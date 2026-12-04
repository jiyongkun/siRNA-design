#!/usr/bin/env python3
"""从 NCBI 下载靶基因、同家族基因与对照基因的 RefSeq mRNA（GenBank 格式）。

用法：
    python scripts/fetch_targets.py --config config.json [--dry-run] [--force]

targets.tsv 中填了 gene_id 就直接使用；留空则按“基因名 + 物种”检索。
已存在的 targets/<基因名>.gb 默认跳过，方便中断后继续运行。
"""
import argparse
import json
import os
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def get(url, retries=4):
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                return response.read().decode("utf-8", "replace")
        except Exception as exc:  # 网络错误时退避重试
            if attempt == retries - 1:
                common.fail(f"访问 NCBI 失败：{exc}",
                            "检查网络或稍后重试；已经下载的 targets/<基因名>.gb 会保留")
            common.eprint(f"  第 {attempt + 1} 次请求失败，稍后重试：{exc}")
            time.sleep(3 * (attempt + 1))
    return ""


def loads(text, what):
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        common.fail(f"NCBI 返回的内容无法解析（{what}）",
                    "通常是网络中断或 NCBI 暂时不可用，稍后重试")


def eutils_url(endpoint, params, ncbi):
    query = dict(params)
    query.setdefault("tool", "sirna_design_pipeline")
    if ncbi.get("email"):
        query["email"] = ncbi["email"]
    if ncbi.get("api_key"):
        query["api_key"] = ncbi["api_key"]
    return f"{EUTILS}/{endpoint}?{urllib.parse.urlencode(query)}"


def esearch_gene(symbol, organism, ncbi):
    url = eutils_url("esearch.fcgi", {
        "db": "gene",
        "term": f"{symbol}[gene] AND {organism}[orgn]",
        "retmode": "json",
        "retmax": 20,
    }, ncbi)
    data = loads(get(url), "基因检索")
    return data.get("esearchresult", {}).get("idlist", [])


def elink_refseq_rna(gene_id, ncbi):
    url = eutils_url("elink.fcgi", {
        "dbfrom": "gene",
        "db": "nuccore",
        "id": gene_id,
        "linkname": "gene_nuccore_refseqrna",
        "retmode": "json",
    }, ncbi)
    data = loads(get(url), "RefSeq 关联查询")
    out = []
    for linkset in data.get("linksets", []):
        for linkdb in linkset.get("linksetdbs", []):
            if linkdb.get("linkname") == "gene_nuccore_refseqrna":
                out.extend(linkdb.get("links", []))
    return out


def efetch_gb(uids, ncbi):
    if not uids:
        return ""
    url = eutils_url("efetch.fcgi", {
        "db": "nuccore",
        "id": ",".join(uids),
        "rettype": "gbwithparts",
        "retmode": "text",
    }, ncbi)
    return get(url)


def main():
    parser = argparse.ArgumentParser(description="从 NCBI 下载靶基因的 RefSeq mRNA 序列")
    parser.add_argument("--config", help="配置文件路径，默认环境变量 SIRNA_CONFIG 或 config.json")
    parser.add_argument("--dry-run", action="store_true", help="只打印将要下载的内容，不联网")
    parser.add_argument("--force", action="store_true", help="已存在的 GenBank 文件也重新下载")
    args = parser.parse_args()

    cfg = common.load_config(args.config)
    ncbi = cfg.get("ncbi", {})
    sp = common.species(cfg)
    organism = sp.get("ncbi_organism") or sp.get("scientific_name")
    if not organism:
        common.fail("配置缺少 species.ncbi_organism")

    outdir = common.targets_dir(cfg)
    os.makedirs(outdir, exist_ok=True)
    rows = common.load_targets(cfg)
    meta_path = os.path.join(outdir, "metadata.json")
    meta = {"species": sp, "records": {}}
    if os.path.exists(meta_path):
        try:
            with open(meta_path, encoding="utf-8") as f:
                meta = json.load(f)
        except json.JSONDecodeError:
            pass
    meta["species"] = sp

    print(f"物种：{organism}")
    print(f"基因数：{len(rows)}")
    print(f"输出目录：{outdir}")

    for row in rows:
        symbol = row["symbol"]
        path = os.path.join(outdir, f"{symbol}.gb")
        if os.path.exists(path) and os.path.getsize(path) > 0 and not args.force:
            print(f"{symbol}: 已存在，跳过（需要重下请加 --force）")
            continue

        gene_id = row["gene_id"]
        if not gene_id:
            ids = esearch_gene(symbol, organism, ncbi)
            if not ids:
                common.eprint(f"警告：{symbol} 在 NCBI Gene 中未检索到，已跳过")
                continue
            gene_id = ids[0]
            time.sleep(0.4)
        if args.dry_run:
            print(f"[dry-run] {symbol}: GeneID {gene_id}")
            continue

        uids = elink_refseq_rna(gene_id, ncbi)
        print(f"{symbol}（GeneID {gene_id}）：{len(uids)} 条 RefSeq RNA")
        if not uids:
            common.eprint(f"警告：{symbol} 没有关联的 RefSeq RNA，已跳过")
            continue
        gb_text = efetch_gb(uids, ncbi)
        if not gb_text.strip():
            common.eprint(f"警告：{symbol} 下载内容为空，已跳过")
            continue
        with open(path, "w", encoding="utf-8") as f:
            f.write(gb_text)
        meta.setdefault("records", {})[symbol] = {
            "gene_id": gene_id,
            "n_uids": len(uids),
            "gb_file": path,
        }
        time.sleep(0.5)

    if not args.dry_run:
        with open(meta_path, "w", encoding="utf-8") as f:
            json.dump(meta, f, indent=2, ensure_ascii=False)
        print("下载完成")
    else:
        print("dry-run 结束，未写入任何文件")


if __name__ == "__main__":
    main()
