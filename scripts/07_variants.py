#!/usr/bin/env python3
"""把入选 siRNA 的靶位点映射回基因组，并查询 Ensembl 已知变异。

输出：<workdir>/variants.tsv，同时把变异数写回 siRNA_candidates.xlsx。

说明：该步骤需要访问 Ensembl REST 服务。网络不可用时只打印警告，不影响前面
步骤已经生成的结果；可在 config.json 中设置 optional.variants=false 关闭。

用法：
    python scripts/07_variants.py --config config.json
"""
import argparse
import json
import os
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

from openpyxl import load_workbook

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

REST = "https://rest.ensembl.org"
MAX_WORKERS = 6


def load_map(path):
    mapping = {}
    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                mapping[fields[0]] = fields[1]
    return mapping


def get_json(url, retries=2):
    headers = {
        "Accept": "application/json",
        "User-Agent": "sirna-design-pipeline",
    }
    for _ in range(retries):
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=30) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception:
            continue
    return None


def annotate(species_slug, transcript, start, end):
    """返回 (染色体, 基因组起点, 基因组终点, 变异数, 变异编号列表, 状态)。"""
    region = urllib.parse.quote(f"{start}..{end}", safe=".")
    mapped = get_json(f"{REST}/map/cdna/{transcript}/{region}?species={species_slug}")
    if mapped is None:
        return ("", start, end, 0, [], "查询失败")
    mappings = mapped.get("mappings") or []
    if not mappings:
        return ("", start, end, 0, [], "未映射")
    mapping = mappings[0]
    chromosome = mapping["seq_region_name"]
    genomic_start, genomic_end = mapping["start"], mapping["end"]
    overlaps = get_json(
        f"{REST}/overlap/region/{species_slug}/{chromosome}:{genomic_start}-{genomic_end}"
        f"?feature=variation")
    if overlaps is None:
        return (chromosome, genomic_start, genomic_end, 0, [], "变异查询失败")
    ids = sorted({item["id"] for item in overlaps if item.get("id")})
    return (chromosome, genomic_start, genomic_end, len(ids), ids, "ok")


def main():
    parser = argparse.ArgumentParser(description="查询候选靶位点上的已知变异")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    if not common.p(cfg, "optional.variants", True):
        print("配置中已关闭变异查询，跳过该步骤")
        return

    species_slug = common.species(cfg)["ensembl_slug"]
    work = common.workdir(cfg)
    window = int(cfg["params"]["window"])
    common.require_file(os.path.join(work, "id2gene.tsv"), "先运行 04_blast.py")
    id2gene = load_map(os.path.join(work, "id2gene.tsv"))
    xlsx_path = common.out_path(cfg, "siRNA_candidates.xlsx")
    hits_path = os.path.join(work, "hits_cdna.tsv")
    common.require_file(xlsx_path, "先运行 06_select.py 生成候选序列表")
    common.require_file(hits_path, "先运行 04_blast.py")

    workbook = load_workbook(xlsx_path)
    if "候选序列" not in workbook.sheetnames:
        common.fail(f"{xlsx_path} 中缺少“候选序列”工作表")
    worksheet = workbook["候选序列"]
    header = [cell.value for cell in worksheet[1]]
    if "候选编号" not in header or "基因" not in header:
        common.fail("“候选序列”工作表缺少“候选编号”或“基因”列")
    id_column = header.index("候选编号") + 1
    gene_column = header.index("基因") + 1

    selected_gene = {}
    for row_index in range(2, worksheet.max_row + 1):
        candidate_id = worksheet.cell(row=row_index, column=id_column).value
        if candidate_id:
            selected_gene[candidate_id] = worksheet.cell(row=row_index, column=gene_column).value

    # 每条候选选一致性最高、比对长度最长的完全比对，用于定位基因组坐标（BLAST 表格无表头）
    best = {}
    with open(hits_path, encoding="utf-8") as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            query_id, subject_id = fields[0], fields[1]
            if query_id not in selected_gene:
                continue
            query_gene = selected_gene[query_id]
            if id2gene.get(subject_id, "").lower() != str(query_gene).lower():
                continue
            if not (int(fields[6]) == 1 and int(fields[7]) == window
                    and int(fields[3]) == window and int(fields[5]) == 0):
                continue
            key = (float(fields[2]), int(fields[3]))
            # 查询是反义链，与 cDNA 正义链匹配时 BLAST 会把 subject 坐标反向报告，
            # 因此取较小值作为靶序列在转录本上的起点（1 基）。
            start_on_transcript = min(int(fields[8]), int(fields[9]))
            if query_id not in best or key > best[query_id][0]:
                best[query_id] = (key, subject_id.split(".")[0], start_on_transcript)

    unique_targets = {}
    for query_id, (_, transcript, start) in best.items():
        unique_targets.setdefault((transcript, start), []).append(query_id)

    results = {}
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = {
            executor.submit(annotate, species_slug, transcript, start, start + window - 1):
                (transcript, start)
            for (transcript, start) in unique_targets
        }
        for future in as_completed(futures):
            key = futures[future]
            try:
                results[key] = future.result()
            except Exception:
                results[key] = ("", key[1], key[1] + window - 1, 0, [], "查询失败")

    # 列已存在时复用，避免重复运行时不断新增列
    if "靶位点已知变异数" not in header:
        variant_count_column = len(header) + 1
        worksheet.cell(row=1, column=variant_count_column, value="靶位点已知变异数")
    else:
        variant_count_column = header.index("靶位点已知变异数") + 1
    if "变异 ID（前 3 个）" not in header:
        variant_id_column = variant_count_column + 1
        worksheet.cell(row=1, column=variant_id_column, value="变异 ID（前 3 个）")
    else:
        variant_id_column = header.index("变异 ID（前 3 个）") + 1

    lines = ["候选编号\t基因\tEnsembl转录本\t染色体\t起点\t终点\t变异数\t变异ID"]
    queried = 0
    for row_index in range(2, worksheet.max_row + 1):
        candidate_id = worksheet.cell(row=row_index, column=id_column).value
        if not candidate_id:
            continue
        if candidate_id not in best:
            worksheet.cell(row=row_index, column=variant_count_column, value="未映射")
            continue
        _, transcript, start = best[candidate_id]
        chromosome, genomic_start, genomic_end, count, ids, status = results[(transcript, start)]
        if status == "ok":
            queried += 1
            worksheet.cell(row=row_index, column=variant_count_column, value=count)
            worksheet.cell(row=row_index, column=variant_id_column, value=";".join(ids[:3]))
        else:
            worksheet.cell(row=row_index, column=variant_count_column, value=status)
        gene = worksheet.cell(row=row_index, column=gene_column).value
        lines.append(f"{candidate_id}\t{gene}\t{transcript}\t{chromosome}\t"
                     f"{genomic_start}\t{genomic_end}\t{count}\t{';'.join(ids[:10])}")

    workbook.save(xlsx_path)
    out_path = common.out_path(cfg, "variants.tsv")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"完成：{out_path}（成功查询 {queried}/{len(unique_targets)} 个位点）")
    if queried < len(unique_targets):
        common.eprint("提示：部分位点未能查询，常见原因是网络不通或 Ensembl 无对应转录本")


if __name__ == "__main__":
    main()
