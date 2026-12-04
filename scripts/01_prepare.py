#!/usr/bin/env python3
"""解析 NCBI GenBank 记录，提取每个基因的 RefSeq mRNA 序列与编码区坐标。

输出（均在 <workdir>/targets/ 下）：
    transcripts.tsv  每个转录本的长度与 CDS 起点、终点
    targets.fa       靶基因与对照基因的转录本
    family.fa        同家族基因的转录本（只用于交叉检查）
    all.fa           以上两类合并，供结构可及性计算与同家族比对

用法：
    python scripts/01_prepare.py --config config.json
"""
import argparse
import os
import sys

from Bio import SeqIO

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402


def is_mrna(accession):
    return accession.startswith("NM_") or accession.startswith("XM_")


def parse_gene(target_dir, symbol):
    path = os.path.join(target_dir, f"{symbol}.gb")
    if not os.path.exists(path):
        common.eprint(f"警告：找不到 {path}，该基因将被跳过")
        return []
    records = []
    for record in SeqIO.parse(path, "genbank"):
        accessions = record.annotations.get("accessions") or [record.id]
        accession = accessions[0]
        if not is_mrna(accession):
            continue
        sequence = str(record.seq).upper()
        if not sequence:
            continue
        cds_start, cds_end = None, None
        for feature in record.features:
            if feature.type == "CDS":
                cds_start = int(feature.location.start)
                cds_end = int(feature.location.end)
                break
        records.append({
            "gene": symbol,
            "accession": accession,
            "length": len(sequence),
            "cds_start": cds_start,
            "cds_end": cds_end,
            "curated": accession.startswith("NM_"),
            "seq": sequence,
        })
    return records


def write_fasta(path, records):
    with open(path, "w", encoding="utf-8") as f:
        for record in records:
            f.write(f">{record['gene']}|{record['accession']}|{record['cds_start']}|"
                    f"{record['cds_end']}|{record['length']}|{int(record['curated'])}\n")
            sequence = record["seq"]
            for i in range(0, len(sequence), 70):
                f.write(sequence[i:i + 70] + "\n")


def main():
    parser = argparse.ArgumentParser(description="把 GenBank 记录整理成转录本表与 FASTA")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    target_dir = common.targets_dir(cfg)
    design = common.design_genes(cfg)
    family = common.family_genes(cfg)
    if not design:
        common.fail("targets.tsv 中没有 role=target 或 role=control 的基因")

    design_rows, family_rows, all_rows = [], [], []
    for symbol in design:
        records = parse_gene(target_dir, symbol)
        if not records:
            common.eprint(f"警告：{symbol} 没有可用的 RefSeq mRNA 记录")
        design_rows.extend(records)
        all_rows.extend(records)
        print(f"{symbol}：{len(records)} 条 mRNA（其中 NM_ {sum(r['curated'] for r in records)} 条）")
    for symbol in family:
        records = parse_gene(target_dir, symbol)
        family_rows.extend(records)
        all_rows.extend(records)
        print(f"{symbol}（同家族，仅交叉检查）：{len(records)} 条 mRNA")

    if not design_rows:
        common.fail("没有任何靶基因或对照基因得到 mRNA 序列",
                    "检查 targets/<基因名>.gb 是否下载成功，或先运行 fetch_targets.py")

    with open(os.path.join(target_dir, "transcripts.tsv"), "w", encoding="utf-8") as f:
        f.write("gene\taccession\tlength\tcds_start\tcds_end\tcurated\n")
        for record in all_rows:
            f.write(f"{record['gene']}\t{record['accession']}\t{record['length']}\t"
                    f"{record['cds_start']}\t{record['cds_end']}\t{int(record['curated'])}\n")

    write_fasta(os.path.join(target_dir, "targets.fa"), design_rows)
    write_fasta(os.path.join(target_dir, "family.fa"), family_rows)
    write_fasta(os.path.join(target_dir, "all.fa"), design_rows + family_rows)
    print(f"完成：{os.path.join(target_dir, 'transcripts.tsv')}")


if __name__ == "__main__":
    main()
