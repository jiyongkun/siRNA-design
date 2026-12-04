#!/usr/bin/env python3
"""（可选）核对手工整理的文献 siRNA 序列是否与靶转录本完全一致。

输入：literature.tsv（gene、target、source、note 四列，见 literature.example.tsv）
输出：<workdir>/文献序列.xlsx

用法：
    python scripts/optional/08_manual_verified.py --config config.json
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import common  # noqa: E402


def read_transcripts(path):
    data = {}
    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            gene, accession, length, cds_start, cds_end, _curated = line.rstrip("\n").split("\t")
            data[accession] = {
                "gene": gene,
                "length": int(length),
                "cds_start": None if cds_start == "None" else int(cds_start),
                "cds_end": None if cds_end == "None" else int(cds_end),
            }
    return data


def revcomp(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def main():
    parser = argparse.ArgumentParser(description="核对文献 siRNA 序列与靶转录本是否一致")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    literature_path = common.p(cfg, "optional.literature_tsv")
    if not literature_path:
        common.fail("配置缺少 optional.literature_tsv",
                    "把 optional.literature_tsv 指向按 literature.example.tsv 格式整理的文件")
    literature_path = common.resolve_path(cfg, literature_path)
    common.require_file(literature_path, "参考 literature.example.tsv 准备文献序列清单")

    target_dir = common.targets_dir(cfg)
    transcripts = read_transcripts(os.path.join(target_dir, "transcripts.tsv"))
    fasta = common.read_fasta(os.path.join(target_dir, "all.fa"))
    accession_seq = {}
    for header, sequence in fasta.items():
        parts = header.split("|")
        if len(parts) >= 2:
            accession_seq[parts[1]] = sequence

    by_gene = {}
    for accession, transcript in transcripts.items():
        by_gene.setdefault(transcript["gene"], []).append(accession)

    df = pd.read_csv(literature_path, sep="\t", dtype=str)
    if "gene" not in df.columns or "target" not in df.columns:
        common.fail("文献序列表必须包含 gene 与 target 两列")

    rows = []
    for _, record in df.iterrows():
        gene = "" if pd.isna(record.get("gene", "")) else str(record.get("gene", "")).strip()
        raw_target = record.get("target", "")
        target = "" if pd.isna(raw_target) else str(raw_target).upper().replace("U", "T").strip()
        hits = []
        for accession in by_gene.get(gene, []):
            position = accession_seq.get(accession, "").find(target)
            if position >= 0:
                hits.append(f"{accession}:{position}")
        rows.append({
            "基因": gene,
            "靶序列": target,
            "正义链 5′→3′": target.replace("T", "U") + "dTdT",
            "反义链 5′→3′": revcomp(target) + "dTdT",
            "匹配转录本与位置": ";".join(hits) if hits else "未匹配",
            "来源": record.get("source", ""),
            "备注": record.get("note", ""),
            "是否与靶转录本一致": "是" if hits else "否",
        })

    out_path = common.out_path(cfg, "文献序列.xlsx")
    pd.DataFrame(rows).to_excel(out_path, index=False)
    matched = sum(1 for row in rows if row["是否与靶转录本一致"] == "是")
    print(f"输出：{out_path}（共 {len(rows)} 条，完全一致 {matched} 条）")


if __name__ == "__main__":
    main()
