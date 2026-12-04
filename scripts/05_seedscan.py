#!/usr/bin/env python3
"""统计每条候选的种子区在全转录组其它基因中的精确匹配情况。

种子区（seed region）指反义链第 2–8 位，共 7 nt；它决定 siRNA 与 mRNA 的
初始配对，因此即使整条序列不完全匹配，种子区命中也可能造成脱靶。

输出：<workdir>/seed_hits.tsv

用法：
    python scripts/05_seedscan.py --config config.json
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402
import seedlib  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description="扫描候选序列种子区的全转录组命中")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    paths = common.species_paths(cfg)
    cdna_path = paths["cdna_fa"]
    common.require_file(cdna_path, "先运行 04_blast.py 解压 cDNA 序列")
    family_fasta = os.path.join(common.targets_dir(cfg), "all.fa")
    candidates_path = common.out_path(cfg, "candidates_top.tsv")
    common.require_file(candidates_path, "先运行 03_generate.py 生成候选序列")
    out_path = common.out_path(cfg, "seed_hits.tsv")
    window = int(cfg["params"]["window"])
    family_map = common.family_of(cfg)

    try:
        candidates = pd.read_csv(candidates_path, sep="\t", dtype=str)
    except pd.errors.EmptyDataError:
        common.fail(f"候选表为空：{candidates_path}",
                    "检查 targets.tsv 与前面的过滤条件，或重新运行 03_generate.py")
    rows = []
    seed_of = {}
    for _, row in candidates.iterrows():
        # 反义链第 2–8 位，对应靶序列第 (window-7) 至 (window-1) 位（从 1 计数）
        seed = row["t19"][window - 8:window - 1]
        seed_of[row["cand_id"]] = seed
        rows.append({"cand_id": row["cand_id"], "gene": row["gene"], "seed7": seed})

    seeds = sorted(set(seed_of.values()))
    if not seeds:
        common.fail("没有可扫描的种子区序列")
    print(f"候选 {len(rows)} 条，唯一种子区 {len(seeds)} 个，开始扫描转录组")
    transcriptome_hits = seedlib.scan_transcriptome(cdna_path, seeds)
    family_hits = seedlib.family_hits(family_fasta, seeds)

    lines = ["cand_id\tgene\tseed7\tn_other_genes\ttop_other_genes\tfamily_seed_gene"]
    for row in rows:
        seed = row["seed7"]
        others = sorted(g for g in transcriptome_hits[seed] if g.lower() != row["gene"].lower())
        family_matches = sorted(family_hits[seed] & family_map.get(row["gene"], set()))
        lines.append(f"{row['cand_id']}\t{row['gene']}\t{seed}\t{len(others)}\t"
                     f"{';'.join(others[:5])}\t{';'.join(family_matches)}")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"完成：{out_path}")


if __name__ == "__main__":
    main()
