#!/usr/bin/env python3
"""逐个列举 19 nt 候选片段，执行硬性过滤与规则评分。

输出（均在 <workdir> 下）：
    candidates_top.tsv  每个基因得分最高的若干候选
    queries.fa          送 BLAST 的反义链序列
    summary.tsv         每个基因在各过滤环节的剩余数量

用法：
    python scripts/03_generate.py --config config.json
"""
import argparse
import os
import random
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def gc_pct(sequence):
    return 100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence)


def max_run(sequence):
    best = current = 1
    for i in range(1, len(sequence)):
        current = current + 1 if sequence[i] == sequence[i - 1] else 1
        best = max(best, current)
    return best


def max_gc_run(sequence):
    best = current = 0
    for base in sequence:
        current = current + 1 if base in "GC" else 0
        best = max(best, current)
    return best


def has_direct_repeat(sequence, k=4):
    """是否存在长度为 k 的重复片段（Reynolds 规则使用）。"""
    for i in range(len(sequence) - k + 1):
        if sequence.find(sequence[i:i + k], i + 1) != -1:
            return True
    return False


def hard_pass(candidate, params):
    """硬性条件：长度、GC、连续相同碱基、正义链与反义链 5′ 首位碱基。"""
    if len(candidate) != params["window"]:
        return False
    if any(base not in "ACGT" for base in candidate):
        return False
    gc = gc_pct(candidate)
    if gc < params["gc_min"] or gc > params["gc_max"]:
        return False
    if max_run(candidate) > params["max_homopolymer"]:
        return False
    if candidate[0] not in params["sense_first_base"]:
        return False
    # 反义链 5′ 第 1 位是靶序列 3′ 末位碱基的互补碱基
    antisense_first = chr(COMPLEMENT[ord(candidate[-1])]).replace("T", "U")
    if antisense_first not in params["antisense_first_base"]:
        return False
    return True


def ui_tei(candidate):
    """Ui-Tei 规则，共 4 条，每条 1 分。"""
    antisense = revcomp(candidate)
    score = 0
    if candidate[0] in "GC":
        score += 1
    if antisense[0] in "AT":
        score += 1
    if sum(1 for base in antisense[:7] if base in "AT") >= 4:
        score += 1
    if max_gc_run(candidate) <= 9:
        score += 1
    return score


def reynolds(candidate):
    """Reynolds 规则，共 8 条，每条 1 分。"""
    score = 0
    gc = gc_pct(candidate)
    if 30 <= gc <= 52:
        score += 1
    if sum(1 for base in candidate[14:19] if base in "AT") >= 3:
        score += 1
    if not has_direct_repeat(candidate, 4):
        score += 1
    if candidate[18] == "A":
        score += 1
    if candidate[2] == "A":
        score += 1
    if candidate[9] == "T":
        score += 1
    if candidate[18] in "AT":
        score += 1
    if candidate[12] != "G":
        score += 1
    return score


def amarzguioui(candidate):
    """Amarzguioui 规则，共 6 条，每条 1 分。"""
    score = 0
    gc = gc_pct(candidate)
    if 30 <= gc <= 50:
        score += 1
    if candidate[18] in "AT":
        score += 1
    if candidate[0] in "GC":
        score += 1
    if sum(1 for base in candidate[12:19] if base in "AT") >= 4:
        score += 1
    if candidate[18] == "A":
        score += 1
    if candidate[12] != "G":
        score += 1
    return score


def read_transcripts(path):
    transcripts = {}
    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            gene, accession, length, cds_start, cds_end, curated = line.rstrip("\n").split("\t")
            transcripts[accession] = {
                "gene": gene,
                "length": int(length),
                "cds_start": None if cds_start == "None" else int(cds_start),
                "cds_end": None if cds_end == "None" else int(cds_end),
                "curated": curated == "1",
                "seq": None,
            }
    return transcripts


def load_accessibility(path):
    values = {}
    if not os.path.exists(path):
        return values
    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            accession, start0, probability = line.rstrip("\n").split("\t")
            values[(accession, int(start0))] = float(probability)
    return values


def position_score(start0, transcript, params):
    """候选片段落在 CDS/UTR 不同位置时的得分。"""
    scores = params["position_scores"]
    if transcript["cds_start"] is None:
        return scores["unknown"]
    window = params["window"]
    if start0 + window <= transcript["cds_start"] or start0 >= transcript["cds_end"]:
        return scores["utr"]
    distance_start = start0 - transcript["cds_start"]
    distance_end = transcript["cds_end"] - (start0 + window)
    return scores["full"] if distance_start >= 50 and distance_end >= 50 else scores["near_end"]


def main():
    parser = argparse.ArgumentParser(description="列举候选片段并计算规则得分")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    params = cfg["params"]
    window = int(params["window"])
    weights = params["weights"]
    fallback = params["accessibility"]["fallback"]
    target_dir = common.targets_dir(cfg)
    out_tsv = common.out_path(cfg, "candidates_top.tsv")
    queries_path = common.out_path(cfg, "queries.fa")
    summary_path = common.out_path(cfg, "summary.tsv")
    design = common.design_genes(cfg)

    transcripts = read_transcripts(os.path.join(target_dir, "transcripts.tsv"))
    sequences = common.read_fasta(os.path.join(target_dir, "all.fa"))
    for header, sequence in sequences.items():
        accession = header.split("|")[1]
        if accession in transcripts:
            transcripts[accession]["seq"] = sequence
    accessibility = load_accessibility(common.out_path(cfg, "accessibility.tsv"))

    gene_accessions = defaultdict(list)
    for accession, transcript in transcripts.items():
        gene_accessions[transcript["gene"]].append(accession)

    summary_lines = ["gene\ttranscripts\thard_pass\tunique_candidates\tkept_for_blast"]
    all_rows = []
    query_count = 0

    with open(queries_path, "w", encoding="utf-8") as query_file:
        for gene in design:
            accessions = [a for a in gene_accessions.get(gene, []) if transcripts[a]["seq"]]
            if not accessions:
                common.eprint(f"警告：{gene} 没有可用序列")
                summary_lines.append(f"{gene}\t0\t0\t0\t0")
                continue
            curated = [a for a in accessions if transcripts[a]["curated"]]
            curated_set = set(curated) if curated else set(accessions)
            denominator = len(curated_set)

            occurrences = defaultdict(list)
            n_pass = 0
            for accession in accessions:
                transcript = transcripts[accession]
                sequence = transcript["seq"]
                length = len(sequence)
                for start0 in range(0, length - window + 1):
                    if start0 + window > length - params["terminal_avoid_nt"]:
                        continue
                    candidate = sequence[start0:start0 + window]
                    if not hard_pass(candidate, params):
                        continue
                    n_pass += 1
                    occurrences[candidate].append((accession, start0))

            rows = []
            for candidate, positions in occurrences.items():
                gc = gc_pct(candidate)
                ui, rey, ama = ui_tei(candidate), reynolds(candidate), amarzguioui(candidate)
                values = [accessibility[(a, i)] for a, i in positions if (a, i) in accessibility]
                accessibility_mean = sum(values) / len(values) if values else fallback
                best_position = max(position_score(i, transcripts[a], params) for a, i in positions)
                covered = len({a for a, i in positions if a in curated_set})
                coverage = covered / denominator if denominator else 0
                gc_score = max(0.0, weights["gc"] - params["gc_penalty_per_pct"] * abs(gc - params["gc_target"]))
                base = (
                    ui / 4 * weights["ui_tei"]
                    + rey / 8 * weights["reynolds"]
                    + ama / 6 * weights["amarzguioui"]
                    + weights["accessibility"] * accessibility_mean
                    + gc_score
                    + best_position
                    + weights["coverage"] * coverage
                )
                rows.append({
                    "gene": gene,
                    "t19": candidate,
                    "sense": candidate.replace("T", "U"),
                    "antisense": revcomp(candidate).replace("T", "U"),
                    "gc": round(gc, 1),
                    "ui": ui,
                    "rey": rey,
                    "ama": ama,
                    "acc": round(accessibility_mean, 4),
                    "pos": best_position,
                    "coverage": round(coverage, 3),
                    "base": round(base, 2),
                    "n_occ": len(positions),
                    "primary_acc": positions[0][0],
                    "primary_start": positions[0][1],
                    "all_accs": ";".join(sorted({a for a, _ in positions})),
                })

            rows.sort(key=lambda r: (-r["base"], r["t19"]))
            kept = rows[:params["pre_blast_n"]]
            for k, row in enumerate(kept, 1):
                row["cand_id"] = f"{gene}_c{k:03d}"
                all_rows.append(row)
                query_file.write(f">{row['cand_id']}\n{revcomp(row['t19'])}\n")
                query_count += 1
            summary_lines.append(f"{gene}\t{len(accessions)}\t{n_pass}\t{len(rows)}\t{len(kept)}")
            print(f"{gene}：转录本 {len(accessions)}，硬性条件通过 {n_pass} 个片段，"
                  f"去重后候选 {len(rows)}，送 BLAST {len(kept)}")

        # 阴性对照：打乱序列，固定随机种子保证可复现
        rng = random.Random(params["random_seed"])
        scrambled = []
        tries = 0
        while len(scrambled) < params["n_negative_controls"] and tries < 200000:
            tries += 1
            sequence = "".join(rng.choice("ACGT") for _ in range(window))
            if (hard_pass(sequence, params)
                    and params["gc_target"] - 5 <= gc_pct(sequence) <= params["gc_target"] + 5
                    and sequence not in scrambled):
                scrambled.append(sequence)
        if not scrambled:
            common.eprint("警告：未能生成合适的阴性对照序列")
        for k, sequence in enumerate(scrambled, 1):
            query_id = f"Scrambled_s{k:02d}"
            all_rows.append({
                "gene": "Scrambled",
                "cand_id": query_id,
                "t19": sequence,
                "sense": sequence.replace("T", "U"),
                "antisense": revcomp(sequence).replace("T", "U"),
                "gc": round(gc_pct(sequence), 1),
                "ui": ui_tei(sequence),
                "rey": reynolds(sequence),
                "ama": amarzguioui(sequence),
                "acc": 0.5,
                "pos": 0,
                "coverage": 0.0,
                "base": 0.0,
                "n_occ": 0,
                "primary_acc": "",
                "primary_start": 0,
                "all_accs": "",
            })
            query_file.write(f">{query_id}\n{revcomp(sequence)}\n")
            query_count += 1

    columns = ["gene", "cand_id", "t19", "sense", "antisense", "gc", "ui", "rey", "ama",
               "acc", "pos", "coverage", "base", "n_occ", "primary_acc", "primary_start", "all_accs"]
    with open(out_tsv, "w", encoding="utf-8") as f:
        f.write("\t".join(columns) + "\n")
        for row in all_rows:
            f.write("\t".join(str(row[c]) for c in columns) + "\n")
    with open(summary_path, "w", encoding="utf-8") as f:
        f.write("\n".join(summary_lines) + "\n")
    print(f"查询序列 {query_count} 条，写入 {queries_path}")


if __name__ == "__main__":
    main()
