#!/usr/bin/env python3
"""合并 BLAST 与种子区扫描结果，执行硬性排除条件、扣分、排序与入选。

输出（均在 <workdir> 下）：
    siRNA_candidates.xlsx  候选序列、汇总、订单表、对照与被排除候选
    duplexes.fasta         入选双链（正义链与反义链，末端为 dTdT）
    controls.fasta         阳性对照与阴性对照双链

用法：
    python scripts/06_select.py --config config.json
"""
import argparse
import os
import sys
from collections import defaultdict

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402


def load_id2gene(path):
    mapping = {}
    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                mapping[fields[0]] = fields[1]
    return mapping


def load_transcripts(path):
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
            }
    return transcripts


def full_length_alignment(fields, window):
    length, gap = int(fields[3]), int(fields[5])
    qstart, qend = int(fields[6]), int(fields[7])
    return qstart == 1 and qend == window and length == window and gap == 0


def seed_match(query_seq, subject_seq):
    return len(query_seq) >= 8 and len(query_seq) == len(subject_seq) and query_seq[1:8] == subject_seq[1:8]


def load_seed_hits(path):
    info = {}
    if not os.path.exists(path):
        return info
    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            info[fields[0]] = {
                "n": int(fields[3]),
                "family": [x for x in fields[5].split(";") if x],
            }
    return info


def main():
    parser = argparse.ArgumentParser(description="执行硬性排除、排序并生成候选序列表与订单表")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    params = cfg["params"]
    exclusions = params["exclusions"]
    window = int(params["window"])
    work = common.workdir(cfg)
    target_dir = common.targets_dir(cfg)

    for name in ("id2gene.tsv", "candidates_top.tsv", "hits_cdna.tsv",
                 "hits_family.tsv", "seed_hits.tsv", "summary.tsv"):
        common.require_file(os.path.join(work, name), "请先按顺序运行前面的步骤")

    id2gene = load_id2gene(os.path.join(work, "id2gene.tsv"))
    transcripts = load_transcripts(os.path.join(target_dir, "transcripts.tsv"))
    seed_info = load_seed_hits(os.path.join(work, "seed_hits.tsv"))
    family_map = common.family_of(cfg)
    genes = common.target_genes(cfg)
    controls = common.control_genes(cfg)

    gene_curated, gene_all = defaultdict(set), defaultdict(set)
    for accession, transcript in transcripts.items():
        gene_all[transcript["gene"]].add(accession)
        if transcript["curated"]:
            gene_curated[transcript["gene"]].add(accession)

    try:
        df = pd.read_csv(os.path.join(work, "candidates_top.tsv"), sep="\t")
    except pd.errors.EmptyDataError:
        common.fail("候选表为空", "检查 targets.tsv 与前面的过滤条件，或重新运行 03_generate.py")
    candidates = df.to_dict("records")
    candidate_gene = {row["cand_id"]: row["gene"] for row in candidates}

    perfect = defaultdict(set)
    single_mm = defaultdict(set)
    single_mm_position = defaultdict(dict)
    family_best = defaultdict(float)
    family_seed = defaultdict(bool)

    # 全转录组 cDNA 比对：完全匹配与单错配（BLAST 表格无表头）
    with open(os.path.join(work, "hits_cdna.tsv"), encoding="utf-8") as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            query_id, subject_id = fields[0], fields[1]
            mismatches = int(fields[4])
            query_gene = candidate_gene.get(query_id, "")
            subject_gene = id2gene.get(subject_id, "")
            if not query_gene or not subject_gene:
                continue
            if subject_gene.lower() == query_gene.lower():
                continue
            if not full_length_alignment(fields, window):
                continue
            query_seq, subject_seq = fields[10], fields[11]
            if mismatches == 0 and exclusions.get("perfect_match", True):
                perfect[query_id].add(subject_gene)
            elif mismatches == 1:
                single_mm[query_id].add(subject_gene)
                differences = [i + 1 for i, (a, b) in enumerate(zip(query_seq, subject_seq)) if a != b]
                if differences:
                    single_mm_position[query_id][subject_gene] = differences[0]

    # 同家族基因比对：整条一致性与种子区一致性
    with open(os.path.join(work, "hits_family.tsv"), encoding="utf-8") as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            query_id, subject_id = fields[0], fields[1]
            identity = float(fields[2])
            query_gene = candidate_gene.get(query_id, "")
            subject_gene = subject_id.split("|")[0]
            if subject_gene not in family_map.get(query_gene, set()):
                continue
            if not full_length_alignment(fields, window):
                continue
            family_best[query_id] = max(family_best[query_id], identity)
            if seed_match(fields[10], fields[11]):
                family_seed[query_id] = True

    rows, rejected, scrambled_info = [], [], []
    for row in candidates:
        query_id = row["cand_id"]
        seed = seed_info.get(query_id, {"n": 0, "family": []})
        if row["gene"] == "Scrambled":
            scrambled_info.append({
                "cand_id": query_id,
                "t19": row["t19"],
                "sense": row["sense"],
                "antisense": row["antisense"],
                "gc": row["gc"],
                "perfect": len(perfect[query_id]),
                "onemm": len(single_mm[query_id]),
                "seed": seed["n"],
            })
            continue

        reasons = []
        if perfect[query_id]:
            reasons.append("与其它基因完全匹配：" + ",".join(sorted(perfect[query_id])[:3]))
        if family_best[query_id] >= exclusions.get("family_min_identity", 94.0):
            reasons.append(f"与同家族基因一致性 {family_best[query_id]:.2f}%")
        if (family_seed[query_id] or seed["family"]) and exclusions.get("family_seed", True):
            reasons.append("与同家族基因种子区完全匹配：" + ",".join(seed["family"] or ["同家族"]))
        if exclusions.get("non_central_single_mismatch", True):
            risky = [(gene, pos) for gene, pos in single_mm_position[query_id].items()
                     if pos not in (9, 10, 11)]
            if risky:
                reasons.append("与其它基因非中央区单错配：" +
                               ",".join(f"{gene}（第{pos}位）" for gene, pos in sorted(risky)[:3]))
        if reasons:
            rejected.append({
                "基因": row["gene"],
                "候选编号": query_id,
                "排除原因": "；".join(reasons),
            })
            continue

        penalty = min(params["mismatch_penalty_cap"],
                      params["mismatch_penalty"] * len(single_mm[query_id]))
        final_score = float(row["base"]) - penalty
        rows.append({
            "gene": row["gene"],
            "cand_id": query_id,
            "t19": row["t19"],
            "sense": row["sense"],
            "antisense": row["antisense"],
            "gc": row["gc"],
            "ui": int(row["ui"]),
            "rey": int(row["rey"]),
            "ama": int(row["ama"]),
            "acc": row["acc"],
            "pos": int(row["pos"]),
            "coverage": row["coverage"],
            "base": row["base"],
            "penalty": penalty,
            "final": round(final_score, 2),
            "n_occ": int(row["n_occ"]),
            "primary_acc": row["primary_acc"],
            "primary_start": int(row["primary_start"]),
            "all_accs": row["all_accs"],
            "perfect": len(perfect[query_id]),
            "onemm": len(single_mm[query_id]),
            "seed": seed["n"],
            "fam_best": family_best[query_id],
        })

    out_rows, duplex_fasta, control_fasta, control_rows = [], [], [], []
    for gene in genes:
        gene_rows = [x for x in rows if x["gene"] == gene]
        gene_rows.sort(key=lambda x: (-x["final"], x["cand_id"]))
        selected, pool = [], list(gene_rows)
        while len(selected) < params["n_select"] and pool:
            best_index, best_effective = None, None
            for index, candidate in enumerate(pool):
                overlap_count, blocked = 0, False
                for chosen in selected:
                    if chosen["primary_acc"] == candidate["primary_acc"]:
                        overlap = max(
                            0,
                            min(chosen["primary_start"] + window, candidate["primary_start"] + window)
                            - max(chosen["primary_start"], candidate["primary_start"]),
                        )
                        if overlap >= params["overlap_block_nt"]:
                            blocked = True
                            break
                        if overlap >= params["overlap_penalty_from_nt"]:
                            overlap_count += 1
                if blocked:
                    continue
                effective = candidate["final"] - min(
                    params["overlap_penalty_cap"], params["overlap_penalty"] * overlap_count)
                if best_effective is None or effective > best_effective:
                    best_index, best_effective = index, effective
            if best_index is None:
                break
            selected.append(pool.pop(best_index))

        for k, candidate in enumerate(selected, 1):
            accession = candidate["primary_acc"]
            transcript = transcripts.get(accession, {})
            start0 = candidate["primary_start"]
            if transcript.get("cds_start") is None:
                region, distance = "未知", ""
            elif start0 + window <= transcript["cds_start"]:
                region, distance = "5′UTR", ""
            elif start0 >= transcript["cds_end"]:
                region, distance = "3′UTR", ""
            else:
                region, distance = "CDS", start0 - transcript["cds_start"]
            candidate["rank"] = k
            candidate["region"] = region
            candidate["dist"] = distance
            candidate["name"] = f"{gene}-si{k:02d}"
            matched = {a for a in str(candidate.get("all_accs", "")).split(";") if a}
            curated_count = len(gene_curated[gene])
            all_count = len(gene_all[gene])
            if curated_count:
                candidate["cov_count"] = (f"{len(matched & gene_curated[gene])}/{curated_count} "
                                          f"({len(matched)}/{all_count})")
            else:
                candidate["cov_count"] = f"无 NM_ 转录本（{len(matched)}/{all_count}）"
            out_rows.append(candidate)
            duplex_fasta.append(
                f">{candidate['name']}_sense\n{candidate['sense']}dTdT\n"
                f">{candidate['name']}_antisense\n{candidate['antisense']}dTdT\n")
        if len(selected) < params["n_select"]:
            common.eprint(f"{gene}：只有 {len(selected)} 条通过硬性排除条件")

    # 阳性对照：来自 role=control 的基因
    for control_gene in controls:
        gene_rows = [x for x in rows if x["gene"] == control_gene]
        gene_rows.sort(key=lambda x: (-x["final"], x["cand_id"]))
        for k, candidate in enumerate(gene_rows[:params["n_positive_controls"]], 1):
            name = f"{control_gene}-si{k:02d}"
            control_fasta.append(
                f">{name}_sense\n{candidate['sense']}dTdT\n"
                f">{name}_antisense\n{candidate['antisense']}dTdT\n")
            control_rows.append({
                "名称": name,
                "类型": f"阳性对照（{control_gene}）",
                "正义链 5′→3′": candidate["sense"] + "dTdT",
                "反义链 5′→3′": candidate["antisense"] + "dTdT",
                "说明": f"完全匹配 {candidate['perfect']} 个基因，"
                        f"单错配 {candidate['onemm']} 个基因，种子区命中 {candidate['seed']} 个基因",
            })

    # 阴性对照：优先选完全匹配、种子区命中、单错配都最少的打乱序列
    scrambled_info.sort(key=lambda x: (x["perfect"], x["seed"], x["onemm"]))
    if scrambled_info:
        chosen = next((x for x in scrambled_info
                       if x["perfect"] == 0 and x["seed"] == 0 and x["onemm"] == 0),
                      scrambled_info[0])
        control_fasta.append(
            f">Negative-control_sense\n{chosen['sense']}dTdT\n"
            f">Negative-control_antisense\n{chosen['antisense']}dTdT\n")
        control_rows.append({
            "名称": "Negative-control",
            "类型": "阴性对照（打乱序列）",
            "正义链 5′→3′": chosen["sense"] + "dTdT",
            "反义链 5′→3′": chosen["antisense"] + "dTdT",
            "说明": f"完全匹配 {chosen['perfect']} 个基因，单错配 {chosen['onemm']} 个基因，"
                    f"种子区命中 {chosen['seed']} 个基因",
        })
    else:
        common.eprint("警告：没有可用的阴性对照序列")

    with open(os.path.join(work, "controls.fasta"), "w", encoding="utf-8") as f:
        f.writelines(control_fasta)
    with open(os.path.join(work, "duplexes.fasta"), "w", encoding="utf-8") as f:
        f.writelines(duplex_fasta)

    main_columns = [
        ("基因", "gene"), ("候选编号", "cand_id"), ("候选名称", "name"),
        ("基因内排名", "rank"), ("靶序列（19 nt）", "t19"),
        ("正义链 5′→3′", "sense"), ("反义链 5′→3′", "antisense"), ("GC%", "gc"),
        ("Ui-Tei 规则（0–4）", "ui"), ("Reynolds 规则（0–8）", "rey"),
        ("Amarzguioui 规则（0–6）", "ama"),
        ("结构可及性（0–1）", "acc"), ("位点位置得分", "pos"),
        ("NM_ 转录本覆盖比例", "coverage"), ("匹配转录本数（NM_/全部）", "cov_count"),
        ("规则总分", "base"), ("脱靶扣分", "penalty"), ("最终得分", "final"),
        ("完全匹配的其它基因数", "perfect"), ("单错配的其它基因数", "onemm"),
        ("种子区命中的其它基因数", "seed"), ("同家族最高一致性%", "fam_best"),
        ("主匹配转录本", "primary_acc"), ("起始位置（从 0 计数）", "primary_start"),
        ("所在区域", "region"), ("距 CDS 起点", "dist"),
        ("匹配到的全部转录本", "all_accs"),
    ]
    df_out = pd.DataFrame(
        [{label: row.get(key, "") for label, key in main_columns} for row in out_rows],
        columns=[label for label, _ in main_columns])
    if not df_out.empty:
        df_out["正义链 5′→3′"] = df_out["正义链 5′→3′"] + "dTdT"
        df_out["反义链 5′→3′"] = df_out["反义链 5′→3′"] + "dTdT"

    summary_input = pd.read_csv(os.path.join(work, "summary.tsv"), sep="\t")
    rejected_df = pd.DataFrame(rejected)
    summary_rows = []
    for gene in genes:
        source = summary_input[summary_input["gene"] == gene]
        selected_count = sum(1 for row in out_rows if row["gene"] == gene)
        rejected_count = 0 if rejected_df.empty else int((rejected_df["基因"] == gene).sum())
        summary_rows.append({
            "基因": gene,
            "转录本数": int(source["transcripts"].iloc[0]) if len(source) else 0,
            "硬性条件通过片段数": int(source["hard_pass"].iloc[0]) if len(source) else 0,
            "去重后候选数": int(source["unique_candidates"].iloc[0]) if len(source) else 0,
            "送 BLAST 数": int(source["kept_for_blast"].iloc[0]) if len(source) else 0,
            "硬性排除数": rejected_count,
            "最终入选": selected_count,
            "说明": "" if selected_count == params["n_select"]
                    else f"达到全部条件的不足 {params['n_select']} 条",
        })

    order = df_out[["候选名称", "正义链 5′→3′", "反义链 5′→3′"]].copy()
    order.columns = ["名称", "正义链 (5′→3′)", "反义链 (5′→3′)"]
    order["修饰"] = "无"
    order["纯化"] = "HPLC"
    order["退火"] = "是"
    order["规格"] = "1 OD"

    out_xlsx = common.out_path(cfg, "siRNA_candidates.xlsx")
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        df_out.to_excel(writer, sheet_name="候选序列", index=False)
        pd.DataFrame(summary_rows).to_excel(writer, sheet_name="汇总", index=False)
        order.to_excel(writer, sheet_name="订单表", index=False)
        if control_rows:
            pd.DataFrame(control_rows).to_excel(writer, sheet_name="对照", index=False)
        if not rejected_df.empty:
            rejected_df.to_excel(writer, sheet_name="被排除候选", index=False)

    # 便于阅读的格式：加粗表头、冻结首行、按内容调整列宽、覆盖率显示为百分比
    workbook = load_workbook(out_xlsx)
    for worksheet in workbook.worksheets:
        worksheet.freeze_panes = "A2"
        for cell in worksheet[1]:
            cell.font = Font(bold=True)
        for column_cells in worksheet.columns:
            values = [len(str(cell.value)) for cell in column_cells if cell.value is not None]
            width = min(max(values or [8]) + 2, 48)
            worksheet.column_dimensions[get_column_letter(column_cells[0].column)].width = width
    worksheet = workbook["候选序列"]
    header = [cell.value for cell in worksheet[1]]
    if "NM_ 转录本覆盖比例" in header:
        coverage_column = header.index("NM_ 转录本覆盖比例") + 1
        for row_index in range(2, worksheet.max_row + 1):
            worksheet.cell(row=row_index, column=coverage_column).number_format = "0.0%"
    workbook.save(out_xlsx)
    print(f"输出：{out_xlsx}")


if __name__ == "__main__":
    main()
