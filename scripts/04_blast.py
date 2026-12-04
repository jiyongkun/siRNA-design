#!/usr/bin/env python3
"""建立 cDNA 比对库，做全转录组脱靶检查与同家族交叉检查。

输出（均在 <workdir> 下）：
    hits_cdna.tsv    候选反义链与全转录组 cDNA 的比对结果
    hits_family.tsv  候选反义链与同家族基因转录本的比对结果
    id2gene.tsv      Ensembl 转录本编号到基因名的映射

用法：
    python scripts/04_blast.py --config config.json
"""
import argparse
import gzip
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

OUTFMT = ("6 qseqid sseqid pident length mismatch gapopen qstart qend "
          "sstart send qseq sseq")


def run(command):
    print("运行：" + " ".join(command))
    result = subprocess.run(command)
    if result.returncode != 0:
        common.fail(f"命令失败：{command[0]}")


def ensure_fasta(gz_path, fasta_path):
    """若未解压则解压 cDNA 压缩包；重复运行不会重复解压。"""
    if os.path.exists(fasta_path) and os.path.getsize(fasta_path) > 0:
        return
    if not os.path.exists(gz_path):
        common.fail(f"找不到 cDNA 压缩包：{gz_path}",
                    "请从 Ensembl 下载该物种的 cDNA FASTA，并填入 species.ensembl_cdna_gz")
    print("解压 cDNA FASTA")
    os.makedirs(os.path.dirname(fasta_path) or ".", exist_ok=True)
    with gzip.open(gz_path, "rb") as fin, open(fasta_path, "wb") as fout:
        shutil.copyfileobj(fin, fout)


def build_id2gene(fasta_path, out_tsv):
    if (os.path.exists(out_tsv) and os.path.getsize(out_tsv) > 0
            and os.path.getmtime(out_tsv) >= os.path.getmtime(fasta_path)):
        print(f"复用已有的转录本-基因映射：{out_tsv}")
        return
    print("生成转录本编号到基因名的映射（要求 FASTA 标题中含 gene_symbol:）")
    count = 0
    with open(fasta_path, encoding="utf-8", errors="replace") as f, \
            open(out_tsv, "w", encoding="utf-8") as out:
        out.write("transcript\tgene\n")
        for line in f:
            if not line.startswith(">"):
                continue
            accession = line[1:].split()[0]
            gene = ""
            for token in line.split():
                if token.startswith("gene_symbol:"):
                    gene = token.split(":", 1)[1]
                    break
            out.write(f"{accession}\t{gene}\n")
            count += 1
    print(f"  写入 {count} 条转录本")


def main():
    parser = argparse.ArgumentParser(description="用 BLAST 检查候选序列的脱靶情况")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    blastn = common.find_tool(
        "BLASTN", "blastn", "安装 BLAST+ 后 blastn 会出现在 PATH 中，也可以设置环境变量 BLASTN")
    makeblastdb = common.find_tool(
        "MAKEBLASTDB", "makeblastdb",
        "安装 BLAST+ 后 makeblastdb 会出现在 PATH 中，也可以设置环境变量 MAKEBLASTDB")

    paths = common.species_paths(cfg)
    blast_cfg = cfg["blast"]
    word_size = str(blast_cfg["word_size"])
    evalue = str(blast_cfg["evalue"])
    max_targets = str(blast_cfg["max_target_seqs"])
    family_max_targets = str(blast_cfg["family_max_target_seqs"])
    threads = str(int(blast_cfg.get("threads") or 0) or min(16, os.cpu_count() or 4))

    ensure_fasta(paths["ensembl_cdna_gz"], paths["cdna_fa"])
    os.makedirs(os.path.dirname(paths["blast_db"]) or ".", exist_ok=True)
    if not os.path.exists(paths["blast_db"] + ".nin") and not os.path.exists(paths["blast_db"] + ".nsq"):
        print("建立 cDNA BLAST 库（只需建立一次）")
        run([makeblastdb, "-in", paths["cdna_fa"], "-dbtype", "nucl",
             "-out", paths["blast_db"], "-parse_seqids"])

    work = common.workdir(cfg)
    id2gene_path = os.path.join(work, "id2gene.tsv")
    build_id2gene(paths["cdna_fa"], id2gene_path)

    queries = common.out_path(cfg, "queries.fa")
    common.require_file(queries, "先运行 03_generate.py 生成候选序列")
    family_fasta = os.path.join(common.targets_dir(cfg), "all.fa")
    family_db = os.path.join(work, "family_db")

    # 查询是反义链，只能与 cDNA 正义链（数据库的反向链）配对，
    # 因此固定搜索 minus 链，避免把正义链自身的匹配误算成脱靶。
    common_params = ["-task", "blastn-short", "-word_size", word_size,
                     "-evalue", evalue, "-max_hsps", "1", "-dust", "no",
                     "-strand", "minus", "-num_threads", threads, "-outfmt", OUTFMT]

    run([blastn] + common_params + ["-query", queries, "-db", paths["blast_db"],
                                    "-max_target_seqs", max_targets,
                                    "-out", common.out_path(cfg, "hits_cdna.tsv")])

    # 家族 FASTA 的标题是“基因|转录本|坐标”，不是合法序列编号，
    # 因此这里不加 -parse_seqids，否则 makeblastdb 会拒绝建库。
    run([makeblastdb, "-in", family_fasta, "-dbtype", "nucl",
         "-out", family_db])
    run([blastn] + common_params + ["-query", queries, "-db", family_db,
                                    "-max_target_seqs", family_max_targets,
                                    "-out", common.out_path(cfg, "hits_family.tsv")])
    print("BLAST 完成")


if __name__ == "__main__":
    main()
