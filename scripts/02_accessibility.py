#!/usr/bin/env python3
"""计算每个 19 nt 候选片段位置的结构可及性。

结构可及性指 RNA 局部保持单链、容易被 siRNA 结合的程度。这里用 ViennaRNA
的 RNAplfold 计算每个碱基不形成配对（不成对）的概率，再取 19 nt 范围内的平均值。

输出：<workdir>/accessibility.tsv（accession、start0、unpaired_prob）

用法：
    python scripts/02_accessibility.py --config config.json
"""
import argparse
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402


def run_plfold(tool, sequence, target_len, window, maxspan):
    rna = sequence.replace("T", "U")
    fasta = ">q\n"
    for i in range(0, len(rna), 70):
        fasta += rna[i:i + 70] + "\n"
    with tempfile.TemporaryDirectory() as tmpdir:
        result = subprocess.run(
            [tool, "-W", str(window), "-L", str(maxspan), "-u", "1"],
            input=fasta, text=True, cwd=tmpdir, capture_output=True)
        path = os.path.join(tmpdir, "q_lunp")
        if not os.path.exists(path):
            common.eprint(f"  RNAplfold 未生成结果：{result.stderr.strip()[:300]}")
            return []
        per_base = {}
        with open(path, encoding="utf-8") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.split()
                if len(fields) < 2 or not fields[0].isdigit() or fields[1] == "NA":
                    continue
                per_base[int(fields[0])] = float(fields[1])
        out = []
        for start0 in range(0, len(sequence) - target_len + 1):
            values = [per_base.get(pos) for pos in range(start0 + 1, start0 + target_len + 1)]
            if any(v is None for v in values):
                continue
            out.append((start0, sum(values) / target_len))
        return out


def main():
    parser = argparse.ArgumentParser(description="用 RNAplfold 计算候选片段的结构可及性")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()
    cfg = common.load_config(args.config)

    if not common.p(cfg, "params.accessibility.enabled", True):
        print("配置中已关闭结构可及性计算，跳过该步骤（评分时使用默认值）")
        return

    tool = common.find_tool(
        "RNAPLFOLD", "RNAplfold",
        "安装 ViennaRNA 后 RNAplfold 会出现在 PATH 中，也可以设置环境变量 RNAPLFOLD 指向绝对路径")

    target_len = int(common.p(cfg, "params.window", 19))
    window = int(common.p(cfg, "params.accessibility.window", 80))
    maxspan = int(common.p(cfg, "params.accessibility.maxspan", 40))
    fasta_path = os.path.join(common.targets_dir(cfg), "all.fa")
    common.require_file(fasta_path, "先运行 01_prepare.py 生成转录本 FASTA")
    out_path = common.out_path(cfg, "accessibility.tsv")

    sequences = common.read_fasta(fasta_path)
    if not sequences:
        common.fail(f"{fasta_path} 中没有序列")

    processed = 0
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("accession\tstart0\tunpaired_prob\n")
        for header, sequence in sequences.items():
            parts = header.split("|")
            if len(parts) < 2:
                common.eprint(f"警告：跳过无法识别的 FASTA 标题：{header}")
                continue
            accession = parts[1]
            for start0, value in run_plfold(tool, sequence, target_len, window, maxspan):
                f.write(f"{accession}\t{start0}\t{value:.6f}\n")
            processed += 1
            if processed % 10 == 0:
                print(f"已处理 {processed}/{len(sequences)} 条转录本")
    print(f"完成：{out_path}")


if __name__ == "__main__":
    main()
