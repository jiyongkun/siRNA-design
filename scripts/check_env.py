#!/usr/bin/env python3
"""运行前的环境自检：Python 版本、依赖包、外部程序与配置文件。

用法：
    python scripts/check_env.py --config config.json

发现问题时会列出具体缺项与安装建议。
"""
import argparse
import importlib
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

PACKAGES = [
    ("pandas", "pandas"),
    ("Bio", "biopython"),
    ("openpyxl", "openpyxl"),
    ("ahocorasick", "pyahocorasick"),
]


def check_python():
    if sys.version_info < (3, 8):
        return [f"Python 版本过低（当前 {sys.version.split()[0]}），请安装 Python 3.8 或更高版本"]
    print(f"Python：{sys.version.split()[0]}")
    return []


def check_packages(problems):
    for module, package in PACKAGES:
        try:
            importlib.import_module(module)
            print(f"依赖包：{package} 已安装")
        except Exception:
            problems.append(f"缺少 Python 依赖包 {package}（pip install {package}）")


def find_tool(env_var, command):
    return os.environ.get(env_var) or shutil.which(command)


def check_tools(cfg, problems):
    for env_var, command in (("BLASTN", "blastn"), ("MAKEBLASTDB", "makeblastdb")):
        path = find_tool(env_var, command)
        if path:
            print(f"外部程序：{command} -> {path}")
        else:
            problems.append(f"找不到 {command}（安装 BLAST+，或设置环境变量 {env_var}）")
    if common.p(cfg, "params.accessibility.enabled", True):
        path = find_tool("RNAPLFOLD", "RNAplfold")
        if path:
            print(f"外部程序：RNAplfold -> {path}")
        else:
            problems.append("找不到 RNAplfold（安装 ViennaRNA，或设置环境变量 RNAPLFOLD；"
                            "也可以把 params.accessibility.enabled 设为 false 暂时跳过）")
    else:
        print("结构可及性计算已关闭，不检查 RNAplfold")


def check_inputs(cfg, problems):
    print(f"输出目录：{common.workdir(cfg)}")
    targets_path = common.resolve_path(cfg, cfg["inputs"]["targets_tsv"])
    if not os.path.exists(targets_path):
        problems.append(f"找不到靶基因清单 {targets_path}（复制 targets.example.tsv 后修改）")
        return
    try:
        rows = common.load_targets(cfg)
        print(f"靶基因清单：{targets_path}（{len(rows)} 个基因）")
    except SystemExit:
        problems.append("靶基因清单格式有误，请参考 targets.example.tsv")
        return

    paths = common.species_paths(cfg)
    if os.path.exists(paths["cdna_fa"]) and os.path.getsize(paths["cdna_fa"]) > 0:
        print(f"cDNA 序列：{paths['cdna_fa']}")
    elif os.path.exists(paths["ensembl_cdna_gz"]):
        print(f"cDNA 压缩包：{paths['ensembl_cdna_gz']}（首次运行会自动解压）")
    else:
        print(f"提示：尚未准备 cDNA 序列，运行到 BLAST 步骤前需要放到 {paths['ensembl_cdna_gz']}")


def main():
    parser = argparse.ArgumentParser(description="检查运行环境与配置")
    parser.add_argument("--config", help="配置文件路径")
    args = parser.parse_args()

    problems = check_python()
    cfg = common.load_config(args.config)
    check_packages(problems)
    check_tools(cfg, problems)
    check_inputs(cfg, problems)

    if problems:
        print("\n发现以下问题：", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        sys.exit(1)
    print("\n环境检查通过，可以开始运行。")


if __name__ == "__main__":
    main()
