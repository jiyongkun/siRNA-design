#!/usr/bin/env bash
# 一键运行 siRNA 设计流程。
#
# 用法：
#   bash run_all.sh                          # 使用同目录下的 config.json
#   bash run_all.sh path/to/config.json      # 指定配置文件
#   bash run_all.sh -c path/to/config.json
#
# 可选环境变量：
#   PYTHON=/path/to/python   指定 Python 解释器（默认 python3）
#   SIRNA_ENV=/path/to/env   指定 conda 环境目录，会把其 bin 目录加入 PATH
set -euo pipefail

usage() {
  cat <<'EOF'
用法：bash run_all.sh [-c] [config.json]

  -c, --config FILE   指定配置文件；省略时使用同目录下的 config.json
  -h, --help          显示本帮助

可选环境变量：
  PYTHON       Python 解释器，默认 python3
  SIRNA_ENV    conda 环境目录，例如 /path/to/miniconda3/envs/sirna-design
EOF
}

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="$HERE/config.json"

while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help)
      usage
      exit 0
      ;;
    -c|--config)
      if [[ $# -lt 2 ]]; then
        echo "错误：$1 后面需要跟配置文件路径" >&2
        exit 2
      fi
      CONFIG="$2"
      shift 2
      ;;
    *)
      CONFIG="$1"
      shift
      ;;
  esac
done

PYTHON="${PYTHON:-python3}"
if ! command -v "$PYTHON" >/dev/null 2>&1; then
  echo "错误：找不到 Python 解释器 $PYTHON，请安装 Python 3.8 或以上版本" >&2
  exit 1
fi

if [[ -n "${SIRNA_ENV:-}" ]]; then
  export PATH="$SIRNA_ENV/bin:$PATH"
fi

# 先把相对路径的配置文件转成绝对路径，避免切换到脚本目录后找不到
if [[ "$CONFIG" != /* ]]; then
  CONFIG="$PWD/$CONFIG"
fi

if [[ ! -f "$CONFIG" ]]; then
  echo "错误：找不到配置文件 $CONFIG" >&2
  echo "请先复制 config.example.json 为 config.json 并修改。" >&2
  exit 1
fi

cd "$HERE"

step() {
  local title="$1"
  shift
  echo
  echo "===== $title ====="
  "$@"
}

step "环境与配置检查" "$PYTHON" scripts/check_env.py --config "$CONFIG"
step "1/7 下载靶基因序列" "$PYTHON" scripts/fetch_targets.py --config "$CONFIG"
step "2/7 整理转录本与坐标" "$PYTHON" scripts/01_prepare.py --config "$CONFIG"
step "3/7 计算结构可及性" "$PYTHON" scripts/02_accessibility.py --config "$CONFIG"
step "4/7 列举候选并评分" "$PYTHON" scripts/03_generate.py --config "$CONFIG"
step "5/7 全转录组脱靶比对" "$PYTHON" scripts/04_blast.py --config "$CONFIG"
step "6/7 种子区扫描" "$PYTHON" scripts/05_seedscan.py --config "$CONFIG"
step "7/7 排除、排序与出表" "$PYTHON" scripts/06_select.py --config "$CONFIG"
step "附加步骤：已知变异查询" "$PYTHON" scripts/07_variants.py --config "$CONFIG"

LITERATURE="$("$PYTHON" -c 'import json, sys; c = json.load(open(sys.argv[1], encoding="utf-8-sig")); print((c.get("optional") or {}).get("literature_tsv") or "")' "$CONFIG")"
if [[ -n "$LITERATURE" ]]; then
  step "附加步骤：文献序列核对" "$PYTHON" scripts/optional/08_manual_verified.py --config "$CONFIG"
fi

echo
echo "全部步骤完成，结果见配置中的 project.workdir。"
