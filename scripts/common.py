#!/usr/bin/env python3
"""配置读取、路径解析与基因清单工具。

所有可调参数都来自 config.json。本模块负责：
- 用默认值补全配置，缺项时给出明确提示；
- 把相对路径统一按 config.json 所在目录解析；
- 查找并校验外部程序与输入文件。
"""
import copy
import json
import os
import shutil
import sys

DEFAULTS = {
    "project": {
        "name": "sirna_design",
        "workdir": "runs/sirna_design",
    },
    "species": {
        "scientific_name": "",
        "ncbi_organism": "",
        "assembly": "",
        "ensembl_slug": "",
        "ensembl_cdna_gz": "db/cdna.fa.gz",
        "cdna_fa": "db/cdna.fa",
        "blast_db": "db/cdna",
    },
    "inputs": {
        "targets_tsv": "targets.tsv",
    },
    "params": {
        "window": 19,
        "terminal_avoid_nt": 50,
        "gc_min": 35,
        "gc_max": 55,
        "max_homopolymer": 3,
        "sense_first_base": "GC",
        "antisense_first_base": "AU",
        "pre_blast_n": 300,
        "n_select": 20,
        "n_positive_controls": 2,
        "n_negative_controls": 3,
        "random_seed": 20260101,
        "weights": {
            "ui_tei": 10,
            "reynolds": 10,
            "amarzguioui": 10,
            "accessibility": 25,
            "gc": 15,
            "position": 15,
            "coverage": 15,
        },
        "gc_target": 45,
        "gc_penalty_per_pct": 1.5,
        "position_scores": {
            "full": 15,
            "near_end": 10,
            "utr": 5,
            "unknown": 10,
        },
        "accessibility": {
            "enabled": True,
            "window": 80,
            "maxspan": 40,
            "fallback": 0.4,
        },
        "exclusions": {
            "perfect_match": True,
            "non_central_single_mismatch": True,
            "family_min_identity": 94.0,
            "family_seed": True,
        },
        "mismatch_penalty": 3,
        "mismatch_penalty_cap": 15,
        "overlap_block_nt": 17,
        "overlap_penalty_from_nt": 10,
        "overlap_penalty": 3,
        "overlap_penalty_cap": 9,
    },
    "blast": {
        "word_size": 7,
        "evalue": 10,
        "max_target_seqs": 5000,
        "family_max_target_seqs": 100,
        "threads": 0,
    },
    "ncbi": {
        "email": "",
        "api_key": "",
    },
    "optional": {
        "variants": True,
        "literature_tsv": "",
    },
}

VALID_ROLES = {"target", "control", "family"}


def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)


def fail(message, hint=None):
    text = message if not hint else f"{message}\n提示：{hint}"
    sys.exit(text)


def default_config_path():
    return os.environ.get("SIRNA_CONFIG") or os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "config.json")


def _deep_merge(base, override):
    """把用户配置合并到默认配置上，嵌套字典逐层合并。"""
    merged = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def _validate(cfg):
    sp = cfg["species"]
    if not (sp.get("ncbi_organism") or sp.get("scientific_name")):
        fail("配置缺少 species.ncbi_organism",
             "请填写 NCBI 检索用的物种名，例如 Mus musculus 或 Homo sapiens")
    for key in ("ensembl_slug", "cdna_fa", "blast_db"):
        if not sp.get(key):
            fail(f"配置缺少 species.{key}", "请参考 config.example.json 的 species 部分")
    if not sp.get("ensembl_cdna_gz") and not os.path.exists(resolve_path(cfg, sp["cdna_fa"])):
        fail("既没有 cDNA 压缩包，也没有解压后的 cDNA FASTA",
             "请设置 species.ensembl_cdna_gz，或把 species.cdna_fa 指向已有的 FASTA 文件")
    params = cfg["params"]
    if int(params["window"]) != 19:
        fail("当前版本只支持 19 nt 的 siRNA 候选片段（params.window 必须为 19）",
             "三套经验规则与种子区位置都是按 19 nt 定义的")
    if float(params["gc_min"]) >= float(params["gc_max"]):
        fail("params.gc_min 必须小于 params.gc_max")
    if int(params["n_select"]) < 1:
        fail("params.n_select 必须大于 0")
    if int(params["pre_blast_n"]) < int(params["n_select"]):
        fail("params.pre_blast_n 不能小于 params.n_select",
             "送 BLAST 的候选数必须不少于最终保留数")


def load_config(path=None):
    path = os.path.abspath(path or default_config_path())
    if not os.path.exists(path):
        fail(f"找不到配置文件：{path}",
             "先复制 config.example.json 为 config.json，再按注释修改")
    try:
        with open(path, encoding="utf-8-sig") as f:
            user_cfg = json.load(f)
    except json.JSONDecodeError as exc:
        fail(f"config.json 格式错误：第 {exc.lineno} 行第 {exc.colno} 列：{exc.msg}",
             "常见原因是多了或少了逗号、引号不成对")
    if not isinstance(user_cfg, dict):
        fail("config.json 的最外层必须是 { ... }")

    cfg = _deep_merge(DEFAULTS, user_cfg)
    cfg["_config_path"] = path
    cfg["_config_dir"] = os.path.dirname(path)
    cfg["_workdir"] = resolve_path(cfg, cfg["project"]["workdir"])
    _validate(cfg)
    os.makedirs(targets_dir(cfg), exist_ok=True)
    return cfg


def resolve_path(cfg, path):
    """相对路径按 config.json 所在目录解析。"""
    if not path:
        return path
    return path if os.path.isabs(path) else os.path.normpath(os.path.join(cfg["_config_dir"], path))


def species_paths(cfg):
    """返回已解析为绝对路径的 cDNA 压缩包、FASTA 与 BLAST 库前缀。"""
    sp = cfg["species"]
    return {
        "ensembl_cdna_gz": resolve_path(cfg, sp["ensembl_cdna_gz"]),
        "cdna_fa": resolve_path(cfg, sp["cdna_fa"]),
        "blast_db": resolve_path(cfg, sp["blast_db"]),
    }


def workdir(cfg):
    return cfg["_workdir"]


def targets_dir(cfg):
    return os.path.join(cfg["_workdir"], "targets")


def out_path(cfg, name):
    return os.path.join(cfg["_workdir"], name)


def _targets_tsv(cfg):
    return resolve_path(cfg, cfg["inputs"]["targets_tsv"])


def require_file(path, hint):
    if not os.path.exists(path):
        fail(f"找不到文件：{path}", hint)


def load_targets(cfg):
    """读取 targets.tsv，返回 symbol, gene_id, role, family_group 四列。"""
    path = _targets_tsv(cfg)
    require_file(path, "请参考 targets.example.tsv 准备靶基因清单")
    rows, seen = [], set()
    with open(path, encoding="utf-8-sig") as f:
        header = [h.strip() for h in f.readline().rstrip("\n").split("\t")]
        if "symbol" not in header and "gene" not in header:
            fail("targets.tsv 缺少 symbol 列", "第一行应为表头：symbol\tgene_id\trole\tfamily_group")
        for line_no, line in enumerate(f, start=2):
            line = line.rstrip("\n")
            if not line.strip():
                continue
            values = line.split("\t")
            if len(values) < len(header):
                values += [""] * (len(header) - len(values))
            d = dict(zip(header, values))
            d["symbol"] = (d.get("symbol") or d.get("gene") or "").strip()
            d["gene_id"] = (d.get("gene_id") or "").strip()
            d["role"] = (d.get("role") or "target").strip()
            d["family_group"] = (d.get("family_group") or "").strip()
            if not d["symbol"]:
                continue
            if d["role"] not in VALID_ROLES:
                fail(f"targets.tsv 第 {line_no} 行 role={d['role']} 不合法",
                     "role 只能是 target、control 或 family")
            if d["symbol"] in seen:
                fail(f"targets.tsv 中基因名重复：{d['symbol']}", "每个基因只保留一行")
            seen.add(d["symbol"])
            rows.append(d)
    if not rows:
        fail(f"targets.tsv 中没有基因记录：{path}")
    return rows


def by_role(cfg, *roles):
    return [r["symbol"] for r in load_targets(cfg) if r["role"] in roles]


def design_genes(cfg):
    """需要生成候选的基因：靶基因与阳性对照。"""
    return by_role(cfg, "target", "control")


def target_genes(cfg):
    return by_role(cfg, "target")


def control_genes(cfg):
    return by_role(cfg, "control")


def family_genes(cfg):
    return by_role(cfg, "family")


def all_genes(cfg):
    return [r["symbol"] for r in load_targets(cfg)]


def family_of(cfg):
    """同一 family_group 内互为同家族（不含自身）。"""
    groups = {}
    for r in load_targets(cfg):
        if r["family_group"]:
            groups.setdefault(r["family_group"], set()).add(r["symbol"])
    out = {}
    for grp in groups.values():
        for symbol in grp:
            out[symbol] = grp - {symbol}
    return out


def gene_id(cfg, symbol):
    for r in load_targets(cfg):
        if r["symbol"] == symbol:
            return r["gene_id"]
    return ""


def p(cfg, dotted, default=None):
    """按点号路径读取参数，例如 p(cfg, 'params.n_select')。"""
    cur = cfg
    for key in dotted.split("."):
        if not isinstance(cur, dict) or key not in cur:
            return default
        cur = cur[key]
    return cur


def species(cfg):
    return cfg.get("species", {})


def find_tool(env_var, command, hint):
    """优先用环境变量指定可执行文件，否则在 PATH 中查找。"""
    path = os.environ.get(env_var) or shutil.which(command)
    if not path:
        fail(f"找不到程序 {command}", hint)
    return path


def read_fasta(path):
    """读取 FASTA，返回 {header: sequence}。"""
    seqs = {}
    name = None
    buf = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].strip()
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs
