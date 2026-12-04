#!/usr/bin/env python3
# 通用 7-mer 种子区扫描模块
# 说明：siRNA 反义链第 2–8 位（种子区）对应 mRNA 上的靶序列第 12–18 位
import ahocorasick


def parse_fasta(path):
    """逐个返回 (记录ID, 基因名, 序列)。"""
    name, gene, buf = None, "", []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, gene, "".join(buf)
                head = line[1:].strip()
                name = head.split()[0]
                gene = ""
                for tok in head.split():
                    if tok.startswith("gene_symbol:"):
                        gene = tok.split(":", 1)[1]
                        break
                if not gene and "|" in head:
                    gene = head.split("|")[0]
                buf = []
            else:
                buf.append(line.strip().upper())
    if name:
        yield name, gene, "".join(buf)


def scan_transcriptome(fa_path, seeds, cap=None):
    """返回 seed -> 基因名集合；cap 为 None 时不限制。"""
    A = ahocorasick.Automaton()
    for s in seeds:
        A.add_word(s, s)
    A.make_automaton()
    hits = {s: set() for s in seeds}
    for _, gene, seq in parse_fasta(fa_path):
        if not gene:
            continue
        for _, s in A.iter(seq):
            if cap is None or len(hits[s]) < cap:
                hits[s].add(gene)
    return hits


def family_hits(family_fa, seeds):
    """返回 seed -> 命中的同家族基因集合。"""
    fam = {}
    for _, gene, seq in parse_fasta(family_fa):
        fam.setdefault(gene, []).append(seq)
    out = {s: set() for s in seeds}
    for s in seeds:
        for gene, seqs in fam.items():
            if any(s in seq for seq in seqs):
                out[s].add(gene)
    return out
