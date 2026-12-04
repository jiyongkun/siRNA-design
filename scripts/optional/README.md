# 可选步骤：核对文献中的 siRNA 序列

这一部分不属于主流程。只有需要把已发表文献中的 siRNA 与自己的靶转录本逐一核对时才使用。

## 准备清单

按 `literature.example.tsv` 的格式整理 `literature.tsv`：

| 列名 | 说明 |
|---|---|
| `gene` | 靶基因名，需与 `targets.tsv` 一致 |
| `target` | 文献中的 19 nt 靶序列，用 DNA 写法（T 而不是 U） |
| `source` | 文献标题或 DOI |
| `note` | 物种、细胞系、修饰方式等备注 |

## 运行

1. 在 `config.json` 的 `optional.literature_tsv` 中填入 `literature.tsv` 的路径；
2. 运行：

```bash
python scripts/optional/08_manual_verified.py --config config.json
```

3. 输出 `<workdir>/文献序列.xlsx`。

## 输出说明

- “匹配转录本与位置”给出该序列匹配到的转录本编号与起点；
- “是否与靶转录本一致”为“是”表示序列与至少一条靶转录本完全一致；
- 该步骤只核对序列是否与靶转录本一致，不做脱靶与同家族检查。需要这些信息时，应把文献序列作为候选走一遍主流程的 BLAST 与种子区扫描步骤。

## 说明

文献中的序列可能带有化学修饰或长度差异（例如 21 nt 或 19 nt + dTdT）。本步骤按 19 nt 精确匹配，请先去掉末端 dTdT 等非靶向部分，只保留与 mRNA 配对的 19 nt。
