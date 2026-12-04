![siRNA 设计流程：从靶基因到候选双链](./docs/images/banner.png)

# siRNA 设计流程

下载靶基因转录本，寻找 19 nt 候选位点，检查结构可及性、脱靶匹配和同家族相似性，最后给出排序后的候选表、合成订单表和双链 FASTA。

**新手先看「快速开始」** · [结果怎么看](#结果怎么看) · [遇到问题](#常见问题)

*仅用于科研阶段的序列筛选，不保证敲低效率，也不能替代实验验证；不得直接用于临床或治疗。*

图片未显示时，可直接打开[横幅原图](docs/images/banner.png)。

---

## 先弄懂：这个流程会做什么

siRNA（小干扰 RNA）在这里指一段 19 nt（nt 表示核苷酸数）的双链 RNA。它的**反义链**（也叫引导链）能与靶 mRNA（信使 RNA，携带基因编码信息）互补配对，引导细胞降解靶 mRNA。流程要做的，就是从靶基因的 mRNA 上选出适合实验测试的 19 nt 片段。

第一次接触这些名词，可以先看这张表：

| 名词 | 在这里的意思 |
|---|---|
| 转录本 | 一个基因转录出的 RNA 序列；同一基因可能有多种转录本 |
| CDS（编码区） | 转录本中会被翻译成蛋白质的部分 |
| UTR（非翻译区） | CDS 两端不翻译成蛋白质的部分，分为 5′UTR 和 3′UTR |
| 脱靶 | 候选除了目标基因外，还可能与其它基因的转录本发生结合 |
| 种子区 | 反义链第 2–8 位，共 7 nt；这段序列参与识别靶 mRNA |
| BLAST | 把一条序列与大量序列逐一比较、找出相似区域的程序 |

你只需要准备两类输入：

1. **靶基因清单**：要设计哪些基因、哪些基因只用于同家族比较、哪个基因作为阳性对照；
2. **该物种的 Ensembl cDNA 文件**：包含已知转录本序列，用来检查候选是否与其它基因明显相似。cDNA 是由 mRNA 得到的 DNA 序列；在本流程中，可以直接把它理解为用于比对的转录本序列集合。

最终最重要的文件是：

```text
<project.workdir>/siRNA_candidates.xlsx
```

使用模板默认配置时，这个文件是 `runs/human_example/siRNA_candidates.xlsx`；如果你修改过 `project.workdir`，请到实际指定的目录查找。

其中的 **「订单表」** 可以交给序列合成供应商核对，**「候选序列」** 用于比较和挑选，**「汇总」** 用于查看基因为什么没有达到预期数量。

> **它不能保证什么？**
>
> - 得分高不代表敲低效率一定高；得分只用于同一基因内部的候选排序。
> - 比对只覆盖你提供的 Ensembl cDNA 文件，不包含内含子、未注释转录本、个体变异和所有细胞内的实际情况，因此不能称为“全基因组绝对特异”。
> - 流程不代替实验验证，也不自动设计特殊化学修饰；如需 2′-O-甲基（一种核糖修饰）、硫代磷酸酯（一种磷酸骨架修饰）等，应另行确认实验方案和供应商要求。

## 目录

- [先弄懂：这个流程会做什么](#先弄懂这个流程会做什么)
- [快速开始](#快速开始)
- [第一步：安装运行环境](#第一步安装运行环境)
- [第二步：准备物种 cDNA 文件](#第二步准备物种-cdna-文件)
- [第三步：填写基因清单和配置](#第三步填写基因清单和配置)
- [第四步：运行并查看结果](#第四步运行并查看结果)
- [结果怎么看](#结果怎么看)
- [基因角色与家族分组](#基因角色与家族分组)
- [候选序列的结构](#候选序列的结构)
- [筛选、打分与排除规则](#筛选打分与排除规则)
- [常用参数](#常用参数)
- [输出文件清单](#输出文件清单)
- [换物种或换一批基因](#换物种或换一批基因)
- [只想重跑其中一步](#只想重跑其中一步)
- [可选功能](#可选功能)
- [常见问题](#常见问题)
- [结果解释与实验验证](#结果解释与实验验证)
- [目录结构](#目录结构)
- [引用与致谢](#引用与致谢)
- [许可](#许可)

---

## 快速开始

如果这是第一次使用，按下面的顺序操作即可：

| 顺序 | 要做的事 | 完成标志 |
|---|---|---|
| 1 | 安装 Python 依赖、BLAST+ 和 ViennaRNA | `check_env.py` 不再报告缺少程序或 Python 包 |
| 2 | 下载所研究物种的 Ensembl cDNA 压缩包 | `db/` 中有对应的 `.fa.gz` 文件 |
| 3 | 复制并修改 `config.json` 和 `targets.tsv` | 物种名、数据库路径、基因清单正确 |
| 4 | 运行 `bash run_all.sh` | 终端出现“全部步骤完成” |
| 5 | 打开 `siRNA_candidates.xlsx` | 先看「汇总」，再看「候选序列」和「订单表」 |

以下命令默认在 Linux 或 macOS 终端中执行，并假定当前位于 `pipeline/` 目录。若目录不同，请先进入实际路径：

```bash
cd /path/to/pipeline
```

---

## 第一步：安装运行环境

流程需要：

- Python 3.8 或更高版本；
- Python 包：`pandas`、`biopython`、`openpyxl`、`pyahocorasick`；
- BLAST+ 的 `blastn` 和 `makeblastdb`，用于序列相似性比对；
- ViennaRNA 的 `RNAplfold`，用于计算 RNA 局部结构；
- 网络能访问 NCBI E-utilities；查询已知变异时还需要访问 Ensembl REST。

### 方式 A：用 conda 一次装好（推荐）

```bash
conda env create -f environment.yml
conda activate sirna-design
```

### 方式 B：使用已有 Python 环境

```bash
python3 -m pip install -r requirements.txt
```

然后另行安装 BLAST+ 和 ViennaRNA，并确认下面三个命令能在终端中找到：

```bash
blastn -version
makeblastdb -version
RNAplfold --version
```

如果不在 `PATH` 中，也可以用环境变量指定可执行文件的绝对路径：

```bash
export BLASTN=/path/to/blastn
export MAKEBLASTDB=/path/to/makeblastdb
export RNAPLFOLD=/path/to/RNAplfold
```

> 如果暂时无法安装 ViennaRNA，可以先把 `params.accessibility.enabled` 改为 `false`。流程仍能运行，但结构可及性一项使用默认值，候选排序所依据的信息会减少。

---

## 第二步：准备物种 cDNA 文件

从 Ensembl FTP 下载该物种的 **cDNA all** FASTA 文件。FASTA 是一种保存序列的文本格式；Ensembl 官方文件的标题含有 `gene_symbol:`，程序据此把转录本编号转换成基因名。

### 人类示例：GRCh38（主示例）

```bash
mkdir -p db
wget -c "https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz" \
  -O db/Homo_sapiens.GRCh38.cdna.all.fa.gz
```

### 小鼠示例：GRCm39（附加示例）

```bash
mkdir -p db
wget -c "https://ftp.ensembl.org/pub/current_fasta/mus_musculus/cdna/Mus_musculus.GRCm39.cdna.all.fa.gz" \
  -O db/Mus_musculus.GRCm39.cdna.all.fa.gz
```

其他物种可在 Ensembl FTP 的 `pub/current_fasta/<物种目录>/cdna/` 下查找。文件名通常为：

```text
<物种名>.<基因组版本>.cdna.all.fa.gz
```

下载后不需要手动解压，也不需要手动建立 BLAST 数据库；首次运行到比对步骤时会自动处理，以后重复使用。

**正式项目建议固定 Ensembl 版本。** `current_fasta` 会随数据库更新而变化。若需要长期可重复，可把 URL 中的 `current_fasta` 换成具体版本目录，例如 `release-115/fasta/...`，并在实验记录中写明版本和文件校验值。

---

## 第三步：填写基因清单和配置

### 1. 复制模板

```bash
cp config.example.json config.json
cp targets.example.tsv targets.tsv
```

`config.json` 是 JSON 格式，字符串、数字和布尔值的写法要与模板保持一致。JSON **不能写 `//` 注释**，最后一个字段后也不能多写逗号。

### 2. 修改 `config.json` 中最关键的几项

人类示例通常只需确认：

```json
{
  "project": {
    "name": "human_example",
    "workdir": "runs/human_example"
  },
  "species": {
    "ncbi_organism": "Homo sapiens",
    "ensembl_slug": "homo_sapiens",
    "ensembl_cdna_gz": "db/Homo_sapiens.GRCh38.cdna.all.fa.gz",
    "cdna_fa": "db/human_cdna.fa",
    "blast_db": "db/human_cdna"
  },
  "inputs": {
    "targets_tsv": "targets.tsv"
  }
}
```

如果改用小鼠，只需把 `project` 和 `species` 中的这些字段替换为：

```text
"name": "mouse_example",
"workdir": "runs/mouse_example",
"scientific_name": "Mus musculus",
"assembly": "GRCm39",
"ncbi_organism": "Mus musculus",
"ensembl_slug": "mus_musculus",
"ensembl_cdna_gz": "db/Mus_musculus.GRCm39.cdna.all.fa.gz",
"cdna_fa": "db/mouse_cdna.fa",
"blast_db": "db/mouse_cdna"
```

路径规则：`targets_tsv`、cDNA 和输出目录的相对路径，都以 **`config.json` 所在目录**为基准，而不是以你执行命令时所在的目录为基准。也可以直接写绝对路径。

**`project.name` 只是名称记录，不会自动创建或改变输出目录。** 如果把项目名从 `human_example` 改成 `my_project`，也要把 `project.workdir` 改成例如 `runs/my_project`，否则结果仍写入原来的 `runs/human_example`。

`ensembl_slug` 用于已知变异查询，例如 `mus_musculus`、`homo_sapiens`。如果它填写错误，变异标注可能失败，但不影响已经生成的候选序列。

### 3. 修改 `targets.tsv`

第一行必须是表头，各列之间用 **Tab 制表符**分隔：

```text
symbol	gene_id	role	family_group
TP53	7157	target	P53
TP63	8626	family	P53
EGFR	1956	target	ERBB
ERBB2	2064	family	ERBB
MYC	4609	target	
GAPDH	2597	control	
```

| 列名 | 是否必填 | 怎么填 |
|---|---|---|
| `symbol` | 必填 | 官方基因符号，例如 `TP53`；需与下载的 `<基因名>.gb` 文件名一致 |
| `gene_id` | 建议填写 | NCBI Gene 的数字编号，例如 `7157`；**不是 `NM_` 转录本编号**。留空会按“基因名 + 物种”自动检索 |
| `role` | 必填 | `target`、`family` 或 `control`；留空时按 `target` 处理 |
| `family_group` | 可留空 | 同一家族或同一相似性检查组的名称；同组基因互为比较对象 |

用 Excel 编辑时，请选择“另存为 → 文本文件（制表符分隔）”，不要直接保存为 `.xlsx`，并确认文件名仍为 `targets.tsv`。

第一次试跑建议只保留 **1 个靶基因、1 个家族基因和 1 个对照基因**，先确认环境和网络可用；正式设计时再加入全部基因。模板附带 3 个靶基因、2 个家族基因和 1 个对照基因，首次完整运行会比单基因示例更耗时。

### 4. 先做环境检查

```bash
python scripts/check_env.py --config config.json
```

检查通过后再运行完整流程。需要注意：**cDNA 尚未下载时，这一步只显示提示，不会判定为失败**，所以还要确认 `species.ensembl_cdna_gz` 指向的文件确实存在。

---

## 第四步：运行并查看结果

### 一键运行

```bash
bash run_all.sh
```

也可以指定另一份配置：

```bash
bash run_all.sh -c /path/to/config.json
```

如果使用固定的 conda 环境目录：

```bash
SIRNA_ENV=/path/to/miniconda3/envs/sirna-design bash run_all.sh
```

或明确指定 Python：

```bash
PYTHON=/path/to/miniconda3/envs/sirna-design/bin/python bash run_all.sh
```

运行过程中，终端会依次显示：

![七步流程：下载、整理、结构可及性计算、候选生成与评分、比对、种子区扫描、排序导出](./docs/images/workflow.gif)

*动图：主流程的 7 个步骤。动图未播放时可打开 [GIF 原图](docs/images/workflow.gif)、[静态图](docs/images/workflow.png)或[可编辑矢量图](docs/images/workflow.svg)。*

已知变异查询是附加步骤；网络不可用时只会提示部分位点查询失败，不会删除前面的候选结果。

### 先看「汇总」

打开 `runs/<项目名>/siRNA_candidates.xlsx` 的 **「汇总」** 工作表。这张表回答：每个基因从转录本到最终候选，数量在哪一步减少。

- **硬性条件通过片段数**：所有转录本中通过长度、GC 等基础条件的片段总数，包含不同转录本上的重复序列；
- **去重后候选数**：相同 19 nt 序列合并后的数量；
- **送 BLAST 数**：按初步得分截取前 `pre_blast_n` 条后的数量；
- **硬性排除数**：因完全匹配、同家族高一致性、同家族种子区匹配或非中央区单错配而被排除的数量；
- **最终入选**：经过排序和重叠避让后实际写入结果表的数量。

如果“最终入选”少于 `n_select`，先看前三项数量，再参考 [候选不足 20 条](#某个基因最终不足-20-条)。

---

## 结果怎么看

### 「候选序列」中的重点列

这张表用于比较候选，不建议只按“最终得分”从高到低直接订购。先理解下面几列：

| 列名 | 含义与用途 |
|---|---|
| `候选名称` | 最终排名名称，例如 `TP53-si01`；订单表使用这个名称 |
| `候选编号` | 内部编号，例如 `TP53_c001`，用于关联 BLAST、种子区和变异结果 |
| `基因内排名` | 同一基因内的入选顺序，从 1 开始 |
| `靶序列（19 nt）` | 靶 mRNA 上的 19 nt 序列，使用 DNA 写法（T，而不是 U） |
| `正义链 / 反义链 5′→3′` | 最终给出的两条 RNA 序列，末尾已加 `dTdT` |
| `GC%` | 19 nt 中 G 和 C 所占百分比 |
| `Ui-Tei / Reynolds / Amarzguioui` | 三套经验规则的原始满足条数，分别为 0–4、0–8、0–6；不是折算后的得分 |
| `结构可及性（0–1）` | 19 nt 内每个碱基不形成配对的平均概率；越高表示越可能保持单链、便于结合 |
| `位点位置得分` | CDS 内部、CDS 两端附近、UTR 或位置未知对应的得分 |
| `NM_ 转录本覆盖比例` | 候选序列出现在多少条 NM_ 转录本中；有 NM_ 时只以该基因的 NM_ 转录本总数为分母 |
| `匹配转录本数（NM_/全部）` | 同时给出 NM_ 覆盖数和全部转录本覆盖数，避免两者口径混淆 |
| `规则总分` | 三套规则、结构、GC、位置和转录本覆盖折算后的总分，满分 100 |
| `脱靶扣分 / 最终得分` | 其它基因单错配带来的扣分，以及扣分后的分数；不包含选择时临时计算的重叠扣分 |
| `完全匹配的其它基因数` | 与其它基因转录本 19/19 完全相同的数量；通过筛选的候选应为 0 |
| `单错配的其它基因数` | 与其它基因仅有 1 个碱基差异的基因数量；只作风险参考和扣分依据 |
| `种子区命中的其它基因数` | 种子区对应的 7 nt 靶序列在多少个其它基因中出现；**只作参考，不参与排序扣分** |
| `同家族最高一致性%` | 与同家族基因的 19 nt 完整比对中，最高的碱基一致比例 |
| `主匹配转录本 / 起始位置` | 用于填写位置和进行重叠避让的转录本及起点；**起点从 0 开始计数** |
| `所在区域 / 距 CDS 起点` | 按主匹配转录本填写的 5′UTR、CDS、3′UTR 或未知，以及相对 CDS 起点的距离 |
| `匹配到的全部转录本` | 包含该 19 nt 序列的所有 RefSeq 转录本编号，用分号分隔 |
| `靶位点已知变异数 / 变异 ID` | 成功查询 Ensembl 后附加；查询失败或未映射时会显示相应状态，不能直接解释为“没有变异” |

补充说明：

- **NM_** 是 NCBI 人工审编的 mRNA 参考序列，**XM_** 是计算预测的转录本。没有 NM_ 时，流程可以使用 XM_，但会在覆盖列标注“无 NM_ 转录本”，并改用该基因全部可用转录本计算覆盖比例。
- 同一条 19 nt 序列如果出现在多个转录本上，只保留一行。位置得分取这些转录本中的最高项，而“所在区域”按主匹配转录本填写。
- “种子区命中数”的数值可能很大。它统计的是含相应 7 nt 序列的**其它基因数**，不是已经证实的脱靶位点数量，也不代表一定会发生种子区介导的脱靶。

### 「订单表」

订单表只保留候选名称、两条链和下单选项：

- 正义链和反义链均按 **5′→3′** 方向书写；
- 19 nt 靶向序列使用 RNA 碱基 `A/U/C/G`，末尾的 `dTdT` 是 DNA 写法的 3′ 端突出；
- 预填了 `修饰=无`、`纯化=HPLC`、`退火=是`、`规格=1 OD`。

这些预填项只是供核对的默认下单信息，**不代表流程已经进行了退火、纯化或质量检测**。

提交订单前，建议逐项核对：

- 基因名称与候选编号是否对应你的靶基因；
- 正义链和反义链是否按 5′→3′ 阅读，不要把两条链的方向弄反；
- 两条链末尾的 `dTdT` 是否与供应商的合成要求一致；
- 是否需要退火、HPLC 纯化、特定规格或化学修饰；
- 阳性对照是否就是你实验室已有体系使用的对照。

### 「对照」

- **阳性对照**：从 `role=control` 的基因中按相同规则选出的前几条候选。例如 `GAPDH` 对照是针对该基因筛出的候选序列，**不等于已经实验验证有效的通用阳性对照**。如果实验室已有确定序列，可直接使用已有序列，或用文献核对步骤检查。
- **阴性对照**：随机生成的序列。`n_negative_controls` 控制先生成多少条候选打乱序列，最终从中选择一条完全匹配、种子区命中和单错配都最少的序列；只有成功生成可用的打乱序列时才会导出。
- `controls.fasta` 包含阳性对照和阴性对照；`duplexes.fasta` 只包含正式 `target` 基因的入选双链，不包含对照。

### 「被排除候选」

只有存在被排除候选时才会出现这张表。它列出候选编号和主要排除原因，例如：

- 与某个其它基因完全匹配；
- 与同家族基因的一致性达到阈值；
- 与同家族基因的种子区完全匹配；
- 与其它基因存在非中央区单错配。

---

## 基因角色与家族分组

`role` 决定一个基因是否生成候选、是否进入最终订单，以及是否只用于比较。

![target、family、control 三种基因角色的区别](./docs/images/gene_roles.png)

图片未显示时，可直接打开[角色示意图原图](docs/images/gene_roles.png)。

| 角色 | 下载转录本 | 生成候选 | 进入 target 订单 | 主要用途 |
|---|---:|---:|---:|---|
| `target` | 是 | 是 | 是 | 为该基因设计并保留候选 |
| `family` | 是 | 否 | 否 | 提供同家族转录本，只用于交叉检查 |
| `control` | 是 | 是 | 否，进入「对照」和 `controls.fasta` | 选择阳性对照候选 |

`family_group` 的规则：

- 同一组内的基因互为同家族比较对象，**包括两个都是 `target` 的情况**；
- 组名只是文本标签，例如 `DGAT`、`ACSS`，不需要与官方分类名称一致；
- 不准备做同家族检查时，把 `family_group` 留空即可；
- 不要为了“凑分组”把不相似的基因放在同一组，否则会增加不必要的排除。

---

## 候选序列的结构

下图解释了订单表中 19 nt 区域、反义链位置编号、种子区、中央区和末端 `dTdT` 的关系。

![siRNA 正义链、反义链、种子区第 2–8 位、中央区第 9–11 位和 dTdT 示意图](./docs/images/candidate_anatomy.png)

图片未显示时，可直接打开[序列结构原图](docs/images/candidate_anatomy.png)。

- **种子区**：反义链第 2–8 位，共 7 nt，参与对靶 mRNA 的早期识别；
- **中央区**：反义链第 9–11 位。默认情况下，其它基因在这个区域发生单错配不会直接排除，但会扣分；错配在第 9–11 位之外则直接排除；
- **dTdT**：加在两条链 3′ 端的两个 DNA 碱基，不计入 19 nt 的 GC、规则得分和匹配长度；
- 图中的位置编号从每条链各自的 **5′ 端**开始，因此正义链和反义链的编号方向相反。

---

## 筛选、打分与排除规则

### 1. 必须先通过的硬性条件

以下条件不满足时，候选不会进入评分：

- 长度为 19 nt，且只含 `A/C/G/T`；
- GC 含量在 `gc_min` 与 `gc_max` 之间，默认 **35%–55%**，包含边界；
- 同一碱基连续出现不超过 `max_homopolymer` 个；默认值为 3，因此连续 4 个相同碱基会被淘汰；
- 正义链 5′ 第 1 位为 G 或 C；
- 反义链 5′ 第 1 位为 A 或 U；
- 靶片段之后至少保留 `terminal_avoid_nt` 个转录本末端碱基，默认 50 nt，避免位点过于靠近转录本 3′ 末端。

### 2. 经验规则与综合得分

三套经验规则分别统计满足的条目数，再折算到配置的权重。**表中的“满分”是折算后的得分上限，不是原始规则条目数。**

| 评分项 | 原始范围或计算方式 | 默认权重/满分 |
|---|---|---:|
| Ui-Tei 规则 | 满足 4 条中的几条，原始 0–4 分；按 `ui / 4` 折算 | 10 |
| Reynolds 规则 | 满足 8 条中的几条，原始 0–8 分；按 `rey / 8` 折算 | 10 |
| Amarzguioui 规则 | 满足 6 条中的几条，原始 0–6 分；按 `ama / 6` 折算 | 10 |
| 结构可及性 | 19 nt 内单碱基不成对概率的平均值，范围 0–1；没有可用数值时使用 `fallback` | 25 |
| GC 接近 45% | 15 − 1.5 ×（GC% 与 45 之差的绝对值），最低为 0 | 15 |
| 靶位点位置 | 完全位于 CDS 内且距 CDS 两端至少 50 nt：15；与 CDS 有重叠但不满足前一项：10；完全位于 UTR：5；CDS 位置未知：10 | 15 |
| NM_ 转录本覆盖比例 | 覆盖比例 × 15；没有 NM_ 时改用全部转录本 | 15 |

权重可以在 `params.weights` 中调整。默认总分为 100。改变权重后需要重新生成候选，因为候选排序和 `cand_id` 都可能变化。

### 3. 送 BLAST 前的数量限制

每个基因先按“规则总分”排序，只保留前 `pre_blast_n` 条进入比对，默认 300 条。这个设置用于控制运行时间；如果去重后的候选很多、但最终大量被排除，可以适当增大该值。

### 4. 最终硬性排除条件

默认情况下，出现以下任一情况会被排除：

1. 与其它基因的转录本在 19 nt 完整比对中 **19/19 完全匹配**；
2. 与同家族基因的 19 nt 完整比对一致性达到 `family_min_identity`，默认 **94%**；在 19 nt 上相当于至少 18 个碱基一致；
3. 与同家族基因的种子区完全匹配；
4. 与其它基因仅有 1 个碱基不同，且错配位于反义链第 **9–11 位之外**。

可以在 `params.exclusions` 中分别关闭这些检查，但除非有明确的实验理由，不建议为了增加候选数量而关闭。

### 5. 扣分、重叠避让与最终选择

- 其它基因的单错配：默认每个基因扣 3 分，最多扣 15 分；中央区单错配不会直接排除；
- 同一主匹配转录本上，与已选候选重叠 **≥17 nt** 的候选不再同时入选；
- 重叠 **10–16 nt** 时，每与一条已选候选重叠扣 3 分，最多扣 9 分，再决定是否选择；
- 每个 `target` 基因按排名保留 `n_select` 条，默认 20 条；`control` 基因最多保留 `n_positive_controls` 条，默认 2 条。

重叠扣分只影响挑选时的实际优先级，不会回写到「候选序列」的 `最终得分` 列；该列显示的是规则总分减去单错配扣分后的结果。

---

## 常用参数

完整默认值见 [`config.example.json`](config.example.json)。一般只需修改下面这些字段：

| 字段 | 默认值 | 什么时候修改 |
|---|---:|---|
| `project.name` | `human_example` | 项目名称记录；修改它不会自动改变输出目录 |
| `project.workdir` | `runs/human_example` | 实际结果目录；换项目时通常与 `project.name` 一起修改 |
| `species.ncbi_organism` | `Homo sapiens` | 换物种，例如 `Mus musculus` |
| `species.ensembl_slug` | `homo_sapiens` | 换物种；用于 Ensembl 变异查询 |
| `species.ensembl_cdna_gz` | 人类示例路径 | 更换 cDNA 压缩包 |
| `species.cdna_fa` | `db/human_cdna.fa` | 更改解压后的 FASTA 路径 |
| `species.blast_db` | `db/human_cdna` | 更改 BLAST 数据库前缀 |
| `inputs.targets_tsv` | `targets.tsv` | 使用另一份基因清单 |
| `params.gc_min` / `gc_max` | `35` / `55` | 候选过少，需要谨慎放宽 GC 范围时 |
| `params.max_homopolymer` | `3` | 控制连续相同碱基的最大允许长度；3 表示 4 连碱基淘汰 |
| `params.terminal_avoid_nt` | `50` | 调整靶片段与转录本 3′ 末端之间至少保留的长度 |
| `params.pre_blast_n` | `300` | 进入 BLAST 的候选上限；增大可保留更多潜在候选，但会增加运行时间 |
| `params.n_select` | `20` | 每个 `target` 基因最终保留条数 |
| `params.n_positive_controls` | `2` | 每个 `control` 基因最多导出多少条候选 |
| `params.n_negative_controls` | `3` | 生成多少条随机打乱序列供挑选；最终只导出 1 条阴性对照 |
| `params.random_seed` | `20260101` | 改变随机阴性对照序列；相同种子和输入可重复 |
| `params.accessibility.enabled` | `true` | 没有安装 ViennaRNA 时可设为 `false` |
| `params.accessibility.fallback` | `0.4` | 可及性结果缺失或关闭计算时使用的平均值 |
| `params.exclusions.*` | 全部开启 | 调整完全匹配、非中央区单错配、家族一致性和家族种子区检查 |
| `params.exclusions.family_min_identity` | `94.0` | 修改同家族完整比对一致性阈值 |
| `params.weights` | 总分 100 | 调整各评分项的相对重要性；修改后需从候选生成步骤重跑 |
| `blast.threads` | `0` | BLAST 线程数；`0` 表示自动，最多 16 线程 |
| `ncbi.email` / `ncbi.api_key` | 空 | 可选；填写自己的 NCBI 邮箱或 API key，提高下载稳定性 |
| `optional.variants` | `true` | 是否查询 Ensembl 已知变异 |
| `optional.literature_tsv` | 空 | 文献序列清单路径；留空时不执行文献核对 |

`params.window` 当前必须为 `19`。三套经验规则、种子区位置和下游排除逻辑都按 19 nt 定义，不能直接改成 21 nt。

### 进阶：结构可及性与重叠参数

| 字段 | 默认值 | 含义 |
|---|---:|---|
| `params.accessibility.window` | `80` | RNAplfold 计算局部结构时的滑动窗口长度 |
| `params.accessibility.maxspan` | `40` | 允许考虑的最远碱基配对跨度 |
| `params.mismatch_penalty` | `3` | 每个其它基因单错配的扣分值 |
| `params.mismatch_penalty_cap` | `15` | 单错配扣分上限 |
| `params.overlap_block_nt` | `17` | 同一主转录本上与已选候选重叠达到该长度时不再同时入选 |
| `params.overlap_penalty_from_nt` | `10` | 开始施加重叠扣分的长度 |
| `params.overlap_penalty` | `3` | 每一处 10–16 nt 重叠的扣分值 |
| `params.overlap_penalty_cap` | `9` | 重叠扣分上限 |
| `params.position_scores.full` | `15` | 完全位于 CDS 内，且距 CDS 起点和终点均至少 50 nt |
| `params.position_scores.near_end` | `10` | 与 CDS 有重叠，但不满足 `full` 的距离要求，包括靠近两端或跨越 CDS/UTR 边界的片段 |
| `params.position_scores.utr` | `5` | 完全位于 5′UTR 或 3′UTR |
| `params.position_scores.unknown` | `10` | 转录本没有可用 CDS 坐标 |

---

## 输出文件清单

所有结果都写入 `project.workdir`，默认是 `runs/<项目名>/`。

| 路径 | 内容 |
|---|---|
| `targets/<基因名>.gb` | 从 NCBI 下载的 GenBank 记录；已存在时默认跳过 |
| `targets/metadata.json` | 下载时使用的物种、Gene ID 和记录数等信息 |
| `targets/transcripts.tsv` | 转录本编号、基因、长度、CDS 起止位置及是否为 NM_ |
| `targets/targets.fa` | `target` 和 `control` 基因的转录本 |
| `targets/family.fa` | `family` 基因的转录本，仅用于比较 |
| `targets/all.fa` | 上述转录本的合集 |
| `accessibility.tsv` | 每个转录本每个起点的 19 nt 平均单碱基不成对概率 |
| `candidates_top.tsv` | 每个基因送 BLAST 的候选、序列、原始规则分和综合得分 |
| `queries.fa` | 送 BLAST 的反义链序列 |
| `summary.tsv` | 各基因在候选生成阶段的数量变化 |
| `hits_cdna.tsv` | 与 Ensembl cDNA 的 BLAST 比对结果，表格无表头 |
| `hits_family.tsv` | 与本清单中家族/靶基因转录本的 BLAST 比对结果，表格无表头 |
| `id2gene.tsv` | Ensembl 转录本编号到基因符号的映射 |
| `seed_hits.tsv` | 每条候选的 7 nt 种子区对应靶序列在其它基因中的命中情况 |
| `siRNA_candidates.xlsx` | **主结果表**：候选、汇总、订单、对照和被排除候选 |
| `duplexes.fasta` | 正式入选的 target 双链，正义链和反义链均带 `dTdT` |
| `controls.fasta` | 阳性对照和一条阴性对照双链 |
| `variants.tsv` | 运行 `07_variants.py` 后的已知变异查询结果 |
| `文献序列.xlsx` | 配置文献清单并运行可选步骤后生成 |

`siRNA_candidates.xlsx` 的工作表：

1. **候选序列**：最终入选的 target 候选；
2. **汇总**：每个基因各阶段剩余数量；
3. **订单表**：名称、两条链和合成下单选项；
4. **对照**：存在对照序列时生成；
5. **被排除候选**：存在被排除候选时生成。

---

## 换物种或换一批基因

### 换物种

1. 下载新物种的 Ensembl cDNA 文件，并确认标题包含 `gene_symbol:`；
2. 修改 `config.json` 中的 `ncbi_organism`、`ensembl_slug` 和三个 cDNA/BLAST 路径；
3. 修改 `targets.tsv` 中的基因符号和 NCBI Gene ID；
4. 如果使用新的工作目录，直接运行；如果沿用旧工作目录，先删除旧的 `targets/<基因名>.gb`，避免误用其它物种或旧基因的缓存；
5. 运行 `bash run_all.sh`。

### 只换一批基因，但沿用同一物种和 cDNA

- 修改 `targets.tsv` 后重新运行 `bash run_all.sh`；
- 新基因会自动下载，已经存在的 `<基因名>.gb` 会复用；
- **只修改已有基因的 `gene_id` 不会触发重新下载**。如果原来填错了 Gene ID，请删除该基因的 `.gb` 文件后重新下载；
- 如果某个基因的 GenBank 文件下载不完整，删除对应的 `targets/<基因名>.gb` 后重新运行 `fetch_targets.py`；
- `fetch_targets.py --force` 会重新下载清单中的**所有基因**，不只是某一个基因。

### 更换了 cDNA 文件

以下文件带缓存，需要手动清理后再运行：

- `species.cdna_fa` 指向的解压 FASTA；
- `species.blast_db` 前缀对应的全部 BLAST 数据库文件；
- 工作目录中的 `id2gene.tsv`。

随后至少重跑 `04_blast.py`、`05_seedscan.py` 和 `06_select.py`。为避免新旧候选结果混用，也可以直接使用一个新的 `project.workdir`。

---

## 只想重跑其中一步

先进入 `pipeline/` 目录。下面的 `--config config.json` 也可以换成你的配置文件路径。

| 改动内容 | 建议重跑的脚本 |
|---|---|
| 只调整 `n_select`、阳性对照保留数、重叠避让、单错配扣分、排除开关或 `family_group` | `06_select.py`，必要时再运行 `07_variants.py` |
| 修改基因的 `role` | `01_prepare.py` → `03_generate.py` → `04_blast.py` → `05_seedscan.py` → `06_select.py` |
| 修改阴性对照生成数量或随机种子 | 从 `03_generate.py` 开始重跑，使新的打乱序列进入查询、种子区扫描和选择 |
| 只调整种子区扫描逻辑 | `05_seedscan.py` → `06_select.py` |
| 更换了 cDNA，或调整 BLAST 参数、重新建立比对库 | `04_blast.py` → `05_seedscan.py` → `06_select.py` |
| 调整 GC、连续碱基、末端避让、`pre_blast_n`、经验规则权重或覆盖计算 | `03_generate.py` → `04_blast.py` → `05_seedscan.py` → `06_select.py` |
| 调整 RNAplfold 参数或可及性开关 | `02_accessibility.py` → `03_generate.py` → `04_blast.py` → `05_seedscan.py` → `06_select.py` |
| 更换基因清单、Gene ID 或重新下载转录本 | 从 `fetch_targets.py` 和 `01_prepare.py` 开始完整重跑 |
| 只更新已知变异 | `07_variants.py` |

例如，只修改了最终保留数量：

```bash
python scripts/06_select.py --config config.json
python scripts/07_variants.py --config config.json   # 需要变异列时再运行
```

如果修改了候选生成或评分权重，不要只运行 `06_select.py`。这会使新的 `candidates_top.tsv` 与旧的 BLAST、种子区结果或候选编号不对应。

也可以单独下载或整理序列：

```bash
python scripts/fetch_targets.py --config config.json --dry-run  # 只检查 Gene ID，不下载
python scripts/fetch_targets.py --config config.json --force    # 重新下载全部基因
python scripts/01_prepare.py --config config.json
```

> 一键运行会复用已下载的 GenBank、解压后的 cDNA 和 BLAST 数据库，但每次都会重新执行 RNAplfold、BLAST 比对和种子区扫描。因此，“一键运行”并不意味着所有计算结果都会自动跳过。

---

## 可选功能

### 关闭结构可及性计算

将配置改为：

```text
"accessibility": {
  "enabled": false
}
```

如果工作目录中已有上一次生成的 `accessibility.tsv`，请先把它移到其他位置或删除；否则 `03_generate.py` 仍会读取其中的旧结构数值。然后重新运行 `03_generate.py` 及后续步骤。此时没有可用的结构数据，可及性使用 `fallback`，不同候选在这一项上没有实际结构差异。

### 关闭或重新运行变异查询

将 `optional.variants` 设为 `false`，一键流程会跳过变异查询。网络恢复后可单独运行：

```bash
python scripts/07_variants.py --config config.json
```

该步骤只查询最终入选候选的靶位点，并把结果写入 Excel 和 `variants.tsv`。`0` 表示成功查询且未发现 Ensembl 已知变异；“查询失败”“未映射”等状态不能当作 `0`。

### 核对文献中的 siRNA 序列

按 [`literature.example.tsv`](literature.example.tsv) 准备清单：

```text
gene	target	source	note
TP53	AACGGCTGGAGTCCCTGTC	示例文献	占位序列，请替换为文献中的 19 nt 靶序列
```

- `target` 应是与靶 mRNA 对应的 **19 nt 靶序列**；推荐按示例使用 DNA 写法（T），直接粘贴 RNA 序列（U）也可以，程序会转换为 T；
- 先去掉末端 `dTdT` 和其他不属于靶向配对区的修饰或突出碱基；
- 将 `optional.literature_tsv` 指向该文件，然后运行：

```bash
python scripts/optional/08_manual_verified.py --config config.json
```

输出 `文献序列.xlsx`，给出是否与靶转录本完全一致、匹配的转录本和位置。此步骤**不做**脱靶、家族或种子区检查；详细说明见 [`scripts/optional/README.md`](scripts/optional/README.md)。

---

## 常见问题

### 提示找不到 RNAplfold

安装 ViennaRNA：

```bash
conda install -c bioconda viennarna
```

或设置：

```bash
export RNAPLFOLD=/path/to/RNAplfold
```

也可以暂时把 `params.accessibility.enabled` 设为 `false`。

### 提示找不到 blastn 或 makeblastdb

安装 BLAST+：

```bash
conda install -c bioconda blast
```

或分别设置 `BLASTN`、`MAKEBLASTDB` 为可执行文件的绝对路径。

### 环境检查通过，但运行到 BLAST 时找不到 cDNA

`check_env.py` 对缺失的 cDNA 只给出提示。请检查：

- `species.ensembl_cdna_gz` 是否指向真实存在的 `.fa.gz`；
- 相对路径是否相对于 `config.json` 所在目录；
- 文件名和目录大小写是否正确；
- 压缩包是否下载完整。

### NCBI 下载中断或某个基因被跳过

已下载且非空的 `targets/<基因名>.gb` 会自动跳过，重新运行可继续下载其余基因。

- 若提示未检索到基因，请核对 `symbol`、`ncbi_organism`，并填写准确的 NCBI Gene ID；
- 若提示没有关联的 RefSeq RNA，可在 NCBI Gene 页面确认该基因是否有 `NM_` 或 `XM_` 转录本；
- 若 `.gb` 文件不完整，删除该文件后重新运行；
- 网络不稳定时，可填写 `ncbi.email`，有 NCBI API key 时同时填写 `ncbi.api_key`。

### 某个基因最终不足 20 条

先看 Excel 的 **「汇总」**：

1. **硬性条件通过片段数很少**：可能是转录本较短、GC 范围较严，或序列中存在较多连续相同碱基。可考虑适度放宽 `gc_min`、`gc_max`，但要记录修改并重新评估候选；
2. **去重后候选不少，但送 BLAST 数达到上限**：可增大 `pre_blast_n`，让更多候选进入后续检查；
3. **硬性排除数很多**：检查 `family_group` 是否把过于相似或本不属于同一检查组的基因放在一起，也可以查看「被排除候选」中的具体原因；
4. **最终重叠避让后不足**：同一转录本上位点过于集中时，高重叠候选不会同时入选。可增加进入 BLAST 的候选数量，或接受较少的候选；
5. **没有 NM_ 转录本**：流程会使用 XM_，但 XM_ 是计算预测记录，可靠性通常低于 NM_。

不建议为了凑够 20 条而直接关闭所有特异性排除条件。对大多数实验，3–4 条经过仔细比较的候选比单纯凑数更有价值。

### 种子区命中数很高，需要全部排除吗

不需要。这个数字只表示有多少其它基因的转录本含有相应的 7 nt 靶序列，在现有流程中仅作参考。默认只对**同家族基因**的种子区完全匹配执行硬性排除；不要把“种子区命中数高”直接等同于已经证实的脱靶。

### 为什么候选的“最终得分”不是最高，排名却靠前

最终选择还考虑同一主转录本上的位置重叠。重叠较少的候选可能因重叠扣分而在挑选时优先；此外，`最终得分` 不包含选择阶段临时计算的重叠扣分。可结合 `主匹配转录本`、`起始位置` 和全部转录本覆盖情况判断。

### 没有 NM_ 转录本，覆盖比例怎么理解

有 NM_ 时，覆盖比例的分母是该基因的 NM_ 转录本总数。没有 NM_ 时，流程使用全部可用的 NM_/XM_ 转录本，并在 `匹配转录本数（NM_/全部）` 中明确标注“无 NM_ 转录本”。此时不能把该比例与有 NM_ 基因的比例直接等同看待。

### 起始位置为什么从 0 开始

`起始位置（从 0 计数）` 是程序内部使用的坐标：转录本第一个碱基为 0。它主要用于重叠计算和位置比较，不是常用的 1 基生物学坐标，也不直接对应 CDS 或基因组坐标。

### 结果与上一次不同

检查以下内容是否变化：

- `random_seed`；
- `targets.tsv` 中的基因、Gene ID、角色和家族分组；
- `config.json` 中的筛选、权重、排除和数据库路径；
- NCBI RefSeq 与 Ensembl cDNA 的版本；
- 是否从正确的步骤完整重跑。

数据库更新可能改变转录本集合、比对结果和变异查询结果。

### 更换了 cDNA，结果却没有变化

解压 FASTA、BLAST 数据库和 `id2gene.tsv` 都可能被复用。请按 [更换了 cDNA 文件](#更换了-cdna-文件) 清理缓存，并从 `04_blast.py` 开始重跑。最稳妥的做法是为新数据版本设置新的 `project.workdir`。

### 可以只修改 `n_select` 后重跑最后一步吗

可以。`n_select`、排除开关、单错配扣分和重叠选择逻辑都在 `06_select.py` 中使用。但若修改了 GC、权重、候选上限、结构计算或基因清单，就必须从相应的上游步骤重跑，不能只运行最后一步。

### 能否直接用 Excel 编辑 `targets.tsv`

可以，但必须保存为**制表符分隔的文本文件**，并保持四列表头。不要保存成 `.xlsx`，也不要用空格代替 Tab。若中文备注导致编码问题，优先使用 UTF-8；基因符号和路径建议使用英文。

---

## 结果解释与实验验证

- 评分用于同一基因内部的候选排序，不代表敲低效率，也不表示不同基因之间可以直接比较总分；
- 优先考虑同时覆盖多条 NM_ 转录本、位于 CDS 内部、结构可及性较高、没有其它基因完全匹配和非中央区单错配的候选；
- 种子区命中数很多时，不应仅凭这一列决定取舍，应结合同家族检查、完整比对和实验需求；
- 每个靶基因建议订购至少 3–4 条候选，在目标细胞中通过 qPCR 检测 mRNA 下降，必要时再用 Western blot 检查蛋白水平；
- 阳性对照用于确认转染和检测体系，阴性对照用于评估非特异效应；它们的实际有效性仍需在所用实验体系中验证；
- 若靶基因与同家族基因高度相似，即使流程保留了候选，也应结合逐条比对结果和引物特异性实验判断；
- 变异查询只反映 Ensembl 中已记录的变异，不判断其临床意义，也不覆盖所有个体、细胞系或肿瘤中的序列差异。

---

## 目录结构

```text
pipeline/
├── README.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── environment.yml
├── config.example.json
├── targets.example.tsv
├── literature.example.tsv
├── run_all.sh
├── docs/
│   └── images/                 # README 配图：PNG 原图、GIF 动图和可编辑 SVG
└── scripts/
    ├── check_env.py            # 环境、配置和基因清单自检
    ├── common.py               # 配置读取、路径解析与基因清单工具
    ├── fetch_targets.py        # 从 NCBI 下载 RefSeq mRNA
    ├── 01_prepare.py           # 解析 GenBank，生成转录本表和 FASTA
    ├── 02_accessibility.py      # RNAplfold 结构可及性
    ├── 03_generate.py          # 列举候选、基础过滤和规则评分
    ├── 04_blast.py             # 转录组与同家族 BLAST
    ├── 05_seedscan.py          # 种子区对应靶序列扫描
    ├── 06_select.py            # 排除、扣分、重叠避让、排序和出表
    ├── 07_variants.py          # Ensembl 已知变异标注（可选）
    ├── seedlib.py              # 种子区扫描模块
    └── optional/
        ├── 08_manual_verified.py
        └── README.md
```

---

## 引用与致谢

如果本流程对研究有帮助，请引用本仓库：

> Ji, Y. (2026). siRNA design pipeline (Version 1.0.0) [Computer software]. https://github.com/jiyongkun/siRNA-design

引用信息记录在 [`CITATION.cff`](CITATION.cff) 中，GitHub 页面右侧的「Cite this repository」按钮可直接导出 BibTeX 或 APA 格式。

本流程使用以下工具、数据库和经验规则。发表时请按需引用：

- BLAST+：Camacho C, et al. BLAST+: architecture and applications. *BMC Bioinformatics*. 2009.
- ViennaRNA：Lorenz R, et al. ViennaRNA Package 2.0. *Algorithms Mol Biol*. 2011.
- Ui-Tei 规则：Ui-Tei K, et al. Guidelines for the selection of highly effective siRNA sequences. *Nucleic Acids Research*. 2004.
- Reynolds 规则：Reynolds A, et al. Rational siRNA design for RNA interference. *Nature Biotechnology*. 2004.
- Amarzguioui 规则：Amarzguioui M, Prydz H. An algorithm for selection of functional siRNA sequences. *Biochemical and Biophysical Research Communications*. 2004.
- Ensembl 与 NCBI RefSeq 数据库。

## 许可

MIT License，见 [LICENSE](LICENSE)。

---
