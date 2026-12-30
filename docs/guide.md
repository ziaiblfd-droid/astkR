<!-- intro 入门指南 软件介绍 -->
# astkR 使用手册

**可变剪接（Alternative Splicing，AS）** 是指同一个基因的前体 RNA 通过不同的剪接方式，形成多种成熟 RNA 转录本。例如，同一段外显子可以在一种转录本中保留，在另一种转录本中被跳过。

**astkR** 是一个用于可变剪接分析的 R 包。它从 Salmon 转录本定量结果和 GTF 注释中识别七类剪接事件，计算包含比例（PSI）及组间差值（ΔPSI），检验差异并绘图。还可进一步分析序列特征、功能富集和表观信号，或用机器学习区分高、低 PSI 事件。

astkR 的分析流程与功能设计参考了 [ASTK（Alternative Splicing ToolKit）](https://github.com/huang-sh/astk)。本手册以小鼠 **iMEF1** 数据为例，分步介绍如何在 R 中完成分析。

## 从哪里开始

| 手上已有的数据 | 第一步 |
| --- | --- |
| 暂时没有数据 | [安装 astkR，运行内置小例子](#install) |
| RNA-seq 和 ChIP-seq 的 FASTQ | [确认分组、准备参考文件](#design)，再分别[定量](#rna)和[生成信号轨道](#chip) |
| 转录本 quant.sf 和匹配 GTF | [填写样本表](#samples)，可以直接做差异剪接 |
| 另有基因组 FASTA 或 BigWig | 核心分析后加入[序列](#sequence)或[表观特征](#epi) |
| 已有 astkR 的 result.rds | [读取结果继续分析](#events-4)，或直接[重新筛选、导出图片和报告](#review-4) |

本手册使用 astkR **0.7.0**。

<!-- install 入门指南 安装与自检 -->
# 安装与自检

先让一个不需要联网下载样本的例子跑通，再安装自己要用的模块。以下代码在 **R 控制台**运行。首次安装需要联网，之后只需加载包。

## 安装 R 与本体

从 [CRAN](https://cran.r-project.org/) 选择操作系统并安装 64 位 R，可再安装 [RStudio Desktop](https://posit.co/download/rstudio-desktop/)。本体要求 R ≥ 4.1；可选包可能需要更高版本。核心分析不依赖原版 ASTK、Python 或 Conda。

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages("jsonlite")
url <- "https://github.com/ziaiblfd-droid/astkR/releases/download/v0.7.0/astkR_0.7.0.tar.gz"
pkg <- file.path(tempdir(), basename(url))
download.file(url, pkg, mode = "wb")
install.packages(pkg, repos = NULL, type = "source")
library(astkR)
packageVersion("astkR")
```

也可手动[下载 astkR_0.7.0.tar.gz](https://github.com/ziaiblfd-droid/astkR/releases/download/v0.7.0/astkR_0.7.0.tar.gz)。不要解压或选择 GitHub 自动生成的 Source code。装好 jsonlite 后，运行 `install.packages(file.choose(), repos = NULL, type = "source")`，选择下载的文件。更新旧版前请重启 R。

示例脚本需要 astkR ≥ 0.7.0。若版本与预期不符，用 `find.package("astkR")` 核对加载路径。升级后请重新下载[教程文件](#files)，并在新目录运行。

## 用模拟数据自检

```r
library(astkR)
source(system.file("examples", "demo.R", package = "astkR"))
```

应看到一行 `mean_ctrl = 0.25`、`mean_case = 0.75`、`dpsi = 0.5`。这里仅有一个人工构造的 SE 事件，用来检查安装和差值方向，不能用于推断显著性。

## 按模块补装依赖

序列模块无需额外 R 包。`data.table` 可加速读写。要跑完整小鼠实例，在相同 R 环境中依次执行：

```r
install.packages(c("data.table", "BiocManager", "randomForest", "e1071", "FNN"),
                 repos = "https://cloud.r-project.org")
# BigWig 依赖
BiocManager::install(c("GenomicRanges","IRanges","S4Vectors"),
                     ask = FALSE, update = FALSE)
install.packages("cpp11bigwig", repos = "https://cloud.r-project.org")
stopifnot(packageVersion("cpp11bigwig") >= "0.3.1")
# 小鼠 GO
BiocManager::install(c("AnnotationDbi","clusterProfiler","org.Mm.eg.db"),
                     ask = FALSE, update = FALSE)
```

只用随机森林需要 `randomForest`；SVM 用 `e1071`，KNN 用 `FNN`。人类分析另装 `org.Hs.eg.db`，Reactome 另装 `ReactomePA`，均通过 `BiocManager::install()`。KEGG 需要在线查询。

```r
pkgs <- c("astkR","jsonlite","cpp11bigwig","clusterProfiler",
          "org.Mm.eg.db","randomForest","e1071","FNN")
vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
```

需要的项目应为 `TRUE`。缺少二进制包时，Windows 编译某些依赖可能需要匹配 R 版本的 [Rtools](https://cran.r-project.org/bin/windows/Rtools/)，macOS 可能需要命令行开发工具。Linux 请按错误信息补齐编译器和开发库。用 `BiocManager::valid()` 检查版本混用，详见 [Bioconductor 安装说明](https://bioconductor.org/install/)。

<!-- design 数据准备 iMEF1 实验设计 -->
# iMEF1 实验设计

要比较的是同一小鼠细胞系的两个处理条件。先看原始样本标题，再给处理组起便于读图的名字。不要只按文件名里的 KO 或 WT 分类。

## 确认样本身份

RNA 来自 [GSE165458](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165458)（[ENA 设计](https://www.ebi.ac.uk/ena/browser/view/PRJNA694645)），ChIP 来自 [GSE165460](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165460)（[ENA 设计](https://www.ebi.ac.uk/ena/browser/view/PRJNA694649)）。两批数据都只取 iMEF1。HOT 指 4-hydroxytamoxifen 处理。RNA 标题中两组均含 KO；这里的 CTL 是未处理对照，不是另一个 WT 细胞系。

| 展示名 | 条件与计算角色 | RNA 双端，按重复 1 至 4 | H3K4me3 单端 |
|---|---|---|---|
| CTL | KO HOT−，ctrl | SRR13521687 至 SRR13521690 | SRR13521810 |
| KO | KO HOT+，case | SRR13521683 至 SRR13521686 | SRR13521809 |

`ΔPSI = HOT+ − HOT−`。不能把差异简单归为排除了药物处理影响的纯基因型效应。两个 ChIP 是不同条件，每个条件只有一条所选轨道，并非四个 RNA 重复各配一个 ChIP。WT、Input、H3K4me1 和 iMEF2 均未纳入本例。

> 本次验证从已有的 Salmon 定量和 BigWig 开始。按处理条件匹配轨道，不再为 CTL 配 WT 或将 HOT± 同时输入一个模型。18 个原始 FASTQ 的 MD5 均与 ENA 清单一致。原有定量由 Salmon 2.4.1 使用修剪后的 reads 生成，原轨道生成脚本采用 CPM、10 bp 分箱。以下从 FASTQ 开始的示例未重新执行，预处理不同会改变具体数值。

## 建立项目目录

下载[教程文件包](files/imef1.zip)并解压到一个空目录，例如 `D:/imef1`，让 `samples.csv`、`runs.csv`、`prepare.sh` 和 `imef1.R` 直接放在这个目录。已有定量和轨道可跳过外部预处理，直接看[样本表](#samples)。

```text
imef1/
  samples.csv     runs.csv     prepare.sh     imef1.R
  raw/            原始 .fastq.gz
  reference/      GTF、转录本、基因组与索引
  qc/             测序质量、比对日志
  salmon/quant/   每个 RNA 样本一个子目录
  bam/            排序与索引后的 ChIP 比对
  bigwig/         两条 H3K4me3 轨道
  result/         astkR 结果
```

## 安装预处理工具

本节到 ChIP 章节的命令在 **Linux 或 WSL2 的 Bash 终端**运行，不要粘贴到 R。Windows 可通过 [WSL](https://learn.microsoft.com/windows/wsl/install) 使用 Ubuntu。先按 [Miniforge](https://github.com/conda-forge/miniforge) 的系统说明安装并重开终端。这里的 Conda 环境只用于处理原始数据。大数据建议在 Linux 本地文件系统或服务器运行。

```bash
cd /mnt/d/imef1   # WSL 示例；Linux 改成自己的项目路径
conda create -n imef-pre -c conda-forge -c bioconda --strict-channel-priority \
  salmon=1.10.3 fastqc bowtie2 samtools deeptools curl -y
conda activate imef-pre
conda list --explicit > preprocessing-versions.txt
df -h .
```

## 下载与核对数据

[runs.csv](files/runs.csv) 来自 ENA，含标题、双单端、下载地址、字节数和 MD5。共 18 个压缩 FASTQ，约 53.5 GiB，另需为索引、BAM、临时文件和结果留充足空间。全基因组 decoy 索引尤其耗内存。已下载者按 SRR 命名放入 `raw/`，比如 `SRR13521683_1.fastq.gz`、`SRR13521683_2.fastq.gz` 和 `SRR13521809.fastq.gz`。

```bash
bash prepare.sh reference
# 尚未下载原始数据才运行下一行，已有文件不会重新下载
bash prepare.sh download
bash prepare.sh verify
bash prepare.sh qc
```

`reference` 从 [GENCODE 小鼠 M25](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/) 取 GRCm38 基因组、转录本和注释。`verify` 核对 ENA 原文件，18 行均应为 OK；若由 SRA 自行转换或已修剪，压缩字节不同，不能直接套用 ENA MD5，须核对自己的来源记录。查看 `qc/*_fastqc.html` 的碱基质量、接头、长度和异常样本。严重污染应先排查或清理，双端始终保持同步。脚本不会自动修剪。

<!-- rna 数据准备 RNA-seq 定量 -->
# RNA-seq 定量

目的：把每对 RNA FASTQ 变成一张按**转录本**列出的丰度表。已有匹配的 Salmon `quant.sf` 可直接进入[样本表](#samples)。

## 建索引并定量

激活 `imef-pre`，进入放有 `prepare.sh` 的目录。先完成[参考下载](#design)。按可用资源调整线程数。

```bash
THREADS=4 bash prepare.sh rna
```

脚本先从基因组 FASTA 标题提取 decoy 名称，将转录本放在前、基因组放在后合并建索引。`--gencode` 保留与 GTF 对应的转录本 ID，`-l A` 推断文库方向，`-1/-2` 是同一双端文库的两端。以下是脚本内单样本命令的展开示例，已批量运行就无需重复执行。

```bash
salmon quant -i salmon/index -l A \
  -1 raw/SRR13521687_1.fastq.gz -2 raw/SRR13521687_2.fastq.gz \
  --validateMappings --seqBias --gcBias -p 4 \
  -o salmon/quant/SRR13521687
```

## 检查 8 张定量表

```bash
find salmon/quant -name quant.sf
head -n 3 salmon/quant/SRR13521687/quant.sf
grep percent_mapped salmon/quant/*/aux_info/meta_info.json
```

应有 8 份 `quant.sf`，表头含 `Name` 和 `TPM`，前者通常形如带版本号的 `ENSMUST…`。检查各样本映射比例、推断文库类型和异常离群样本。不要用基因计数矩阵、基因 TPM 或已合并的重复替代。

> 该项目 RNA 标题注明 spike-in。本例仅对小鼠参考做相对丰度定量，不进行 spike-in 绝对校准。索引、偏差校正和修剪方式会影响结果，版本或参数改变后应另建输出目录。

## 只有其他数据怎么办

自己的单端 RNA 需把 `-1/-2` 改为 `-r reads.fastq.gz`，重新填写样本表。外部数据应成套更换 GTF、转录本、基因组与后续轨道。不要靠删除版本号来掩盖不匹配。参考 [Salmon 官方文档](https://salmon.readthedocs.io/en/latest/salmon.html)。

<!-- chip 数据准备 ChIP-seq 信号 -->
# ChIP-seq 信号

目的：从两份单端 H3K4me3 FASTQ 取得连续的基因组信号。只做 RNA 剪接分析可跳过。本例不需要先调用峰；peak BED 也不能直接当 BigWig。

## 比对与生成 BigWig

```bash
conda activate imef-pre
THREADS=4 bash prepare.sh chip
```

脚本解压 GRCm38 基因组，建立 Bowtie 2 索引，用 `-U` 比对单端 reads。SAMtools 保留 MAPQ ≥ 30 的主比对，过滤未比对、次级及补充比对，按坐标排序并建立索引。最后用 deepTools 的 `bamCoverage` 生成 5 bp 分箱的 CPM 覆盖度。以下为单条轨道的最后一步，已批量处理时不用再次运行。

```bash
bamCoverage -b bam/SRR13521810.bam -o bigwig/SRR13521810.bw \
  --binSize 5 --normalizeUsing CPM -p 4
```

## 输出与质控

```bash
samtools quickcheck -v bam/*.bam
samtools idxstats bam/SRR13521810.bam | head
tail -n 5 qc/SRR13521810.align.log
ls -lh bigwig/*.bw
```

`quickcheck` 正常时通常无输出；查看两份 `qc/*.align.log` 的总体比对率和 `qc/*.filtered.txt` 的保留量。检查 `chr1` 等名称能否与 GTF 对上。预期 `SRR13521810.bw` 对 CTL、`SRR13521809.bw` 对 KO。建议在基因组浏览器用相同纵轴查看若干基因区域，排查整条轨道近乎空白或异常尖峰。

## 可以怎样解释

这是**按测序深度归一化的读段覆盖度**，没有扣除 Input、去重、黑名单过滤、片段延伸或 spike-in 校正，不等于 IP/Input 富集倍数。CPM 不能证明全局修饰升降。正式研究需评估文库复杂度、重复、背景、片段长度和实验设计，选择可比的归一化方案。每条件一条轨道仅适合探索性描述，不能代替有重复的差异结合检验。

已有 BigWig 时可直接改 `imef1.R` 的 `tracks`。必须确认条件、细胞系、物种、组装版本、染色体命名、单位和生成方法相容。详见 [Bowtie 2](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)、[SAMtools](https://www.htslib.org/doc/samtools.html)、[bamCoverage](https://deeptools.readthedocs.io/en/latest/content/tools/bamCoverage.html)。

<!-- samples 数据准备 样本表与预检 -->
# 样本表与预检

从这里开始只用 R。如果在 Linux 完成上游、在 Windows 做下游，只需转移定量表、参考 GTF、教程文件和所选模块的 FASTA、BigWig，保留相对目录结构。

## 样本表怎么填

下载 [samples.csv](files/samples.csv) 和 [imef1.R](files/imef1.R)，放到项目根目录。每一行代表一个样本，而不是一个 FASTQ 文件。双端测序的两端只产生一张定量表。

| 列名 | 本例 | 含义 |
|---|---|---|
| group | CTL_KO | 比较名称，两个条件共用一个值 |
| condition | ctrl / case | 统计角色，只能用这两个小写值 |
| cohort | CTL / KO | 展示名，用于图例和分组文件名 |
| name | CTL_iMEF1_rep1 | 唯一样本名称 |
| path | salmon/quant/SRR13521687/quant.sf | 相对 CSV 的路径，或绝对路径 |
| replicate | 1 至 4 | 组内唯一的正整数，不用于配对检验 |

自己的实验每组至少需两个独立生物学重复，不可把技术重复当成不同生物学样本。本例脚本专门检查 4+4；其他设计直接调用 `run_astk()`。不支持直接加入批次、配对或协变量模型。

## 切换目录并预检

```r
setwd("D:/imef1")  # 换成你的项目根目录
getwd()
list.files()
source("imef1.R")
s <- preflight()
s[, c("name","condition","cohort","path")]
```

`source()` 只载入配置和函数。预检会核对 8 个 RNA 样本的 SRR 目录、重复编号和两条轨道的文件名，并检查定量表头、参考文件及依赖。应看到 `ctrl` 对 CTL 和 `case` 对 KO 各 4 个。沿用已有数据时请按本例的 SRR 命名放置文件或建立链接。文件名不能证明内容正确，仍要核对原始记录和参考版本。

只做核心分析时，改用以下预检。若文件已解压，可在 `source()` 后设置 `gtf <- "reference/gencode.vM25.annotation.gtf"`，FASTA 同理。用正斜线书写 Windows 路径。

```r
preflight(sequence = FALSE, go = FALSE, epi = FALSE, methods = character())
```

## 核对转录本 ID（可选）

`preflight()` 检查文件和表头。如果不确定 Salmon 索引和 GTF 是否匹配，可以再运行下面的检查。它会读取完整的定量表和注释、生成事件，但不计算 PSI，也不创建结果目录。下一章的 `core()` 会自动完成同样的检查。

```r
qc <- astkR::check_astk_inputs("samples.csv", gtf)
qc[, c("sample", "transcripts", "total_tpm", "zero_tpm", "missing", "match_rate")]
```

`match_rate` 表示所选事件涉及的去重转录本 ID 中，有多少能在该样本的定量表中找到，**不是测序比对率**。没有事件时为 NA。完全不匹配会停止，部分缺失或 TPM 全零会警告。请核对参考基因组、注释版本、ID 后缀和 Salmon 索引，不要直接删掉版本号。已跑完分析时，直接[查看匹配结果与缺失原因](#review-2)。

## 选择运行方式

第一次建议按下一章逐步运行。熟悉后可以用[整套脚本](#files)。两种方式选一种，不要在同一输出目录重复执行。需要重跑时，在 `source()` **之后**指定新目录，如 `out <- "result/imef1_trial2"`，不要提前建好这个末级目录。

<!-- events 分析流程 事件与差异剪接 -->
# 事件与差异剪接

输入是样本表、8 份 `quant.sf` 和 GTF。本章只需核心依赖，不需要基因组 FASTA 或 ChIP。沿用上一步 `source("imef1.R")` 的环境。

## 运行核心分析

```r
r <- core()
head(r$significant)
table(r$differential$event_type, r$differential$tested)
```

`core()` 是示例脚本中的辅助函数，调用的是下面的公开接口。自己写脚本可选下方写法，**不要两段都运行**。

```r
r <- astkR::run_astk(
  samples = "samples.csv", gtf = "reference/gencode.vM25.annotation.gtf.gz",
  output_dir = "result/imef1", event_type = "ALL",
  psi_policy = "strict", p_value = 0.05, abs_dpsi = 0.1
)
```

## 七类剪接事件

| 类型 | 含义 | 关注的变化 |
|---|---|---|
| SE | 外显子跳跃 | 中间外显子是否被包含 |
| A5 / A3 | 可变 5′ / 3′ 剪接位点 | 供体或受体位点选择 |
| MX | 互斥外显子 | 两个可选外显子的使用 |
| RI | 内含子保留 | 内含子是否被保留 |
| AF / AL | 可变首 / 末外显子 | 转录本起始或末端外显子选择 |

`events/` 记录事件和相关转录本；`tpm/` 是丰度，`psi/` 是分样本的 PSI。对于每个事件，分子是 `alternative_transcripts` 的 TPM 和，分母是 `total_transcripts` 的 TPM 和。非 SE 事件的正方向由事件定义决定，不能一概解释为更多外显子包含。

```r
head(r$events$SE, 2)
head(r$psi$CTL_KO$SE, 3)
head(r$psi_qc)
```

## 统计口径与阈值

本例显式使用 `strict`：总丰度为零或转录本覆盖不全时 PSI 为 NA。默认 `astk` 用于历史兼容，会将极小的包含丰度按零处理。不要混合两套名单。`psi_qc.csv` 的 `incomplete`、`zero_total`、`missing_psi` 可帮助定位缺失原因。

同一比较、同一事件类型内，以两组各自重复之间的 PSI 差建立背景，在表达量相近的窗口中估计经验 P 值。默认窗口最多 1001 条差值。默认 `empirical="astk"` 沿用历史算法，`p_raw` 为背景绝对差严格大于观测绝对差的比例乘 0.5。它不是常规双侧检验。零值表示有限窗口内没有更大的差异，不是零错误概率。

| 字段 | 怎么读 |
|---|---|
| tested | 重复 PSI 完整且事件丰度满足要求才检验；未检验不等于不显著 |
| mean_ctrl、mean_case | CTL 和 KO 的平均 PSI |
| dpsi | mean_case 减 mean_ctrl；0.10 是 10 个百分点 |
| p_raw、p_value | 原始经验值和同一比较、类型内按基因做 BH 校正后的值 |
| significant.csv | 满足 tested、p_value < 0.05 且绝对 ΔPSI > 0.1 的事件 |

> `p_value` 不是全实验 FDR。`min_tpm` 默认 0，提高它会影响样本 PSI 和检验资格。`abs_dpsi = 0` 关闭效应量筛选。先确定阈值再分析，避免按出图结果反复选择。

需要更换经验 P 值算法或 BH 校正范围时，先看[统计选项与示例对照](#review-3)。按本教程运行时，保留上述设置即可。

## 读取已有结果

刚运行完 `r <- core()` 可以直接用 `r`。只有重新打开 R 时，才需要在项目根目录加载之前保存的结果。

```r
source("imef1.R")
# 如果不是默认目录，在这里重新指定 out
r <- readRDS(dest("result.rds"))
r$parameters
subset(r$significant, event_type == "SE" & dpsi > 0)
```

`result.rds` 只保存核心对象。0.7.0 在已有 iMEF1 定量上用严格 PSI、`empirical="astk"`、`adjust_scope="gene"` 得到 78,450 个注释事件、51,846 个可检验、173 个入选。按原始 TPM 和事件转录本名单重新计算，627,600 个 PSI 位置（含缺失）及全部 ΔPSI 与包输出一致。这是计算核对，不能证明统计模型已校准。

| 类型 | 注释事件 | 可检验 | 入选且 ΔPSI > 0 | 入选且 ΔPSI < 0 |
|---|---:|---:|---:|---:|
| SE | 18,793 | 13,497 | 23 | 30 |
| A5 | 8,421 | 6,045 | 18 | 5 |
| A3 | 9,891 | 6,775 | 13 | 17 |
| MX | 1,624 | 904 | 8 | 5 |
| RI | 4,164 | 3,214 | 12 | 5 |
| AF | 29,721 | 18,122 | 9 | 16 |
| AL | 5,836 | 3,289 | 5 | 7 |

<!-- plots 分析流程 图表解读 -->
# 图表解读

上一章的 iMEF1 结果中，SE 事件有 23 个 ΔPSI 为正、30 个为负。打开 `result/imef1/img/`，先用 PCA 检查 8 个样本，再看这 53 个显著事件在热图、柱状图和火山图中如何呈现。`core()` 已经生成这些图，无需再运行绘图代码。

## PCA 与热图

![pca|SE 的 PCA：每个点是一个 RNA 样本。](img/pca.png)

`PCA/` 使用 PSI 完整且有变化的事件，不限显著。先看同组重复是否聚在一起，有无明显离群。轴整体翻转不改变相对距离；不能单凭分群判断处理导致了差异。

![heatmap|SE 热图：本次严格口径中共有 53 行事件、8 列样本。](img/heatmap.png)

`heatmap/` 仅画显著且 PSI 完整的事件。多比较取各比较显著事件的交集。查看 `counts.csv` 与 `SE_hm.csv` 核实计数与原值。按差异筛选后再画出的分离不能当作独立验证。

## 柱状图与火山图

![bar|sig01 柱状图：SE 正向 23 个，负向 30 个。](img/bar.png)

`bar/` 统计的是显著事件数，不是不同基因数。负向表示 KO 中该事件定义的包含比例更低。`sig01/` 提供对应名单及 PSI。例如 `significant.csv` 第一条 SE 的 CTL 为 0.583，KO 为 0.757，差值约 +0.174，校正 P 约 0.034，两个条件都通过。

![volcano|SE 火山图：同时查看变化幅度和统计证据。](img/volcano.png)

横向看 ΔPSI 方向，纵向越高代表 P 越小。经验 P 为 0 时图中采用有限高度展示，原始表不变。可在 `differential.csv` 追查事件，不要从图上倒推精确 P 值。

## UpSet 的交集是什么

单比较且有显著结果时，`upset/` 汇总各类型显著**基因**的交集；多比较则按事件类型展示带方向的显著事件交集。两者计数对象不同。同一基因可以贡献多个事件。

需要 PDF 或高分辨率图片时，可用已有结果[重新导出](#review-4)。接下来，我们按高、低 PSI 分组，比较事件的[序列特征](#sequence)。

<!-- sequence 分析流程 序列特征 -->
# 序列特征

问题从“哪些事件改变了”转为“同一条件中，高、低 PSI 事件的序列有什么差别”。需有核心对象 `r` 与匹配的**基因组** FASTA，不能用转录本 FASTA 代替。

## 分组并提取

```r
panels <- sequences(r)
subset(panels, panel == "CTL_SE")
```

对应 `astkR::analyse_sequences(r, fasta, dest("Sequence_feature"), low_psi=.25, high_psi=.75)`。每个条件、每类事件分别取四个重复均有值的平均 PSI，≥ 0.75 为 high，≤ 0.25 为 low，中间值不参与。这不是显著事件子集。`sequence_summary.csv` 记录阈值、缺失和可评分窗口数。

若关注显著上升与下降，可另设输出路径并用 `mode="significant"`。若使用 `psi_grouping="quantile"`，阈值表示分位数而非固定 PSI；下游表观分析也要同步改。本次严格模式下，CTL 的 SE 中有 5,913 个 high 和 5,171 个 low。

## 位点强度与长度

`sss/` 中 `splice_scores.csv` 是 MaxEntScan 位点评分。5′ 位点用外显子 3 nt 与内含子 6 nt，3′ 位点用内含子 20 nt 与外显子 3 nt，负链按转录方向处理。分数不是概率，缺失不等于低分。首末端伪位点不宜解释成真实剪接位点。

![sss|CTL 的 SE 事件：比较 high 与 low 的位点评分。](img/sss.png)

`len/` 下 `element_len.csv` 为相邻坐标绝对差加 1 后取 log2 的长度。`vcmp/` 比较两组分布，使用秩和检验并在面板和特征类别内做 BH 校正。事件之间可能共享基因，星号不代表因果关系。

## 三种 GC 输出

![gcc|CTL 的高 PSI SE 事件：各位置 75 bp 滑窗的平均 GC。](img/gcc.png)

| 目录 | 默认参数与用途 |
|---|---|
| gcc | 75 bp 滑窗，步长 1 bp，观察局部变化 |
| gcc_b150 | 150 bp 窗口，给分类器使用 |
| gcc_whole | 整段保留侧翼，用于 high / low 比较 |

默认两侧各取 150 bp，再排除评分窗口，实际可能仅剩 130、144 或 147 bp。短于窗口时取实际长度，所以后两者可能完全相同。定位到 `gcc/CTL_SE_high_gcc/`，`gcc.csv` 是逐事件数值，`gcc.png` 才是平均曲线。

<!-- go 分析流程 功能富集与比较 -->
# 功能富集与比较

输入是显著事件关联的**基因**。每个比较和事件类型单独去重，问某个功能条目在这些基因中是否比背景更常见。这不是基因表达上调分析，也不是外显子结构域受损预测。

## 运行小鼠 GO BP

```r
status <- go_bp(r)
read.csv(dest("enrich","ecmp","comparison_summary.csv"))
```

示例调用 `functional_enrichment()`，物种 `mm`，数据库 `GO`，本体 `BP`（生物过程），默认传入富集后端的 P 和 q 阈值均为 0.1。`CC` 是细胞组分，`MF` 是分子功能。此处不是前面差异检验的阈值。

`enrich/Over_representation/` 保存总体富集、`input_genes.csv`、`gene_mapping.csv` 和 `enrichment_summary.csv`。先看输入基因数、映射数和 `status`。`no_enriched_terms` 表示没有通过筛选的条目，`no_test_result` 需核查注释或基因集大小；报错查看 `detail`，不要把失败当成阴性结果。

本次用 `clusterProfiler 4.18.4` 和 `org.Mm.eg.db 3.22.0`。A5、MX、RI、AL 分别有 16、264、15、48 个条目通过；SE、A3、AF 未见通过条目。不同版本注释可能改变结果。

![go|iMEF1 A5 的 GO BP 示例。读图时结合 CSV 的基因数、比例和校正值。](img/go.png)

## 长度分组比较

`enrich/ecmp/` 按前两个可变位点的坐标差绝对值加 1 划分事件，再按组去重基因、分别富集。默认 1–51、51–251、251–1001 bp 两端都包含，边界重叠，超过 1001 bp 仍参与总体分析。`length_scheme="disjoint"` 可改为互斥的 1–51、52–250、≥251 bp，基因仍可能跨组。

![length|iMEF1 SE 长度比较。某一组有条目并不证明它与另一组有显著差异。](img/length.png)

例如，SE 的 251–1001 bp 组只有 `Mamdc2`。本次所用注释库可识别该基因，但没有对应的 BP 注释，后端返回 `no_test_result`。这不同于 `no_enriched_terms`（检验后无条目通过）和 `no_significant_genes`（没有入选基因）。`go_bp()` 会检查总体和长度组两份状态表：未能检验会提示，后端报错会停止。不要把小组中少数基因对应的大量相关条目当成相互独立的证据。

## 选择背景与数据库

默认 `background="annotation"` 使用注释背景。若研究问题限定在可检验事件的基因中，可用下面的独立目录做敏感性分析。不同背景得到不同条目并不意外。

```r
astkR::functional_enrichment(r, dest("go_tested"),
  organism = "mm", databases = "GO", ontology = "BP",
  background = "tested", length_scheme = "disjoint")
```

`databases` 也可选 `c("GO","KEGG","Reactome")`，后两者不是本例已验证的结果。用 `compare_dir=NULL` 只做总体富集。自定义 GMT 可用 `astkR::enrich_results(r$significant, "sets.gmt", dest("gmt"), universe=unique(r$differential$gene_id[r$differential$tested]))`，此例合并各类型，须保证 ID 和版本一致。

<!-- epi 分析流程 表观特征 -->
# 表观特征分析

把每个剪接位点作为中心，观察附近的 H3K4me3 信号在高低 PSI 事件中如何分布。对应原 ASTK 的信号矩阵、平均曲线与热图工作流。

## 核对轨道并运行

```r
print(tracks)
table(r$samples$cohort)
profile_tracks(r)
```

`tracks` 必须是 CTL 对 SRR13521810、KO 对 SRR13521809。示例循环处理两条轨道和两种分箱。若要了解单次调用，可在新目录中单独执行下例，结果无需重复加入模型。

```r
ctl <- r$samples$name[r$samples$cohort == "CTL"]
signal <- astkR::analyse_epigenetics(
  r, ctl, tracks[["CTL"]], dest("example_ctl"),
  mark = "H3K4me3", prefix = "CTL", low_psi = .25, high_psi = .75,
  exon_flank = 150L, intron_flank = 150L, bin_size = 5L,
  alt_only = TRUE, plots = TRUE
)
head(signal)
```

## 矩阵与曲线

在 `Epigenetic/CTL/` 和 `Epigenetic/KO/` 下分别查看：

| 路径 | 内容 |
|---|---|
| b5/H3K4me3 | 可变位点两侧各 150 bp，共 60 个 5 bp 箱 / 位点，逐事件 CSV |
| b5/H3K4me3_heatmap | 独立及组合热图、平均曲线、profile.csv |
| b150/H3K4me3 | 所有位点各侧一个 150 bp 箱，用作模型输入 |
| 各分箱下的 signal_summary.csv、METHODS.txt | 事件数、缺失箱数、样本、阈值和路径 |

每个箱取有覆盖碱基的**最大信号**，无覆盖记 NA，负链按转录方向翻转。包不会再做归一化。`b150` 不是把 `b5` 的均值曲线取平均。箱宽必须整除两侧总宽度。本次实测从 10 bp 轨道提取 5 bp 箱，不会提高原轨道的分辨率。

![epi|KO HOT+ 轨道（SRR13521809）的 SE 示例。上方看平均趋势，下方看事件间差异。](img/epi.png)

热图各组、各位点独立按行均值排序，相邻面板同一行不保证是同一事件。色阶截断只影响显示。核查 `missing_signal` 和原始矩阵，信号缺失不可随意填 0。组间差异仅提示关联，不证明 H3K4me3 导致剪接改变。

<!-- ml 分析流程 机器学习 -->
# 机器学习

分类器回答的是：在同一条件、同一种事件类型内，能否用序列和表观特征区分 **high PSI 与 low PSI**？它不预测 CTL 或 KO，也不训练可直接部署的最终模型。

## 检查特征表

先完成序列和表观章节。按 `event_id` 合并可变位点评分、两侧 GC150、相邻元件长度及本条件全位点 H3K4me3。只用序列时，把 `features()` 和 `models()` 中的 `epi` 都改为 `FALSE`。

```r
hi <- features("CTL", "SE", "high", epi = TRUE)
lo <- features("CTL", "SE", "low", epi = TRUE)
dim(hi)
names(hi)
stopifnot(identical(names(hi), names(lo)),
          !length(intersect(hi$event_id, lo$event_id)))
```

`merge_splice_features()` 要求各输入块首列是唯一的 `event_id`，同一标签内的 ID 集合完全一致。不能把 PSI、显著性、标签或样本编号当特征。缺失、常量列和标准化在训练折内处理。

## 训练与评估

```r
scores <- models(r, methods = c("RF","SVM","KNN"), epi = TRUE)
scores[, c("group","type","algorithm","mean_auc","mean_balanced_accuracy")]
```

示例按基因分组做 5 折交叉验证，种子 42，同一基因的事件不跨训练和测试折。仅在训练集下采样平衡类别。默认每种算法用单个参数配置，RF 同时做一次置换。想先试一个模型，可用下例独立输出；多个候选参数会启用内层调参。

```r
fit <- astkR::splice_classifier(hi, lo, dest("rf_tuning"),
  algorithm = "RF", folds = 5L, inner_folds = 3L, seed = 42L,
  grid = expand.grid(ntree = c(65L, 120L), nodesize = 5L, mtry = 3L))
fit$summary
```

## 看懂评估结果

本次 2 个条件 × 7 类事件 × 3 种算法共 [42 个联合模型](files/imef1-models.csv)，共 210 个测试折。核查折外预测时，同一基因没有跨折，重算的 AUC 与汇总表一致。MX 的五折平均 AUC 仅为 0.465–0.495，接近随机。流程正常完成不代表每类事件都能被可靠区分。

`ML/model_summary.csv` 汇总各条件、类型和算法。每个模型目录有 `summary.csv`、`metrics.csv`、`predictions.csv`、`tuning.csv`、`importance.csv`。先看每类基因数与折间波动，再看分数。每类需有足够多的不同基因覆盖外层和内层各折，数量过少应减少折数或停止建模。

![roc|CTL 的 SE 随机森林，使用序列和 KO HOT− 轨道（SRR13521810）。浅线表示各折，深线表示合并的折外预测。](img/roc.png)

正类为 high。`mean_auc` 是各折 AUC 等权平均，`pooled_auc` 是拼接折外预测后计算的 AUC。0.5 附近表示排序接近随机。类别不平衡时结合平衡准确率；模型分数不是校准概率。

![importance|同一 CTL SE 模型的置换重要性：打乱某列后折外 AUC 平均下降多少。](img/importance.png)

`auc_drop` 较大说明模型更依赖该列，不代表有因果作用。相关特征可相互替代。要评估表观信息的增益，应对同一批事件使用相同折分比较仅序列与联合特征。

**SE 对照**：CTL 有 11,084 个事件、KO 有 11,202 个事件。分别用 9 个序列特征和加入 8 个 H3K4me3 信号后的 17 个特征，核对每个事件的标签、基因和折号一致后比较五折平均 AUC。CTL 随机森林从 0.7241 变为 0.7291。两个条件、三种算法的变化为 −0.0006 至 +0.0086，不能据此认定加入表观特征一定有帮助。见[六组对照](files/imef1-SE.csv)。

<!-- review 查阅与下载 结果核对与重筛 -->
# 结果核对与重筛

如果结果与示例不同，先核对输入和参数。只想[调整筛选条件或导出图片](#review-4)时，直接使用保存的 `result.rds` 即可，不必重新定量。

## 核对原分析的版本与参数

在项目根目录运行，仅读取可信的 RDS 文件。`packageVersion()` 显示当前安装的版本，`original$parameters` 记录生成结果时的版本和设置。也可以直接打开结果目录中的 `parameters.json`。

```r
original <- readRDS("result/imef1/result.rds")
packageVersion("astkR")
original$parameters[c("version", "psi_policy", "empirical", "adjust_scope", "p_value", "abs_dpsi")]
```

## 为什么有些事件没有 PSI

先看 `input_qc.csv` 中各样本的[转录本匹配率](#samples-3)，再看 `psi_qc.csv` 中各类事件缺失的原因。也可以直接查看上面读入的对象：

```r
original$input_qc[, c("sample", "missing", "match_rate")]
head(original$psi_qc)
```

严格模式下，如果包含型 TPM 为 0、事件总 TPM 为 10 且覆盖完整，PSI 是 0；总 TPM 为 0 或缺转录本时是 NA。查看 `psi_qc.csv`：`measured_zero` 是覆盖完整且总量为正的实测零包含数；`zero_total` 是完整但总量为零；`incomplete` 是转录本不全；`below_min_tpm` 统计覆盖完整、总量为正但低于门槛的事件。`zero_as_zero` 单独记录历史模式把零总量计为零的次数。

本次 8 个样本均匹配 77,663 / 78,095 个事件相关转录本（99.45%）。未匹配的 432 个 ID 全部列在 Salmon 索引 `duplicate_clusters.tsv` 的 `DuplicateRef` 中。严格模式下，受影响的 675 个事件未参与检验。遇到覆盖警告时应先核查自己的索引，不能把缺失丰度补零或将保留转录本的 TPM 复制给重复 ID。

## 选定统计口径

只改 BH 校正范围时，可以[直接重筛](#review-4)。更换经验 P 值算法则要重新运行核心分析。下面用七类事件演示如何只把 `empirical` 改为 `finite`，结果另存，不改变主流程的 `r` 和 `out`。在项目根目录运行，确保新目录尚不存在。

```r
trial <- astkR::run_astk(
  samples = "samples.csv", gtf = "reference/gencode.vM25.annotation.gtf.gz",
  output_dir = "result/imef1_finite", event_type = "ALL",
  psi_policy = "strict", empirical = "finite", adjust_scope = "gene",
  p_value = 0.05, abs_dpsi = 0.1
)
nrow(trial$significant)
```

在本次 iMEF1 测试中，入选事件数从 173 个变为 38 个。两次都使用严格 PSI 和基因内 BH 校正。要按原版兼容口径计算，明确传 `psi_policy = "astk", empirical = "astk", adjust_scope = "gene"`。

| 选项 | 含义 |
|---|---|
| `empirical = "astk"` | 历史半尾：背景绝对差严格大于观测绝对差的比例乘 0.5 |
| `empirical = "finite"` | 实验选项：(背景绝对差大于或等于观测值的条数 + 1) / (实际窗口条数 + 1)，不乘 0.5 |
| `adjust_scope = "gene"` | 每个比较内，在同一事件类型的同一基因内做 BH |
| `"event_type"` | 每个比较内，同类型所有可检验事件做 BH |
| `"comparison"` | 每个比较内，合并本次所选类型的可检验事件做 BH |
| `"none"` | 不校正，`p_value` 等于 `p_raw` |

例如观测绝对差是 0.25，窗口内两条差值也都是 0.25，历史估计为 0，实验估计为 1。`reference_n` 为 2 时，实验估计最小也只有 1/3，不能用 0.05 筛出事件。参考差值可能共享重复；非零估计不等于已经校准的双侧检验，BH 也不代表已证明控制全实验 FDR。所有口径均分开处理不同比较，未检验行不参加校正。

下表为 iMEF1 七类事件合并运行的结果。固定严格 PSI、P < 0.05、|ΔPSI| > 0.1，所列数字为入选事件数。`run_imef1()` 也可传入 `empirical` 和 `adjust_scope`。两种估计需各运行一次，再按下一节的方法分别重筛。校正范围应在分析前确定，不能按入选数量倒选。

| 经验估计 | 基因内 BH | 类型内 BH | 比较内 BH | 不校正 |
|---|---:|---:|---:|---:|
| astk | 173 | 4 | 4 | 587 |
| finite | 38 | 0 | 0 | 142 |

## 重新筛选、导出图片和报告

**只改校正范围。** 下面从主教程所有可检验事件的 `p_raw` 重新做类型内 BH 校正，保持原来的 P 值和 ΔPSI 阈值。iMEF1 示例中入选事件从 173 个变为 4 个。`output_dir` 用于另存表格、图片和报告，省略它则只返回对象。

```r
x <- astkR::refilter_astk("result/imef1/result.rds", adjust_scope = "event_type",
                         output_dir = "result/review_by_type")
nrow(x$significant)
```

**只导出图片或报告。** 以下两条命令分别使用原始结果，可独立运行。要导出重筛结果，把路径 `"result/imef1/result.rds"` 换成 `x`。每次导出都要指定尚不存在的目录。

```r
astkR::plot_astk("result/imef1/result.rds", "result/review_pdf", format = "pdf", pointsize = 12)
```

```r
html <- astkR::astk_report("result/imef1/result.rds", "result/original_report")
browseURL(html)
```

图片保存在 `result/review_pdf/img/`。可选 `png`、`pdf`、`svg`（需要 Cairo）或 `tiff`，位图可设 `dpi = 300`。

重筛不复制原 TPM，也不会自动更新下游分析。改变入选名单后，请重跑依赖该名单的模块。改变样本、注释、PSI 策略、窗口大小或经验算法时，需要重新运行核心分析。

## 记录与恢复

核心目录包含 `input_qc.csv`、`parameters.json`、`sessionInfo.txt`、`stages.csv` 和 `report.html`。报告展示各比较的事件数、检验数、显著数、参数、质控与核心图；移动时保留相邻的 `img/`。旧 RDS 缺少的输入质控不会凭空补齐。分享前检查样本名和路径。

`stages.csv` 按 UTC 记录调用内各步骤的开始、完成、失败或中断。若只看到 `started`，请确认进程是否仍在运行。`completed` 表示函数返回，富集是否有条目仍以模块状态表为准。脚本在 `run_astk()` 之外单独调用的模块不计入该日志。已有可读的 `result.rds` 时按[中断后继续](#files-4)补做所需模块；不自动续写失败目录。

<!-- files 查阅与下载 示例下载与结果索引 -->
# 示例下载与结果索引

<div class="actions"><a href="files/imef1.zip" download>下载 iMEF1 教程文件</a><a href="https://github.com/ziaiblfd-droid/astkR/releases/download/v0.7.0/astkR_0.7.0.tar.gz">下载 R 包</a></div>

## 文件清单

| 文件 | 用途 |
|---|---|
| [runs.csv](files/runs.csv) | 10 条 ENA 记录，含 FASTQ 链接、大小与 MD5 |
| [prepare.sh](files/prepare.sh) | Linux / WSL 上游，分步准备参考、质控、定量和轨道 |
| [samples.csv](files/samples.csv) | R 读取的 8 个 RNA 样本，含相对路径 |
| [imef1.R](files/imef1.R) | 预检、核心、序列、GO、表观和建模函数 |

压缩包只含这四个文件，不含测序数据、参考基因组或 R 依赖。R 包发布资产的 SHA-256 为 `9b8b0bba2b1c4c71697ff5569a2d44ae6aaffb17b5cd4a5b93f43c1c17750f4d`。

**0.7.0 实测汇总**（单独下载，不在教程压缩包内）：[七类事件与 PSI 核对](files/imef1-events.csv)、[统计口径对照](files/imef1-scopes.csv)、[联合模型](files/imef1-models.csv)、[SE 相同折分对照](files/imef1-SE.csv)。核对时请先确认输入与参数一致。Windows R 4.4.3 和 Linux R 4.5.3 均通过 `R CMD check --no-manual`，允许缺少可选包；iMEF1 全量分析在 Linux 运行。

## 一次运行

先完成[安装](#install)与[数据准备](#design)，再在 R 中选择以下一种流程。只有 `run_imef1()` 会串起多个模块。不要在已经逐步跑完的目录中再次运行。

```r
setwd("D:/imef1")
source("imef1.R")
out <- "result/imef1"
r <- run_imef1(types = "ALL", go = TRUE, epi = TRUE,
               methods = c("RF","SVM","KNN"))
```

只有定量表和注释时，先单独试跑 SE：

```r
source("imef1.R")
out <- "result/core_SE"
r <- run_imef1(types = "SE", sequence = FALSE, go = FALSE,
               epi = FALSE, methods = character())
```

有基因组但没有 ChIP 时，保留序列和随机森林：`run_imef1(epi=FALSE, go=FALSE, methods="RF")`。默认运行所有类型，机器学习默认只跑 RF。完整流程需要较多内存和磁盘；建议先以单个类型试运行。

## 在哪里找结果

以下路径相对于 `out`。图、表及结果对象都在这里，上游大文件仍在各自输入目录。

| 路径 | 首先查看 |
|---|---|
| RESULTS.txt、samples.csv、sessionInfo.txt | 差值方向、分组、运行环境 |
| report.html、input_qc.csv、parameters.json、stages.csv | 核心报告、输入匹配率、参数与步骤日志 |
| events/、tpm/、psi/、psi_qc.csv | 事件构成、表达量、包含率与缺失 |
| dpsi/、sig01/ | 分类型全量检验及显著名单；合并表在根目录 |
| img/ | 五类核心图及支持表 |
| Sequence_feature/ | sequence_summary.csv 和各类序列特征图表 |
| enrich/ | Over_representation 与 ecmp 各自的状态表 |
| Epigenetic/ | 按条件、分箱区分的信号和图 |
| ML/ | model_summary.csv、各模型评估和特征表 |
| result.rds、file_index.txt | 核心对象；一键流程完成时生成文件清单 |

## 中断后继续

确认失败原因并保留原目录。核心完成后可用 `source("imef1.R")`，重新设置原 `out`，运行 `r <- readRDS(dest("result.rds"))`，只调用还没开始的模块。若某模块已经留下部分文件，改用新的输出目录单独运行相应公开函数，不把新旧文件混合。切换阈值或样本必须重建依赖这些参数的结果。

<!-- help 查阅与下载 常见问题与引用 -->
# 常见问题与引用

## 安装或路径报错

**找不到包或版本不对。** 比较 `.libPaths()`、`find.package("astkR")` 和 `packageVersion("astkR")`，核对终端与 RStudio 是否用同一个 R。手动下载时请认准 Release 资产名。网络受限可先在联网环境下载，再转移安装包。

**找不到文件。** 用 `getwd()`、`file.exists("samples.csv")`、`file.exists(read.csv("samples.csv")$path)` 逐个检查。WSL 的 `/mnt/d/` 对应 Windows 的 `D:/`。Bash 报 `$'\r'` 时把脚本行尾转为 LF。

**已有输出目录。** 核心分析要求新的末级目录。重新 `source()` 会恢复示例的默认 `out`，重跑前重新指定。不要覆盖先前结果。

## 数据几乎全是 NA

**转录本 ID 不匹配。** 对照 `quant.sf` 的 `Name` 和 GTF 的 `transcript_id`，核查版本后缀与 Salmon 索引。只有基因 ID、混用物种或错用注释版本时，应修正输入而非强行替换字符串。

**没有显著事件或热图为空。** 检查 `tested`、缺失 PSI、重复数、效应阈值与 `img/heatmap/counts.csv`。多比较交集可能为空。没有显著结果不是软件必然出错。

**序列无法评分或 BigWig 无覆盖。** 先确认 GRCm38 与 GRCm39 没有混用，再看 `chr1` 与 `1` 等命名，以及具体区域有无覆盖。留意 FASTA 是否误用转录本序列。

**模型合并失败。** 核查序列与轨道是否来自相同 `r`、条件、类型、高低阈值以及 `b150` 全位点矩阵。不要靠打乱行、取交集或补虚假样本让模型运行。

## 记录与反馈

报告中注明 astkR 版本、GEO/SRR、实验对照、参考版本、软件与参数、PSI 口径、校正范围、轨道单位、基因折分和随机种子。实测使用现有定量和轨道，不含 FASTQ 重处理。请勿将示例数字当作自己的实验结果。

```r
help(package = "astkR")
help("run_astk", package = "astkR")
sessionInfo()
```

请在 [GitHub Issues](https://github.com/ziaiblfd-droid/astkR/issues) 附最小可复现代码、脱敏表头、版本和完整报错。`samples.csv`、`METHODS.txt`、`psi_qc.csv`、RDS 可能包含绝对路径，公开前先检查。

## 方法与数据来源

- [ASTK 原项目](https://github.com/huang-sh/astk) 与[中文手册](https://huang-sh.github.io/astk-doc/#/zh-cn/content/epi_analysis)：分析框架和功能设计参考。
- [SUPPA2](https://doi.org/10.1186/s13059-018-1417-1)：事件定义和基于表达量的差异剪接方法。
- [MaxEntScan](https://doi.org/10.1089/1066527041410418)：位点模型，查找表来源见 [NOTICE](https://github.com/ziaiblfd-droid/astkR/blob/main/inst/maxent/NOTICE)。
- [RNA-seq 原始记录](https://www.ebi.ac.uk/ena/browser/view/PRJNA694645) 与 [ChIP-seq 原始记录](https://www.ebi.ac.uk/ena/browser/view/PRJNA694649)：数据设计及下载来源。
- [GENCODE vM25](https://www.gencodegenes.org/mouse/release_M25.html)、[Salmon](https://salmon.readthedocs.io/)、[deepTools](https://deeptools.readthedocs.io/)、[clusterProfiler](https://bioconductor.org/packages/clusterProfiler/)：参考注释和分析工具。按实际使用模块运行 `citation("clusterProfiler")` 等获取引用。
