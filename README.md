# astkR

独立的可变剪接分析 R 包。以 [ASTK](https://github.com/huang-sh/astk) 为方法框架，从 Salmon 转录本丰度和匹配的 GTF 出发，在 R 中识别注释支持的剪接事件、计算 PSI、检验差异，并整合序列与表观信号。非原版 ASTK 官方发行版。

**[中文使用手册](https://ziaiblfd-droid.github.io/astkR/)** · [安装包](https://github.com/ziaiblfd-droid/astkR/releases/tag/v0.6.1) · [iMEF1 教程](https://ziaiblfd-droid.github.io/astkR/#design) · [反馈问题](https://github.com/ziaiblfd-droid/astkR/issues)

## 安装与自检

R ≥ 4.1。核心分析无需 Python、Conda 或原版 ASTK。外部 FASTQ 预处理与 R 包安装分开。

```r
install.packages("jsonlite", repos = "https://cloud.r-project.org")
url <- "https://github.com/ziaiblfd-droid/astkR/releases/download/v0.6.1/astkR_0.6.1.tar.gz"
pkg <- file.path(tempdir(), basename(url))
download.file(url, pkg, mode = "wb")
install.packages(pkg, repos = NULL, type = "source")
library(astkR)
source(system.file("examples", "demo.R", package = "astkR"))
```

## 核心分析

每个比较需要 `ctrl` 和 `case` 各至少两个生物学重复。[样本表模板](https://ziaiblfd-droid.github.io/astkR/files/samples.csv) 中 `cohort` 是展示名称。下例在项目根目录运行，输出目录必须不存在。

```r
r <- astkR::run_astk("samples.csv", "reference/gencode.vM25.annotation.gtf.gz",
                     "result/core", psi_policy = "strict")
head(r$significant)
```

支持 SE、A5、A3、MX、RI、AF、AL。ΔPSI = case 均值减 ctrl 均值。默认筛选要求同一比较和事件类型内的基因内 BH 校正 P < 0.05 且 |ΔPSI| > 0.1，不代表全实验 FDR。上例显式采用严格 PSI；函数默认 `astk` 用于历史兼容。

| 任务 | 入口 | 额外输入或依赖 |
| --- | --- | --- |
| 序列评分、GC、元件长度 | `analyse_sequences` | 基因组 FASTA |
| 基因富集与长度分组比较 | `functional_enrichment` | Bioconductor 注释、clusterProfiler 等 |
| 自定义基因集 | `enrich_results` | GMT 或命名列表 |
| 剪接位点表观信号 | `analyse_epigenetics` | BigWig、cpp11bigwig ≥ 0.3.1 |
| 高低 PSI 分类与交叉验证 | `merge_splice_features`、`splice_classifier` | randomForest、e1071 或 FNN |

参见 `help(package = "astkR")` 和[分模块安装说明](https://ziaiblfd-droid.github.io/astkR/#install)。不直接读取原始 FASTQ，不发现注释外新剪接位点，不含 NEASE、GSEA、Motif 或 ChromHMM。

## 来源

GPL-3.0-or-later。保留 [ASTK、SUPPA2 的版权声明](LICENSE)与 [MaxEntScan 数据来源](inst/maxent/NOTICE)。研究中请记录版本、数据来源、参考注释、统计口径及使用的上游方法。请勿在公开 Issue 中上传敏感样本信息或未脱敏的本地路径。
