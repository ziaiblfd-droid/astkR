# astkR

可变剪接（Alternative Splicing，AS）使同一个基因的前体 RNA 能通过不同的剪接方式形成多种成熟 RNA 转录本。

**astkR** 是一个用于可变剪接分析的 R 包。从 Salmon 转录本定量和匹配的 GTF 出发，可识别七类剪接事件、计算 PSI 和 ΔPSI、检验差异并绘图，还支持序列特征、功能富集、表观信号分析和机器学习分类。分析流程与功能设计参考了 [ASTK（Alternative Splicing ToolKit）](https://github.com/huang-sh/astk)。

**[中文使用手册](https://ziaiblfd-droid.github.io/astkR/)** · **[English manual](https://ziaiblfd-droid.github.io/astkR/en.html)** · [安装包](https://github.com/ziaiblfd-droid/astkR/releases/tag/v0.7.0) · [iMEF1 教程](https://ziaiblfd-droid.github.io/astkR/#design) · [反馈问题](https://github.com/ziaiblfd-droid/astkR/issues)

## 安装与自检

稳定版 **0.7.0** 已包含[质控、统计选项与结果复用](https://ziaiblfd-droid.github.io/astkR/#review)。iMEF1 示例比较同一 KO 细胞系的 HOT+（KO）与 HOT−（CTL），每组 4 份 RNA 定量，各配一条同处理的 H3K4me3 轨道。CTL 不代表 WT。

R ≥ 4.1。核心分析无需 Python、Conda 或原版 ASTK。外部 FASTQ 预处理与 R 包安装分开。

```r
install.packages("jsonlite", repos = "https://cloud.r-project.org")
url <- "https://github.com/ziaiblfd-droid/astkR/releases/download/v0.7.0/astkR_0.7.0.tar.gz"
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

## 0.7.0 新增功能

`check_astk_inputs()` 检查所选事件的转录本匹配率。`run_astk()` 另输出输入质控、核心参数、运行日志和 HTML 报告。历史默认值不变；推荐显式指定 `psi_policy = "strict"`，避免把零总量误作实测零包含。

`empirical = "finite"` 是带并列值和加一处理的实验估计，并非已经校准的双侧检验。`adjust_scope` 可选 `gene`、`event_type`、`comparison` 或 `none`。用 `refilter_astk()` 从原始经验值重新校正与筛选，`plot_astk()` 导出核心图，`astk_report()` 生成报告。三个函数均可直接读取可信的 `result.rds`，无需原始定量文件。改变 PSI 或经验算法仍需重新计算。

## 来源

GPL-3.0-or-later。保留 [ASTK、SUPPA2 的版权声明](LICENSE)与 [MaxEntScan 数据来源](inst/maxent/NOTICE)。研究中请记录版本、数据来源、参考注释、统计口径及使用的上游方法。请勿在公开 Issue 中上传敏感样本信息或未脱敏的本地路径。
