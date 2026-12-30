<!-- intro Getting_started Introduction -->
# astkR user manual

**Alternative splicing (AS)** allows a single gene to produce different mature RNA transcripts by splicing its precursor RNA in different ways. For example, one transcript may include an exon that another transcript skips.

**astkR** is an R package for alternative splicing analysis. It uses Salmon transcript abundances and a matching GTF annotation to identify seven event types, calculate percent spliced in (PSI) and differences between conditions (ΔPSI), test for differential splicing and plot the results. You can also analyze sequence features, functional enrichment and epigenetic signals, or use machine learning to distinguish high- from low-PSI events.

The workflow and features draw on [ASTK (Alternative Splicing ToolKit)](https://github.com/huang-sh/astk). This manual walks through the analysis in R using mouse **iMEF1** data.

## Where to start

| What you have | First step |
| --- | --- |
| No data yet | [Install astkR and run the built-in example](#install) |
| RNA-seq and ChIP-seq FASTQ files | [Check the design and prepare references](#design), then [quantify RNA](#rna) and [generate signal tracks](#chip) |
| Transcript quant.sf files and matching GTF | [Prepare the sample sheet](#samples) and run differential splicing analysis |
| A genome FASTA or BigWig tracks as well | Add [sequence](#sequence) or [epigenetic features](#epi) after the core analysis |
| An astkR result.rds file | [Resume analysis](#events-4) or [refilter events and export plots or reports](#review-4) |

This manual uses astkR **0.7.0**.

<!-- install Getting_started Installation -->
# Installation and self-test

Start with the built-in example. It requires no sample downloads. Install optional modules only as needed. Run the following commands in the **R console**. The initial installation requires internet access.

## Install R and astkR

Install 64-bit R from [CRAN](https://cran.r-project.org/). [RStudio Desktop](https://posit.co/download/rstudio-desktop/) is optional. The package requires R 4.1 or later; optional packages may require a newer version. Core analysis does not require ASTK, Python or Conda.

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

Alternatively, [download astkR_0.7.0.tar.gz](https://github.com/ziaiblfd-droid/astkR/releases/download/v0.7.0/astkR_0.7.0.tar.gz). Keep it compressed and avoid GitHub's automatically generated Source code archives. After installing jsonlite, run `install.packages(file.choose(), repos = NULL, type = "source")` and select the downloaded package. Restart R before updating an existing installation.

The tutorial requires astkR ≥ 0.7.0. If the version differs from what you expected, check the library path with `find.package("astkR")`. After upgrading, download the [tutorial files](#files) again and use a new output directory.

## Test with simulated data

```r
library(astkR)
source(system.file("examples", "demo.R", package = "astkR"))
```

Expect one row with `mean_ctrl = 0.25`, `mean_case = 0.75` and `dpsi = 0.5`. This single artificial SE event checks the installation and the direction of the difference. It cannot establish significance.

## Install optional dependencies

The sequence module needs no additional R packages. `data.table` can speed up file operations. For the full mouse example, run these commands in the same R environment:

```r
install.packages(c("data.table", "BiocManager", "randomForest", "e1071", "FNN"),
                 repos = "https://cloud.r-project.org")
# BigWig dependencies
BiocManager::install(c("GenomicRanges","IRanges","S4Vectors"),
                     ask = FALSE, update = FALSE)
install.packages("cpp11bigwig", repos = "https://cloud.r-project.org")
stopifnot(packageVersion("cpp11bigwig") >= "0.3.1")
# Mouse GO
BiocManager::install(c("AnnotationDbi","clusterProfiler","org.Mm.eg.db"),
                     ask = FALSE, update = FALSE)
```

Random forests use `randomForest`, SVM uses `e1071`, and KNN uses `FNN`. Install `org.Hs.eg.db` for human data and `ReactomePA` for Reactome with `BiocManager::install()`. KEGG queries require internet access.

```r
pkgs <- c("astkR","jsonlite","cpp11bigwig","clusterProfiler",
          "org.Mm.eg.db","randomForest","e1071","FNN")
vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
```

Every required package should return `TRUE`. If binaries are unavailable, Windows may need [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version, and macOS may need command line developer tools. On Linux, install compilers and development libraries as indicated by the errors. Check version compatibility with `BiocManager::valid()` and the [Bioconductor installation guide](https://bioconductor.org/install/).

<!-- design Data_preparation iMEF1 design -->
# The iMEF1 experiment

This example compares two treatment conditions in the same mouse cell line. Check the original sample titles before choosing display labels. Names containing KO or WT alone are not sufficient.

## Identify the samples

RNA data come from [GSE165458](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165458) ([ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJNA694645)) and ChIP data from [GSE165460](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165460) ([ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJNA694649)). Both use only iMEF1 here. HOT denotes 4-hydroxytamoxifen treatment. Both sets of RNA titles contain KO. CTL denotes the untreated control, not a separate WT cell line.

| Label | Condition and role | Paired-end RNA, replicates 1 to 4 | Single-end H3K4me3 |
|---|---|---|---|
| CTL | KO HOT−, ctrl | SRR13521687 to SRR13521690 | SRR13521810 |
| KO | KO HOT+, case | SRR13521683 to SRR13521686 | SRR13521809 |

`ΔPSI = HOT+ − HOT−`. The contrast does not isolate a genotype effect independent of treatment. Each condition has one selected ChIP track, not one per RNA replicate. WT, Input, H3K4me1 and iMEF2 are excluded from this example.

> Validation started from existing Salmon quantifications and BigWigs. Tracks are matched by treatment: no WT track for CTL and no combining HOT± as separate features in one model. All 18 FASTQ checksums matched the ENA manifest. Existing quantifications used Salmon 2.4.1 with trimmed reads and the original track script used 10 bp CPM bins. The FASTQ steps below were not rerun; preprocessing differences can change results.

## Set up the project directory

Extract the [tutorial archive](files/imef1.zip) into an empty directory such as `D:/imef1`, with `samples.csv`, `runs.csv`, `prepare.sh` and `imef1.R` at its root. If quantifications and tracks are ready, skip preprocessing and go to the [sample sheet](#samples).

```text
imef1/
  samples.csv     runs.csv     prepare.sh     imef1.R
  raw/            original .fastq.gz files
  reference/      GTF, transcripts, genome and indices
  qc/             read quality and alignment logs
  salmon/quant/   one directory per RNA sample
  bam/            sorted and indexed ChIP alignments
  bigwig/         two H3K4me3 tracks
  result/         astkR outputs
```

## Install preprocessing tools

Run commands from here through the ChIP chapter in a **Linux or WSL2 Bash terminal**, not in R. On Windows you can use Ubuntu via [WSL](https://learn.microsoft.com/windows/wsl/install). Follow the [Miniforge](https://github.com/conda-forge/miniforge) instructions for your system and reopen the terminal. This Conda environment is for raw data preprocessing only. For large datasets, prefer a Linux filesystem or server.

```bash
cd /mnt/d/imef1   # WSL example; substitute your project path on Linux
conda create -n imef-pre -c conda-forge -c bioconda --strict-channel-priority \
  salmon=1.10.3 fastqc bowtie2 samtools deeptools curl -y
conda activate imef-pre
conda list --explicit > preprocessing-versions.txt
df -h .
```

## Download and verify the data

The ENA manifest [runs.csv](files/runs.csv) lists titles, read layouts, URLs, file sizes and MD5 checksums. The 18 compressed FASTQ files total about 53.5 GiB. Allow extra space for indices, BAM files, temporary files and results. The whole-genome decoy index can consume substantial memory. Place existing files in `raw/` using SRR names, e.g. `SRR13521683_1.fastq.gz`, `SRR13521683_2.fastq.gz` and `SRR13521809.fastq.gz`.

```bash
bash prepare.sh reference
# Skip the download step if you already have the raw files.
bash prepare.sh download
bash prepare.sh verify
bash prepare.sh qc
```

`reference` downloads the GRCm38 genome, transcripts and annotation from [GENCODE mouse M25](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/). For the original ENA files, `verify` should report OK on all 18 lines. Files converted from SRA or trimmed locally have different bytes, so verify them against your own source records. Inspect `qc/*_fastqc.html` for base quality, adapters, length and outliers. Investigate contamination before proceeding. Keep paired reads synchronized. The script does not trim reads automatically.

<!-- rna Data_preparation RNA-seq quantification -->
# RNA-seq quantification

Convert each RNA FASTQ pair to a **transcript-level** abundance table. If you already have matching Salmon `quant.sf` files, go to the [sample sheet](#samples).

## Build the index and quantify

Activate `imef-pre`, enter the directory containing `prepare.sh` and finish [downloading references](#design). Set the thread count to fit your machine.

```bash
THREADS=4 bash prepare.sh rna
```

The script extracts decoy names from genome FASTA headers and builds the index from transcripts followed by the genome. `--gencode` keeps IDs compatible with the GTF, `-l A` infers library type, and `-1/-2` specify the two mates of one library. The following shows the single-sample command. Skip it if the batch step has run.

```bash
salmon quant -i salmon/index -l A \
  -1 raw/SRR13521687_1.fastq.gz -2 raw/SRR13521687_2.fastq.gz \
  --validateMappings --seqBias --gcBias -p 4 \
  -o salmon/quant/SRR13521687
```

## Check all eight tables

```bash
find salmon/quant -name quant.sf
head -n 3 salmon/quant/SRR13521687/quant.sf
grep percent_mapped salmon/quant/*/aux_info/meta_info.json
```

Expect eight `quant.sf` files with `Name` and `TPM` columns. Names typically look like versioned `ENSMUST…` IDs. Inspect mapping rates, inferred library types and outliers. Do not substitute gene counts, gene TPM or pooled replicates.

> The RNA titles mention spike-ins. This example estimates relative abundances against the mouse reference only, without absolute spike-in calibration. Indexing, bias correction and trimming affect results. Use a fresh output directory after changing versions or settings.

## Adapt to other inputs

For single-end RNA use `-r reads.fastq.gz` instead of `-1/-2` and update the sample sheet. For other datasets, use a consistent set of GTF, transcriptome, genome and tracks. Do not mask mismatches by stripping version suffixes. See the [Salmon documentation](https://salmon.readthedocs.io/en/latest/salmon.html).

<!-- chip Data_preparation ChIP-seq tracks -->
# ChIP-seq signal tracks

Generate continuous genomic signals from two single-end H3K4me3 FASTQ files. Skip this chapter for RNA-only analysis. This example does not require peak calling. Peak BED files cannot substitute for BigWig tracks.

## Align reads and create BigWig files

```bash
conda activate imef-pre
THREADS=4 bash prepare.sh chip
```

The script decompresses GRCm38, builds a Bowtie 2 index and aligns single-end reads with `-U`. SAMtools keeps primary alignments with MAPQ ≥ 30, removes unmapped, secondary and supplementary records, then sorts by coordinate and indexes the BAM. Finally, deepTools `bamCoverage` generates CPM coverage in 5 bp bins. This single-track example illustrates the last step. Do not repeat it after batch processing.

```bash
bamCoverage -b bam/SRR13521810.bam -o bigwig/SRR13521810.bw \
  --binSize 5 --normalizeUsing CPM -p 4
```

## Inspect output and quality

```bash
samtools quickcheck -v bam/*.bam
samtools idxstats bam/SRR13521810.bam | head
tail -n 5 qc/SRR13521810.align.log
ls -lh bigwig/*.bw
```

`quickcheck` is usually silent on success. Inspect overall alignment rates in both `qc/*.align.log` files and retained counts in `qc/*.filtered.txt`. Check chromosome names such as `chr1` against the GTF. Expect `SRR13521810.bw` for CTL and `SRR13521809.bw` for KO. View several loci at the same vertical scale in a genome browser to identify nearly empty tracks or unusual spikes.

## Interpret the signal

This is **read coverage normalized for sequencing depth**, not IP/Input fold enrichment. The example does not subtract Input, remove duplicates, filter blacklisted regions, extend fragments or apply spike-in correction. CPM cannot establish a global change in a modification. For research, assess library complexity, replication, background, fragment length and design before choosing normalization. One track per condition supports exploratory descriptions, not a replicated differential binding test.

To use existing BigWigs, edit `tracks` in `imef1.R`. Check condition, cell line, species, assembly, chromosome naming, units and processing. See [Bowtie 2](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml), [SAMtools](https://www.htslib.org/doc/samtools.html) and [bamCoverage](https://deeptools.readthedocs.io/en/latest/content/tools/bamCoverage.html).

<!-- samples Data_preparation Sample sheet and checks -->
# Sample sheet and preflight checks

From here on, use R. If you preprocess on Linux and analyze on Windows, transfer the quantification tables, GTF, tutorial files and any required FASTA and BigWig files. Preserve the relative directory structure.

## Fill in the sample sheet

Place [samples.csv](files/samples.csv) and [imef1.R](files/imef1.R) in the project root. Each row represents a sample, not a FASTQ file. Both mates of a paired-end library contribute to one quantification table.

| Column | Example | Meaning |
|---|---|---|
| group | CTL_KO | Comparison name shared by both conditions |
| condition | ctrl / case | Statistical role; only these two lowercase values are accepted |
| cohort | CTL / KO | Display label for legends and group filenames |
| name | CTL_iMEF1_rep1 | Unique sample name |
| path | salmon/quant/SRR13521687/quant.sf | Relative to the CSV or an absolute path |
| replicate | 1 to 4 | Unique positive integer within a condition, not a pairing variable |

Use at least two independent biological replicates per condition. Technical replicates are not independent samples. This script checks for four samples per condition. For other designs, call `run_astk()` directly. It does not fit batch, paired or covariate models.

## Set the directory and check inputs

```r
setwd("D:/imef1")  # Replace with your project root
getwd()
list.files()
source("imef1.R")
s <- preflight()
s[, c("name","condition","cohort","path")]
```

`source()` only loads settings and functions. Preflight checks the eight RNA accession directories, replicate numbers, track filenames, quantification headers, references and packages. Expect four ctrl samples labeled CTL and four case samples labeled KO. For existing inputs use the tutorial SRR names or links. Verify contents and references independently of filenames.

For core analysis only, use the check below instead. For uncompressed files, set `gtf <- "reference/gencode.vM25.annotation.gtf"` after `source()` and adjust the FASTA path similarly. Use forward slashes in Windows paths.

```r
preflight(sequence = FALSE, go = FALSE, epi = FALSE, methods = character())
```

## Check transcript IDs (optional)

`preflight()` checks files and column headers. If you are unsure whether the Salmon index matches the GTF, run the check below. It reads the full quantifications and annotation and generates events, but does not compute PSI or create a results directory. The next chapter's `core()` runs this check automatically.

```r
qc <- astkR::check_astk_inputs("samples.csv", gtf)
qc[, c("sample", "transcripts", "total_tpm", "zero_tpm", "missing", "match_rate")]
```

`match_rate` is the fraction of distinct transcript IDs from the selected events found in that sample. It is **not a read mapping rate**. It is NA if there are no events. No matching IDs stops the analysis. Partial matches or all-zero TPM generate warnings. Check the assembly, annotation version, ID suffixes and Salmon index. Do not strip version numbers to force a match. If you have already run the analysis, [inspect the saved checks and missing PSI counts](#review-2).

## Choose how to run

For a first run, follow the next chapters step by step. Later you can use the [combined workflow](#files). Do not run both in the same directory. To repeat an analysis, set a new path such as `out <- "result/imef1_trial2"` **after** `source()`. Do not create the final directory yourself.

<!-- events Analysis Differential splicing -->
# Events and differential splicing

Use the sample sheet, eight `quant.sf` files and the GTF. Only core dependencies are required; no genome FASTA or ChIP data are needed. Continue in the session where you ran `source("imef1.R")`.

## Run the core analysis

```r
r <- core()
head(r$significant)
table(r$differential$event_type, r$differential$tested)
```

`core()` is a tutorial helper. The equivalent public interface is shown below for your own scripts. **Run only one of these blocks.**

```r
r <- astkR::run_astk(
  samples = "samples.csv", gtf = "reference/gencode.vM25.annotation.gtf.gz",
  output_dir = "result/imef1", event_type = "ALL",
  psi_policy = "strict", p_value = 0.05, abs_dpsi = 0.1
)
```

## Seven event types

| Type | Name | What varies |
|---|---|---|
| SE | Skipped exon | Inclusion of an internal exon |
| A5 / A3 | Alternative 5′ / 3′ splice site | Donor or acceptor choice |
| MX | Mutually exclusive exons | Which of two exons is used |
| RI | Retained intron | Whether an intron is retained |
| AF / AL | Alternative first / last exon | Transcript start or end exon |

`events/` lists event definitions and transcripts, `tpm/` stores abundances, and `psi/` stores sample PSI values. The numerator is the sum of TPM for `alternative_transcripts`, and the denominator is the sum for `total_transcripts`. For non-SE events, interpret a positive change according to the event definition. It does not always mean more exon inclusion.

```r
head(r$events$SE, 2)
head(r$psi$CTL_KO$SE, 3)
head(r$psi_qc)
```

## Statistical settings and thresholds

The example explicitly uses `strict`: zero total abundance or incomplete transcript coverage gives NA. The default `astk` policy treats negligible inclusion as zero for historical compatibility. Keep results from different policies separate. Inspect `incomplete`, `zero_total` and `missing_psi` in `psi_qc.csv`.

Within each comparison and event type, the method uses PSI differences between replicates of the same condition as the background. The expression-matched window includes up to 1,001 differences by default. With the default `empirical="astk"`, `p_raw` is half the fraction of absolute background differences strictly greater than the observed absolute difference. This is not a conventional two-sided test. A zero means that no larger difference appeared in the finite window, not that the error probability is zero.

| Field | Interpretation |
|---|---|
| tested | Requires complete replicate PSI and eligible abundance. Untested is distinct from nonsignificant. |
| mean_ctrl, mean_case | Mean PSI in CTL and KO, respectively |
| dpsi | mean_case minus mean_ctrl; 0.10 is ten percentage points |
| p_raw, p_value | Raw empirical estimate and BH-adjusted value within each gene, comparison and event type |
| significant.csv | Tested events with p_value < 0.05 and absolute ΔPSI > 0.1 |

> `p_value` is not an experiment-wide FDR. Raising `min_tpm` above its default of 0 affects PSI availability and testing eligibility. `abs_dpsi = 0` disables the effect filter. Choose thresholds before inspecting results.

To change the empirical estimator or BH adjustment scope, first [compare the statistical settings](#review-3). Keep the settings above to follow the tutorial.

## Load a saved result

If you just ran `r <- core()`, keep using `r`. Only reload the saved result from the project root when returning in a new R session.

```r
source("imef1.R")
# Reset out here if you used a nondefault directory
r <- readRDS(dest("result.rds"))
r$parameters
subset(r$significant, event_type == "SE" & dpsi > 0)
```

`result.rds` stores the core object only. With existing iMEF1 quantifications, strict PSI, `empirical="astk"` and `adjust_scope="gene"`, version 0.7.0 found 78,450 annotated, 51,846 tested and 173 selected events. Recalculation from TPMs and transcript sets matched all 627,600 PSI positions including missing values, and all ΔPSI values. This checks arithmetic, not statistical calibration.

| Type | Annotated | Tested | Selected ΔPSI > 0 | Selected ΔPSI < 0 |
|---|---:|---:|---:|---:|
| SE | 18,793 | 13,497 | 23 | 30 |
| A5 | 8,421 | 6,045 | 18 | 5 |
| A3 | 9,891 | 6,775 | 13 | 17 |
| MX | 1,624 | 904 | 8 | 5 |
| RI | 4,164 | 3,214 | 12 | 5 |
| AF | 29,721 | 18,122 | 9 | 16 |
| AL | 5,836 | 3,289 | 5 | 7 |

<!-- plots Analysis Reading the plots -->
# Reading the plots

In the previous chapter, 23 selected SE events had positive ΔPSI and 30 had negative ΔPSI. Open `result/imef1/img/` and check the eight samples in the PCA first. Then find these 53 events in the heatmap, bar plot and volcano plot. `core()` has already generated the figures.

## PCA and heatmap

![pca|SE PCA: each point represents one RNA sample.](img/pca.png)

`PCA/` uses all variable events with complete PSI, not just significant events. Check whether replicates cluster and whether any stand out. Flipping a principal axis preserves relative distances. Clustering alone cannot establish a treatment effect.

![heatmap|SE heatmap: 53 event rows and eight sample columns with strict PSI.](img/heatmap.png)

`heatmap/` includes only significant events with complete PSI. For multiple comparisons it uses the intersection of the significant lists. Check `counts.csv` and `SE_hm.csv` for counts and underlying values. Separation after selection by differential splicing is not independent validation.

## Bar and volcano plots

![bar|The sig01 bar plot shows 23 positive and 30 negative SE events.](img/bar.png)

`bar/` counts significant events, not unique genes. Negative ΔPSI means lower inclusion in KO under that event definition. `sig01/` contains the lists and PSI values. The first SE in `significant.csv` had mean PSI of 0.583 in CTL and 0.757 in KO, a difference of about +0.174 with adjusted P around 0.034. It passed both thresholds.

![volcano|SE volcano plot: effect size and statistical evidence.](img/volcano.png)

The horizontal axis shows ΔPSI. Higher points have smaller P values. Empirical zeroes appear at a finite height without changing the table. Look up exact values in `differential.csv`.

## What does UpSet count?

For one comparison with significant results, `upset/` shows intersections of **genes** associated with significant events across types. For multiple comparisons, it shows intersections of significant **events** by type and direction. One gene may contribute several events.

For PDF or high-resolution figures, [export plots from the saved result](#review-4). Next, compare [sequence features](#sequence) between high- and low-PSI events.

<!-- sequence Analysis Sequence features -->
# Sequence features

How do high- and low-PSI events differ within one condition? Use the core object `r` and a matching **genome** FASTA, not a transcript FASTA.

## Group events and extract features

```r
panels <- sequences(r)
subset(panels, panel == "CTL_SE")
```

This calls `astkR::analyse_sequences(r, fasta, dest("Sequence_feature"), low_psi=.25, high_psi=.75)`. For each condition and event type, calculate the mean PSI only when all four replicates have values. High is ≥ 0.75 and low is ≤ 0.25. Intermediate events are excluded. These groups are not restricted to significant events. `sequence_summary.csv` records thresholds, missing values and scorable windows.

To compare significant increases and decreases, use `mode="significant"` and a separate output path. With `psi_grouping="quantile"`, thresholds specify quantiles instead of fixed PSI values. Use the same grouping in the epigenetic analysis. With strict PSI the CTL SE panel included 5,913 high and 5,171 low events.

## Splice site strength and length

`sss/` contains `splice_scores.csv` with MaxEntScan scores. The 5′ site uses 3 exonic and 6 intronic nucleotides. The 3′ site uses 20 intronic and 3 exonic nucleotides. Negative-strand sites follow transcriptional orientation. Scores are not probabilities. Missing scores are not low scores. Do not interpret terminal pseudo-sites as actual splice sites.

![sss|Splice site scores for high- and low-PSI SE events in CTL.](img/sss.png)

`len/element_len.csv` reports the log2 of the absolute difference between adjacent coordinates plus one, with the addition performed before taking the logarithm. `vcmp/` compares groups with a rank-sum test and BH adjustment within each panel and feature class. Events may share genes. Significance marks do not imply causation.

## Three GC outputs

![gcc|Mean GC across 75 bp sliding windows for high-PSI SE events in CTL.](img/gcc.png)

| Directory | Defaults and purpose |
|---|---|
| gcc | 75 bp sliding windows, 1 bp step, for local profiles |
| gcc_b150 | 150 bp windows for classifiers |
| gcc_whole | Entire retained flank for high versus low comparisons |

Each flank starts at 150 bp. Removing the scoring window can leave 130, 144 or 147 bp. If the flank is shorter than the window, its actual length is used. The last two outputs can therefore be identical. In `gcc/CTL_SE_high_gcc/`, `gcc.csv` contains event-level values and `gcc.png` shows the mean profile.

<!-- go Analysis Functional enrichment -->
# Functional enrichment and comparison

This analysis uses **genes** associated with significant events. It deduplicates genes within each comparison and event type, then asks whether functional terms occur more often than expected against a background. It does not test gene upregulation or predict disruption of exon-encoded domains.

## Run mouse GO biological process analysis

```r
status <- go_bp(r)
read.csv(dest("enrich","ecmp","comparison_summary.csv"))
```

The script calls `functional_enrichment()` with species `mm`, database `GO` and ontology `BP` (biological process). Both P and q cutoffs passed to the enrichment backend default to 0.1. `CC` denotes cellular component and `MF` molecular function. These cutoffs are separate from the differential splicing thresholds.

`enrich/Over_representation/` contains the overall results, `input_genes.csv`, `gene_mapping.csv` and `enrichment_summary.csv`. Check input and mapped gene counts and `status` first. `no_enriched_terms` means no terms passed filtering. For `no_test_result`, check annotation and gene set sizes. For errors, read `detail`. A failure is not a negative result.

With `clusterProfiler 4.18.4` and `org.Mm.eg.db 3.22.0`, 16, 264, 15 and 48 terms passed for A5, MX, RI and AL respectively. None passed for SE, A3 or AF. Annotation versions can change these results.

![go|iMEF1 A5 GO BP results. Check counts, ratios and adjusted values in the CSV.](img/go.png)

## Compare length groups

`enrich/ecmp/` groups events using the absolute coordinate difference between the first two alternative sites plus one. Genes are deduplicated and tested separately within each group. Default intervals of 1–51, 51–251 and 251–1001 bp include both endpoints and overlap at boundaries. Longer events still enter the overall analysis. With `length_scheme="disjoint"`, the intervals are 1–51, 52–250 and ≥251 bp. Genes can still occur in several groups.

![length|iMEF1 SE length groups. A term found in one group does not establish a significant difference between groups.](img/length.png)

For example, the 251–1001 bp SE group contained only `Mamdc2`. The installed database recognized this gene but had no BP annotation for it, yielding `no_test_result`. This differs from `no_enriched_terms` (tested, none passed) and `no_significant_genes` (no selected genes). `go_bp()` checks both status tables, warns about untestable inputs and stops on backend errors. Many related terms driven by a few genes are not independent evidence.

## Choose a background and databases

The default `background="annotation"` uses the annotation background. If your question concerns only genes with tested events, use a separate directory for this sensitivity analysis. Different backgrounds may produce different terms.

```r
astkR::functional_enrichment(r, dest("go_tested"),
  organism = "mm", databases = "GO", ontology = "BP",
  background = "tested", length_scheme = "disjoint")
```

`databases` also accepts `c("GO","KEGG","Reactome")`. KEGG and Reactome were not validated in this example. Set `compare_dir=NULL` for overall enrichment only. For custom GMT sets, use `astkR::enrich_results(r$significant, "sets.gmt", dest("gmt"), universe=unique(r$differential$gene_id[r$differential$tested]))`. This example pools event types. Match the ID system and versions.

<!-- epi Analysis Epigenetic features -->
# Epigenetic feature analysis

Center each profile on a splice site and compare nearby H3K4me3 signals between high- and low-PSI events. This follows the signal matrix, average profile and heatmap workflow in ASTK.

## Check the tracks and run

```r
print(tracks)
table(r$samples$cohort)
profile_tracks(r)
```

In this example, `tracks` maps CTL to SRR13521810 and KO to SRR13521809. The script processes two tracks at two bin sizes. To inspect a single call, use a new directory as below. Do not include the same features twice in a model.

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

## Matrices and profiles

Look inside `Epigenetic/CTL/` and `Epigenetic/KO/`:

| Path | Contents |
|---|---|
| b5/H3K4me3 | Event CSVs with 150 bp on each side of alternative sites, 60 bins of 5 bp per site |
| b5/H3K4me3_heatmap | Individual and combined heatmaps, mean profiles and profile.csv |
| b150/H3K4me3 | One 150 bp bin on each side of every site for model input |
| signal_summary.csv and METHODS.txt under each bin size | Event counts, missing bins, samples, thresholds and paths |

Each bin uses the **maximum covered signal**. Uncovered bins are NA and negative strands are reversed. There is no additional normalization. `b150` is not an average of `b5` profiles. Bin size must divide the total width. Sampling a 10 bp track in 5 bp bins, as in this validation, cannot increase the original resolution.

![epi|SE events with the KO HOT+ track (SRR13521809). The top shows the mean profile and the bottom shows variation across events.](img/epi.png)

Heatmap rows are sorted independently by row mean for each group and site. Adjacent panels may have different events at the same row. Color clipping affects display only. Check `missing_signal` and the raw matrices. Do not arbitrarily replace missing signal with zero. Group differences suggest associations, not a causal effect of H3K4me3 on splicing.

<!-- ml Analysis Machine learning -->
# Machine learning

Can sequence and epigenetic features distinguish **high PSI from low PSI** within one condition and event type? The classifier does not predict CTL versus KO or train a final deployment model.

## Inspect feature tables

Complete the sequence and epigenetic chapters first. Join alternative site scores, GC150 on both sides, adjacent element lengths and condition-specific H3K4me3 at all sites by `event_id`. For sequence alone, set `epi = FALSE` in both `features()` and `models()`.

```r
hi <- features("CTL", "SE", "high", epi = TRUE)
lo <- features("CTL", "SE", "low", epi = TRUE)
dim(hi)
names(hi)
stopifnot(identical(names(hi), names(lo)),
          !length(intersect(hi$event_id, lo$event_id)))
```

`merge_splice_features()` requires unique `event_id` values in the first column of every input block and identical ID sets within each label. Exclude PSI, significance, labels and sample IDs from features. Missing values, constant columns and scaling are handled within training folds.

## Train and evaluate

```r
scores <- models(r, methods = c("RF","SVM","KNN"), epi = TRUE)
scores[, c("group","type","algorithm","mean_auc","mean_balanced_accuracy")]
```

The example uses five-fold cross-validation grouped by gene with seed 42. Events from a gene never span training and test sets in the same split. Class balancing by downsampling applies only to training data. Each algorithm uses one parameter configuration by default. RF also runs one permutation. The following standalone example tries one algorithm with multiple configurations, enabling inner-fold tuning.

```r
fit <- astkR::splice_classifier(hi, lo, dest("rf_tuning"),
  algorithm = "RF", folds = 5L, inner_folds = 3L, seed = 42L,
  grid = expand.grid(ntree = c(65L, 120L), nodesize = 5L, mtry = 3L))
fit$summary
```

## Interpret model evaluation

Two conditions, seven event types and three algorithms yielded [42 combined models](files/imef1-models.csv) with 210 test folds. No gene crossed folds within a model, and AUCs recalculated from held-out predictions matched the summary. Mean five-fold AUC for MX ranged from 0.465 to 0.495, close to chance. Successful execution does not guarantee reliable discrimination for every event type.

`ML/model_summary.csv` summarizes conditions, event types and algorithms. Each model directory contains `summary.csv`, `metrics.csv`, `predictions.csv`, `tuning.csv` and `importance.csv`. Check gene counts per class and variation across folds first. Each class needs enough distinct genes for all outer and inner folds. If not, reduce the number of folds or stop modeling.

![roc|CTL SE random forest with sequence and the KO HOT− track (SRR13521810). Light lines represent individual folds and the dark line pools held-out predictions.](img/roc.png)

High PSI is the positive class. `mean_auc` weights each fold equally. `pooled_auc` uses all out-of-fold predictions together. An AUC near 0.5 indicates nearly random ranking. For imbalanced classes, consider balanced accuracy as well. Model scores are not calibrated probabilities.

![importance|Permutation importance for the same CTL SE model: mean drop in held-out AUC after shuffling one column.](img/importance.png)

A larger `auc_drop` suggests greater model reliance on a feature, not causality. Correlated features can substitute for one another. To measure the added value of epigenetic signals, compare sequence-only and combined models on identical events and folds.

**SE comparison**: CTL had 11,084 events and KO had 11,202. We compared nine sequence features with 17 features including eight H3K4me3 signals, checking that each event retained the same label, gene and fold. Mean five-fold AUC for the CTL random forest changed from 0.7241 to 0.7291. Differences across the two conditions and three algorithms ranged from −0.0006 to +0.0086. These results do not establish a consistent benefit from adding epigenetic signals. See [all six comparisons](files/imef1-SE.csv).

<!-- review Reference Check and refilter results -->
# Check and refilter results

If your counts differ from the example, check the inputs and settings first. To [change filters or export plots](#review-4), use the saved `result.rds` without repeating quantification.

## Check the original version and settings

Run this from the project root. Only load trusted RDS files. `packageVersion()` shows the installed version. `original$parameters` records the version and settings used for the analysis. You can also open `parameters.json` in the results directory.

```r
original <- readRDS("result/imef1/result.rds")
packageVersion("astkR")
original$parameters[c("version", "psi_policy", "empirical", "adjust_scope", "p_value", "abs_dpsi")]
```

## Why are some PSI values missing?

Check [transcript matching](#samples-3) by sample in `input_qc.csv`, then inspect missing values by event type in `psi_qc.csv`. You can also use the object loaded above:

```r
original$input_qc[, c("sample", "missing", "match_rate")]
head(original$psi_qc)
```

Under strict PSI, complete coverage with inclusion TPM of 0 and total TPM of 10 gives PSI 0. A zero total or a missing transcript gives NA. In `psi_qc.csv`, `measured_zero` counts observed zero inclusion with complete coverage and positive total abundance. `zero_total` counts complete events with zero total, `incomplete` counts missing transcript coverage, and `below_min_tpm` counts complete events with positive but insufficient abundance. `zero_as_zero` records zero totals reported as PSI 0 under the historical policy.

All eight samples matched 77,663 of 78,095 event transcripts (99.45%). All 432 missing IDs were listed as `DuplicateRef` in the Salmon index file `duplicate_clusters.tsv`. Strict PSI excluded the 675 affected events from testing. Investigate coverage warnings against your own index. Do not fill missing values with zero or copy the retained transcript TPM to duplicate IDs.

## Choose statistical settings

If only the BH scope changes, [refilter the saved result](#review-4). Changing the empirical estimator requires a new core analysis. The example below changes only `empirical` to `finite` for all seven types. It keeps `r` and `out` intact. Run it from the project root with a new output directory.

```r
trial <- astkR::run_astk(
  samples = "samples.csv", gtf = "reference/gencode.vM25.annotation.gtf.gz",
  output_dir = "result/imef1_finite", event_type = "ALL",
  psi_policy = "strict", empirical = "finite", adjust_scope = "gene",
  p_value = 0.05, abs_dpsi = 0.1
)
nrow(trial$significant)
```

In the iMEF1 example the selected count changed from 173 to 38. Both runs used strict PSI and gene-level BH adjustment. To reproduce the historical compatibility settings, use `psi_policy = "astk", empirical = "astk", adjust_scope = "gene"`.

| Option | Meaning |
|---|---|
| `empirical = "astk"` | Historical half-tail: half the fraction of absolute background differences strictly greater than the observed magnitude |
| `empirical = "finite"` | Experimental: (count at least as large as the observed magnitude + 1) / (actual window size + 1), without halving |
| `adjust_scope = "gene"` | BH adjustment within each gene and event type in a comparison |
| `"event_type"` | BH across all tested events of one type in a comparison |
| `"comparison"` | BH across all tested events of the selected types in a comparison |
| `"none"` | No adjustment; `p_value` equals `p_raw` |

If the observed absolute difference and both reference differences are 0.25, the historical estimate is 0 and the experimental estimate is 1. With `reference_n` of 2, the smallest experimental estimate is 1/3, so nothing passes a 0.05 cutoff. Reference differences can share replicates. A nonzero estimate does not establish a calibrated two-sided test, and BH does not guarantee experiment-wide FDR control here. Comparisons always remain separate. Untested rows do not enter adjustment.

These selected event counts use all seven iMEF1 types, strict PSI, P < 0.05 and |ΔPSI| > 0.1. `run_imef1()` also accepts `empirical` and `adjust_scope`. Run the core once per estimator, then refilter each result as shown below. Choose the correction scope before analysis, not by the number of hits.

| Estimator | Gene BH | Event type BH | Comparison BH | Unadjusted |
|---|---:|---:|---:|---:|
| astk | 173 | 4 | 4 | 587 |
| finite | 38 | 0 | 0 | 142 |

## Refilter events and export plots or reports

**Change only the adjustment scope.** Recalculate BH within each event type using `p_raw` from all tested events in the main tutorial, keeping the original P and ΔPSI thresholds. In iMEF1 the selected count changed from 173 to 4. Set `output_dir` to save new tables, plots and a report, or omit it to return only the object.

```r
x <- astkR::refilter_astk("result/imef1/result.rds", adjust_scope = "event_type",
                         output_dir = "result/review_by_type")
nrow(x$significant)
```

**Export plots or a report only.** Each example below runs independently on the original result. To export refiltered results, replace `"result/imef1/result.rds"` with `x`. Choose a new directory for every export.

```r
astkR::plot_astk("result/imef1/result.rds", "result/review_pdf", format = "pdf", pointsize = 12)
```

```r
html <- astkR::astk_report("result/imef1/result.rds", "result/original_report")
browseURL(html)
```

The plots are saved in `result/review_pdf/img/`. Choose `png`, `pdf`, `svg` (requires Cairo) or `tiff`. Use `dpi = 300` for raster output.

Refiltering does not copy the original TPM table or rerun enrichment, sequence analysis, epigenetic analysis or classification. Changes to samples, annotation, PSI policy, window size or empirical estimator require a new core analysis. If the selection changes, rerun any downstream steps that depend on it.

## Logs and recovery

Core outputs include `input_qc.csv`, `parameters.json`, `sessionInfo.txt`, `stages.csv` and `report.html`. The report includes counts by comparison, tested and selected events, settings, QC and core figures. Keep `img/` beside the report. QC missing from an old RDS cannot be reconstructed automatically. Review sample names and paths before sharing.

`stages.csv` records starts, completions, failures and interruptions in UTC. If only `started` appears, check whether the process is still running. `completed` means that the function returned; consult module status tables for enrichment outcomes. Separate calls outside `run_astk()` are not logged here. With a readable `result.rds`, [resume the required modules](#files-4). Failed directories are not automatically reused.

<!-- files Reference Downloads and results -->
# Example files and results

<div class="actions"><a href="files/imef1.zip" download>Download iMEF1 files</a><a href="https://github.com/ziaiblfd-droid/astkR/releases/download/v0.7.0/astkR_0.7.0.tar.gz">Download R package</a></div>

## File list

| File | Purpose |
|---|---|
| [runs.csv](files/runs.csv) | Ten ENA records with FASTQ links, sizes and MD5 checksums |
| [prepare.sh](files/prepare.sh) | Linux / WSL steps for references, QC, quantification and tracks |
| [samples.csv](files/samples.csv) | Eight RNA samples with relative paths for R |
| [imef1.R](files/imef1.R) | Preflight, core, sequence, GO, epigenetic and modeling functions |

The archive contains only these four files, not sequencing data, reference genomes or R dependencies. The SHA-256 of the stable R package release asset is `9b8b0bba2b1c4c71697ff5569a2d44ae6aaffb17b5cd4a5b93f43c1c17750f4d`.

**0.7.0 validation tables** (separate downloads, not in the tutorial zip): [events and PSI checks](files/imef1-events.csv), [statistical settings](files/imef1-scopes.csv), [combined models](files/imef1-models.csv), [SE with matched folds](files/imef1-SE.csv). Check inputs and settings before comparing numbers. `R CMD check --no-manual` passed on Windows R 4.4.3 and Linux R 4.5.3 with optional packages allowed to be absent. The full iMEF1 analysis ran on Linux.

## Run the combined workflow

Complete [installation](#install) and [data preparation](#design), then choose one of these workflows in R. `run_imef1()` connects multiple modules. Do not rerun it in a directory used for the step-by-step analysis.

```r
setwd("D:/imef1")
source("imef1.R")
out <- "result/imef1"
r <- run_imef1(types = "ALL", go = TRUE, epi = TRUE,
               methods = c("RF","SVM","KNN"))
```

With only quantifications and annotation, start with SE alone:

```r
source("imef1.R")
out <- "result/core_SE"
r <- run_imef1(types = "SE", sequence = FALSE, go = FALSE,
               epi = FALSE, methods = character())
```

With a genome but no ChIP data, keep sequence analysis and random forest: `run_imef1(epi=FALSE, go=FALSE, methods="RF")`. The default uses all event types and RF only. A full run needs substantial memory and disk space. Start with one event type.

## Find your results

Paths below are relative to `out`. Plots, tables and result objects are stored here. Large upstream files remain in their input directories.

| Path | What to inspect |
|---|---|
| RESULTS.txt, samples.csv, sessionInfo.txt | Direction of differences, groups and R environment |
| report.html, input_qc.csv, parameters.json, stages.csv | Core report, transcript coverage, settings and stage log |
| events/, tpm/, psi/, psi_qc.csv | Event definitions, abundances, inclusion and missing values |
| dpsi/, sig01/ | All tests and selected events by type; combined tables at the root |
| img/ | Five core plot types and supporting tables |
| Sequence_feature/ | sequence_summary.csv, sequence feature tables and figures |
| enrich/ | Status tables for Over_representation and ecmp |
| Epigenetic/ | Signals and figures by condition and bin size |
| ML/ | model_summary.csv, individual evaluations and feature tables |
| result.rds, file_index.txt | Core object and a file list generated when the combined workflow finishes |

## Resume after interruption

Diagnose the failure and keep the original directory. If the core analysis finished, run `source("imef1.R")`, restore the original `out`, then use `r <- readRDS(dest("result.rds"))`. Call only modules that have not started. If a module left partial output, rerun its public function in a new directory. Do not mix old and new files. Rebuild dependent results after changing thresholds or samples.

<!-- help Reference FAQ and references -->
# Troubleshooting and references

## Installation and path errors

**Missing package or wrong version.** Compare `.libPaths()`, `find.package("astkR")` and `packageVersion("astkR")`. Make sure RStudio and your terminal use the same R installation. Check the release asset name. On restricted networks, download the package elsewhere and transfer it.

**File not found.** Check `getwd()`, `file.exists("samples.csv")` and `file.exists(read.csv("samples.csv")$path)`. WSL's `/mnt/d/` corresponds to `D:/` on Windows. For Bash errors containing `$'\r'`, convert the script to LF line endings.

**Output directory already exists.** Core analysis requires a new final directory. Running `source()` again resets `out` to the tutorial default. Set it again before rerunning. Do not overwrite previous results.

## Missing results or mostly NA values

**Transcript ID mismatch.** Compare `Name` in `quant.sf` with `transcript_id` in the GTF. Check version suffixes and the Salmon index. Correct gene-level input, species mismatches or annotation versions at the source instead of forcing string replacements.

**No significant events or an empty heatmap.** Inspect `tested`, missing PSI, replicate counts, effect thresholds and `img/heatmap/counts.csv`. The intersection across comparisons may be empty. No significant results alone do not indicate a software failure.

**Missing sequence scores or BigWig coverage.** Check for a mix of GRCm38 and GRCm39, chromosome names like `chr1` versus `1`, and coverage of the regions in question. Make sure the FASTA contains genomic sequences, not transcripts.

**Feature merge fails.** Confirm that sequences and tracks use the same `r`, condition, type, high/low thresholds and all-site `b150` matrices. Do not shuffle rows, silently intersect IDs or fabricate samples to make a model run.

## Reporting and feedback

Record the astkR version, GEO/SRR accessions, contrast, references, software and parameters, PSI policy, adjustment scope, track units, gene folds and random seed. Validation used existing quantifications and tracks, without FASTQ reprocessing. Do not report example numbers as your own results.

```r
help(package = "astkR")
help("run_astk", package = "astkR")
sessionInfo()
```

Include a minimal reproducible example, anonymized headers, versions and the complete error in [GitHub Issues](https://github.com/ziaiblfd-droid/astkR/issues). Check `samples.csv`, `METHODS.txt`, `psi_qc.csv` and RDS files for absolute paths before sharing.

## Methods and data sources

- [ASTK repository](https://github.com/huang-sh/astk) and [ASTK documentation](https://huang-sh.github.io/astk-doc/): workflow and feature design.
- [SUPPA2](https://doi.org/10.1186/s13059-018-1417-1): event definitions and expression-based differential splicing.
- [MaxEntScan](https://doi.org/10.1089/1066527041410418): splice site models. See the [NOTICE](https://github.com/ziaiblfd-droid/astkR/blob/main/inst/maxent/NOTICE) for lookup table sources.
- [RNA-seq records](https://www.ebi.ac.uk/ena/browser/view/PRJNA694645) and [ChIP-seq records](https://www.ebi.ac.uk/ena/browser/view/PRJNA694649): experimental design and downloads.
- [GENCODE vM25](https://www.gencodegenes.org/mouse/release_M25.html), [Salmon](https://salmon.readthedocs.io/), [deepTools](https://deeptools.readthedocs.io/) and [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/): annotation and analysis tools. Use `citation("clusterProfiler")` or the corresponding call for each package used.
