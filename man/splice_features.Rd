\name{splice_features}
\alias{splice_features}
\alias{analyse_sequences}
\title{Extract and compare ASTK splice-site features}
\usage{
splice_features(event_ids, fasta, alt_only = FALSE, exon_flank = 150L,
  intron_flank = 150L, bin_size = 150L, exclude_site = TRUE)

analyse_sequences(result, fasta, output_dir, mode = c("psi", "significant"),
  alt_only = FALSE, exon_flank = 150L, intron_flank = 150L,
  bin_size = 150L, exclude_site = TRUE, low_psi = 0.25, high_psi = 0.75,
  psi_grouping = c("fixed", "quantile"))
}
\arguments{
  \item{event_ids}{Character vector of SUPPA2-style event IDs.}
  \item{fasta}{Matching plain or gzip-compressed genome FASTA.}
  \item{alt_only}{Restrict sequence windows to the original ASTK alternative splice-site indices. Lengths always use all adjacent coordinates.}
  \item{exon_flank, intron_flank}{Flank lengths in bases before excluding the scoring window.}
  \item{bin_size}{With the default 150, \code{analyse_sequences} writes 75 bp sliding windows in \code{gcc}, 150 bp features in \code{gcc_b150}, and whole retained flanks in \code{gcc_whole}. With other settings \code{gcc} contains whole flanks and values at least 10 also produce \code{gcc_b<size>}. Use zero for whole flanks only. Short flanks use their actual retained length.}
  \item{exclude_site}{Exclude the MaxEntScan window from GC calculations.}
  \item{result}{A \code{\link{run_astk}} result or its saved RDS.}
  \item{output_dir}{Directory for feature sets, figures, and comparison tables.}
  \item{mode}{\code{psi} independently selects extreme mean PSI events in each condition; \code{significant} splits significant events by delta PSI sign.}
  \item{low_psi, high_psi}{Inclusive mean PSI thresholds or quantile probabilities. Events missing any replicate in that condition are excluded.}
  \item{psi_grouping}{For mode \code{psi}, use fixed cutoffs or type 7 quantiles of complete event means within each condition and event type. If the quantiles coincide, exclude events tied at that value from both groups. See \code{sequence_summary.csv} for actual cutoffs and excluded counts. Plot stars use BH-adjusted P within each panel and feature class.}
}
\description{Extracts strand-aware ASTK MaxEntScan scores, adjacent coordinate lengths, and GC flanks for seven SUPPA2 event types. Outputs BED and oriented FASTA windows, per-set CSV and PNG files, and rank-sum comparisons with BH adjustment.}
\value{\code{splice_features} returns a list of site scores, element lengths, GC regions, and score windows. \code{analyse_sequences} invisibly returns a summary of event counts and valid scores.}
\details{The 5-prime window is 3 exon plus 6 intron bases; the 3-prime window is 20 intron plus 3 exon bases. Ambiguous or unavailable windows are not scored. ASTK lengths are absolute coordinate differences plus one, including for introns. GC uses total sequence length as denominator. The gcc profile labels the sliding-window width and exon/intron flank widths on each plot. The rank-sum comparison for GC uses whole flanks, even if a sliding-bin profile was requested. Comparison plots use side-by-side high/low boxplots with Mann-Whitney significance brackets, in the style of ASTK vcmp.}
