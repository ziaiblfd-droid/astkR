\name{run_astk}
\alias{run_astk}
\title{Analyze alternative splicing in R}
\description{Generates splicing events and calculates PSI and differential splicing without external executables.}
\usage{
run_astk(samples, gtf, output_dir = NULL, event_type = "ALL",
         p_value = 0.05, abs_dpsi = 0.1, quant_dir = NULL,
         min_tpm = 0, window_size = 1001L, fasta = NULL,
         gene_sets = NULL, sequence_mode = "psi",
         enrichment_databases = NULL, organism = "mm",
         sequence_low_psi = 0.25, sequence_high_psi = 0.75,
         psi_policy = c("astk", "strict"),
         psi_grouping = c("fixed", "quantile"),
         length_scheme = c("astk", "disjoint"))
}
\arguments{
  \item{samples}{Data frame or CSV file with columns \code{group}, \code{condition}, \code{name}, \code{path}, and \code{replicate}. Each comparison needs at least two samples in each of \code{ctrl} and \code{case}. An optional \code{cohort} column supplies display labels for PCA, volcano plots and sequence panels. Otherwise use facial stages, distinct consistent sample prefixes or the statistical roles. Reused samples must have consistent labels.}
  \item{gtf}{Path to a plain or gzip-compressed GTF whose transcript IDs match the Salmon quantifications.}
  \item{output_dir}{Optional new output directory. Existing paths are not overwritten.}
  \item{event_type}{\code{ALL}, or a character vector of event types: SE, A5, A3, MX, RI, AF, AL.}
  \item{p_value}{Strict upper threshold for the within-gene BH-adjusted empirical P value.}
  \item{abs_dpsi}{Strict lower threshold for absolute delta PSI. Zero disables the effect filter.}
  \item{quant_dir}{Optional base directory for relative quantification paths; defaults to the CSV directory, or the current directory for an in-memory table.}
  \item{min_tpm}{Minimum mean TPM over the event's quantified transcripts per sample for PSI. The same number sets a minimum geometric mean of event-summed TPM per condition for empirical testing.}
  \item{window_size}{Maximum number of expression-matched replicate differences for the empirical test.}
  \item{fasta}{Optional genome FASTA for MaxEntScan, GC, length and feature comparisons.}
  \item{gene_sets}{Optional GMT file path or named list of gene IDs for over-representation analysis.}
  \item{sequence_mode}{\code{psi} compares within-condition high/low PSI groups, or \code{significant} compares significant delta PSI sign groups.}
  \item{enrichment_databases}{Optional vector containing GO, KEGG and/or Reactome. Produces overall ORA and length-stratified comparisons under \code{enrich/Over_representation} and \code{enrich/ecmp}.}
  \item{organism}{Mouse (\code{mm}) or human (\code{hs}) for functional enrichment.}
  \item{sequence_low_psi, sequence_high_psi}{Inclusive thresholds or quantile probabilities for low and high mean PSI within a condition.}
  \item{psi_policy}{Default \code{astk} treats negligible inclusion as zero. \code{strict} uses the ratio without rounding and sets PSI to missing for zero total TPM or incomplete transcript coverage. The \code{psi_qc} table reports per-sample event counts by type.}
  \item{psi_grouping}{Fixed mean PSI cutoffs or quantiles, as in \code{\link{analyse_sequences}}.}
  \item{length_scheme}{ASTK-compatible or disjoint bins, as in \code{\link{functional_enrichment}}.}
}
\details{Delta PSI is mean case PSI minus mean control PSI. The empirical baseline is built from within-condition pairs of biological replicates within each comparison and event type. P values are BH-adjusted per gene within each comparison and event type, not across the whole experiment. Events with missing PSI in any replicate or nonpositive event abundance in any replicate are not tested. Zero empirical P values indicate no larger differences in the finite reference window, not certainty. With small event sets, interpret the empirical estimates cautiously.}
\value{A list with \code{events}, \code{psi} matrices indexed by comparison and type, \code{differential} and \code{significant} tables, the resolved \code{samples}, \code{parameters}, and \code{output_dir}. Differential rows include a \code{tested} flag, unadjusted \code{p_raw}, and adjusted \code{p_value}. Untested rows can have delta PSI but have missing P values.}
\section{Plots}{Bar counts and signed UpSet intersections use significant events. Each heatmap and its CSV include only events significant in every comparison with finite PSI across all distinct samples. PCA uses all complete variable events.}
\seealso{\code{\link{generate_events}}, \code{\link{analyse_sequences}},
  \code{\link{functional_enrichment}}}
