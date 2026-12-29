\name{analyse_epigenetics}
\alias{analyse_epigenetics}
\alias{epigenetic_signal}
\alias{plot_epigenetics}
\title{Extract and plot splice-site BigWig signal}
\description{Compute maximum signal in consecutive bins around splice sites
for selected events or for groups based on mean inclusion levels.}
\usage{
epigenetic_signal(event_ids, bigwig, bin_size = 5L, alt_only = TRUE,
                  exon_flank = 150L, intron_flank = 150L)

analyse_epigenetics(result, samples, bigwig, output_dir, mark = "ATAC",
                    prefix = "sample", low_psi = .25, high_psi = .75,
                    psi_grouping = c("fixed", "quantile"), bin_size = 5L,
                    alt_only = TRUE, exon_flank = 150L, intron_flank = 150L,
                    plots = TRUE)

plot_epigenetics(signals, file)
}
\arguments{
  \item{event_ids}{Character vector of event IDs of one type, as produced by
  \code{generate_events}. Repeated IDs are used once.}
  \item{bigwig}{Path to a local BigWig file matching the tissue, stage, genome
  assembly and chromosome names of the input. Reading requires cpp11bigwig.}
  \item{bin_size}{Positive integer width in bases dividing the combined flank width.}
  \item{alt_only}{Restrict to alternative sites; otherwise include all sites,
  including pseudo-sites at transcript ends.}
  \item{exon_flank, intron_flank}{Positive integer widths in bases.}
  \item{result}{Result from \code{run_astk}, possibly restored with \code{readRDS}.}
  \item{samples}{Distinct sample names for one cohort, as in \code{result$samples$name}.
  Each name must identify a single quantification path.}
  \item{output_dir}{A new directory for matrices, summary, methods and optional plots.}
  \item{mark, prefix}{Track label and sample prefix used for output names.}
  \item{low_psi, high_psi}{Inclusive lower and upper cutoffs, or quantile
  probabilities for quantile grouping.}
  \item{psi_grouping}{Use fixed thresholds or type 7 quantiles per event type.
  Exclude ties shared by both groups. Only complete replicate means are used.}
  \item{plots}{Write mean profiles and heatmaps for groups with coverage.}
  \item{signals}{One data frame from \code{epigenetic_signal} or a named list
  of one or two such frames with matching columns.}
  \item{file}{Output PNG path.}
}
\details{
Bins are ordered in transcription direction. A bin with no covered bases is
missing, not zero. An entirely uncovered query raises an error. The method
does not normalize values or infer track units. The plot shows column means
and independently sorts events by decreasing row mean within each site and
group. Rows are not aligned across sites. The shared colour scale uses the
range of the group-specific 1st and 98th percentiles, with a fallback for
constant signals. Display clipping does not change the returned values.
}
\value{
\code{epigenetic_signal} returns a data frame with \code{event_id} followed by
numeric columns for each site and zero-based bin.
\code{analyse_epigenetics} invisibly returns the summary data frame, including
missing signal bins per group and missing PSI means per event type.
\code{plot_epigenetics} invisibly returns a data frame of mean profiles.
}
\examples{
\dontrun{
r <- readRDS("result.rds")
analyse_epigenetics(r, c("facial.11.5.Rep1", "facial.11.5.Rep2"),
                    "facial.ATAC.11.bw", "E11_ATAC",
                    low_psi = .2, high_psi = .8)
}
}
