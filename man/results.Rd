\name{check_astk_inputs}
\alias{check_astk_inputs}
\alias{refilter_astk}
\alias{plot_astk}
\alias{astk_report}
\title{Check transcript coverage and reuse a core analysis}
\description{Inspect inputs before testing, or reuse an existing core analysis without reading quantification files again.}
\usage{
check_astk_inputs(samples, gtf, quant_dir = NULL, event_type = "ALL")

refilter_astk(result, p_value = NULL, abs_dpsi = NULL, adjust_scope = NULL,
              output_dir = NULL)

plot_astk(result, output_dir, format = c("png", "pdf", "svg", "tiff"),
          pointsize = 12, dpi = 300)

astk_report(result, output_dir)
}
\arguments{
\item{samples, gtf, quant_dir, event_type}{As in \code{\link{run_astk}}.}
\item{result}{A core result or trusted path to its \code{result.rds}.}
\item{p_value, abs_dpsi, adjust_scope}{As in \code{\link{run_astk}}. NULL keeps the saved setting. Older checkpoints default to gene-level adjustment.}
\item{output_dir}{A new directory. Omit for in-memory filtering.}
\item{format}{Core plot format. SVG requires Cairo support.}
\item{pointsize}{Base font size in points (6 to 18).}
\item{dpi}{Resolution for PNG and TIFF (72 to 600).}
}
\details{Coverage is the fraction of distinct transcripts in selected events found in a sample, or NA if no event exists. Complete mismatch stops the analysis. Refiltering starts from all tested raw values; it does not change the PSI policy or empirical estimator and does not rerun downstream analyses. The exported checkpoint excludes the original TPM matrix. Keep report.html with its img directory.}
\value{Preflight returns one row per unique quantification. Filtering returns a new core result. Plotting returns the image directory invisibly; reporting returns the HTML path.}
\seealso{\code{\link{run_astk}}}
