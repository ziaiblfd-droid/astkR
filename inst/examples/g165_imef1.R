# Rscript g165_imef1.R PROJECT_DIR ANNOTATION.gtf NEW_OUTPUT_DIR [SAMPLE_CSV]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4) {
    stop("Usage: Rscript g165_imef1.R PROJECT_DIR ANNOTATION.gtf NEW_OUTPUT_DIR [SAMPLE_CSV]")
}
project <- args[[1L]]
metadata <- if (length(args) == 4L) args[[4L]] else file.path(project, "metadata", "imef1_ctl_ko.csv")
library(astkR)
if (Sys.getenv("ASTKR_VERIFY_STANDALONE") == "1") {
    stopifnot(!any(nzchar(Sys.which(c("astk", "python", "python3", "conda")))))
    cat("Standalone verified: no ASTK, Python or Conda executable on PATH.\n")
}
start <- proc.time()[["elapsed"]]
fasta <- Sys.getenv("ASTKR_FASTA", unset = "")
gene_sets <- Sys.getenv("ASTKR_GMT", unset = "")
db <- trimws(strsplit(Sys.getenv("ASTKR_ENRICHMENT", ""), ",", fixed = TRUE)[[1L]])
result <- run_astk(samples = metadata, gtf = args[[2L]], output_dir = args[[3L]],
                   quant_dir = project, event_type = "ALL", p_value = 0.05, abs_dpsi = 0.1,
                   fasta = if (nzchar(fasta)) fasta else NULL,
                   gene_sets = if (nzchar(gene_sets)) gene_sets else NULL,
                   sequence_mode = Sys.getenv("ASTKR_SEQUENCE_MODE", "psi"),
                   enrichment_databases = db, organism = "mm",
                   psi_policy = Sys.getenv("ASTKR_PSI_POLICY", "astk"),
                   psi_grouping = Sys.getenv("ASTKR_PSI_GROUPING", "fixed"),
                   length_scheme = Sys.getenv("ASTKR_LENGTH_SCHEME", "astk"),
                   sequence_low_psi = as.numeric(Sys.getenv("ASTKR_LOW_PSI", "0.25")),
                   sequence_high_psi = as.numeric(Sys.getenv("ASTKR_HIGH_PSI", "0.75")))
print(data.frame(event_type = names(result$events), events = vapply(result$events, nrow, integer(1)),
                 tested = vapply(names(result$events), function(t) {
                     sum(result$differential$event_type == t & result$differential$tested)
                 }, integer(1)),
                 significant = vapply(names(result$events), function(t) {
                     sum(result$significant$event_type == t)
                 }, integer(1)), row.names = NULL))
cat("Engine:", result$parameters$engine, "Samples:", nrow(result$samples),
    "Elapsed seconds:", round(proc.time()[["elapsed"]] - start, 1), "\n")
cat("Output:", result$output_dir, "\n")
