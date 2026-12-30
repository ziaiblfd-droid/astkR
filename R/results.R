number <- function(x, name, low, high) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < low || x > high)
        stop("Invalid ", name, ": expected a finite number in [", low, ", ", high, "].", call. = FALSE)
}

new_output <- function(path) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path) ||
        !dir.create(path, recursive = TRUE, showWarnings = FALSE))
        stop("output_dir must be a new writable directory; existing paths are not overwritten.",
             call. = FALSE)
    path <- normalizePath(path, winslash = "/", mustWork = TRUE)
    writeLines(utils::capture.output(utils::sessionInfo()), file.path(path, "sessionInfo.txt"))
    path
}

run_stage <- function(path, stage, expr) {
    if (is.null(path)) return(force(expr))
    log <- file.path(path, "stages.csv")
    record <- function(status, message = "") {
        row <- data.frame(stage = stage, status = status,
                          utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                          message = message)
        exists <- file.exists(log)
        utils::write.table(row, log, append = exists, col.names = !exists,
                           row.names = FALSE, sep = ",", qmethod = "double")
    }
    record("started")
    value <- tryCatch(force(expr), error = function(e) {
        record("failed", conditionMessage(e))
        stop(e)
    }, interrupt = function(e) {
        record("interrupted")
        stop("Interrupted during ", stage, call. = FALSE)
    })
    record("completed")
    value
}

core_object <- function(result) {
    if (is.character(result)) result <- readRDS(input_file(result, "Core RDS"))
    if (!is.list(result) || !all(c("events", "psi", "differential", "significant",
                                   "samples", "parameters") %in% names(result)) ||
        !all(c("tested", "p_raw", "event_type", "group", "gene_id", "dpsi") %in%
             names(result$differential)))
        stop("Expected a run_astk result or its result.rds.", call. = FALSE)
    if (is.null(result$parameters$adjust_scope)) result$parameters$adjust_scope <- "gene"
    if (is.null(result$parameters$empirical)) result$parameters$empirical <- "astk"
    result
}

refilter_astk <- function(result, p_value = NULL, abs_dpsi = NULL, adjust_scope = NULL,
                          output_dir = NULL) {
    result <- core_object(result)
    p <- result$parameters
    if (is.null(p_value)) p_value <- p$p_value
    if (is.null(abs_dpsi)) abs_dpsi <- p$abs_dpsi
    if (is.null(adjust_scope)) adjust_scope <- p$adjust_scope
    number(p_value, "p_value", 0, 1)
    number(abs_dpsi, "abs_dpsi", 0, 1)
    scope <- match.arg(adjust_scope, c("gene", "event_type", "comparison", "none"))
    d <- result$differential
    d$p_value <- adjust_events(d, scope)
    result$differential <- d
    result$significant <- selected_events(d, p_value, abs_dpsi)
    p$adjust_scope <- scope
    p$p_value <- p_value
    p$abs_dpsi <- abs_dpsi
    p$refilter_version <- as.character(utils::packageVersion("astkR"))
    result$parameters <- p
    result$output_dir <- NULL
    if (!is.null(output_dir)) {
        path <- new_output(output_dir)
        result <- run_stage(path, "refilter_export", write_results(result, path))
        run_stage(path, "plots", plot_results(result, path))
        run_stage(path, "report", write_report(result, path))
    }
    result
}

plot_astk <- function(result, output_dir, format = c("png", "pdf", "svg", "tiff"),
                      pointsize = 12, dpi = 300) {
    result <- core_object(result)
    format <- match.arg(format)
    number(pointsize, "pointsize", 6, 18)
    number(dpi, "dpi", 72, 600)
    path <- new_output(output_dir)
    run_stage(path, "plots", plot_results(result, path, format = format,
                                          pointsize = pointsize, dpi = dpi))
    invisible(file.path(path, "img"))
}

astk_report <- function(result, output_dir) {
    result <- core_object(result)
    path <- new_output(output_dir)
    run_stage(path, "plots", plot_results(result, path))
    run_stage(path, "report", write_report(result, path))
}

html_escape <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
}

write_report <- function(result, path) {
    table_html <- function(x) {
        if (is.null(x)) return("<p>Not available in this checkpoint.</p>")
        cells <- function(row) paste0("<td>", html_escape(row), "</td>", collapse = "")
        c("<div><table><thead><tr>", paste0("<th>", html_escape(names(x)), "</th>"),
          "</tr></thead><tbody>", paste0("<tr>", apply(x, 1L, cells), "</tr>"),
          "</tbody></table></div>")
    }
    d <- result$differential
    s <- result$significant
    p <- result$parameters
    counts <- do.call(rbind, lapply(names(result$psi), function(g) {
        types <- names(result$events)
        count <- function(x) tabulate(match(x, types), nbins = length(types))
        hits <- s[s$group == g, , drop = FALSE]
        data.frame(comparison = g, type = types, total = count(d$event_type[d$group == g]),
                   tested = count(d$event_type[d$group == g & d$tested]),
                   selected = count(hits$event_type), positive = count(hits$event_type[hits$dpsi > 0]),
                   negative = count(hits$event_type[hits$dpsi < 0]))
    }))
    keys <- intersect(c("version", "refilter_version", "psi_policy", "empirical", "adjust_scope",
                        "p_value", "abs_dpsi", "min_tpm", "window_size"), names(p))
    figures <- list.files(file.path(path, "img"), "\\.png$", recursive = TRUE)
    images <- vapply(figures, function(f) {
        src <- html_escape(paste0("img/", f))
        sprintf('<a href="%s"><img loading="lazy" src="%s" alt="%s"></a>', src, src, src)
    }, character(1))
    file <- file.path(path, "report.html")
    writeLines(enc2utf8(c(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>astkR | Core results</title>',
        '<meta name="viewport" content="width=device-width,initial-scale=1"><style>',
        'body{margin:auto;padding:24px;max-width:1050px;color:#182934;font:16px/1.5 system-ui}',
        'h2{margin-top:2em;color:#00695c}div{overflow:auto}table{border-collapse:collapse;width:100%}',
        'th,td{padding:7px;text-align:left;border-bottom:1px solid #ccd9db}th{background:#edf5f3}',
        'section{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,360px),1fr))}',
        'img{width:100%}</style><body><h1>astkR | Core results</h1>',
        sprintf("<p>%d distinct samples | %d tested records | %d selected records</p>",
                length(unique(result$samples$path)), sum(d$tested), nrow(s)),
        "<h2>Comparisons</h2><p>dPSI = case minus control. Counts are per comparison, not unique events.</p>",
        table_html(counts), "<h2>Core settings</h2>",
        table_html(data.frame(parameter = keys, value = vapply(p[keys], as.character, character(1)))),
        "<p>Selection: P below threshold and absolute dPSI above threshold (0 disables effect filtering).</p>",
        "<p>Empirical estimates depend on the reference window. No experiment-wide FDR guarantee.</p>",
        "<h2>Input coverage</h2>", table_html(result$input_qc),
        "<h2>PSI quality</h2>", table_html(result$psi_qc[setdiff(names(result$psi_qc), "path")]),
        "<h2>Figures</h2><section>", images, "</section></body></html>")), file, useBytes = TRUE)
    file
}
