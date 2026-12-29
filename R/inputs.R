input_file <- function(path, label) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
        stop(label, " must be one file path.", call. = FALSE)
    }
    path <- path.expand(path)
    if (!file.exists(path) || dir.exists(path) || file.access(path, 4L) != 0L) {
        stop(label, " is not a readable file: ", path, call. = FALSE)
    }
    normalizePath(path, winslash = "/", mustWork = TRUE)
}

prepare_samples <- function(samples, quant_dir) {
    columns <- c("group", "condition", "name", "path", "replicate")
    base <- getwd()
    if (is.character(samples)) {
        csv <- input_file(samples, "Sample CSV")
        base <- dirname(csv)
        samples <- utils::read.csv(csv, colClasses = "character", check.names = FALSE,
                                   fileEncoding = "UTF-8-BOM", na.strings = NULL)
    }
    if (!is.data.frame(samples) || !nrow(samples) || anyDuplicated(names(samples)) ||
        !all(columns %in% names(samples))) {
        stop("Provide a sample table with columns: ", paste(columns, collapse = ", "), call. = FALSE)
    }
    if ("cohort" %in% names(samples)) columns <- c(columns, "cohort")
    samples <- as.data.frame(samples)[, columns, drop = FALSE]
    samples[] <- lapply(samples, function(x) trimws(as.character(x)))
    if (anyNA(samples) || any(vapply(samples, function(x) any(!nzchar(x)), logical(1)))) {
        stop("Sample fields cannot be empty or missing.", call. = FALSE)
    }
    if (!all(samples$condition %in% c("ctrl", "case"))) {
        stop("Sample condition must be ctrl or case.", call. = FALSE)
    }
    rep <- suppressWarnings(as.integer(samples$replicate))
    if (anyNA(rep) || any(rep < 1L) || any(!grepl("^[0-9]+$", samples$replicate))) {
        stop("Replicate numbers must be positive integers.", call. = FALSE)
    }
    samples$replicate <- rep
    if (!is.null(quant_dir)) {
        if (!is.character(quant_dir) || length(quant_dir) != 1L || !dir.exists(quant_dir)) {
            stop("quant_dir must be an existing directory.", call. = FALSE)
        }
        base <- normalizePath(quant_dir, winslash = "/", mustWork = TRUE)
    }
    samples$path <- vapply(samples$path, function(path) {
        path <- path.expand(path)
        if (!grepl("^(/|\\\\|[A-Za-z]:[/\\\\])", path)) path <- file.path(base, path)
        input_file(path, "Salmon quantification")
    }, character(1), USE.NAMES = FALSE)
    groups <- unique(samples$group)
    if (anyDuplicated(tolower(gsub("[^A-Za-z0-9_.-]+", "_", groups)))) {
        stop("Comparison names collide after filename normalization. Rename the groups.", call. = FALSE)
    }
    if (anyDuplicated(unique(samples[c("name", "path")])$name)) {
        stop("Each sample name must refer to a single quantification path.", call. = FALSE)
    }
    if ("cohort" %in% columns && anyDuplicated(unique(samples[c("path", "cohort")])$path)) {
        stop("Shared samples must have consistent cohort labels.", call. = FALSE)
    }
    for (group in groups) {
        s <- samples[samples$group == group, , drop = FALSE]
        if (sum(s$condition == "ctrl") < 2L || sum(s$condition == "case") < 2L) {
            stop("Comparison ", group, " needs at least two samples per condition.", call. = FALSE)
        }
        if (anyDuplicated(s$name) || anyDuplicated(s$path) ||
            anyDuplicated(s[c("condition", "replicate")]) || any(grepl("[\t\r\n]", s$name))) {
            stop("Duplicate sample, quantification, or within-condition replicate in ", group, ".",
                 call. = FALSE)
        }
    }
    samples[order(match(samples$group, unique(samples$group)),
                  match(samples$condition, c("ctrl", "case")), samples$replicate), , drop = FALSE]
}

read_quant <- function(path) {
    header <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)
    cols <- if (length(header)) match(c("Name", "TPM"), header[[1L]]) else c(NA, NA)
    if (anyNA(cols)) stop("Missing Salmon Name or TPM column: ", path, call. = FALSE)
    classes <- rep("NULL", length(header[[1L]]))
    classes[cols] <- c("character", "numeric")
    d <- utils::read.delim(path, quote = "", comment.char = "", colClasses = classes,
                           check.names = FALSE)
    if (!nrow(d) || anyNA(d$Name) || any(!nzchar(d$Name)) || anyDuplicated(d$Name) ||
        any(!is.finite(d$TPM) | d$TPM < 0)) {
        stop("Invalid or duplicate transcript IDs or invalid TPM: ", path, call. = FALSE)
    }
    setNames(d$TPM, d$Name)
}
