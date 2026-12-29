event_types <- function(event_type) {
    all <- c("SE", "A5", "A3", "MX", "RI", "AF", "AL")
    if (identical(event_type, "ALL")) return(all)
    if (!is.character(event_type) || !length(event_type) || !all(event_type %in% all)) {
        stop("event_type must be ALL or one or more of ", paste(all, collapse = ", "), call. = FALSE)
    }
    unique(event_type)
}

read_exons <- function(gtf) {
    path <- input_file(gtf, "GTF")
    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con))
    parts <- list()
    attr_id <- function(x, key) {
        pattern <- paste0('(?:^|;)[[:space:]]*', key, '[[:space:]]+"([^";]+)"')
        match <- regmatches(x, regexpr(pattern, x, perl = TRUE), invert = FALSE)
        if (length(match) != length(x)) stop("An exon lacks a quoted ", key, " attribute.", call. = FALSE)
        sub('^[^"]*"([^"]+)"$', "\\1", match)
    }
    repeat {
        lines <- readLines(con, n = 50000L, warn = FALSE)
        if (!length(lines)) break
        lines <- grep("^[^#\t]+\t[^\t]+\texon\t", lines, value = TRUE)
        if (!length(lines)) next
        fields <- strsplit(lines, "\t", fixed = TRUE)
        if (any(lengths(fields) != 9L)) stop("A GTF exon row does not have nine fields.", call. = FALSE)
        col <- function(i) vapply(fields, `[[`, character(1), i)
        attributes <- col(9L)
        parts[[length(parts) + 1L]] <- data.frame(
            seqname = col(1L), gene_id = attr_id(attributes, "gene_id"),
            tx = attr_id(attributes, "transcript_id"), strand = col(7L),
            s = suppressWarnings(as.integer(col(4L))), e = suppressWarnings(as.integer(col(5L))))
    }
    if (!length(parts)) stop("No exon records in the GTF.", call. = FALSE)
    ex <- unique(do.call(rbind, parts))
    if (anyNA(ex$s) || anyNA(ex$e) || any(ex$s < 1L | ex$e < ex$s) ||
        !all(ex$strand %in% c("+", "-"))) stop("Invalid GTF exon coordinates or strand.", call. = FALSE)
    loci <- unique(ex[c("tx", "gene_id", "seqname", "strand")])
    if (anyDuplicated(loci$tx)) stop("A transcript ID occurs in more than one locus.", call. = FALSE)
    locus <- unique(ex[c("gene_id", "seqname", "strand")])
    key <- function(d) paste(d$gene_id, d$seqname, d$strand, sep = "\t")
    ex$locus <- match(key(ex), key(locus))
    ex$tx <- match(ex$tx, loci$tx)
    ex <- ex[order(ex$tx, ex$s, ex$e, method = "radix"), , drop = FALSE]
    list(exons = ex[c("locus", "tx", "s", "e")], locus = locus, transcripts = loci$tx)
}
