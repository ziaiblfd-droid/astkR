# BigWig and BED intervals are zero-based and half-open. The site widths
# encode both splice-site class and (by sign) pseudo-sites at transcript ends.
epi_sites <- function(ids, exon_flank, intron_flank) {
    sites <- parse_splice_ids(ids)
    donor <- abs(sites$width) == 9L
    plus <- sites$strand == "+"
    center <- sites$coordinate - as.integer(plus != donor)
    sites$start <- center - ifelse(plus == donor, exon_flank, intron_flank)
    sites$end <- center + ifelse(plus == donor, intron_flank, exon_flank)
    sites$site <- paste0("A", sites$index, "_", ifelse(sites$width < 0, "pse_", ""),
                         ifelse(donor, "5SS", "3SS"))
    sites
}

# For non-overlapping runs, all records intersecting [a,b) are consecutive.
# Query the original runs, not the approximate BigWig zoom levels.
epi_max <- function(runs, a, b) {
    out <- rep(NA_real_, length(a))
    if (!nrow(runs)) return(out)
    if (any(runs$start[-1L] < runs$end[-nrow(runs)]))
        stop("Expected ordered non-overlapping BigWig records.", call. = FALSE)
    first <- findInterval(a, runs$end) + 1L
    last <- findInterval(b - 1L, runs$start)
    i <- which(first <= last)
    out[i] <- runs$value[first[i]]
    while (length(i)) {
        i <- i[first[i] < last[i]]
        first[i] <- first[i] + 1L
        out[i] <- pmax(out[i], runs$value[first[i]], na.rm = TRUE)
    }
    out
}

epi_track <- function(sites, bigwig, bin_size) {
    if (!requireNamespace("cpp11bigwig", quietly = TRUE))
        stop("Install cpp11bigwig to read BigWig tracks.", call. = FALSE)
    bigwig <- input_file(bigwig, "BigWig")
    span <- sites$end[1L] - sites$start[1L]
    nb <- as.integer(span / bin_size)
    ans <- matrix(NA_real_, nrow(sites), nb)
    for (idx in split(seq_len(nrow(sites)), sites$seqname)) {
        chrom <- sites$seqname[idx[1L]]
        starts <- sort(unique(sites$start[idx]))
        lo <- max(0, min(starts))
        hi <- max(starts) + span
        if (hi <= lo) next
        # Avoid scanning a chromosome for a handful of isolated queries.
        if (length(starts) <= 20L) {
            vals <- vapply(starts, function(x) {
                if (x + span <= 0) return(rep(NA_real_, nb))
                z <- cpp11bigwig::read_bigwig(bigwig, chrom, max(0, x), x + span)
                a <- x + (seq_len(nb) - 1L) * bin_size
                epi_max(z, a, a + bin_size)
            }, numeric(nb))
            vals <- matrix(vals, ncol = nb, byrow = TRUE)
        } else {
            runs <- cpp11bigwig::read_bigwig(bigwig, chrom, lo, hi)
            a <- as.vector(outer((seq_len(nb) - 1L) * bin_size, starts, "+"))
            vals <- matrix(epi_max(runs, a, a + bin_size), ncol = nb, byrow = TRUE)
            rm(runs)
        }
        ans[idx, ] <- vals[match(sites$start[idx], starts), , drop = FALSE]
    }
    neg <- which(sites$strand == "-")
    ans[neg, ] <- ans[neg, rev(seq_len(nb)), drop = FALSE]
    if (!any(is.finite(ans))) stop("No signal coverage. Check chromosome names and assembly.", call. = FALSE)
    ans
}

epi_wide <- function(sites, signal, ids, type, alt_only) {
    indices <- if (alt_only) astk_alt_sites[[type]] else seq_along(astk_sites[[type]])
    pieces <- lapply(indices, function(j) {
        rows <- which(sites$event_type == type & sites$index == j)
        ix <- rows[match(ids, sites$event_id[rows])]
        if (anyNA(ix)) stop("Missing event in site table.", call. = FALSE)
        m <- signal[ix, , drop = FALSE]
        colnames(m) <- paste0(sites$site[rows[1L]], "_", seq_len(ncol(m)) - 1L)
        m
    })
    data.frame(event_id = ids, do.call(cbind, pieces), check.names = FALSE, row.names = NULL)
}

epi_widths <- function(exon_flank, intron_flank, bin_size) {
    for (x in list(exon_flank, intron_flank, bin_size)) {
        if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 || x != floor(x))
            stop("Widths must be positive whole numbers.", call. = FALSE)
    }
    if ((exon_flank + intron_flank) %% bin_size != 0)
        stop("The total flank width must be divisible by bin_size.", call. = FALSE)
}

epigenetic_signal <- function(event_ids, bigwig, bin_size = 5L, alt_only = TRUE,
                              exon_flank = 150L, intron_flank = 150L) {
    epi_widths(exon_flank, intron_flank, bin_size)
    ids <- unique(as.character(event_ids))
    if (!length(ids) || anyNA(ids)) stop("Supply event IDs of one type.", call. = FALSE)
    sites <- epi_sites(ids, exon_flank, intron_flank)
    type <- unique(sites$event_type)
    if (length(type) != 1L) stop("Use one event type per matrix.", call. = FALSE)
    if (alt_only) sites <- sites[sites$index %in% astk_alt_sites[[type]], , drop = FALSE]
    epi_wide(sites, epi_track(sites, bigwig, bin_size), ids, type, alt_only)
}

epi_panels <- function(result, samples, low, high, grouping) {
    if (!is.character(samples) || !length(samples) || anyNA(samples) ||
        anyDuplicated(samples) || !all(samples %in% result$samples$name))
        stop("Supply distinct sample names from the PSI result.", call. = FALSE)
    if (length(low) != 1L || length(high) != 1L || !is.numeric(low) || !is.numeric(high) ||
        !is.finite(low) || !is.finite(high) || low < 0 || low >= high || high > 1)
        stop("Require 0 <= low_psi < high_psi <= 1.", call. = FALSE)
    s <- result$samples
    rows <- match(samples, s$name)
    selected <- s$name %in% samples
    if (is.null(s$path) || anyNA(s$path[selected]) || any(!nzchar(s$path[selected])) ||
        anyDuplicated(s$path[rows]) || any(s$path[selected] != s$path[rows][match(s$name[selected], samples)]))
        stop("Sample names and quantification paths must match one to one.", call. = FALSE)
    if (length(unique(pca_cohorts(s)[selected])) != 1L)
        stop("Select samples from one cohort for each track.", call. = FALSE)
    types <- names(result$events)
    setNames(lapply(types, function(type) {
        ids <- result$events[[type]]$event_id
        if (!length(ids)) return(NULL)
        avg <- Reduce(`+`, lapply(rows, function(i) {
            m <- result$psi[[s$group[i]]][[type]]
            m[ids, s$name[i]]
        })) / length(rows)
        panel <- psi_groups(setNames(avg, ids), low, high, grouping)
        names(panel$qc)[names(panel$qc) == "missing"] <- "missing_psi"
        panel
    }), types)
}

epi_write <- function(d, file) {
    if (requireNamespace("data.table", quietly = TRUE)) {
        data.table::fwrite(d, file, nThread = 1L)
    } else utils::write.csv(d, file, row.names = FALSE, na = "")
}

analyse_epigenetics <- function(result, samples, bigwig, output_dir, mark = "ATAC",
                                prefix = "sample", low_psi = .25, high_psi = .75,
                                psi_grouping = c("fixed", "quantile"), bin_size = 5L,
                                alt_only = TRUE, exon_flank = 150L, intron_flank = 150L,
                                plots = TRUE) {
    epi_widths(exon_flank, intron_flank, bin_size)
    psi_grouping <- match.arg(psi_grouping)
    bigwig <- input_file(bigwig, "BigWig")
    for (x in list(mark, prefix)) {
        if (!is.character(x) || length(x) != 1L || is.na(x) || !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x))
            stop("Use a simple track name and prefix.", call. = FALSE)
    }
    panels <- epi_panels(result, samples, low_psi, high_psi, psi_grouping)
    ids <- unlist(lapply(panels, `[[`, "ids"), use.names = FALSE)
    if (!length(ids)) stop("No events meet the PSI criteria.", call. = FALSE)
    if (!dir.create(output_dir, recursive = TRUE, showWarnings = FALSE))
        stop("Use a new output directory.", call. = FALSE)
    sites <- epi_sites(ids, exon_flank, intron_flank)
    if (alt_only) {
        keep <- vapply(seq_len(nrow(sites)), function(i)
            sites$index[i] %in% astk_alt_sites[[sites$event_type[i]]], logical(1))
        sites <- sites[keep, , drop = FALSE]
    }
    signal <- epi_track(sites, bigwig, bin_size)
    writeLines(c(paste("BigWig:", bigwig), paste("Samples:", paste(samples, collapse = ", ")),
                 paste("PSI grouping:", psi_grouping, "low:", low_psi, "high:", high_psi),
                 paste("PSI policy:", if (is.null(result$parameters$psi_policy)) "astk" else result$parameters$psi_policy),
                 paste("Exon/intron flank:", exon_flank, intron_flank, "bin:", bin_size),
                 "Maximum over covered bases; absent signal is NA. Negative strand reversed.",
                 "Per-site mean profiles; rows sorted independently by site mean; shared 1st/98th percentile scale."),
               file.path(output_dir, "METHODS.txt"))
    epi_output(panels, sites, signal, mark, prefix, output_dir, bin_size, alt_only, plots)
}

epi_output <- function(panels, sites, signal, mark, prefix, output_dir, bin_size, alt_only, plots) {
    csv <- file.path(output_dir, mark)
    fig <- file.path(output_dir, paste0(mark, "_heatmap"))
    dir.create(csv, recursive = TRUE, showWarnings = FALSE)
    if (plots) dir.create(fig, recursive = TRUE, showWarnings = FALSE)
    rows <- list()
    for (type in names(panels)) {
        p <- panels[[type]]
        if (is.null(p)) next
        sets <- list()
        stem <- paste(prefix, type, sep = "_")
        for (g in names(p$ids)) {
            ids <- p$ids[[g]]
            name <- paste0(stem, "_", g, ".b", bin_size, if (alt_only) ".alt", ".csv")
            missing <- 0L
            if (length(ids)) {
                d <- epi_wide(sites, signal, ids, type, alt_only)
                missing <- sum(is.na(d[-1L]))
                epi_write(d, file.path(csv, name))
                sets[[g]] <- d
                if (plots && any(is.finite(as.matrix(d[-1L]))))
                    plot_epigenetics(sets[g], file.path(fig, paste0(stem, "_", g, ".png")))
            }
            rows[[length(rows) + 1L]] <- data.frame(mark, prefix, type, subset = g,
                events = length(ids), bin_size, alt_only, missing_signal = missing, p$qc,
                file = if (length(ids)) name else NA_character_)
        }
        if (plots && length(sets) == 2L &&
            any(vapply(sets, function(d) any(is.finite(as.matrix(d[-1L]))), logical(1)))) {
            profiles <- plot_epigenetics(sets, file.path(fig, paste0(stem, ".png")))
            epi_write(profiles, file.path(fig, paste0(stem, "_profile.csv")))
        }
    }
    summary <- do.call(rbind, rows)
    utils::write.csv(summary, file.path(output_dir, "signal_summary.csv"), row.names = FALSE)
    invisible(summary)
}
