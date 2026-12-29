astk_sites <- list(SE = c(9, 23, 9, 23), MX = rep(c(9, 23), 3),
                   A5 = c(9, 9, 23), A3 = c(9, 23, 23), RI = c(23, 9, 23, 9),
                   AF = c(-23, 9, -23, 9, 23), AL = c(9, 23, -9, 23, -9))
astk_alt_sites <- list(SE = 2:3, MX = 2:5, A5 = 1:2, A3 = 2:3, RI = 2:3,
                       AF = c(2, 4), AL = c(2, 4))

parse_splice_ids <- function(ids) {
    parts <- strsplit(ids, "[:;]")
    rows <- lapply(seq_along(parts), function(i) {
        p <- parts[[i]]
        if (length(p) < 5L || !p[2L] %in% names(astk_sites) ||
            !tail(p, 1L) %in% c("+", "-")) return(NULL)
        type <- p[2L]
        strand <- tail(p, 1L)
        raw <- unlist(strsplit(p[4L:(length(p) - 1L)], "-", fixed = TRUE), use.names = FALSE)
        v <- suppressWarnings(as.integer(raw))
        right <- (type %in% c("A5", "AF")) == (strand == "+")
        n <- switch(type, MX = 8L, AF = 6L, AL = 6L, 4L)
        if (length(v) != n || anyNA(v) || any(v < 1L)) return(NULL)
        v <- switch(type, MX = v[c(1:3, 6:7, 4)],
                    A5 = , A3 = if (right) v[c(3, 1, 2)] else v[c(1, 2, 4)],
                    AF = , AL = if (right) v[c(1, 2, 4, 5, 3)] else v[c(1:3, 5:6)],
                    v)
        if (strand == "-") v <- rev(v)
        data.frame(event_id = ids[i], event_type = type, seqname = p[3L],
                   strand = strand, index = seq_along(v), coordinate = v,
                   width = astk_sites[[type]])
    })
    bad <- lengths(rows) == 0L
    if (any(bad)) stop("Invalid SUPPA2 event ID: ", ids[which(bad)[1L]], call. = FALSE)
    if (!length(rows)) return(data.frame(event_id = character(), event_type = character(),
        seqname = character(), strand = character(), index = integer(),
        coordinate = integer(), width = numeric()))
    do.call(rbind, rows)
}

maxent_models <- local({
    models <- NULL
    function() {
        if (is.null(models)) {
            path <- system.file("maxent", package = "astkR", mustWork = TRUE)
            models <<- list(donor = unlist(jsonlite::fromJSON(file.path(path, "ss5seq_score.json"))),
                            acceptor = jsonlite::fromJSON(file.path(path, "ss3_score.json")))
        }
        models
    }
})

maxent_score <- function(sequence, width) {
    sequence <- toupper(sequence)
    out <- rep(NA_real_, length(sequence))
    ok <- !is.na(sequence) & nchar(sequence) == width & grepl("^[ACGT]+$", sequence)
    if (!any(ok)) return(out)
    model <- maxent_models()
    bg <- c(A = .27, C = .23, G = .23, T = .27)
    donor <- which(ok & width == 9L)
    acceptor <- which(ok & width == 23L)
    consensus <- function(s, a, b, p, q) {
        x <- substr(s, a, a)
        y <- substr(s, b, b)
        unname(log2(p[x] * q[y] / (bg[x] * bg[y])))
    }
    if (length(donor)) {
        s <- sequence[donor]
        weight <- model$donor[paste0(substr(s, 1, 3), substr(s, 6, 9))]
        weight[is.na(weight)] <- 1e-12
        out[donor] <- consensus(s, 4, 5, c(A=.004, C=.0032, G=.9896, T=.0032),
                               c(A=.0034, C=.0039, G=.0042, T=.9884)) + log2(weight)
    }
    if (length(acceptor)) {
        s <- sequence[acceptor]
        score <- consensus(s, 19, 20, c(A=.9903, C=.0032, G=.0034, T=.0030),
                           c(A=.0027, C=.0037, G=.9905, T=.0030))
        trimmed <- paste0(substr(s, 1, 18), substr(s, 21, 23))
        starts <- c(1, 8, 15, 5, 12, 5, 8, 12, 15)
        widths <- c(rep(7, 5), 3, 4, 3, 4)
        bases <- c("A", "C", "G", "T")
        for (i in seq_along(starts)) {
            index <- integer(length(s))
            for (j in seq.int(starts[i], length.out = widths[i])) {
                index <- 4L * index + match(substr(trimmed, j, j), bases) - 1L
            }
            score <- score + if (i <= 5L) log2(model$acceptor[[i]][index + 1L])
                             else -log2(model$acceptor[[i]][index + 1L])
        }
        out[acceptor] <- score
    }
    out
}

# BED boundaries are zero-based; offsets are measured in transcript direction.
splice_regions <- function(sites, exon_flank, intron_flank, exclude_site) {
    donor <- abs(sites$width) == 9
    plus <- sites$strand == "+"
    # Negative widths flag pseudo-sites, not a different BED coordinate convention.
    center <- sites$coordinate - as.integer(plus != donor)
    up <- ifelse(donor, 3L, 20L)
    down <- ifelse(donor, 6L, 3L)
    region <- function(a, b) {
        sites$start <- ifelse(plus, center + a, center - b)
        sites$end <- ifelse(plus, center + b, center - a)
        sites
    }
    list(score = region(-up, down),
         ups = region(-ifelse(donor, exon_flank, intron_flank), if (exclude_site) -up else 0L),
         dws = region(if (exclude_site) down else 0L, ifelse(donor, intron_flank, exon_flank)))
}

read_splice_windows <- function(fasta, regions) {
    value <- rep(NA_character_, nrow(regions))
    if (!length(value)) return(value)
    wanted <- split(seq_len(nrow(regions)), regions$seqname)
    con <- if (grepl("\\.gz$", fasta, ignore.case = TRUE)) gzfile(fasta, "rt") else file(fasta, "rt")
    on.exit(close(con))
    chr <- ""
    chunks <- character()
    save_chr <- function() {
        j <- wanted[[chr]]
        if (!length(j)) return()
        dna <- paste0(chunks, collapse = "")
        j <- j[regions$start[j] >= 0 & regions$end[j] <= nchar(dna) &
               regions$end[j] > regions$start[j]]
        if (!length(j)) return()
        for (i in split(j, regions$start[j] %/% 100000L)) {
            left <- min(regions$start[i])
            segment <- substr(dna, left + 1L, max(regions$end[i]))
            value[i] <<- toupper(substring(segment, regions$start[i] - left + 1L,
                                          regions$end[i] - left))
        }
    }
    repeat {
        lines <- readLines(con, n = 50000L, warn = FALSE)
        if (!length(lines)) break
        headers <- which(startsWith(lines, ">"))
        breaks <- c(0L, headers, length(lines) + 1L)
        for (i in seq_len(length(breaks) - 1L)) {
            first <- breaks[i]
            last <- breaks[i + 1L] - 1L
            if (first > 0L) {
                save_chr()
                chr <- sub("[[:space:]].*$", "", substring(lines[first], 2L))
                chunks <- character()
            }
            if (chr %in% names(wanted) && last > first) {
                chunks <- c(chunks, paste0(lines[seq.int(first + 1L, last)], collapse = ""))
            }
        }
    }
    save_chr()
    negative <- which(regions$strand == "-" & !is.na(value))
    value[negative] <- vapply(strsplit(chartr("ACGTRYMKBDHV", "TGCAYRKMVHDB",
                                             value[negative]), "", fixed = TRUE),
                              function(x) paste0(rev(x), collapse = ""), character(1))
    value
}

gc_bins <- function(seq, width, bin_size) {
    # ASTK uses one-base strides and stops two bases before the last possible start.
    starts <- seq_len(if (bin_size < 10 || width <= bin_size) 1L else max(1L, width - bin_size - 1L))
    size <- if (bin_size < 10 || width <= bin_size) width else bin_size
    seq <- toupper(seq)
    if (length(starts) == 1L) {
        x <- substr(seq, 1L, size)
        return(matrix(nchar(gsub("[^GC]", "", x)) / nchar(x), ncol = 1L))
    }
    # Prefix counts avoid allocating a substring per overlapping window.
    t(vapply(seq, function(x) {
        if (is.na(x)) return(rep(NA_real_, length(starts)))
        bases <- utf8ToInt(x)
        total <- c(0L, cumsum(bases == 67L | bases == 71L))
        (total[starts + size] - total[starts]) / size
    }, numeric(length(starts)), USE.NAMES = FALSE))
}

splice_features <- function(event_ids, fasta, alt_only = FALSE, exon_flank = 150L,
                            intron_flank = 150L, bin_size = 150L, exclude_site = TRUE) {
    fasta <- input_file(fasta, "Genome FASTA")
    valid_width <- function(x, low) is.numeric(x) && length(x) == 1L && is.finite(x) &&
        x >= low && x <= .Machine$integer.max && x == floor(x)
    if (!valid_width(exon_flank, if (exclude_site) 4L else 1L) ||
        !valid_width(intron_flank, if (exclude_site) 21L else 1L) || !valid_width(bin_size, 0L)) {
        stop("Invalid exon_flank, intron_flank or bin_size.", call. = FALSE)
    }
    sites <- parse_splice_ids(unique(as.character(event_ids)))
    left <- which(sites$index > 1L)
    lengths <- sites[left, c("event_id", "event_type")]
    lengths$element <- sites$index[left] - 2L
    lengths$length_bp <- abs(sites$coordinate[left] - sites$coordinate[left - 1L]) + 1L
    if (alt_only) {
        keep <- mapply(function(type, i) i %in% astk_alt_sites[[type]], sites$event_type, sites$index)
        sites <- sites[as.logical(keep), , drop = FALSE]
    }
    sites$site <- if (nrow(sites)) paste0("A", sites$index, "_",
        ifelse(sites$width < 0, "pse_", ""), ifelse(abs(sites$width) == 9, "5SS", "3SS")) else character()
    regions <- splice_regions(sites, exon_flank, intron_flank, exclude_site)
    seqs <- read_splice_windows(fasta, do.call(rbind, regions))
    n <- nrow(sites)
    for (i in seq_along(regions)) {
        index <- if (n) (i - 1L) * n + seq_len(n) else integer()
        regions[[i]]$sequence <- seqs[index]
    }
    sites$sequence <- regions$score$sequence
    sites$score <- maxent_score(sites$sequence, abs(sites$width))
    if (n && all(is.na(sites$sequence))) {
        warning("No splice windows matched the FASTA. Check its assembly and chromosome names.", call. = FALSE)
    }
    gc <- lapply(c("ups", "dws"), function(side) {
        r <- regions[[side]]
        donor <- abs(r$width) == 9
        r$element <- ifelse(donor == (side == "ups"), "exon", "intron")
        r$gc <- nchar(gsub("[^GC]", "", r$sequence)) / nchar(r$sequence)
        r
    })
    names(gc) <- c("ups", "dws")
    list(scores = sites, lengths = lengths, gc = gc, score_regions = regions$score,
         bin_size = bin_size, exon_flank = exon_flank, intron_flank = intron_flank)
}

feature_wide <- function(ids, columns, rows, labels, values) {
    m <- matrix(NA_real_, length(ids), length(columns), dimnames = list(NULL, columns))
    if (length(values)) m[cbind(match(rows, ids), match(labels, columns))] <- values
    data.frame(event_id = ids, m, check.names = FALSE)
}

feature_png <- function(path, draw, width = 1280, height = 750) {
    grDevices::png(path, width = width, height = height, res = 125)
    on.exit(grDevices::dev.off())
    draw()
}

feature_boxplot <- function(x, path, title, ylab) {
    feature_png(path, function() {
        graphics::par(mar = c(3.5, 5, 2.5, 2), mgp = c(3.2, .65, 0))
        if (!length(x) || !any(is.finite(unlist(x)))) {
            graphics::plot.new()
            graphics::title(paste(title, "- no usable values"))
        } else {
            graphics::boxplot(x, las = 1, outline = TRUE, ylab = ylab, boxwex = .3,
                              boxfill = "white", boxcol = "#0072BD", whiskcol = "#0072BD",
                              whisklty = 1, staplecol = "#0072BD", medcol = "#009900",
                              medlwd = 1.25, outpch = 1, outcol = "black", outcex = .9)
        }
    }, width = max(1050, length(x) * 185), height = 790)
}

compare_feature_plot <- function(a, b, features, stats, path, title, ylab, xlab) {
    feature_png(path, function() {
        graphics::par(mar = c(7, 5, 4, 9), xpd = FALSE)
        if (!length(features)) {
            graphics::plot.new()
            graphics::title(title)
            return()
        }
        left <- unlist(lapply(features, function(f) a[[f]]), use.names = FALSE)
        right <- unlist(lapply(features, function(f) b[[f]]), use.names = FALSE)
        all_values <- c(left, right)
        all_values <- all_values[is.finite(all_values)]
        if (!length(all_values)) {
            graphics::plot.new()
            graphics::title(title)
            graphics::text(.5, .5, "No usable values")
            return()
        }
        positions <- rep(seq_along(features), each = 2L) + c(-.19, .19)
        values <- lapply(seq_along(positions), function(i) {
            f <- features[(i + 1L) %/% 2L]
            x <- if (i %% 2L) a[[f]] else b[[f]]
            as.numeric(x[is.finite(x)])
        })
        span <- diff(range(all_values))
        if (!is.finite(span) || span == 0) span <- max(abs(all_values), 1) * .1
        pair_max <- vapply(features, function(f) {
            z <- c(a[[f]], b[[f]])
            if (any(is.finite(z))) max(z[is.finite(z)]) else NA_real_
        }, numeric(1))
        bracket_y <- pair_max + .11 * span
        ylim <- range(c(all_values, bracket_y + .06 * span), finite = TRUE)
        colors <- c("#3274A1", "#E1812C")
        graphics::plot(NA_real_, NA_real_, type = "n", axes = FALSE, xlab = "",
                       ylab = ylab, main = title, ylim = ylim,
                       xlim = c(.5, length(features) + .5), xaxs = "i")
        usr <- graphics::par("usr")
        graphics::rect(usr[1L], usr[3L], usr[2L], usr[4L], col = "#EAEAF2", border = NA)
        ticks <- graphics::axTicks(2)
        graphics::abline(h = ticks, col = "white")
        boxes <- graphics::boxplot(values, plot = FALSE)
        graphics::bxp(boxes, at = positions, add = TRUE, axes = FALSE, boxwex = .36,
                      boxfill = rep(colors, length(features)), boxcol = "#333333",
                      medcol = "#222222", whiskcol = "#333333", whisklty = 1,
                      staplecol = "#333333", outcol = "#333333", outpch = 18, outcex = .55)
        graphics::axis(2, at = ticks, las = 1, lwd = 0)
        graphics::axis(1, at = seq_along(features), labels = features, tick = FALSE,
                       las = 2, cex.axis = .85)
        graphics::mtext(xlab, side = 1, line = 5.6, cex = .9)
        graphics::legend(usr[2L] + .02 * diff(usr[1:2]), usr[4L],
                         legend = c(stats$group1[1L], stats$group2[1L]),
                         title = "condition", fill = colors, bty = "n", xpd = NA, cex = .85)
        graphics::mtext("Stars: BH-adjusted P", side = 3, line = .15, cex = .72)
        star <- ifelse(stats$p_adjust <= 1e-4, "****",
                ifelse(stats$p_adjust <= .001, "***",
                ifelse(stats$p_adjust <= .01, "**",
                ifelse(stats$p_adjust <= .05, "*", "ns"))))
        for (i in seq_along(features)) {
            if (!is.finite(stats$p_adjust[i]) || !is.finite(pair_max[i])) next
            y <- bracket_y[i]
            h <- .025 * span
            x1 <- i - .19
            x2 <- i + .19
            graphics::segments(c(x1, x1, x2), c(y - h, y, y),
                               c(x1, x2, x2), c(y, y, y - h),
                               lwd = 1.1)
            graphics::text(i, y + .018 * span, labels = star[i], cex = .78)
        }
    }, width = max(1100, 150 * length(features)), height = 850)
}

write_feature_regions <- function(x, folder, stem) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    bed <- data.frame(x$seqname, x$start, x$end, x$event_id, score = 0L, x$strand)
    ok <- !is.na(x$sequence)
    utils::write.table(bed[ok, , drop = FALSE], file.path(folder, paste0(stem, ".bed")),
                       sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    writeLines(if (any(ok)) as.vector(rbind(paste0(">", x$event_id[ok]), x$sequence[ok])) else character(),
               file.path(folder, paste0(stem, ".fa")))
}

plot_gc_profile <- function(profile, path, bin_size, exon_flank, intron_flank) {
    feature_png(path, function() {
        graphics::par(mfrow = c(1, max(1L, length(profile))),
                      mar = c(3, 3.5, 2, 1), oma = c(3, 2, 4, 0))
        if (!length(profile)) graphics::plot.new()
        window_label <- if (bin_size < 10L) "Whole flank" else
            paste0("Window setting: ", bin_size, " bp")
        yrange <- range(c(.35, .65, unlist(profile, use.names = FALSE)), finite = TRUE)
        paired <- all(vapply(profile, function(y) length(unlist(y)) == 2L, logical(1)))
        for (site in names(profile)) {
            y <- profile[[site]]
            if (is.numeric(y) && length(y) == 2L) y <- list(ups = y[1L], dws = y[2L])
            boundary <- length(y$ups)
            values <- c(y$ups, y$dws)
            # The exon-side window nearest the site is b0 in the ASTK tables.
            pos <- seq_along(values) - boundary - endsWith(site, "_3SS")
            graphics::plot(pos, values, type = if (length(pos) > 2L) "l" else "b",
                           col = "#246C9A", lwd = 1.7, ylim = yrange, xaxt = "n",
                           xlab = "", ylab = "", main = site, cex.main = .95, yaxs = "i")
            if (length(pos) == 2L) graphics::axis(1, at = pos, labels = c("Up", "Down"))
            else graphics::axis(1, cex.axis = .8)
            graphics::abline(v = pos[boundary] + .5, lty = 3, col = "#888888")
        }
        graphics::mtext(paste0(window_label, " | Exon/intron flank ",
                               exon_flank, "/", intron_flank, " bp"),
                        side = 3, outer = TRUE, line = 1.2, font = 2)
        graphics::mtext("GC fraction", side = 2, outer = TRUE, line = .3)
        graphics::mtext(if (paired) "Flank" else "Window index (exon-side boundary = 0)",
                        side = 1, outer = TRUE, line = .3)
    }, width = max(1000, 325 * length(profile)), height = 600)
}

gc_windows <- function(bin_size) {
    if (bin_size == 150L) return(c(gcc = 75L, gcc_b150 = 150L, gcc_whole = 0L))
    if (bin_size < 10L) return(c(gcc = 0L))
    c(gcc = 0L, setNames(bin_size, paste0("gcc_b", bin_size)))
}

write_splice_set <- function(x, ids, type, stem, output_dir) {
    score <- x$scores[x$scores$event_type == type & x$scores$event_id %in% ids, , drop = FALSE]
    lens <- x$lengths[x$lengths$event_type == type & x$lengths$event_id %in% ids, , drop = FALSE]
    dirs <- setNames(file.path(output_dir, c("sss", "gcc", "len"),
                               paste0(stem, c("_sss", "_gcc", "_len"))),
                     c("sss", "gcc", "len"))
    windows <- gc_windows(x$bin_size)
    dirs[names(windows)] <- file.path(output_dir, names(windows), paste0(stem, "_gcc"))
    for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    sites <- sort(unique(score$site))
    s <- feature_wide(ids, sites, score$event_id, score$site, score$score)
    e <- feature_wide(ids, as.character(sort(unique(lens$element))), lens$event_id,
                      as.character(lens$element), log2(lens$length_bp))
    utils::write.csv(s, file.path(dirs["sss"], "splice_scores.csv"), row.names = FALSE)
    utils::write.csv(e, file.path(dirs["len"], "element_len.csv"), row.names = FALSE)
    feature_boxplot(s[-1L], file.path(dirs["sss"], "splice_scores_box.png"), stem, "MaxEnt score")
    feature_boxplot(e[-1L], file.path(dirs["len"], "element_len.png"), stem, "log2(length)")
    gc <- profile <- setNames(vector("list", length(windows)), names(windows))
    gc_full <- list()
    for (site in sites) {
        j <- which(x$score_regions$site == site & x$score_regions$event_id %in% ids)
        r <- x$score_regions[j, , drop = FALSE]
        write_feature_regions(r, file.path(dirs["sss"], site), site)
        for (side in c("ups", "dws")) {
            j <- which(x$gc[[side]]$site == site & x$gc[[side]]$event_id %in% ids)
            target <- ids[ids %in% x$gc[[side]]$event_id[j]]
            r <- x$gc[[side]][j, , drop = FALSE]
            r <- r[match(target, r$event_id), , drop = FALSE]
            label <- paste(site, r$element[1L], sep = "_")
            folder <- file.path(dirs["gcc"], site)
            part <- paste(site, side, sep = "_")
            write_feature_regions(r, folder, part)
            gc_full[[label]] <- r$gc
            width <- r$end[1L] - r$start[1L]
            for (kind in names(windows)) {
                size <- windows[[kind]]
                g <- if (size == 0L || width <= size) matrix(r$gc, ncol = 1L) else
                    gc_bins(r$sequence, width, size)
                bin <- if (side == "ups") seq_len(ncol(g)) - ncol(g) - (r$element[1L] == "intron")
                       else seq_len(ncol(g)) - (r$element[1L] == "exon")
                colnames(g) <- if (size == 0L) label else paste0(label, "_b", bin)
                folder <- file.path(dirs[kind], site)
                dir.create(folder, showWarnings = FALSE)
                epi_write(data.frame(event_id = target, g, check.names = FALSE),
                          file.path(folder, paste0(part, "_gcc.csv")))
                gc[[kind]][[length(gc[[kind]]) + 1L]] <- g
                profile[[kind]][[site]][[side]] <- colMeans(g, na.rm = TRUE)
            }
        }
    }
    for (kind in names(windows)) {
        g <- data.frame(event_id = ids, do.call(cbind, gc[[kind]]), check.names = FALSE)
        epi_write(g, file.path(dirs[kind], "gcc.csv"))
        plot_gc_profile(profile[[kind]], file.path(dirs[kind], "gcc.png"),
                        windows[[kind]], x$exon_flank, x$intron_flank)
    }
    list(sss = as.list(s[-1L]), len = as.list(e[-1L]), gcc = gc_full)
}

compare_splice_sets <- function(a, b, labels, stem, output_dir, type) {
    for (kind in names(a)) {
        features <- union(names(a[[kind]]), names(b[[kind]]))
        if (!length(features)) next
        rows <- lapply(features, function(f) {
            x <- a[[kind]][[f]]
            y <- b[[kind]][[f]]
            x <- x[is.finite(x)]
            y <- y[is.finite(y)]
            test <- if (length(x) && length(y)) suppressWarnings(stats::wilcox.test(
                x, y, exact = FALSE, correct = TRUE)) else NULL
            med1 <- if (length(x)) stats::median(x) else NA_real_
            med2 <- if (length(y)) stats::median(y) else NA_real_
            data.frame(feature = f, group1 = labels[1L], group2 = labels[2L],
                       n1 = length(x), n2 = length(y),
                       median1 = med1, median2 = med2,
                       statistic = if (is.null(test)) NA_real_ else unname(test$statistic),
                       p_value = if (is.null(test)) NA_real_ else test$p.value)
        })
        stats <- do.call(rbind, rows)
        stats$p_adjust <- stats::p.adjust(stats$p_value, "BH")
        plot_features <- features
        if (kind == "len") {
            plot_features <- switch(type,
                SE = c("ups_intron", "exon", "dws_intron"),
                RI = c("ups_exon", "intron", "dws_exon"),
                paste0("A", as.integer(features) + 1L, "-A", as.integer(features) + 2L))
            stats$element <- plot_features
        }
        folder <- file.path(output_dir, switch(kind, sss = "sss_cmp",
                                                len = "len_cmp", gcc = "GC_cmp"))
        dir.create(folder, recursive = TRUE, showWarnings = FALSE)
        suffix <- switch(kind, sss = "_sss", len = "_lencmp", gcc = "_gcccmp")
        utils::write.csv(stats, file.path(folder, paste0(stem, suffix, ".csv")), row.names = FALSE)
        title <- paste(stem, switch(kind, sss = "splice-site strength",
                                    len = "element length",
                                    gcc = "GCC (whole flank)"))
        left <- setNames(a[[kind]][features], plot_features)
        right <- setNames(b[[kind]][features], plot_features)
        compare_feature_plot(left, right, plot_features, stats,
                             file.path(folder, paste0(stem, suffix, ".png")), title,
                             switch(kind, sss = "score", len = "log2(length)", gcc = "GCC"),
                             if (kind == "len") "element" else "splice_site")
    }
}

psi_groups <- function(avg, low, high, grouping) {
    valid <- is.finite(avg)
    cuts <- c(low, high)
    if (grouping == "quantile") {
        cuts <- stats::quantile(avg[valid], cuts, names = FALSE, type = 7)
    }
    # Do not split a tied boundary arbitrarily or put the same event in both sets.
    overlap <- valid & avg <= cuts[1L] & avg >= cuts[2L]
    list(ids = list(high = names(avg)[valid & !overlap & avg >= cuts[2L]],
                    low = names(avg)[valid & !overlap & avg <= cuts[1L]]),
         qc = data.frame(grouping = grouping, complete = sum(valid), missing = sum(!valid),
                         low_cutoff = cuts[1L], high_cutoff = cuts[2L], excluded_ties = sum(overlap)))
}

analyse_sequences <- function(result, fasta, output_dir, mode = c("psi", "significant"),
                              alt_only = FALSE, exon_flank = 150L, intron_flank = 150L,
                              bin_size = 150L, exclude_site = TRUE,
                              low_psi = 0.25, high_psi = 0.75,
                              psi_grouping = c("fixed", "quantile")) {
    mode <- match.arg(mode)
    psi_grouping <- match.arg(psi_grouping)
    if (!is.numeric(low_psi) || length(low_psi) != 1L || !is.finite(low_psi) ||
        !is.numeric(high_psi) || length(high_psi) != 1L || !is.finite(high_psi) ||
        low_psi < 0 || high_psi > 1 || low_psi >= high_psi) {
        stop("Require 0 <= low_psi < high_psi <= 1.", call. = FALSE)
    }
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    groups <- names(result$psi)
    safe <- make.unique(gsub("[^A-Za-z0-9_.-]+", "_", groups))
    panels <- list()
    cohorts <- list()
    if (mode == "psi") {
        for (group in groups) for (cond in c("ctrl", "case")) {
            samples <- result$samples[result$samples$group == group &
                                      result$samples$condition == cond, , drop = FALSE]
            sample_paths <- sort(samples$path)
            if (any(vapply(cohorts, function(x) identical(x$paths, sample_paths), logical(1)))) next
            prefix <- if ("cohort" %in% names(samples)) unique(samples$cohort) else
                unique(sub("_.*$|\\.[Rr]ep[0-9]+$", "", samples$name))
            if (length(prefix) == 1L && all(startsWith(samples$name,
                paste0("facial.", sub("^E", "", prefix), ".Rep"))))
                prefix <- sub("\\.Rep[0-9]+$", "", samples$name[1L])
            label <- if (length(prefix) == 1L && nzchar(prefix)) prefix else cond
            cohorts[[length(cohorts) + 1L]] <- list(group = group, label = label,
                                                    cols = samples$name, paths = sample_paths)
        }
        labels <- make.unique(gsub("[^A-Za-z0-9_.-]+", "_",
                                   vapply(cohorts, `[[`, character(1), "label")))
        for (i in seq_along(cohorts)) {
            c <- cohorts[[i]]
            for (type in names(result$psi[[c$group]])) {
                m <- result$psi[[c$group]][[type]]
                avg <- rowMeans(m[, c$cols, drop = FALSE])
                split <- psi_groups(avg, low_psi, high_psi, psi_grouping)
                panels[[paste(labels[i], type, sep = "_")]] <- list(
                    type = type, ids = split$ids, qc = split$qc)
            }
        }
    } else {
        for (i in seq_along(groups)) for (type in names(result$psi[[i]])) {
            group <- groups[i]
            stem <- paste(safe[i], type, sep = "_")
            d <- result$significant
            d <- d[d$group == group & d$event_type == type & is.finite(d$dpsi), , drop = FALSE]
            panels[[stem]] <- list(type = type, ids = list(plus = d$event_id[d$dpsi > 0],
                                                         minus = d$event_id[d$dpsi < 0]))
        }
    }
    ids <- unique(unlist(lapply(panels, function(p) unlist(p$ids)), use.names = FALSE))
    features <- splice_features(ids, fasta, alt_only, exon_flank, intron_flank, bin_size, exclude_site)
    summary <- lapply(names(panels), function(stem) {
        p <- panels[[stem]]
        labels <- names(p$ids)
        sets <- lapply(labels, function(label) {
            ids <- unique(p$ids[[label]])
            if (!length(ids)) return(list(sss = list(), len = list(), gcc = list()))
            write_splice_set(features, ids, p$type, paste(stem, label, sep = "_"), output_dir)
        })
        compare_splice_sets(sets[[1L]], sets[[2L]], labels, stem, file.path(output_dir, "vcmp"), p$type)
        rows <- data.frame(panel = stem, event_type = p$type, subset = labels, events = lengths(p$ids),
                   score_windows = vapply(p$ids, function(id) sum(features$scores$event_id %in% id),
                                         integer(1)),
                   scored_windows = vapply(p$ids, function(id) sum(features$scores$event_id %in% id &
                       is.finite(features$scores$score)), integer(1)))
        if (mode == "psi") rows <- cbind(rows, p$qc)
        rows
    })
    summary <- if (length(summary)) do.call(rbind, summary) else data.frame()
    utils::write.csv(summary, file.path(output_dir, "sequence_summary.csv"), row.names = FALSE)
    writeLines(c(paste("Grouping:", mode), paste("Alternative sites only:", alt_only),
        if (mode == "psi") paste("Mean PSI", psi_grouping, "thresholds: high >=", high_psi, "| low <=", low_psi,
                                "| identical sample sets are analysed once."),
        if (mode == "psi" && psi_grouping == "quantile")
            "Type 7 quantiles per condition and event type on complete means; shared cutoff ties excluded.",
        "MaxEntScan: ASTK donor 3+6 nt and acceptor 20+3 nt; sequences follow the transcript strand.",
        "Invalid, out-of-bounds or ambiguous scoring windows are NA. Pseudo-sites are labeled.",
        "Element length follows ASTK abs(adjacent coordinate difference) + 1; plots use log2.",
        paste("GC flanks (exon/intron), bin:", exon_flank, intron_flank, bin_size),
        "gcc/: shared BED and FASTA files.",
        paste0(names(gc_windows(bin_size)), "/: ", ifelse(gc_windows(bin_size) == 0,
            "whole retained flanks", paste(gc_windows(bin_size), "bp windows")), "."),
        paste("Exclude MaxEnt window from GC:", exclude_site),
        if (bin_size >= 10L) paste("GC profile uses one-base stepped", bin_size,
              "bp windows when the retained flank is wider; otherwise it uses the whole retained flank.")
        else "GC profile uses the whole retained flank.",
        "GC denominator includes all extracted bases; vcmp uses whole flanks, not sliding windows.",
        "vcmp: two-sided Mann-Whitney, asymptotic with continuity correction; stars use BH per panel and feature class."),
        file.path(output_dir, "METHODS.txt"))
    invisible(summary)
}
