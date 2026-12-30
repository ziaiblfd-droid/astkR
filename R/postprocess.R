plot_results <- function(result, output_dir, upset_groups = names(result$psi),
                         format = "png", pointsize = 12, dpi = NULL) {
    devices <- grDevices::dev.list()
    on.exit({
        for (id in setdiff(grDevices::dev.list(), devices)) grDevices::dev.off(id)
    }, add = TRUE)
    open_plot <- function(filename, width, height, res) {
        filename <- sub("[.]png$", paste0(".", format), filename)
        w <- width / res
        h <- height / res
        resolution <- if (is.null(dpi)) res else dpi
        switch(format,
            png = grDevices::png(filename, w, h, units = "in", res = resolution, pointsize = pointsize),
            tiff = grDevices::tiff(filename, w, h, units = "in", res = resolution,
                                   compression = "lzw", pointsize = pointsize),
            pdf = if (capabilities("cairo")) grDevices::cairo_pdf(filename, w, h, pointsize = pointsize)
                  else grDevices::pdf(filename, w, h, pointsize = pointsize),
            svg = grDevices::svg(filename, w, h, pointsize = pointsize))
    }
    scope <- result$parameters$adjust_scope
    if (is.null(scope)) scope <- "gene"
    p_label <- switch(scope, gene = "within-gene BH P", event_type = "within-type BH P",
                      comparison = "within-comparison BH P", none = "raw P")
    plot_dir <- file.path(output_dir, "img")
    for (subdir in c("bar", "PCA", "heatmap", "volcano", "upset")) {
        dir.create(file.path(plot_dir, subdir), recursive = TRUE, showWarnings = FALSE)
    }
    types <- names(result$events)
    groups <- names(result$psi)
    heatmap_counts <- list()
    for (group in groups) {
        label <- gsub("[^A-Za-z0-9_.-]+", "_", group)
        sides <- comparison_labels(result$samples[result$samples$group == group, , drop = FALSE])
        effect_label <- sprintf("dPSI (%s - %s)", sides["case"], sides["ctrl"])
        s <- result$significant[result$significant$group == group, , drop = FALSE]
        for (type in types) {
            d <- result$differential[result$differential$group == group &
                                     result$differential$event_type == type, , drop = FALSE]
            open_plot(file.path(plot_dir, "volcano", paste0(label, "_", type, ".vol.png")),
                width = 1200, height = 900, res = 150)
            valid <- is.finite(d$dpsi) & is.finite(d$p_value) & d$p_value >= 0
            if (any(valid)) {
                plot_p <- d$p_value[valid]
                positive <- plot_p[plot_p > 0]
                zero_floor <- min(c(positive, 0.5 / result$parameters$window_size)) / 10
                zero_floor <- max(zero_floor, 1e-300)
                y <- -log10(pmax(plot_p, zero_floor))
                sig <- d$event_id[valid] %in% s$event_id[s$event_type == type]
                point_col <- ifelse(sig & d$dpsi[valid] > 0, "#D55E00",
                             ifelse(sig & d$dpsi[valid] < 0, "#0072B2", "#B8B8B8"))
                plot(d$dpsi[valid], y, pch = 16, cex = .45, col = point_col,
                     xlim = c(-1, 1), xlab = effect_label, ylab = paste0("-log10(", p_label, ")"),
                     main = paste(group, type, "Volcano Plot"))
                if (result$parameters$abs_dpsi > 0)
                    abline(v = c(-1, 1) * result$parameters$abs_dpsi, lty = 2, col = "#444444")
                if (result$parameters$p_value > 0)
                    abline(h = -log10(result$parameters$p_value), lty = 2, col = "#444444")
                legend("bottomright", legend = c("Not selected", "Up", "Down"),
                       col = c("#B8B8B8", "#D55E00", "#0072B2"), pch = 16,
                       cex = .75, bty = "n")
                if (any(plot_p == 0)) {
                    graphics::mtext("Empirical p = 0 shown at the plot ceiling", side = 3,
                                    line = .15, cex = .7, col = "#555555")
                }
            } else {
                plot.new(); title(main = paste(group, type, "(no tested events)"))
            }
            dev.off()
        }
        order <- intersect(c("A3", "A5", "AF", "AL", "MX", "RI", "SE"), types)
        counts <- table(factor(sign(s$dpsi), levels = c(1, -1)), factor(s$event_type, levels = order))
        utils::write.csv(data.frame(event_type = order, plus = counts[1, ], minus = counts[2, ]),
                         file.path(plot_dir, "bar", paste0(label, "_bar(sig01).csv")), row.names = FALSE)
        open_plot(file.path(plot_dir, "bar", paste0(label, "_bar(sig01).png")),
            width = 1200, height = 1200, res = 160)
        graphics::par(mar = c(3.6, 4.5, 1, 1), mgp = c(2.3, .65, 0), las = 1)
        colors <- c("#72B6A1", "#E99675")
        peak <- max(1, counts)
        first <- max(counts[, seq_len(ceiling(length(order) / 5))])
        graphics::barplot(counts, beside = TRUE, space = c(0, .5), col = colors, border = NA,
                          names.arg = order, xlab = "name", ylab = "count",
                          ylim = c(0, max(peak * 1.05, first * 1.22)), yaxs = "i")
        graphics::box()
        graphics::legend("topleft", legend = c("+", "-"), fill = colors, title = "type",
                         inset = .015, border = NA, box.col = "#CCCCCC", bg = "white")
        dev.off()
    }
    for (type in types) {
        sample_rows <- result$samples[!duplicated(result$samples$path), , drop = FALSE]
        matrix_all <- matrix(NA_real_, nrow = nrow(result$events[[type]]),
                             ncol = nrow(sample_rows),
                             dimnames = list(result$events[[type]]$event_id, sample_rows$name))
        for (j in seq_len(nrow(sample_rows))) {
            group <- sample_rows$group[j]
            group_samples <- result$samples[result$samples$group == group, , drop = FALSE]
            psi_group <- result$psi[[group]][[type]]
            source_col <- match(sample_rows$path[j], group_samples$path)
            if (!is.na(source_col)) matrix_all[, j] <- psi_group[match(rownames(matrix_all),
                                                                       rownames(psi_group)), source_col]
        }
        selected <- common_significant_ids(result$significant, type, groups)
        hm <- matrix_all[intersect(selected, rownames(matrix_all)), , drop = FALSE]
        hm <- hm[rowSums(!is.finite(hm)) == 0, , drop = FALSE]
        heatmap_counts[[type]] <- data.frame(event_type = type, common_significant = length(selected),
                                              plotted = nrow(hm), samples = ncol(hm))
        open_plot(file.path(plot_dir, "heatmap", paste0(type, "_hm.png")),
            width = max(1200, ncol(hm) * 110), height = min(2200, max(950, nrow(hm) * 8)) +
                20 * max(0, max(nchar(colnames(hm))) - 15), res = 125)
        if (nrow(hm) > 0L && ncol(hm) > 1L) {
            clustering <- NULL
            if (nrow(hm) > 1L) {
                clustering <- stats::hclust(stats::dist(hm), method = "average")
                hm <- hm[clustering$order, , drop = FALSE]
            }
            palette <- grDevices::colorRampPalette(
                c("#B5D7A8", "#4DA6A0", "#2E5B8A", "#2C2E6B")
            )(101)
            graphics::layout(matrix(c(1, 2, 3), nrow = 1L), widths = c(1.2, 4, .55))
            label_cex <- .95
            bottom <- 2 + max(graphics::strwidth(colnames(hm), "inches", cex = label_cex)) /
                (graphics::par("csi") * graphics::par("mex"))
            graphics::par(mar = c(bottom, 0, 3, 0), yaxs = "i", xaxs = "i")
            if (!is.null(clustering)) {
                graphics::plot(stats::as.dendrogram(clustering), horiz = TRUE, leaflab = "none",
                               ylim = c(nrow(hm) + .5, .5), axes = FALSE, xlab = "", ylab = "")
            } else {
                graphics::plot.new()
            }
            graphics::par(mar = c(bottom, .5, 3, 0))
            graphics::plot(NA, xlim = c(.5, ncol(hm) + .5), ylim = c(.5, nrow(hm) + .5),
                           axes = FALSE, xlab = "", ylab = "")
            for (row in seq_len(nrow(hm))) for (col in seq_len(ncol(hm))) {
                bin <- max(1L, min(101L, as.integer(round(hm[row, col] * 100)) + 1L))
                graphics::rect(col - .5, nrow(hm) - row + .5, col + .5, nrow(hm) - row + 1.5,
                               col = palette[bin], border = NA)
            }
            axis(1, at = seq_len(ncol(hm)), labels = colnames(hm), las = 2, cex.axis = label_cex)
            graphics::title(main = sprintf("%s | %d common significant events", type, nrow(hm)))
            graphics::par(mar = c(bottom, 1, 3, 2.5))
            graphics::image(x = c(0, 1), y = seq(0, 1, length.out = length(palette)),
                            z = matrix(seq(0, 1, length.out = length(palette) - 1L),
                                       nrow = 1L),
                            col = palette, axes = FALSE, xlab = "", ylab = "")
            axis(4, at = c(0, .5, 1), labels = c("0", "0.5", "1"), las = 2, cex.axis = .7)
            graphics::mtext("PSI", side = 3, line = .7, cex = .85)
        } else {
            plot.new()
            title(main = paste(type, "PSI (no common significant events)"))
        }
        dev.off()
        utils::write.csv(data.frame(event_id = as.character(rownames(hm)), hm, check.names = FALSE),
                         file.path(plot_dir, "heatmap", paste0(type, "_hm.csv")), row.names = FALSE)
        pca_file <- file.path(plot_dir, "PCA", paste0(type, "_pca.png"))
        pca_matrix <- matrix_all
        complete <- if (nrow(pca_matrix)) {
            pca_matrix[apply(pca_matrix, 1L, function(x) all(is.finite(x))), , drop = FALSE]
        } else {
            pca_matrix
        }
        open_plot(pca_file, 1400, 900, res = 150)
        if (nrow(complete) > 1L && ncol(complete) > 1L) {
            pca_data <- t(complete)
            variable <- apply(pca_data, 2L, stats::sd) > 0
            pca_data <- pca_data[, variable, drop = FALSE]
            if (ncol(pca_data) > 1L) {
                pca_centered <- scale(pca_data, center = TRUE, scale = FALSE)
                pca_scale <- sqrt(colMeans(pca_centered^2))
                pca_scale[!is.finite(pca_scale) | pca_scale == 0] <- 1
                pc <- stats::prcomp(pca_centered / rep(pca_scale, each = nrow(pca_centered)),
                                    center = FALSE, scale. = FALSE)
                cohort <- pca_cohorts(sample_rows)
                groups_pca <- unique(cohort)
                palette <- c("#2878A5", "#D55E00", "#009E73", "#CC79A7", "#8A6D3B")
                if (length(groups_pca) > length(palette))
                    palette <- grDevices::hcl.colors(length(groups_pca), "Dark 3")
                colors <- setNames(palette[seq_along(groups_pca)], groups_pca)
                utils::write.csv(data.frame(sample = sample_rows$name, cohort = cohort,
                    PC1 = pc$x[, 1L], PC2 = pc$x[, 2L]),
                    file.path(plot_dir, "PCA", paste0(type, "_pca.csv")), row.names = FALSE)
                graphics::layout(matrix(1:2, nrow = 1L), widths = c(4, 1))
                graphics::par(mar = c(5, 5, 4, 1))
                graphics::plot(pc$x[, 1L], pc$x[, 2L], pch = 19, cex = 1.15,
                               col = unname(colors[cohort]),
                               xlab = sprintf("PC1 (%.1f%%)", 100 * summary(pc)$importance[2L, 1L]),
                               ylab = sprintf("PC2 (%.1f%%)", 100 * summary(pc)$importance[2L, 2L]),
                               main = paste(type, "PSI PCA"))
                graphics::par(mar = c(5, 0, 4, 0))
                graphics::plot.new()
                graphics::legend("topleft", legend = groups_pca, col = unname(colors),
                                 pch = 19, cex = .9, bty = "n")
            } else {
                graphics::plot.new()
                graphics::title(main = paste(type, "PCA (insufficient variable events)"))
            }
        } else {
            graphics::plot.new()
            graphics::title(main = paste(type, "PCA (insufficient complete events)"))
        }
        grDevices::dev.off()
    }

    utils::write.csv(do.call(rbind, heatmap_counts), file.path(plot_dir, "heatmap", "counts.csv"),
                     row.names = FALSE)
    significant_genes <- lapply(types, function(type) {
        unique(result$significant$gene_id[
            result$significant$event_type == type & !is.na(result$significant$gene_id)
        ])
    })
    names(significant_genes) <- types
    upset_dir <- file.path(plot_dir, "upset")
    if (length(groups) == 1L && any(lengths(significant_genes))) {
        utils::write.csv(data.frame(
            event_type = types,
            significant_gene_count = vapply(significant_genes, length, integer(1))
        ), file.path(upset_dir, "significant_gene_set_sizes.csv"), row.names = FALSE)
        plot_upset(significant_genes, file.path(upset_dir, "significant_gene"),
                   "Significant-gene intersections by event type", "gene_count", open_plot)
    }
    if (length(groups) > 1L) {
        stopifnot(length(upset_groups) > 0L, all(upset_groups %in% groups), !anyDuplicated(upset_groups))
        prefix <- if (all(startsWith(groups, "facial_"))) "facial_" else ""
        for (type in types) {
            sig <- result$significant[result$significant$event_type == type, , drop = FALSE]
            signed <- unlist(lapply(upset_groups, function(group) {
                rows <- sig[sig$group == group & is.finite(sig$dpsi), , drop = FALSE]
                setNames(list(rows$event_id[rows$dpsi > 0], rows$event_id[rows$dpsi < 0]),
                         paste0(substring(group, nchar(prefix) + 1L), c(".pos", ".neg")))
            }), recursive = FALSE)
            plot_upset(signed, file.path(upset_dir, paste0(prefix, type)),
                       paste(type, "significant-event intersections by comparison and dPSI sign"),
                       "event_count", open_plot)
        }
    }
}

plot_upset <- function(sets, prefix, title, count_column, open_plot = grDevices::png) {
    all_ids <- unique(unlist(sets, use.names = FALSE))
    labels <- names(sets)
    sizes <- lengths(lapply(sets, unique))
    utils::write.csv(data.frame(set = labels, size = sizes), paste0(prefix, "_set_sizes.csv"),
                     row.names = FALSE)
    if (!length(all_ids)) {
        empty <- data.frame(combination = character(), count = integer())
        names(empty)[2L] <- count_column
        utils::write.csv(empty, paste0(prefix, "_intersections.csv"), row.names = FALSE)
        open_plot(paste0(prefix, "_upset.png"), 1280, 750, res = 125)
        on.exit(grDevices::dev.off())
        graphics::plot.new()
        graphics::title(title)
        graphics::text(.5, .5, "No significant events")
        return(invisible(NULL))
    }
    membership <- do.call(cbind, lapply(sets, function(ids) all_ids %in% ids))
    keys <- apply(membership, 1L, function(x) paste(which(x), collapse = "&"))
    counts <- sort(table(keys), decreasing = TRUE)
    members <- lapply(strsplit(names(counts), "&", fixed = TRUE), as.integer)
    idx <- order(lengths(members), -as.integer(counts))
    counts <- counts[idx]
    members <- members[idx]
    counts_table <- data.frame(combination = vapply(members, function(i) {
        paste(labels[i], collapse = "&")
    }, character(1)), count = as.integer(counts))
    names(counts_table)[2L] <- count_column
    utils::write.csv(counts_table, paste0(prefix, "_intersections.csv"), row.names = FALSE)

    shown <- utils::head(as.integer(counts), 80L)
    n <- length(shown)
    open_plot(paste0(prefix, "_upset.png"), width = max(1400, 510 + n * 36),
        height = 870 + 45 * length(sets), res = 145)
    on.exit(grDevices::dev.off(), add = TRUE)
    graphics::layout(matrix(c(0, 2, 1, 3), nrow = 2L), widths = c(1, max(2.2, n / 12)),
                     heights = c(730, 140 + 45 * length(sets)))
    ylim <- c(.5, length(labels) + .5)
    graphics::par(mar = c(.2, .4, 1, .6), xaxs = "i", yaxs = "i", mgp = c(2, .5, 0))
    graphics::plot(NA, xlim = c(.5, n + .5), ylim = c(0, max(shown) * 1.18),
                   axes = FALSE, xlab = "", ylab = "")
    graphics::axis(2, las = 1, cex.axis = .8, tck = -.008, xpd = NA)
    graphics::mtext("Intersection Size", 2, line = 2.4, xpd = NA)
    graphics::box(bty = "l")
    graphics::rect(seq_len(n) - .34, 0, seq_len(n) + .34, shown, col = "black", border = NA)
    graphics::text(seq_len(n), shown, labels = shown, pos = 3, cex = .72)
    row_positions <- seq_along(labels)
    colors <- c("#A1D9F9", "#D69BC5", "#FF9999", "#FFC799", "#99D1B8")
    if (count_column == "event_count") colors <- rep(colors, each = 2)
    graphics::par(mar = c(3.4, .8, .25, 0))
    unit <- max(sizes)
    graphics::plot(NA, xlim = c(unit * 1.08, -unit * .68), ylim = ylim, axes = FALSE,
                   xlab = "", ylab = "")
    graphics::rect(0, row_positions - .24, sizes, row_positions + .24, col = colors, border = NA)
    graphics::text(-unit * .03, row_positions, labels, adj = 0, cex = min(.78, 10 / max(nchar(labels))))
    ticks <- pretty(c(0, unit), n = 3)
    graphics::axis(1, at = ticks[ticks >= 0 & ticks <= unit * 1.08], cex.axis = .75)
    graphics::mtext("Set Size", 1, line = 2, at = unit / 2)
    graphics::par(mar = c(3.4, .4, .25, .6))
    graphics::plot(NA, xlim = c(.5, n + .5), ylim = ylim, axes = FALSE, xlab = "", ylab = "")
    graphics::rect(.5, row_positions - .5, n + .5, row_positions + .5,
                   col = c("#F6F6F6", "white"), border = NA)
    for (i in seq_len(n)) {
        ys <- row_positions[members[[i]]]
        graphics::points(rep(i, length(labels)), row_positions, pch = 16, cex = .95, col = "#E5E5E5")
        if (length(ys) > 1L) graphics::segments(i, min(ys), i, max(ys), col = "red", lwd = 1.5)
        graphics::points(rep(i, length(ys)), ys, pch = 16, cex = 1, col = "red")
    }
}

common_significant_ids <- function(significant, type, groups) {
    selected <- significant[significant$event_type == type, , drop = FALSE]
    Reduce(intersect, lapply(groups, function(group) {
        unique(selected$event_id[selected$group == group])
    }), init = unique(selected$event_id))
}

pca_cohorts <- function(samples) {
    if ("cohort" %in% names(samples)) return(as.character(samples$cohort))
    facial <- "^facial\\.([0-9]+\\.[0-9]+)\\.Rep[0-9]+$"
    if (all(grepl(facial, samples$name))) {
        return(paste0("E", sub(facial, "\\1", samples$name)))
    }
    # Infer only unambiguous prefixes, never a label from replicate order.
    prefix <- sub("_.*$|\\.[Rr]ep[0-9]+$", "", samples$name)
    if (all(nzchar(prefix)) && all(prefix != samples$name) && !is.null(samples$group)) {
        consistent <- vapply(split(seq_len(nrow(samples)), samples$group), function(i) {
            roles <- samples$condition[i]
            length(unique(prefix[i])) == length(unique(roles)) &&
                all(vapply(split(prefix[i], roles), function(x) length(unique(x)) == 1L, logical(1)))
        }, logical(1))
        if (all(consistent)) return(prefix)
    }
    as.character(samples$condition)
}

comparison_labels <- function(samples) {
    labels <- pca_cohorts(samples)
    vapply(c("ctrl", "case"), function(role) {
        paste(unique(labels[samples$condition == role]), collapse = "/")
    }, character(1))
}

sequence_features <- function(events, fasta, output_dir = NULL, flank = 20L,
                              differential = NULL) {
    fasta <- input_file(fasta, "Genome FASTA")
    rows <- list()
    requests <- list()
    for (type in names(events)) {
        e <- events[[type]]
        for (i in seq_len(nrow(e))) {
            id <- e$event_id[i]
            bits <- strsplit(sub("^[^:]+:", "", id), ":", fixed = TRUE)[[1L]]
            strand <- tail(bits, 1L)
            chr <- e$seqname[i]
            coords <- suppressWarnings(as.integer(unlist(regmatches(bits[-length(bits)],
                gregexpr("[0-9]+", bits[-length(bits)])))))
            coords <- coords[is.finite(coords)]
            dpsi <- if (!is.null(differential)) {
                hit <- differential$dpsi[differential$event_type == type &
                                          differential$event_id == id]
                if (length(hit)) stats::median(hit, na.rm = TRUE) else NA_real_
            } else {
                NA_real_
            }
            rows[[length(rows) + 1L]] <- data.frame(event_id = id, gene_id = e$gene_id[i],
                event_type = type, coordinate_count = length(coords),
                coordinate_span_bp = if (length(coords) > 1L) max(coords) - min(coords) + 1L else NA_integer_,
                flank_gc = NA_real_, dpsi = dpsi,
                direction = if (is.finite(dpsi) && dpsi > 0) "+" else
                            if (is.finite(dpsi) && dpsi < 0) "-" else NA_character_)
            if (length(coords)) requests[[length(requests) + 1L]] <- data.frame(
                row = length(rows), chr = chr, start = pmax(1L, coords - flank + 1L),
                end = coords + flank, strand = strand)
        }
    }
    if (length(requests)) {
        requests <- do.call(rbind, requests)
        con <- if (grepl("\\.gz$", fasta, ignore.case = TRUE)) gzfile(fasta, "rt") else file(fasta, "rt")
        on.exit(close(con), add = TRUE)
        wanted_chr <- unique(requests$chr)
        sequence_parts <- character()
        chr <- NULL
        process_chromosome <- function(name, parts) {
            ix <- which(requests$chr == name)
            if (!length(ix)) return(list())
            sequence <- paste0(parts, collapse = "")
            out <- list()
            for (row in unique(requests$row[ix])) {
                j <- ix[requests$row[ix] == row]
                windows <- mapply(substring, MoreArgs = list(text = sequence),
                                  first = pmax(1L, requests$start[j]),
                                  last = pmin(nchar(sequence), requests$end[j]),
                                  USE.NAMES = FALSE)
                letters <- paste0(windows, collapse = "")
                if (requests$strand[j[1L]] == "-") letters <- chartr("ACGT", "TGCA", letters)
                valid_bases <- nchar(gsub("[^ACGT]", "", letters))
                out[[as.character(row)]] <- if (valid_bases) {
                    sum(str_count_gc(letters)) / valid_bases
                } else NA_real_
            }
            out
        }
        save_chromosome <- function() {
            if (is.null(chr) || !chr %in% wanted_chr) return(invisible(NULL))
            values <- process_chromosome(chr, sequence_parts)
            for (key in names(values)) rows[[as.integer(key)]]$flank_gc <<- values[[key]]
            invisible(NULL)
        }
        repeat {
            lines <- readLines(con, n = 50000L, warn = FALSE)
            if (!length(lines)) break
            headers <- which(startsWith(lines, ">"))
            if (!length(headers)) {
                if (!is.null(chr) && chr %in% wanted_chr) {
                    sequence_parts <- c(sequence_parts, paste0(lines, collapse = ""))
                }
                next
            }
            first_header <- headers[1L]
            if (first_header > 1L && !is.null(chr) && chr %in% wanted_chr) {
                sequence_parts <- c(sequence_parts, paste0(lines[seq_len(first_header - 1L)], collapse = ""))
            }
            for (h in seq_along(headers)) {
                save_chromosome()
                header <- headers[h]
                chr <- sub("[[:space:]].*$", "", substring(lines[header], 2L))
                sequence_parts <- character()
                last <- if (h < length(headers)) headers[h + 1L] - 1L else length(lines)
                if (chr %in% wanted_chr && last > header) {
                    sequence_parts <- paste0(lines[seq.int(header + 1L, last)], collapse = "")
                }
            }
        }
        save_chromosome()
    }
    result <- if (length(rows)) do.call(rbind, rows) else
        data.frame(event_id = character(), gene_id = character(), event_type = character(),
                   coordinate_count = integer(), coordinate_span_bp = integer(),
                   flank_gc = numeric(), dpsi = numeric(), direction = character())
    if (!is.null(output_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
        dir.create(file.path(output_dir, "gcc"), showWarnings = FALSE)
        dir.create(file.path(output_dir, "elen"), showWarnings = FALSE)
        utils::write.csv(result, file.path(output_dir, "sequence_features.csv"), row.names = FALSE)
        utils::write.csv(result[c("event_id", "gene_id", "event_type", "dpsi",
                                  "direction", "flank_gc")],
                         file.path(output_dir, "gcc", "splice_flank_gc.csv"), row.names = FALSE)
        utils::write.csv(result[c("event_id", "gene_id", "event_type", "dpsi",
                                  "direction", "coordinate_span_bp")],
                         file.path(output_dir, "elen", "event_coordinate_span.csv"), row.names = FALSE)
        if (nrow(result)) {
            grDevices::png(file.path(output_dir, "sequence_features_by_type.png"),
                           width = 1500, height = 700, res = 130)
            graphics::par(mfrow = c(1, 2), mar = c(8, 5, 3, 1))
            types <- names(events)
            gc_values <- lapply(types, function(type) {
                result$flank_gc[result$event_type == type & is.finite(result$flank_gc)]
            })
            names(gc_values) <- types
            if (any(lengths(gc_values))) {
                graphics::boxplot(gc_values, las = 2, ylab = "GC fraction",
                                  main = "Significant-event splice-flank GC")
            } else {
                graphics::plot.new()
                graphics::title("No valid FASTA-matched splice-flank GC")
            }
            span_values <- lapply(types, function(type) {
                result$coordinate_span_bp[result$event_type == type &
                                           is.finite(result$coordinate_span_bp)]
            })
            names(span_values) <- types
            if (any(lengths(span_values))) {
                graphics::boxplot(lapply(span_values, log10), las = 2,
                                  ylab = "log10 coordinate span (bp)",
                                  main = "Significant-event coordinate span")
            } else {
                graphics::plot.new()
                graphics::title("No event coordinate spans")
            }
            grDevices::dev.off()
        }
        writeLines(c(
            "Input events are the significant events selected by the run_astk workflow.",
            "GC is the fraction of G/C bases in +/- flank windows around event boundary coordinates.",
            "Coordinate span is the genomic span across the coordinates encoded in each event ID.",
            "These native-R summaries are not ASTK MaxEntScan splice-site scores or ASTK exon/intron element-length outputs."
        ),
                   file.path(output_dir, "METHODS.txt"))
    }
    result
}

str_count_gc <- function(x) {
    lengths(regmatches(x, gregexpr("[GC]", x, perl = TRUE)))
}

read_gene_sets <- function(gene_sets) {
    if (is.character(gene_sets) && length(gene_sets) == 1L) {
        con <- if (grepl("\\.gz$", gene_sets, ignore.case = TRUE)) gzfile(gene_sets, "rt") else file(gene_sets, "rt")
        on.exit(close(con))
        lines <- readLines(con, warn = FALSE)
        fields <- strsplit(lines, "\t", fixed = TRUE)
        return(setNames(lapply(fields, function(x) unique(x[-(1:2)])), vapply(fields, `[[`, character(1), 1L)))
    }
    if (is.list(gene_sets) && !is.null(names(gene_sets)) && all(lengths(gene_sets) > 0L)) {
        return(lapply(gene_sets, unique))
    }
    stop("gene_sets must be a GMT path or a named list of gene IDs.", call. = FALSE)
}

enrich_results <- function(significant, gene_sets, output_dir = NULL, q_value = 0.1,
                           universe = NULL) {
    sets <- read_gene_sets(gene_sets)
    genes <- unique(significant$gene_id[!is.na(significant$gene_id)])
    if (is.null(universe)) universe <- unlist(sets, use.names = FALSE)
    universe <- unique(universe)
    rows <- lapply(names(sets), function(term) {
        members <- intersect(sets[[term]], universe)
        hits <- intersect(genes, members)
        data.frame(term = term, overlap = length(hits), gene_set_size = length(members),
                   input_size = length(intersect(genes, universe)), p_value =
                       if (length(hits)) stats::phyper(length(hits) - 1L, length(members),
                           length(universe) - length(members), length(intersect(genes, universe)),
                           lower.tail = FALSE) else 1,
                   genes = paste(hits, collapse = ";"))
    })
    result <- if (length(rows)) do.call(rbind, rows) else data.frame()
    if (nrow(result)) {
        result$q_value <- stats::p.adjust(result$p_value, method = "BH")
        result <- result[order(result$q_value, result$p_value), , drop = FALSE]
    }
    if (!is.null(output_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
        utils::write.csv(result, file.path(output_dir, "GMT.qval.csv"), row.names = FALSE)
        utils::write.csv(result[result$q_value <= q_value, , drop = FALSE],
                         file.path(output_dir, "GMT.significant.csv"), row.names = FALSE)
        writeLines("Over-representation uses the supplied GMT gene sets and the supplied/default gene universe. This is not an online GO/KEGG annotation lookup.",
                   file.path(output_dir, "METHODS.txt"))
    }
    result
}
