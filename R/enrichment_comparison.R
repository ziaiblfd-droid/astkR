alternative_lengths <- function(ids) {
    sites <- parse_splice_ids(unique(ids))
    if (!nrow(sites)) return(integer())
    first <- vapply(astk_alt_sites, `[`, numeric(1), 1L)
    second <- vapply(astk_alt_sites, `[`, numeric(1), 2L)
    a <- sites$index == first[sites$event_type]
    b <- sites$index == second[sites$event_type]
    lengths <- abs(sites$coordinate[b] - sites$coordinate[a]) + 1L
    lengths[match(ids, sites$event_id[a])]
}

length_clusters <- function(bp, length_scheme = "astk") {
    if (length_scheme == "disjoint") {
        return(list(`1-51` = bp >= 1 & bp <= 51, `52-250` = bp >= 52 & bp <= 250,
                    `251-plus` = bp >= 251))
    }
    # Multi-file ASTK lc passes upper + 1 to its half-open selector.
    list(`1-51` = bp >= 1 & bp <= 51, `51-251` = bp >= 51 & bp <= 251,
         `251-1001` = bp >= 251 & bp <= 1001)
}

comparison_plot <- function(terms, bins, path, title) {
    ranked <- terms[order(terms$p.adjust, terms$pvalue), , drop = FALSE]
    ids <- unique(unlist(lapply(bins, function(bin) {
        utils::head(ranked$ID[ranked$Cluster == bin], 8L)
    })))
    d <- ranked[ranked$ID %in% ids, , drop = FALSE]
    feature_png(path, function() {
        if (!nrow(d)) {
            graphics::plot.new()
            graphics::title(title)
            graphics::text(.5, .5, 'No terms to display (see comparison_summary.csv)')
            return()
        }
        labels <- vapply(d$Description[match(ids, d$ID)], function(s) {
            paste(strwrap(s, 48L), collapse = '\n')
        }, character(1))
        graphics::par(mar = c(5, 24, 4, 9))
        x <- seq_along(bins)
        y <- rev(seq_along(ids))
        graphics::plot(NA, xlim = c(.5, length(x) + .5), ylim = c(.5, length(y) + .5),
                       axes = FALSE, xlab = 'Alternative element length (bp)', ylab = '', main = title)
        graphics::abline(h = y, lty = 3, col = '#BBBBBB')
        graphics::axis(1, at = x, labels = bins)
        graphics::axis(2, at = y, labels = labels, las = 1, tick = FALSE, cex.axis = .74)
        pal <- grDevices::colorRampPalette(c('#371EA3', '#46BAC2', '#B3EEBE'))(101)
        limit <- max(d$p.adjust, 1e-12)
        size <- function(n) .65 + 2.5 * sqrt(n / max(d$Count))
        graphics::points(match(d$Cluster, bins), y[match(d$ID, ids)], pch = 19,
                         col = pal[1 + round(100 * d$p.adjust / limit)], cex = size(d$Count))
        n <- unique(round(seq(min(d$Count), max(d$Count), length.out = 3)))
        graphics::legend('topright', inset = c(-.27, 0), xpd = NA, bty = 'n', title = 'BH P',
                         legend = signif(seq(0, limit, length.out = 4), 2), pch = 19,
                         col = pal[c(1, 34, 67, 101)], cex = .85)
        graphics::legend('bottomright', inset = c(-.27, 0), xpd = NA, bty = 'n', title = 'Count',
                         legend = n, pch = 1, pt.cex = size(n), y.intersp = 1.7, cex = .85)
    }, width = 1550, height = max(830, length(ids) * 68 + 200))
}
