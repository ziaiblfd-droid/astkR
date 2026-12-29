plot_epigenetics <- function(signals, file) {
    if (is.data.frame(signals)) signals <- list(signal = signals)
    if (!is.list(signals) || !length(signals) || length(signals) > 2L)
        stop("Supply one or two signal data frames.", call. = FALSE)
    if (is.null(names(signals))) names(signals) <- paste0("group", seq_along(signals))
    if (anyNA(names(signals)) || any(!nzchar(names(signals))) || anyDuplicated(names(signals)))
        stop("Supply distinct group labels.", call. = FALSE)
    cols <- names(signals[[1L]])[-1L]
    for (d in signals) {
        if (!is.data.frame(d) || !nrow(d) || !length(cols) ||
            !identical(names(d), c("event_id", cols)) || !all(vapply(d[-1L], is.numeric, logical(1))))
            stop("Expected nonempty event_id tables with matching numeric columns.", call. = FALSE)
    }
    sites <- sub("_[0-9]+$", "", cols)
    at <- split(seq_along(cols), factor(sites, levels = unique(sites)))
    expected <- unlist(lapply(names(at), function(site)
        paste0(site, "_", seq_along(at[[site]]) - 1L)), use.names = FALSE)
    if (length(unique(lengths(at))) != 1L || !identical(cols, expected))
        stop("Inconsistent splice-site bins.", call. = FALSE)
    values <- lapply(signals, function(d) as.matrix(d[-1L]))
    limits <- vapply(values, function(x)
        stats::quantile(x[is.finite(x)], c(.01, .98), names = FALSE), numeric(2))
    if (!any(is.finite(limits))) stop("All signals are missing.", call. = FALSE)
    z <- range(limits, finite = TRUE)
    if (diff(z) == 0) z <- range(unlist(values), finite = TRUE)
    if (diff(z) == 0) z <- z + c(-.5, .5)
    profiles <- lapply(values, colMeans, na.rm = TRUE)
    palette <- grDevices::colorRampPalette(c("#A50026", "#D73027", "#F46D43", "#FDAE61",
        "#FEE090", "#FFFFBF", "#E0F3F8", "#ABD9E9", "#74ADD1", "#4575B4", "#313695"))(256)
    line_colors <- c("#1F77B4", "#FF7F0E")
    n <- length(at)
    k <- length(values)
    feature_png(file, function() {
        panels <- matrix(seq_len((k + 1L) * n), nrow = k + 1L, byrow = TRUE)
        graphics::layout(cbind(panels, c(max(panels) + 2L, rep(max(panels) + 1L, k))),
                         widths = c(1.24, rep(1, n - 1L), .38),
                         heights = c(1.1, rep(3, k)))
        # layout() shrinks text automatically for multi-panel figures.
        graphics::par(cex = 1.25)
        lim <- range(unlist(profiles), finite = TRUE)
        for (j in seq_along(at)) {
            ix <- at[[j]]
            graphics::par(mar = c(.45, if (j == 1L) 3.9 else .25, .55, .25),
                          mgp = c(1, .4, 0), tcl = -.22)
            m <- do.call(cbind, lapply(profiles, `[`, ix))
            graphics::plot(seq_along(ix), m[, 1L], type = "n", axes = FALSE,
                           ylim = lim, xlab = "", ylab = "")
            graphics::box()
            if (j == 1L) graphics::axis(2, las = 1, cex.axis = 1, at = pretty(lim, n = 3))
            for (i in seq_len(k)) {
                graphics::lines(seq_along(ix), m[, i], col = line_colors[i], lwd = 1.7,
                                type = if (length(ix) == 1L) "p" else "l")
            }
        }
        for (i in seq_len(k)) for (j in seq_along(at)) {
            m <- values[[i]][, at[[j]], drop = FALSE]
            m <- m[order(rowMeans(m, na.rm = TRUE), decreasing = TRUE), , drop = FALSE]
            # Average clipped signal over display rows to avoid aliasing very tall matrices.
            m[] <- pmax(z[1L], pmin(z[2L], m))
            smooth <- nrow(m) >= 1000L
            if (smooth) {
                g <- floor((seq_len(nrow(m)) - 1L) * 460L / nrow(m))
                m <- rowsum(m, g, na.rm = TRUE) / rowsum(1L * is.finite(m), g)
            }
            color <- matrix(palette[1L + round(255 * (m - z[1L]) / diff(z))], nrow(m))
            color[is.na(color)] <- "#D9D9D9"
            graphics::par(mar = c(1.8, if (j == 1L) 3.9 else .25, .3, .25),
                          mgp = c(1, .4, 0), tcl = -.22, xaxs = "i", yaxs = "i")
            graphics::plot.new()
            graphics::plot.window(c(0, 1), c(0, 1))
            graphics::rasterImage(color, 0, 0, 1, 1, interpolate = smooth)
            graphics::box()
            graphics::axis(1, .5, sub("^A[0-9]+_", "", names(at)[j]), cex.axis = .85)
        }
        graphics::par(mar = c(1.8, .7, .3, 3.45), mgp = c(1, .4, 0), tcl = -.22)
        graphics::plot.new()
        graphics::plot.window(c(0, 1), z, xaxs = "i", yaxs = "i")
        graphics::rasterImage(matrix(rev(palette), ncol = 1), 0, z[1L], 1, z[2L])
        graphics::axis(4, las = 1, cex.axis = 1, at = pretty(z, n = 8))
        graphics::box()
        graphics::par(mar = rep(0, 4))
        graphics::plot.new()
        graphics::legend("center", legend = names(values), bty = "n", lwd = 1.7,
                         col = line_colors[seq_len(k)], cex = .76)
    }, width = max(1200L, 450L * n + 300L), height = 1200L)
    invisible(data.frame(feature = cols, do.call(cbind, profiles), check.names = FALSE))
}
