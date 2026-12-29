empirical_test <- function(psi, abundance, ctrl, case, genes, window_size, min_tpm) {
    log_tpm <- log10(abundance)
    avg_ctrl <- rowMeans(log_tpm[, ctrl, drop = FALSE])
    avg_case <- rowMeans(log_tpm[, case, drop = FALSE])
    average <- (avg_ctrl + avg_case) * 0.5
    effect <- rowMeans(psi[, case, drop = FALSE]) - rowMeans(psi[, ctrl, drop = FALSE])
    good <- is.finite(effect) & is.finite(average) & avg_ctrl >= log10(min_tpm) & avg_case >= log10(min_tpm)
    raw <- adjusted <- rep(NA_real_, length(effect))
    idx <- which(good)
    if (length(idx)) {
        null <- function(condition) {
            pairs <- utils::combn(condition, 2L)
            left <- pairs[1L, ]; right <- pairs[2L, ]
            cbind(abundance = as.vector((log_tpm[idx, left, drop = FALSE] +
                                         log_tpm[idx, right, drop = FALSE]) * 0.5),
                  dpsi = as.vector(abs(psi[idx, right, drop = FALSE] - psi[idx, left, drop = FALSE])))
        }
        dist <- rbind(null(ctrl), null(case))
        # Use a stable order for ties and a full, bounded window at the edges.
        dist <- dist[order(dist[, 1L], method = "radix"), , drop = FALSE]
        x <- dist[, 1L]
        right <- pmin(length(x), findInterval(average[idx], x) + 1L)
        left <- pmax(1L, right - 1L)
        nearest <- ifelse(abs(x[right] - average[idx]) < abs(x[left] - average[idx]), right, left)
        nearest <- match(x[nearest], x)
        width <- min(window_size, length(x))
        start <- pmax(1L, pmin(nearest - width %/% 2L, length(x) - width + 1L))
        magnitude <- abs(effect[idx])
        raw[idx] <- vapply(seq_along(start), function(i) {
            k <- seq.int(start[i], length.out = width)
            # Match the upstream right-continuous ECDF and its half-tail convention.
            0.5 * mean(dist[k, 2L] > magnitude[i])
        }, numeric(1))
        for (i in split(idx, genes[idx])) adjusted[i] <- stats::p.adjust(raw[i], method = "BH")
    }
    data.frame(mean_ctrl = rowMeans(psi[, ctrl, drop = FALSE]),
               mean_case = rowMeans(psi[, case, drop = FALSE]), dpsi = effect,
               p_raw = raw, p_value = adjusted, tested = good)
}
