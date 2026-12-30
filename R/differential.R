compare_groups <- function(samples, events, quantified, window_size, min_tpm,
                           empirical, adjust_scope) {
    groups <- unique(samples$group)
    types <- names(events)
    psi <- setNames(vector("list", length(groups)), groups)
    differential <- vector("list", length(groups) * length(types))
    i <- 0L
    for (group in groups) {
        s <- samples[samples$group == group, , drop = FALSE]
        ctrl <- which(s$condition == "ctrl")
        case <- which(s$condition == "case")
        psi[[group]] <- setNames(vector("list", length(types)), types)
        for (type in types) {
            q <- quantified[[type]]
            values <- q$psi[, s$path, drop = FALSE]
            colnames(values) <- s$name
            psi[[group]][[type]] <- values
            e <- events[[type]]
            stats <- empirical_test(values, q$abundance[, s$path, drop = FALSE], ctrl, case,
                                    e$gene_id, as.integer(window_size), min_tpm, empirical,
                                    defer_adjustment = TRUE)
            i <- i + 1L
            differential[[i]] <- data.frame(group = rep(group, nrow(e)), event_type = rep(type, nrow(e)),
                                            event_id = e$event_id, gene_id = e$gene_id, stats)
        }
    }
    d <- do.call(rbind, differential)
    d$p_value <- adjust_events(d, adjust_scope)
    list(psi = psi, differential = d)
}

empirical_test <- function(psi, abundance, ctrl, case, genes, window_size, min_tpm,
                           empirical = "astk", defer_adjustment = FALSE) {
    log_tpm <- log10(abundance)
    avg_ctrl <- rowMeans(log_tpm[, ctrl, drop = FALSE])
    avg_case <- rowMeans(log_tpm[, case, drop = FALSE])
    average <- (avg_ctrl + avg_case) * 0.5
    effect <- rowMeans(psi[, case, drop = FALSE]) - rowMeans(psi[, ctrl, drop = FALSE])
    good <- is.finite(effect) & is.finite(average) & avg_ctrl >= log10(min_tpm) & avg_case >= log10(min_tpm)
    raw <- adjusted <- rep(NA_real_, length(effect))
    reference_n <- integer(length(effect))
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
        reference_n[idx] <- width
        raw[idx] <- vapply(seq_along(start), function(i) {
            k <- seq.int(start[i], length.out = width)
            if (empirical == "finite")
                return((1 + sum(dist[k, 2L] >= magnitude[i])) / (width + 1))
            # Historical right-continuous ECDF and half-tail convention.
            0.5 * mean(dist[k, 2L] > magnitude[i])
        }, numeric(1))
        if (!defer_adjustment) {
            for (i in split(idx, genes[idx])) adjusted[i] <- stats::p.adjust(raw[i], method = "BH")
        }
    }
    data.frame(mean_ctrl = rowMeans(psi[, ctrl, drop = FALSE]),
               mean_case = rowMeans(psi[, case, drop = FALSE]), dpsi = effect,
               p_raw = raw, p_value = adjusted, tested = good, reference_n = reference_n)
}

adjust_events <- function(d, scope) {
    idx <- which(d$tested & is.finite(d$p_raw))
    p <- rep(NA_real_, nrow(d))
    if (scope == "none") {
        p[idx] <- d$p_raw[idx]
    } else if (length(idx)) {
        for (g in split(idx, d$group[idx])) {
            if (scope == "comparison") {
                p[g] <- stats::p.adjust(d$p_raw[g], method = "BH")
            } else for (t in split(g, d$event_type[g])) {
                sets <- if (scope == "gene") split(t, d$gene_id[t]) else list(t)
                for (i in sets) p[i] <- stats::p.adjust(d$p_raw[i], method = "BH")
            }
        }
    }
    p
}

selected_events <- function(d, p_value, abs_dpsi) {
    keep <- d$tested & is.finite(d$p_value) & d$p_value < p_value & is.finite(d$dpsi)
    if (abs_dpsi > 0) keep <- keep & abs(d$dpsi) > abs_dpsi
    d[keep, , drop = FALSE]
}
