ml_table <- function(x) {
    if (is.character(x) && length(x) == 1L)
        x <- utils::read.csv(input_file(x, "Features"), check.names = FALSE)
    if (!is.data.frame(x) || !nrow(x) || ncol(x) < 2L || names(x)[1L] != "event_id" ||
        anyDuplicated(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) ||
        anyNA(x$event_id) || anyDuplicated(x$event_id) || any(!nzchar(x$event_id)))
        stop("Expected a nonempty table with unique event_id first and named features.", call. = FALSE)
    x <- as.data.frame(x)
    x$event_id <- as.character(x$event_id)
    for (j in seq.int(2L, ncol(x))) {
        if (all(is.na(x[[j]]))) x[[j]] <- rep(NA_real_, nrow(x))
        if (!is.numeric(x[[j]]) ||
            grepl("(^|[_.])(d?psi|label|class|target|p_value|significant|subset)([_.]|$)",
                  names(x)[j], ignore.case = TRUE))
            stop("Use numeric predictors only; exclude labels and PSI: ", names(x)[j], call. = FALSE)
    }
    x
}

merge_splice_features <- function(tables) {
    if (!is.list(tables) || !length(tables) || is.null(names(tables)) ||
        anyDuplicated(names(tables)) || any(!nzchar(names(tables))) || anyNA(names(tables)))
        stop("Supply a named list of feature tables.", call. = FALSE)
    out <- NULL
    for (tag in names(tables)) {
        d <- ml_table(tables[[tag]])
        if (is.null(out)) out <- d[1L]
        if (!setequal(out$event_id, d$event_id))
            stop("Event sets differ for block: ", tag, call. = FALSE)
        cols <- paste(tag, names(d)[-1L], sep = "_")
        if (any(cols %in% names(out))) stop("Duplicate feature name.", call. = FALSE)
        out[cols] <- d[match(out$event_id, d$event_id), -1L, drop = FALSE]
    }
    out
}

ml_folds <- function(gene, y, k) {
    if (any(vapply(split(gene, y), function(g) length(unique(g)), integer(1)) < k))
        stop("Too few distinct genes in each class for these folds.", call. = FALSE)
    # Spread mixed-label genes across folds first, then fill gaps with single-class genes.
    counts <- table(gene, factor(y, levels = 0:1))
    group <- (counts[, 1] > 0) + 2L * (counts[, 2] > 0)
    assigned <- integer(nrow(counts))
    order_k <- sample.int(k)
    for (s in c(3L, 1L, 2L)) {
        ix <- which(group == s)
        if (!length(ix)) next
        ix <- ix[sample.int(length(ix))]
        ix <- ix[order(rowSums(counts)[ix], decreasing = TRUE)]
        assigned[ix] <- rep(order_k, length.out = length(ix))
        if (s == 3L) order_k <- order_k[(seq_len(k) - 1L + length(ix)) %% k + 1L]
    }
    assigned[match(gene, rownames(counts))]
}

ml_fit <- function(x, y, algorithm, params, balance) {
    if (balance) {
        n <- min(table(y))
        take <- unlist(lapply(split(seq_along(y), y), function(i) i[sample.int(length(i), n)]))
        x <- x[take, , drop = FALSE]
        y <- y[take]
    }
    med <- apply(x, 2L, stats::median, na.rm = TRUE)
    for (j in seq_len(ncol(x))) x[is.na(x[, j]), j] <- med[j]
    sd <- apply(x, 2L, stats::sd)
    keep <- which(is.finite(sd) & sd > 0)
    if (!length(keep)) stop("No variable training predictors.", call. = FALSE)
    x <- scale(x[, keep, drop = FALSE])
    target <- factor(y, levels = 0:1, labels = c("low", "high"))
    model <- switch(algorithm,
        RF = randomForest::randomForest(x, target, ntree = params$ntree,
            mtry = if (is.null(params$mtry)) max(1, floor(sqrt(ncol(x)))) else
                min(params$mtry, ncol(x)), nodesize = params$nodesize),
        SVM = e1071::svm(x, target, kernel = "radial", scale = FALSE, cost = params$cost,
                         gamma = if (is.null(params$gamma)) 1 / ncol(x) else params$gamma),
        KNN = {
            if (params$k > nrow(x)) stop("k exceeds training size.", call. = FALSE)
            list(x = x, y = y, k = params$k)
        })
    list(model = model, algorithm = algorithm, med = med[keep], center = attr(x, "scaled:center"),
         scale = attr(x, "scaled:scale"), n = length(y))
}

ml_score <- function(fit, x) {
    x <- x[, names(fit$med), drop = FALSE]
    for (j in seq_len(ncol(x))) x[is.na(x[, j]), j] <- fit$med[j]
    x <- scale(x, fit$center, fit$scale)
    m <- fit$model
    switch(fit$algorithm,
        RF = stats::predict(m, x, type = "prob")[, "high"],
        KNN = {
            idx <- FNN::get.knnx(m$x, x, k = m$k)$nn.index
            rowMeans(matrix(m$y[idx], nrow = nrow(x)))
        },
        SVM = {
            dv <- attr(stats::predict(m, x, decision.values = TRUE), "decision.values")
            # libsvm's positive margin denotes the first class in the pair.
            if (!colnames(dv)[1L] %in% c("high/low", "low/high")) stop("Unexpected SVM labels.")
            stats::plogis(if (colnames(dv)[1L] == "high/low") dv[, 1] else -dv[, 1])
        })
}

ml_auc <- function(y, score) {
    n <- sum(y)
    (sum(rank(score)[y == 1L]) - n * (n + 1) / 2) / (n * (length(y) - n))
}

ml_metrics <- function(y, score) {
    pred <- score >= .5
    tp <- sum(y == 1 & pred)
    tn <- sum(y == 0 & !pred)
    fp <- sum(y == 0 & pred)
    fn <- sum(y == 1 & !pred)
    denom <- sqrt(prod(c(tp + fp, tp + fn, tn + fp, tn + fn)))
    data.frame(tp, fn, fp, tn, accuracy = (tp + tn) / length(y),
               balanced_accuracy = (tp / (tp + fn) + tn / (tn + fp)) / 2,
               recall = tp / (tp + fn), precision = if (tp + fp) tp / (tp + fp) else NA_real_,
               f1 = 2 * tp / (2 * tp + fp + fn),
               mcc = if (denom) (tp * tn - fp * fn) / denom else NA_real_,
               auc = ml_auc(y, score))
}

ml_grid <- function(algorithm, grid) {
    defaults <- switch(algorithm, RF = list(ntree = 65L, nodesize = 5L),
                       KNN = list(k = 5L), SVM = list(cost = 1))
    allowed <- c(names(defaults), switch(algorithm, RF = "mtry", SVM = "gamma"))
    if (!is.null(grid)) {
        if (!is.data.frame(grid) || !nrow(grid) || !ncol(grid) ||
            anyDuplicated(names(grid)) || !all(names(grid) %in% allowed))
            stop("Invalid parameter grid.", call. = FALSE)
        for (v in grid) if (!is.numeric(v) || any(!is.finite(v) | v <= 0) ||
            (algorithm != "SVM" && any(v != floor(v)))) stop("Invalid grid values.", call. = FALSE)
        defaults[names(grid)] <- grid
    }
    unique(as.data.frame(defaults))
}

splice_classifier <- function(high, low, output_dir = NULL, algorithm = c("RF", "SVM", "KNN"),
                              folds = 5L, grid = NULL, inner_folds = 3L, balance = TRUE,
                              permutations = 1L, seed = 42L) {
    algorithm <- match.arg(algorithm)
    pkg <- switch(algorithm, RF = "randomForest", SVM = "e1071", KNN = "FNN")
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " for ", algorithm, call. = FALSE)
    for (v in list(folds, inner_folds, permutations, seed)) {
        if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0 ||
            v > 1e8 || v != floor(v)) stop("Invalid integer parameter.", call. = FALSE)
    }
    if (folds < 2 || inner_folds < 2 || !is.logical(balance) || length(balance) != 1L || is.na(balance))
        stop("Require at least two folds and a logical balance flag.", call. = FALSE)
    if (!is.null(output_dir) && file.exists(output_dir)) stop("Use a new output directory.", call. = FALSE)
    params <- ml_grid(algorithm, grid)
    high <- ml_table(high)
    low <- ml_table(low)
    if (!setequal(names(high), names(low))) stop("Different predictor sets.", call. = FALSE)
    data <- rbind(high, low[names(high)])
    id <- data$event_id
    gene <- sub(";.*$", "", id)
    if (anyDuplicated(id) || any(!grepl("^[^;]+;(A3|A5|SE|AF|AL|MX|RI):", id)) ||
        length(unique(sub(":.*$", "", sub("^[^;]+;", "", id)))) != 1L)
        stop("Use disjoint event IDs of one type with gene prefixes.", call. = FALSE)
    y <- as.integer(seq_along(id) <= nrow(high))
    x <- as.matrix(data[-1L])
    x[!is.finite(x)] <- NA_real_
    old <- if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) .GlobalEnv$.Random.seed
    on.exit(if (is.null(old)) rm(".Random.seed", envir = .GlobalEnv) else
        assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
    fold <- ml_folds(gene, y, folds)
    score <- rep(NA_real_, length(y))
    metrics <- tuning <- vector("list", folds)
    imp <- matrix(0, folds, ncol(x), dimnames = list(NULL, colnames(x)))
    fit_on <- function(idx, j, random_seed) {
        set.seed(random_seed)
        ml_fit(x[idx, , drop = FALSE], y[idx], algorithm, as.list(params[j, , drop = FALSE]), balance)
    }
    for (i in seq_len(folds)) {
        train <- which(fold != i)
        test <- which(fold == i)
        set.seed(seed + i)
        auc <- NA_real_
        best <- 1L
        if (nrow(params) > 1L) {
            inner <- ml_folds(gene[train], y[train], inner_folds)
            auc <- vapply(seq_len(nrow(params)), function(j) {
                mean(vapply(seq_len(inner_folds), function(b) {
                    f <- fit_on(train[inner != b], j, seed + i + b)
                    idx <- train[inner == b]
                    ml_auc(y[idx], ml_score(f, x[idx, , drop = FALSE]))
                }, numeric(1)))
            }, numeric(1))
            best <- which.max(auc)
        }
        tuning[[i]] <- data.frame(fold = i, params, inner_auc = auc,
                                  selected = seq_len(nrow(params)) == best)
        fit <- fit_on(train, best, seed + i)
        xt <- x[test, , drop = FALSE]
        score[test] <- ml_score(fit, xt)
        stopifnot(all(is.finite(score[test])), !any(gene[test] %in% gene[train]))
        m <- ml_metrics(y[test], score[test])
        metrics[[i]] <- data.frame(fold = i, trained = fit$n, tested = length(test),
                                    predictors = length(fit$med), m)
        if (permutations) for (j in names(fit$med)) {
            imp[i, j] <- m$auc - mean(replicate(permutations, {
                shuffled <- xt
                shuffled[, j] <- sample(xt[, j])
                ml_auc(y[test], ml_score(fit, shuffled))
            }))
        }
    }
    metrics <- do.call(rbind, metrics)
    importance <- data.frame(feature = colnames(x), missing = colSums(is.na(x)),
        auc_drop = if (permutations) colMeans(imp) else NA_real_,
        fold_sd = if (permutations) apply(imp, 2, stats::sd) else NA_real_, row.names = NULL)
    importance <- importance[order(-importance$auc_drop), ]
    predictions <- data.frame(event_id = id, gene, fold, observed = y, score,
                              predicted = as.integer(score >= .5))
    summary <- data.frame(algorithm, high = nrow(high), low = nrow(low), genes = length(unique(gene)),
                          features = ncol(x), folds, balance, seed, permutations,
                          mean_auc = mean(metrics$auc), mean_accuracy = mean(metrics$accuracy),
                          mean_balanced_accuracy = mean(metrics$balanced_accuracy),
                          pooled_auc = ml_auc(y, score))
    out <- list(summary = summary, metrics = metrics, tuning = do.call(rbind, tuning),
                predictions = predictions, importance = importance)
    if (!is.null(output_dir)) {
        if (!dir.create(output_dir, recursive = TRUE)) stop("Cannot create output directory.")
        for (name in names(out)) epi_write(out[[name]], file.path(output_dir, paste0(name, ".csv")))
        ml_plots(out, output_dir)
    }
    invisible(out)
}

ml_plots <- function(out, path) {
    pred <- out$predictions
    roc <- function(d) {
        d <- d[order(-d$score), ]
        end <- !duplicated(d$score, fromLast = TRUE)
        y <- d$observed
        cbind(fpr = c(0, cumsum(1 - y)[end] / sum(1 - y)),
              tpr = c(0, cumsum(y)[end] / sum(y)))
    }
    feature_png(file.path(path, "ROC.png"), function() {
        graphics::plot(0:1, 0:1, type = "n", xlab = "False positive rate", ylab = "True positive rate",
                       main = paste(out$summary$algorithm, " |  Gene-grouped cross-validation"),
                       las = 1, xaxs = "i", yaxs = "i")
        graphics::abline(0, 1, lty = 2, col = "#888888")
        for (d in split(pred, pred$fold)) graphics::lines(roc(d), col = "#86B7BF", lwd = 1.4)
        graphics::lines(roc(pred), col = "#074B6C", lwd = 3)
        graphics::legend("bottomright", bty = "n", col = c("#074B6C", "#86B7BF"), lwd = c(3, 1.4),
            legend = c(sprintf("Pooled AUC: %.3f", out$summary$pooled_auc),
                       sprintf("Mean fold AUC: %.3f", out$summary$mean_auc)))
    }, 850, 850)
    if (!out$summary$permutations) return(invisible(NULL))
    d <- utils::head(out$importance, 20L)
    feature_png(file.path(path, "importance.png"), function() {
        graphics::par(mar = c(4.5, 1 + max(graphics::strwidth(d$feature, "inches", cex = .8)) /
            graphics::par("csi"), 3, 2))
        v <- rev(d$auc_drop)
        lim <- range(0, v)
        if (!diff(lim)) lim <- c(-.01, .01)
        graphics::barplot(v, names.arg = rev(d$feature), horiz = TRUE, las = 1, cex.names = .8,
            border = NA, col = ifelse(v >= 0, "#197C80", "#D67847"), xlim = lim,
            main = paste(out$summary$algorithm, " |  Permutation importance"),
            xlab = "Mean decrease in held-out AUC")
        graphics::abline(v = 0, col = "#333333")
    }, 1350, 880)
}
