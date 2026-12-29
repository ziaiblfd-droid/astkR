library(astkR)
local({
    set.seed(43)
    ids <- paste0(rep(1:40, each = 2), ";SE:chr1:120-200:220-", 301:380, ":+")
    d <- data.frame(event_id = ids, a = c(rep(1, 40), rep(-1, 40)), b = rnorm(80))
    d$b[3] <- NA_real_
    e <- merge_splice_features(list(ss = d[1:2], gcc = d[80:1, c(1, 3)]))
    stopifnot(identical(e$gcc_b, d$b),
        inherits(try(merge_splice_features(list(a = d, b = d[-1, ])), silent = TRUE), "try-error"),
        inherits(try(merge_splice_features(list(a = transform(d, psi = 1))), silent = TRUE), "try-error"))
    for (method in c("RF", "KNN", "SVM")) {
        pkg <- switch(method, RF = "randomForest", KNN = "FNN", SVM = "e1071")
        if (!requireNamespace(pkg, quietly = TRUE)) next
        f <- function(grid = NULL) splice_classifier(d[1:40, ], d[41:80, c(1,3,2)],
                            algorithm = method, folds = 4L, grid = grid)
        before <- .Random.seed
        z <- f()
        stopifnot(identical(before, .Random.seed), z$summary$mean_auc > .9,
            all(vapply(split(z$predictions$fold, z$predictions$gene),
                function(x) length(unique(x)) == 1L, logical(1))),
            identical(z$predictions, f()$predictions),
            inherits(try(splice_classifier(d, d, algorithm = method), silent = TRUE), "try-error"))
        grid <- switch(method, RF = data.frame(ntree = c(11, 21)),
                       SVM = data.frame(cost = c(.5, 2)), KNN = data.frame(k = c(3, 5)))
        opt <- f(grid)$tuning
        stopifnot(nrow(opt) == 8L, all(is.finite(opt$inner_auc)), sum(opt$selected) == 4L)
    }
})
