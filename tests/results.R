library(astkR)

local({
    root <- tempfile("astkr-results-")
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE))
    path <- function(...) file.path(root, ...)
    fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
    fixture <- function(x, method) {
        astkR:::empirical_test(matrix(x, 1), matrix(10, 1, 4), 1:2, 3:4, "g", 1001, 0, method)
    }
    # Both within-condition differences equal the observed effect, exactly in binary.
    tied <- c(0, .25, .25, .5)
    stopifnot(fixture(tied, "finite")$p_raw == 1,
              fixture(tied, "astk")$p_raw == 0,
              fixture(c(0, .25, .25, .25), "finite")$p_raw == 2 / 3,
              fixture(c(0, .25, .25, .25), "astk")$p_raw == .25,
              fixture(rep(0, 4), "finite")$p_raw == 1)
    d <- data.frame(group = c(rep("a", 5), "b"), event_type = c("SE","SE","SE","RI","RI","RI"),
                    gene_id = c("g","g","h","g","g","g"), tested = c(TRUE,TRUE,TRUE,TRUE,FALSE,TRUE),
                    p_raw = c(.01,.04,.03,.4,.001,.02))
    check <- function(scope, expected) {
        stopifnot(isTRUE(all.equal(astkR:::adjust_events(d, scope), c(expected, NA, .02))))
    }
    check("gene", c(.02,.04,.03,.4))
    check("event_type", c(.03,.04,.04,.4))
    check("comparison", c(.04,.16/3,.16/3,.4))
    check("none", c(.01,.04,.03,.4))
    gtf <- path("mini.gtf")
    writeLines(sprintf('chr1\ttest\texon\t%d\t%d\t.\t+\t.\tgene_id "g"; transcript_id "%s";',
                       c(100,200,300,100,300), c(120,220,330,120,330),
                       c("inc","inc","inc","skip","skip")), gtf)
    s <- data.frame(group = "A<B & C", condition = rep(c("ctrl", "case"), each = 2),
                    replicate = rep(1:2, 2), name = paste0("S", 1:4), path = path(paste0(1:4, ".sf")))
    for (i in 1:4) {
        inc <- c(10, 15, 80, 90)[i]
        writeLines(c("Name\tTPM", paste("inc", inc, sep = "\t"),
                     paste("skip", 100-inc, sep = "\t")), s$path[i])
    }
    qc <- check_astk_inputs(s, gtf)
    stopifnot(all(qc$match_rate == 1), all(qc$total_tpm == 100),
              fails(run_astk(s, gtf, empirical = "unknown")),
              fails(run_astk(s, gtf, adjust_scope = "experiment")))
    out <- path("first")
    r <- run_astk(s, gtf, out, "SE", empirical = "finite", psi_policy = "strict",
                  adjust_scope = "comparison")
    log <- read.csv(path("first", "stages.csv"))
    stopifnot(identical(r$input_qc, qc), r$differential$reference_n == 2,
              r$differential$p_value == 1/3, !nrow(r$significant),
              tail(log$status, 1) == "completed", all(table(log$stage) == 2),
              file.exists(path("first", "parameters.json")),
              any(grepl("A&lt;B &amp; C", readLines(path("first", "report.html")), fixed = TRUE)))
    writeLines(c("Name\tTPM", "inc\t0"), s$path[1])
    partial <- suppressWarnings(check_astk_inputs(s, gtf))
    stopifnot(partial$match_rate[1] == .5, partial$zero_tpm[1] == 1)
    writeLines(c("Name\tTPM", "bad\t1"), s$path[1])
    stopifnot(fails(run_astk(s, gtf, path("bad"))),
              tail(read.csv(path("bad", "stages.csv"))$status, 1) == "failed")
    unlink(c(s$path, gtf))
    saved <- path("first", "result.rds")
    x <- refilter_astk(saved, p_value = .4, adjust_scope = "none", output_dir = path("second"))
    stopifnot(nrow(x$significant) == 1L, identical(x$psi, r$psi),
              identical(readRDS(saved), r), !dir.exists(path("second", "tpm")),
              fails(refilter_astk(saved, p_value = -1)), fails(plot_astk(saved, out)),
              fails(refilter_astk(saved, output_dir = out)),
              file.exists(astk_report(x, path("report"))))
    for (fmt in c("pdf", if (capabilities("cairo")) "svg", if (capabilities("tiff")) "tiff")) {
        images <- plot_astk(x, path(fmt), fmt, dpi = 80)
        files <- list.files(images, paste0("[.]", fmt, "$"), recursive = TRUE, full.names = TRUE)
        stopifnot(length(files) == 5L, all(file.size(files) > 100))
    }
    old <- r
    old$parameters$adjust_scope <- old$parameters$empirical <- old$input_qc <- NULL
    stopifnot(refilter_astk(old)$parameters$adjust_scope == "gene",
              file.exists(astk_report(old, path("legacy"))))
})
