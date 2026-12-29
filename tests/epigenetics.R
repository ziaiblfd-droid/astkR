library(astkR)
local({
    internal <- function(n) getFromNamespace(n, "astkR")
    runs <- data.frame(start = c(1, 3, 9), end = c(3, 5, 10), value = c(-1, 2, 0))
    a <- c(0, 1, 2, 5, 9, 10)
    b <- c(1, 3, 4, 9, 10, 11)
    stopifnot(identical(internal("epi_max")(runs, a, b), c(NA, -1, 2, NA, 0, NA)),
              all(is.na(internal("epi_max")(runs[FALSE, ], a, b))))
    ids <- paste0("g;SE:chr1:120-200:220-300:", c("+", "-"))
    sites <- internal("epi_sites")(ids, 10L, 20L)
    stopifnot(all(sites$start == c(110, 179, 210, 279, 279, 210, 179, 110)),
              all(sites$end - sites$start == 30))
    af <- internal("epi_sites")("g;AF:chr1:50:120-300:150:220-300:+", 10, 20)
    stopifnot(af$start[1] == 29, af$site[1] == "A1_pse_3SS")
    d <- internal("epi_wide")(sites, matrix(1:8, ncol = 1L), rev(ids), "SE", TRUE)
    stopifnot(identical(d$event_id, rev(ids)), identical(d$A2_3SS_0, c(6L, 2L)))
    png <- tempfile(fileext = ".png")
    on.exit(unlink(png))
    d[1L, -1L] <- 1
    p <- plot_epigenetics(d[1L, ], png)
    stopifnot(file.size(png) > 0, all(p$signal == 1))
    d[1L, -1L] <- NA_real_
    stopifnot(inherits(try(plot_epigenetics(d[1L, ], png), silent = TRUE), "try-error"))
    p <- plot_epigenetics(list(high = d[1L, ], low = d[2L, ]), png)
    stopifnot(all(is.na(p$high)), all(p$low == 2:3))
    s <- data.frame(name = c("a", "b"), condition = "ctrl", group = "x", path = c("1", "2"))
    m <- matrix(c(.8, NA, 1, 0), 2, dimnames = list(ids, s$name))
    r <- list(samples = s, events = list(SE = data.frame(event_id = ids), MX = data.frame()),
              psi = list(x = list(SE = m)))
    panels <- internal("epi_panels")
    x <- panels(r, s$name, .2, .8, "fixed")
    stopifnot(is.null(x$MX), x$SE$qc$missing_psi == 1, identical(x$SE$ids$high, ids[1]),
              !length(x$SE$ids$low))
    r$samples$condition[2] <- "case"
    stopifnot(inherits(try(panels(r, s$name, .2, .8, "fixed"), silent = TRUE), "try-error"))
})
