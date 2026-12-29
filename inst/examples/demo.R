# Synthetic cassette exon, four artificial samples. No downloads.
local({
    path <- tempfile("astkr-demo-")
    dir.create(path)
    gtf <- file.path(path, "demo.gtf")
    writeLines(sprintf('chr1\tdemo\texon\t%d\t%d\t.\t+\t.\tgene_id "g"; transcript_id "%s";',
                       c(100,200,300,100,300), c(120,220,330,120,330),
                       c("inc","inc","inc","skip","skip")), gtf)
    samples <- data.frame(group = "demo", condition = rep(c("ctrl","case"), each = 2),
                          cohort = rep(c("CTL","KO"), each = 2), replicate = rep(1:2, 2),
                          name = c("CTL_1","CTL_2","KO_1","KO_2"),
                          path = file.path(path, paste0(1:4, ".sf")))
    inc <- c(20, 30, 70, 80)
    for (i in 1:4) {
        tab <- data.frame(Name = c("inc","skip"), TPM = c(inc[i], 100 - inc[i]))
        write.table(tab, samples$path[i], sep = "\t", quote = FALSE, row.names = FALSE)
    }
    r <- astkR::run_astk(samples, gtf, event_type = "SE", psi_policy = "strict")
    stopifnot(nrow(r$differential) == 1L, abs(r$differential$dpsi - .5) < 1e-8)
    print(r$differential[c("mean_ctrl","mean_case","dpsi")])
})
