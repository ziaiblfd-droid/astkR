library(astkR)

local({
    root <- tempfile("astkr test ")
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE))
    file <- function(name) file.path(root, name)
    exon <- function(gene, tx, strand, coords) {
        sprintf('chr1\ttest\texon\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s";',
                coords[, 1L], coords[, 2L], strand, gene, tx)
    }
    coords <- function(...) matrix(c(...), ncol = 2L, byrow = TRUE)
    gtf <- file("test.gtf.gz")
    con <- gzfile(gtf, "wt")
    writeLines(c(exon("se", "inc", "+", coords(100, 120, 200, 220, 300, 330)),
                 exon("se", "skip", "+", coords(100, 120, 300, 330)),
                 exon("sites", "site_long", "-", coords(500, 550, 600, 630)),
                 exon("sites", "site_short", "-", coords(500, 540, 600, 630)),
                 exon("ri", "retained", "+", coords(800, 950)),
                 exon("ri", "spliced", "+", coords(800, 840, 900, 950))), con)
    close(con)
    events <- generate_events(gtf)
    stopifnot(identical(events$SE$event_id, "se;SE:chr1:120-200:220-300:+"),
              identical(events$A3$event_id, "sites;A3:chr1:550-600:540-600:-"),
              identical(events$RI$event_id, "ri;RI:chr1:800:840-900:950:+"),
              nrow(events$MX) == 0L, nrow(events$A5) == 0L)
    sample <- c("C1", "C2", "K1", "K2", "K3")
    paths <- paste0(sample, ".sf")
    for (i in seq_along(sample)) {
        incl <- c(20, 30, 80, 90, 85)[i]
        writeLines(c("Name\tTPM", paste0("inc\t", incl), paste0("skip\t", 100 - incl),
                     "site_long\t0", "site_short\t0", "retained\t1", "spliced\t1"), file(paths[i]))
    }
    samples <- data.frame(group = "KO vs control", condition = c("ctrl", "ctrl", "case", "case", "case"),
                          name = sample, path = paths, replicate = c(1, 2, 1, 2, 3))
    output <- file("output")
    r <- run_astk(samples, gtf, output, quant_dir = root)
    se <- subset(r$differential, event_type == "SE")
    stopifnot(isTRUE(all.equal(unname(c(r$psi[[1L]]$SE)), c(.2, .3, .8, .9, .85))),
              isTRUE(all.equal(se$dpsi, .6)), se$tested, se$p_value == 0,
              all(r$psi[[1L]]$A3 == 0), !subset(r$differential, event_type == "A3")$tested,
              identical(r$significant$event_id, events$SE$event_id),
              identical(readRDS(file.path(output, "result.rds")), r))
    stopifnot(file.exists(file.path(output, "img", "heatmap", "SE_hm.png")),
              file.exists(file.path(output, "img", "PCA", "SE_pca.png")),
              file.exists(file.path(output, "img", "bar", "KO_vs_control_bar(sig01).png")),
              file.exists(file.path(output, "img", "upset", "significant_gene_upset.png")),
              file.exists(file.path(output, "img", "upset", "significant_gene_intersections.csv")),
              file.exists(file.path(output, "img", "volcano", "KO_vs_control_SE.vol.png")),
              file.exists(file.path(output, "tpm", "transcript_tpm.tsv")),
              file.exists(file.path(output, "dpsi", "KO_vs_control_SE.dpsi")),
              file.exists(file.path(output, "sig01", "psi", "KO_vs_control_SE_c1.sig.psi")),
              file.exists(file.path(output, "sig01", "psi", "KO_vs_control_SE_c2.sig.psi")),
              file.exists(file.path(output, "sig01", "KO_vs_control_SE.sig+.dpsi")),
              file.exists(file.path(output, "sig01", "KO_vs_control_SE.sig-.dpsi")))
    strict <- run_astk(transform(samples, cohort = c("D1", "D1", "D2", "D2", "D2")),
                       gtf, quant_dir = root, psi_policy = "strict")
    stopifnot(all(is.na(strict$psi[[1L]]$A3)), identical(strict$psi[[1L]]$SE, r$psi[[1L]]$SE),
              sum(r$psi_qc$zero_as_zero) == 5L, sum(strict$psi_qc$zero_as_zero) == 0L,
              file.exists(file.path(output, "psi_qc.csv")),
              identical(astkR:::pca_cohorts(strict$samples), c("D1", "D1", "D2", "D2", "D2")),
              identical(astkR:::pca_cohorts(r$samples), r$samples$condition),
              identical(astkR:::pca_cohorts(data.frame(name = c("facial.11.5.Rep1",
                  "facial.12.5.Rep2"))), c("E11.5", "E12.5")))
    bad <- rbind(samples, transform(samples, group = "KO_vs_control"))
    imef <- transform(samples, name = paste0(ifelse(condition == "case", "KO", "CTL"),
                                            "_iMEF2_rep", replicate))
    stopifnot(identical(unname(astkR:::comparison_labels(imef)), c("CTL", "KO")),
              identical(unname(astkR:::comparison_labels(transform(imef,
                  cohort = strict$samples$cohort))), c("D1", "D2")))
    stopifnot(inherits(try(astkR:::prepare_samples(bad, root), silent = TRUE), "try-error"))
    coverage <- matrix(c(0, 2, 1, NA, 1e-5, 2), 2L,
                       dimnames = list(c("inc", "skip"), c("zero", "partial", "tiny")))
    q <- astkR:::calculate_psi(events$SE, coverage, 0, "strict")
    stopifnot(q$psi[1, 1] == 0, is.na(q$psi[1, 2]), q$psi[1, 3] > 0,
              q$qc$incomplete[2L] == 1, all(q$qc$measured_zero == c(1, 0, 0)),
              all(astkR:::calculate_psi(events$SE, coverage, 2, "strict")$qc$below_min_tpm ==
                  c(1, 0, 1)))
    ties <- astkR:::psi_groups(c(a = 0, b = .5, c = .5, d = .5, e = 1, f = NA), .25, .75, "quantile")
    stopifnot(identical(ties$ids, list(high = "e", low = "a")), ties$qc$excluded_ties == 3L,
              ties$qc$missing == 1L,
              all(lengths(astkR:::psi_groups(c(a = NA_real_), .25, .75, "quantile")$ids) == 0L))
    disjoint <- astkR:::length_clusters(c(1, 51, 52, 250, 251, 1001, 1002), "disjoint")
    stopifnot(all(rowSums(do.call(cbind, disjoint)) == 1L),
              all(colSums(do.call(cbind, disjoint)) == c(2, 2, 3)))
    comparison_fixture <- data.frame(group = c("a", "a", "b"), event_type = "SE",
                                     event_id = c("shared", "unique", "shared"))
    stopifnot(identical(astkR:::common_significant_ids(comparison_fixture, "SE", c("a", "b")),
                        "shared"),
              length(astkR:::common_significant_ids(comparison_fixture, "SE", c("a", "c"))) == 0L)
    fasta <- file("test.fa")
    writeLines(c(">chr1", paste(rep("ACGT", 125L), collapse = "")), fasta)
    ri <- list(len = setNames(list(1:3, 2:4, 3:5), c("0", "1", "2")))
    astkR:::compare_splice_sets(ri, ri, c("high", "low"), "RI", file("check"), "RI")
    stopifnot(identical(read.csv(file("check/len_cmp/RI_lencmp.csv"))$element,
                        c("ups_exon", "intron", "dws_exon")))
    sequence_output <- file("sequence_output")
    seqout <- sequence_features(events, fasta, sequence_output,
                                differential = r$significant)
    stopifnot(nrow(seqout) == sum(vapply(events, nrow, integer(1))),
              all(seqout$flank_gc >= 0 & seqout$flank_gc <= 1, na.rm = TRUE),
              file.exists(file.path(sequence_output, "sequence_features_by_type.png")),
              file.exists(file.path(sequence_output, "gcc", "splice_flank_gc.csv")))
    maxent_fixture <- c("g;SE:chr1:20-40:50-70:+", "g;SE:chr1:20-40:50-70:-")
    maxent_file <- file("maxent.fa")
    writeLines(c(">chr1", paste(rep("ACGT", 30L), collapse = "")), maxent_file)
    native_features <- splice_features(maxent_fixture, maxent_file)
    pseudo <- astkR:::parse_splice_ids(c("g;AF:chr1:50:120-300:150:220-300:+",
        "g;AF:chr1:50-120:150:50-220:300:-", "g;AL:chr1:50-120:150:50-220:300:+",
        "g;AL:chr1:50:120-300:150:220-300:-"))
    pseudo <- pseudo[pseudo$width < 0, ]
    windows <- astkR:::splice_regions(pseudo, 150L, 150L, TRUE)
    stopifnot(all(windows$score$start == c(29, 129, 297, 147, 147, 297, 143, 43)),
              all(windows$score$end - windows$score$start == abs(pseudo$width)),
              all(windows$ups$end[pseudo$strand == "+"] == windows$score$start[pseudo$strand == "+"]),
              all(windows$dws$end[pseudo$strand == "-"] == windows$score$start[pseudo$strand == "-"]))
    stopifnot(nrow(native_features$scores) == 8L,
              native_features$exon_flank == 150L, native_features$intron_flank == 150L,
              identical(native_features$lengths$length_bp, rep(c(21L, 11L, 21L), 2L)),
              all(nchar(native_features$scores$sequence) == abs(native_features$scores$width)))
    stopifnot(isTRUE(all.equal(astkR:::maxent_score(
                  c("cagGTAAGT", "ttccaaacgaacttttgtAGgga"), c(9L, 23L)),
                  c(10.86, 2.89), tolerance = .01)))
    psi_output <- file("psi_sequence_output")
    repeated <- r
    repeated$psi[["same samples"]] <- r$psi[[1L]]
    repeated$samples <- rbind(r$samples, transform(r$samples, group = "same samples"))
    repeated$differential <- rbind(r$differential, transform(r$differential, group = "same samples"))
    replay <- file("replay")
    astkR:::plot_results(repeated, replay)
    hm <- read.csv(file.path(replay, "img", "heatmap", "SE_hm.csv"))
    bars <- read.csv(file.path(replay, "img", "bar", "KO_vs_control_bar(sig01).csv"))
    stopifnot(nrow(hm) == 0L, ncol(hm) == 6L, sum(bars$plus) == 1L, sum(bars$minus) == 0L,
              length(list.files(file.path(replay, "img", "upset"), "_upset[.]png$")) == 7L,
              read.csv(file.path(replay, "img", "upset", "SE_intersections.csv"))$event_count == 1L,
              nrow(read.csv(file.path(replay, "img", "upset", "MX_intersections.csv"))) == 0L)
    stopifnot(all(astkR:::alternative_lengths(c(maxent_fixture, maxent_fixture[1])) == 11L),
              identical(unname(colSums(do.call(cbind, astkR:::length_clusters(c(1, 51, 251, 1001, 1002))))),
                        c(2, 2, 2)))
    astkR:::comparison_plot(astkR:::empty_terms(), c("1-51", "51-251"), file("empty.png"), "Empty")
    psi_summary <- analyse_sequences(repeated, fasta, psi_output, mode = "psi", alt_only = TRUE,
                                     exon_flank = 30L, intron_flank = 30L, bin_size = 30L)
    stopifnot(all(c("high", "low") %in% unique(psi_summary$subset)),
              nrow(psi_summary) == 2L * 2L * length(events),
              length(list.files(file.path(psi_output, "sss"),
                                pattern = "_SE_low_sss$")) > 0L,
              length(list.files(file.path(psi_output, "sss"),
                                pattern = "_SE_high_sss$")) > 0L,
              length(list.files(file.path(psi_output, "gcc"), pattern = "gcc\\.png$",
                                recursive = TRUE)) > 0L,
              length(list.files(file.path(psi_output, "vcmp", "GC_cmp"),
                                pattern = "_gcccmp\\.png$")) > 0L,
              any(grepl("30 bp windows", readLines(file.path(psi_output, "METHODS.txt")),
                        fixed = TRUE)))
    empty_sequence <- file("empty_sequence.fa")
    bins <- astkR:::gc_bins(c(paste0(strrep("G", 75), strrep("n", 72)), NA_character_), 147L, 75L)
    stopifnot(ncol(bins) == 71L, all(is.na(bins[2, ])), all(bins[1, ] == (75:5) / 75))
    test_id <- "g;SE:chr1:170-210:250-300:+"
    astkR:::write_splice_set(splice_features(test_id, fasta), test_id, "SE", "panel", file("gcc_test"))
    widths <- vapply(c("gcc", "gcc_b150", "gcc_whole"), function(kind) {
        ncol(read.csv(file.path(file("gcc_test"), kind, "panel_gcc", "gcc.csv"))) - 1L
    }, integer(1))
    stopifnot(all(widths == c(2 * (71 + 68 + 54 + 71), 8, 8)))
    gc_table <- function(folder) {
        path <- list.files(file.path(psi_output, folder), pattern = "^gcc[.]csv$", recursive = TRUE,
                           full.names = TRUE)[1L]
        read.csv(path, check.names = FALSE)
    }
    whole <- gc_table("gcc")
    window <- gc_table("gcc_b30")
    stopifnot(!any(grepl("_b", names(whole))), all(grepl("_b", names(window)[-1L])),
              identical(unname(as.matrix(whole)), unname(as.matrix(window))),
              ncol(astkR:::gc_bins(strrep("ACGT", 10L), 40L, 10L)) > 1L)
    writeLines(c(">chrX", paste(rep("A", 400L), collapse = "")), empty_sequence)
    empty_seq_result <- splice_features("g;SE:chr1:20-40:50-70:+", empty_sequence)
    stopifnot(all(is.na(empty_seq_result$scores$score)),
              all(is.na(empty_seq_result$gc$ups$gc)))
    enrich <- enrich_results(data.frame(gene_id = c("se", "ri")),
                             list(pathway_a = c("se", "ri", "sites"), pathway_b = "sites"),
                             universe = c("se", "ri", "sites"))
    stopifnot(enrich$overlap[match("pathway_a", enrich$term)] == 2L,
              enrich$p_value[match("pathway_a", enrich$term)] == 1)
    stopifnot(inherits(try(run_astk(samples, gtf, output, quant_dir = root), silent = TRUE), "try-error"))
    writeLines(exon("empty", "inc", "+", coords(100, 150)), file("empty.gtf"))
    for (i in seq_along(sample)) writeLines(c("Name\tTPM", "inc\t1"), file(paths[i]))
    empty <- run_astk(samples, file("empty.gtf"), quant_dir = root)
    stopifnot(nrow(empty$differential) == 0L, nrow(empty$psi[[1L]]$SE) == 0L)
})
