# Run source("imef1.R") from the directory containing samples.csv.
# No analysis starts until you call a function. Use a new result directory per run.
gtf <- "reference/gencode.vM25.annotation.gtf.gz"
fasta <- "reference/GRCm38.primary_assembly.genome.fa.gz"
tracks <- c(CTL = "bigwig/SRR13521810.bw", KO = "bigwig/SRR13521809.bw")
out <- "result/imef1"
dest <- function(...) file.path(out, ...)

preflight <- function(sequence = TRUE, go = TRUE, epi = TRUE, methods = "RF") {
    backends <- c(RF = "randomForest", SVM = "e1071", KNN = "FNN")
    stopifnot(all(methods %in% names(backends)), !anyDuplicated(methods))
    pkgs <- c("astkR", "jsonlite", if (go) c("clusterProfiler","AnnotationDbi","org.Mm.eg.db"),
              if (epi) "cpp11bigwig", backends[methods])
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Install: ", paste(missing, collapse = ", "))
    if (epi) stopifnot(packageVersion("cpp11bigwig") >= "0.3.1")
    if (packageVersion("astkR") < "0.7.0") stop("Install astkR >= 0.7.0 for this tutorial")
    s <- read.csv("samples.csv", colClasses = "character")
    stopifnot(nrow(s) == 8, all(s$group == "CTL_KO"), !anyDuplicated(s$name),
              !anyDuplicated(s$path), !anyDuplicated(s[c("condition","replicate")]),
              all(s$cohort == c(ctrl = "CTL", case = "KO")[s$condition]),
              all(s$replicate %in% 1:4), all(s$condition %in% c("ctrl","case")))
    expected <- paste0("SRR", ifelse(s$condition == "ctrl", 13521686L, 13521682L) + as.integer(s$replicate))
    if (!all(basename(dirname(s$path)) == expected)) stop("Check iMEF1 RNA accessions and replicates")
    if (epi && (!setequal(names(tracks), c("CTL", "KO")) || length(tracks) != 2L ||
        !all(basename(tracks[c("CTL", "KO")]) == c("SRR13521810.bw", "SRR13521809.bw"))))
        stop("Use KO HOT- for CTL and KO HOT+ for KO (H3K4me3)")
    files <- c(s$path, gtf, if (sequence || length(methods)) fasta, if (epi) tracks)
    bad <- files[file.access(files, 4) != 0 | file.size(files) <= 0 | dir.exists(files)]
    if (length(bad)) stop("Missing/unreadable: ", paste(bad, collapse = ", "))
    for (f in s$path) {
        q <- read.delim(f, nrows = 3)
        if (!nrow(q) || !all(c("Name","TPM") %in% names(q))) stop("Check quant.sf: ", f)
    }
    print(table(s$condition, s$cohort))
    invisible(s)
}

core <- function(types = "ALL", empirical = "astk", adjust_scope = "gene") {
    if (file.exists(out)) stop("Choose a new out directory, or read result.rds")
    r <- astkR::run_astk(samples = "samples.csv", gtf = gtf, output_dir = out, event_type = types,
                 psi_policy = "strict", p_value = .05, abs_dpsi = .1,
                 empirical = empirical, adjust_scope = adjust_scope)
    writeLines(capture.output(sessionInfo()), dest("sessionInfo.txt"))
    print(table(r$differential$event_type, r$differential$tested))
    print(table(r$significant$event_type))
    r
}

sequences <- function(r) {
    if (file.exists(dest("Sequence_feature"))) stop("Sequence_feature already exists")
    astkR::analyse_sequences(r, fasta, dest("Sequence_feature"), low_psi = .25, high_psi = .75)
}

go_bp <- function(r) {
    if (file.exists(dest("enrich"))) stop("enrich already exists")
    z <- astkR::functional_enrichment(r, dest("enrich","Over_representation"),
        organism = "mm", databases = "GO", ontology = "BP", background = "annotation",
        compare_dir = dest("enrich","ecmp"))
    print(z[c("event_type","terms","status")])
    cmp <- read.csv(dest("enrich","ecmp","comparison_summary.csv"))
    status <- c(z$status, cmp$status)
    if (any(status == "error")) stop("GO failed; check both enrichment summary tables")
    if (any(status %in% c("no_test_result","no_mapped_genes")))
        warning("Some GO panels were not tested; check both enrichment summary tables")
    invisible(z)
}

profile_tracks <- function(r) {
    for (group in names(tracks)) for (bin in c(5L,150L)) {
        message("H3K4me3 ", group, " bin ", bin)
        astkR::analyse_epigenetics(r, r$samples$name[r$samples$cohort == group],
            tracks[[group]], dest("Epigenetic",group,paste0("b",bin)),
            mark = "H3K4me3", prefix = group, bin_size = bin, low_psi = .25,
            high_psi = .75, alt_only = bin == 5L, plots = bin == 5L)
    }
}

features <- function(group, type, label, epi = TRUE) {
    key <- paste(group, type, label, sep = "_")
    alt <- list(SE=2:3, MX=2:5, A5=1:2, A3=2:3, RI=2:3, AF=c(2,4), AL=c(2,4))[[type]]
    block <- function(kind, suffix, file) {
        x <- read.csv(dest("Sequence_feature",kind,paste0(key,"_",suffix),file),
                      check.names = FALSE)
        if (kind == "len") return(x)
        x[c(TRUE, grepl(paste0("^A(",paste(alt,collapse="|"),")_"), names(x)[-1]))]
    }
    z <- list(ss = block("sss","sss","splice_scores.csv"),
              gcc = block("gcc_b150","gcc","gcc.csv"),
              len = block("len","len","element_len.csv"))
    stopifnot(length(alt) > 0L, ncol(z$ss) == 1 + length(alt), ncol(z$gcc) == 1 + 2*length(alt))
    if (epi) z$H3K4me3 <- dest("Epigenetic",group,"b150","H3K4me3",paste0(key,".b150.csv"))
    astkR::merge_splice_features(z)
}

models <- function(r, methods = "RF", epi = TRUE, types = names(r$events)) {
    stopifnot(all(types %in% names(r$events)), length(methods) > 0)
    results <- list()
    for (group in names(tracks)) for (type in types) {
        folder <- dest("ML", paste(group,type,sep="_"))
        if (!dir.create(folder, recursive=TRUE)) stop("Use a new model directory: ", folder)
        high <- features(group, type, "high", epi)
        low <- features(group, type, "low", epi)
        write.csv(high, file.path(folder,"high.features.csv"), row.names=FALSE)
        write.csv(low, file.path(folder,"low.features.csv"), row.names=FALSE)
        for (method in methods) {
            message("Model: ", group, " ", type, " ", method)
            fit <- astkR::splice_classifier(high, low, file.path(folder,method),
                algorithm=method, folds=5L, seed=42L, permutations=as.integer(method=="RF"))
            results[[length(results)+1L]] <- data.frame(group, type, fit$summary)
            write.csv(do.call(rbind,results), dest("ML","model_summary.csv"), row.names=FALSE)
        }
    }
    invisible(do.call(rbind,results))
}

run_imef1 <- function(types = "ALL", go = TRUE, epi = TRUE, methods = "RF", sequence = TRUE,
                      empirical = "astk", adjust_scope = "gene") {
    if (!sequence && length(methods)) stop("Models require sequence features")
    preflight(sequence, go, epi, methods)
    r <- core(types, empirical, adjust_scope)
    if (sequence) sequences(r)
    if (go) go_bp(r)
    if (epi) profile_tracks(r)
    if (length(methods)) models(r, methods, epi)
    writeLines(capture.output(sessionInfo()), dest("sessionInfo.txt"))
    writeLines(list.files(out, recursive=TRUE), dest("file_index.txt"))
    message("Finished: ", normalizePath(out))
    invisible(r)
}
