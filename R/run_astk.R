run_astk <- function(samples, gtf, output_dir = NULL, event_type = "ALL",
                     p_value = 0.05, abs_dpsi = 0.1, quant_dir = NULL,
                     min_tpm = 0, window_size = 1001L, fasta = NULL,
                     gene_sets = NULL, sequence_mode = "psi",
                     enrichment_databases = NULL, organism = "mm",
                     sequence_low_psi = 0.25, sequence_high_psi = 0.75,
                     psi_policy = c("astk", "strict"),
                     psi_grouping = c("fixed", "quantile"),
                     length_scheme = c("astk", "disjoint")) {
    psi_policy <- match.arg(psi_policy)
    psi_grouping <- match.arg(psi_grouping)
    length_scheme <- match.arg(length_scheme)
    types <- event_types(event_type)
    number <- function(x, name, low, high) {
        if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < low || x > high) {
            stop("Invalid ", name, ": expected a finite number in [", low, ", ", high, "].", call. = FALSE)
        }
    }
    number(p_value, "p_value", 0, 1)
    number(abs_dpsi, "abs_dpsi", 0, 1)
    number(min_tpm, "min_tpm", 0, Inf)
    number(window_size, "window_size", 1, .Machine$integer.max)
    if (window_size != as.integer(window_size)) stop("window_size must be an integer.", call. = FALSE)
    if (!is.null(output_dir) && (!is.character(output_dir) || length(output_dir) != 1L ||
        is.na(output_dir) || !nzchar(output_dir) || file.exists(path.expand(output_dir)))) {
        stop("output_dir must be a new directory; existing paths are not overwritten.", call. = FALSE)
    }
    samples <- prepare_samples(samples, quant_dir)
    gtf <- input_file(gtf, "GTF")
    events <- generate_events(gtf, types)
    quant <- lapply(unique(samples$path), read_quant)
    names(quant) <- unique(samples$path)
    transcripts <- unique(unlist(lapply(quant, names), use.names = FALSE))
    tpm <- matrix(unlist(lapply(quant, function(x) unname(x[transcripts])), use.names = FALSE),
                  length(transcripts), length(quant), dimnames = list(transcripts, names(quant)))
    annotated <- unique(unlist(lapply(events, function(x) {
        unlist(strsplit(x$total_transcripts, ",", fixed = TRUE), use.names = FALSE)
    }), use.names = FALSE))
    if (length(annotated)) {
        overlap <- colSums(!is.na(tpm[match(annotated, transcripts), , drop = FALSE]))
        if (any(overlap == 0L)) stop("Selected event transcript IDs do not match a quantification. Check GTF release and ID versions.", call. = FALSE)
    }
    quantified <- lapply(events, calculate_psi, tpm = tpm, min_tpm = min_tpm, psi_policy = psi_policy)
    psi_qc <- do.call(rbind, lapply(types, function(type) {
        q <- quantified[[type]]$qc
        data.frame(event_type = type, sample = samples$name[match(q$path, samples$path)], q)
    }))
    groups <- unique(samples$group)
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
                                    e$gene_id, as.integer(window_size), min_tpm)
            i <- i + 1L
            differential[[i]] <- data.frame(group = rep(group, nrow(e)), event_type = rep(type, nrow(e)),
                                            event_id = e$event_id, gene_id = e$gene_id, stats)
        }
    }
    d <- do.call(rbind, differential)
    keep <- d$tested & !is.na(d$p_value) & d$p_value < p_value
    if (abs_dpsi > 0) keep <- keep & abs(d$dpsi) > abs_dpsi
    result <- list(events = events, psi = psi, differential = d, significant = d[keep, , drop = FALSE],
                   samples = samples, psi_qc = psi_qc,
                   parameters = list(engine = "native-r", method = "empirical",
                   version = as.character(utils::packageVersion("astkR")),
                   psi_policy = psi_policy, psi_grouping = psi_grouping, length_scheme = length_scheme,
                   sequence_mode = sequence_mode, sequence_low_psi = sequence_low_psi,
                   sequence_high_psi = sequence_high_psi,
                   event_type = types, gtf = gtf, p_value = p_value, abs_dpsi = abs_dpsi,
                   min_tpm = min_tpm, window_size = window_size), output_dir = NULL)
    if (!is.null(output_dir)) {
        result <- write_results(result, output_dir)
        plot_results(result, output_dir)
        if (!is.null(fasta)) {
            analyse_sequences(result, fasta, file.path(output_dir, "Sequence_feature"),
                              mode = sequence_mode, low_psi = sequence_low_psi,
                              high_psi = sequence_high_psi, psi_grouping = psi_grouping)
        }
        if (!is.null(gene_sets)) {
            universe <- unique(unlist(lapply(result$events, `[[`, "gene_id"), use.names = FALSE))
            enrich_results(result$significant, gene_sets, file.path(output_dir, "enrich", "GMT"),
                           universe = universe)
        }
        if (length(enrichment_databases)) {
            functional_enrichment(result, file.path(output_dir, "enrich", "Over_representation"),
                                  organism = organism, databases = enrichment_databases,
                                  compare_dir = file.path(output_dir, "enrich", "ecmp"),
                                  length_scheme = length_scheme)
        }
    }
    result
}

write_results <- function(result, output_dir) {
    if (!dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
        stop("Cannot create new result directory: ", output_dir, call. = FALSE)
    }
    output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
    result$output_dir <- output_dir
    result$samples$cohort <- pca_cohorts(result$samples)
    writeLines(c("samples.csv: cohort labels; condition is the statistical role (ctrl=c1, case=c2).",
        vapply(split(result$samples, result$samples$group), function(s) {
            side <- comparison_labels(s)
            sprintf("%s: dPSI = %s (mean_case) - %s (mean_ctrl)", s$group[1L], side["case"], side["ctrl"])
        }, character(1)),
        "events/: event definitions and transcripts. tpm/: transcript abundance.",
        "psi/: sample inclusion levels. psi_qc.csv: coverage and missing values.",
        "dpsi/: all comparisons. sig01/: selected events, signs and corresponding PSI.",
        "img/: bar, PCA, heatmap, volcano and UpSet plots and supporting tables.",
        "result.rds: core analysis object. differential.csv and significant.csv: combined tables.",
        "Optional: Sequence_feature/ (sequence), enrich/ (over-representation and comparisons)."),
        file.path(output_dir, "RESULTS.txt"))
    for (name in c("samples", "differential", "significant", "psi_qc")) {
        utils::write.csv(result[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
    }
    dir.create(file.path(output_dir, "events"))
    dir.create(file.path(output_dir, "dpsi"))
    dir.create(file.path(output_dir, "psi"))
    dir.create(file.path(output_dir, "sig01"))
    dir.create(file.path(output_dir, "sig01", "psi"))
    dir.create(file.path(output_dir, "tpm"))
    for (type in names(result$events)) {
        utils::write.table(result$events[[type]], file.path(output_dir, "events", paste0(type, ".ioe")),
                           sep = "\t", quote = FALSE, row.names = FALSE)
    }
    for (group in names(result$psi)) {
        safe_group <- gsub("[^A-Za-z0-9_.-]+", "_", group)
        for (type in names(result$psi[[group]])) {
            stem <- paste(safe_group, type, sep = "_")
            values <- result$psi[[group]][[type]]
            utils::write.table(data.frame(event_id = rownames(values), values, check.names = FALSE),
                               file.path(output_dir, "psi", paste0(stem, ".psi")),
                               sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
            d <- result$differential[result$differential$group == group &
                                     result$differential$event_type == type, , drop = FALSE]
            utils::write.table(d, file.path(output_dir, "dpsi", paste0(stem, ".dpsi")),
                               sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
            sig <- result$significant[result$significant$group == group &
                                      result$significant$event_type == type, , drop = FALSE]
            utils::write.table(sig, file.path(output_dir, "sig01", paste0(stem, ".sig.dpsi")),
                               sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
            for (direction in c("+", "-")) {
                signed <- sig[is.finite(sig$dpsi) &
                              if (direction == "+") sig$dpsi > 0 else sig$dpsi < 0, ,
                              drop = FALSE]
                utils::write.table(
                    signed,
                    file.path(output_dir, "sig01", paste0(stem, ".sig", direction, ".dpsi")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
                )
            }
            significant_ids <- unique(sig$event_id)
            for (condition in c("ctrl", "case")) {
                sample_index <- which(result$samples$group == group &
                                      result$samples$condition == condition)
                selected <- values[intersect(significant_ids, rownames(values)), , drop = FALSE]
                selected <- selected[, match(result$samples$name[sample_index],
                                             colnames(values)), drop = FALSE]
                side <- if (condition == "ctrl") "c1" else "c2"
                utils::write.table(
                    data.frame(event_id = rownames(selected), selected, check.names = FALSE),
                    file.path(output_dir, "sig01", "psi",
                              paste0(stem, "_", side, ".sig.psi")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
                )
            }
        }
    }
    distinct <- result$samples[!duplicated(result$samples$path), , drop = FALSE]
    tpm_list <- lapply(distinct$path, read_quant)
    transcript_ids <- unique(unlist(lapply(tpm_list, names), use.names = FALSE))
    tpm_matrix <- matrix(NA_real_, nrow = length(transcript_ids), ncol = length(tpm_list),
                         dimnames = list(transcript_ids, distinct$name))
    for (i in seq_along(tpm_list)) tpm_matrix[names(tpm_list[[i]]), i] <- tpm_list[[i]]
    utils::write.table(data.frame(transcript_id = rownames(tpm_matrix), tpm_matrix,
                                  check.names = FALSE),
                       file.path(output_dir, "tpm", "transcript_tpm.tsv"),
                       sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    saveRDS(result, file.path(output_dir, "result.rds"))
    result
}
