run_astk <- function(samples, gtf, output_dir = NULL, event_type = "ALL",
                     p_value = 0.05, abs_dpsi = 0.1, quant_dir = NULL,
                     min_tpm = 0, window_size = 1001L, fasta = NULL,
                     gene_sets = NULL, sequence_mode = "psi",
                     enrichment_databases = NULL, organism = "mm",
                     sequence_low_psi = 0.25, sequence_high_psi = 0.75,
                     psi_policy = c("astk", "strict"),
                     psi_grouping = c("fixed", "quantile"),
                     length_scheme = c("astk", "disjoint"),
                     empirical = c("astk", "finite"),
                     adjust_scope = c("gene", "event_type", "comparison", "none")) {
    empirical <- match.arg(empirical)
    adjust_scope <- match.arg(adjust_scope)
    psi_policy <- match.arg(psi_policy)
    psi_grouping <- match.arg(psi_grouping)
    length_scheme <- match.arg(length_scheme)
    types <- event_types(event_type)
    number(p_value, "p_value", 0, 1)
    number(abs_dpsi, "abs_dpsi", 0, 1)
    number(min_tpm, "min_tpm", 0, Inf)
    number(window_size, "window_size", 1, .Machine$integer.max)
    if (window_size != as.integer(window_size)) stop("window_size must be an integer.", call. = FALSE)
    samples <- prepare_samples(samples, quant_dir)
    gtf <- input_file(gtf, "GTF")
    if (!is.null(output_dir)) output_dir <- new_output(output_dir)
    events <- run_stage(output_dir, "events", generate_events(gtf, types))
    inputs <- run_stage(output_dir, "inputs", read_abundances(samples, events))
    quantified <- run_stage(output_dir, "psi", lapply(events, calculate_psi, tpm = inputs$tpm,
                                                      min_tpm = min_tpm, psi_policy = psi_policy))
    psi_qc <- do.call(rbind, lapply(types, function(type) {
        q <- quantified[[type]]$qc
        data.frame(event_type = type, sample = samples$name[match(q$path, samples$path)], q)
    }))
    tested <- run_stage(output_dir, "differential",
                        compare_groups(samples, events, quantified, window_size, min_tpm,
                                       empirical, adjust_scope))
    d <- tested$differential
    result <- list(events = events, psi = tested$psi, differential = d,
                   significant = selected_events(d, p_value, abs_dpsi),
                   samples = samples, psi_qc = psi_qc, input_qc = inputs$qc,
                   parameters = list(engine = "native-r", method = "empirical",
                   empirical = empirical, adjust_scope = adjust_scope,
                   version = as.character(utils::packageVersion("astkR")),
                   psi_policy = psi_policy, psi_grouping = psi_grouping, length_scheme = length_scheme,
                   sequence_mode = sequence_mode, sequence_low_psi = sequence_low_psi,
                   sequence_high_psi = sequence_high_psi,
                   event_type = types, gtf = gtf, p_value = p_value, abs_dpsi = abs_dpsi,
                   min_tpm = min_tpm, window_size = window_size), output_dir = NULL)
    if (!is.null(output_dir)) {
        result <- run_stage(output_dir, "export", write_results(result, output_dir, inputs$tpm))
        run_stage(output_dir, "plots", plot_results(result, output_dir))
        run_stage(output_dir, "report", write_report(result, output_dir))
        if (!is.null(fasta)) {
            run_stage(output_dir, "sequence", analyse_sequences(result, fasta, file.path(output_dir, "Sequence_feature"),
                              mode = sequence_mode, low_psi = sequence_low_psi,
                              high_psi = sequence_high_psi, psi_grouping = psi_grouping))
        }
        if (!is.null(gene_sets)) {
            universe <- unique(unlist(lapply(result$events, `[[`, "gene_id"), use.names = FALSE))
            run_stage(output_dir, "gmt", enrich_results(result$significant, gene_sets,
                      file.path(output_dir, "enrich", "GMT"), universe = universe))
        }
        if (length(enrichment_databases)) {
            run_stage(output_dir, "enrichment", functional_enrichment(result, file.path(output_dir, "enrich", "Over_representation"),
                                  organism = organism, databases = enrichment_databases,
                                  compare_dir = file.path(output_dir, "enrich", "ecmp"),
                                  length_scheme = length_scheme))
        }
    }
    result
}

write_results <- function(result, output_dir, tpm_matrix = NULL) {
    result$output_dir <- output_dir
    result$samples$cohort <- pca_cohorts(result$samples)
    writeLines(c("samples.csv: cohort labels; condition is the statistical role (ctrl=c1, case=c2).",
        vapply(split(result$samples, result$samples$group), function(s) {
            side <- comparison_labels(s)
            sprintf("%s: dPSI = %s (mean_case) - %s (mean_ctrl)", s$group[1L], side["case"], side["ctrl"])
        }, character(1)),
        "events/: event definitions and transcripts.",
        if (!is.null(tpm_matrix)) "tpm/: transcript abundance." else "Refiltered: original TPM not re-exported.",
        "input_qc.csv (when available): transcript matches. parameters.json: core settings.",
        "report.html: core summary. Keep the img/ directory beside it.",
        "stages.csv: stage history. sessionInfo.txt: R environment.",
        "psi/: sample inclusion levels. psi_qc.csv: coverage and missing values.",
        "dpsi/: all comparisons. sig01/: selected events, signs and corresponding PSI.",
        "img/: bar, PCA, heatmap, volcano and UpSet plots and supporting tables.",
        "result.rds: core analysis object. differential.csv and significant.csv: combined tables.",
        "Optional: Sequence_feature/ (sequence), enrich/ (over-representation and comparisons)."),
        file.path(output_dir, "RESULTS.txt"))
    jsonlite::write_json(result$parameters, file.path(output_dir, "parameters.json"),
                         auto_unbox = TRUE, pretty = TRUE, digits = NA)
    for (name in intersect(c("samples", "differential", "significant", "psi_qc", "input_qc"), names(result))) {
        utils::write.csv(result[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
    }
    dir.create(file.path(output_dir, "events"))
    dir.create(file.path(output_dir, "dpsi"))
    dir.create(file.path(output_dir, "psi"))
    dir.create(file.path(output_dir, "sig01"))
    dir.create(file.path(output_dir, "sig01", "psi"))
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
    if (!is.null(tpm_matrix)) {
        dir.create(file.path(output_dir, "tpm"))
        colnames(tpm_matrix) <- result$samples$name[match(colnames(tpm_matrix), result$samples$path)]
        utils::write.table(data.frame(transcript_id = rownames(tpm_matrix), tpm_matrix,
                                      check.names = FALSE),
                           file.path(output_dir, "tpm", "transcript_tpm.tsv"),
                           sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    }
    saveRDS(result, file.path(output_dir, "result.rds"))
    result
}
