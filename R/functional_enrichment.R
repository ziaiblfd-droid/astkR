enrichment_species <- function(organism) {
    switch(match.arg(organism, c("mm", "hs")),
        mm = list(orgdb = "org.Mm.eg.db", kegg = "mmu", reactome = "mouse"),
        hs = list(orgdb = "org.Hs.eg.db", kegg = "hsa", reactome = "human"))
}

empty_terms <- function() {
    data.frame(ID = character(), Description = character(), GeneRatio = character(),
               BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
               qvalue = numeric(), geneID = character(), Count = integer())
}

enrichment_plot <- function(terms, file, title, status) {
    feature_png(file, function() {
        graphics::par(mar = c(5, 23, 3, 5))
        if (!nrow(terms)) {
            graphics::plot.new()
            graphics::title(title)
            graphics::text(.5, .5, status)
            return()
        }
        d <- utils::head(terms[order(terms$p.adjust, terms$pvalue), , drop = FALSE], 20L)
        ratio <- vapply(strsplit(d$GeneRatio, "/", fixed = TRUE), function(x) {
            as.numeric(x[1L]) / as.numeric(x[2L])
        }, numeric(1L))
        labels <- vapply(d$Description, function(x) paste(strwrap(x, 40L), collapse = "\n"), character(1))
        strength <- -log10(pmax(d$p.adjust, .Machine$double.xmin))
        colors <- grDevices::colorRampPalette(c("#65BBAB", "#17416C"))(100L)
        ci <- 1L + as.integer(99 * strength / max(1, strength))
        y <- rev(seq_len(nrow(d)))
        graphics::plot(ratio, y, pch = 19, col = colors[ci], cex = 1 + 2 * sqrt(d$Count / max(d$Count)),
                       yaxt = "n", xlab = "Gene ratio", ylab = "", main = title,
                       xlim = c(0, max(ratio) * 1.15))
        graphics::axis(2, at = y, labels = labels, las = 1, tick = FALSE, cex.axis = .72)
        graphics::mtext("Point size: count; darker: lower BH-adjusted P", side = 1, line = 3.5, cex = .75)
    }, width = 1450, height = max(600L, 62L * min(nrow(terms), 20L) + 160L))
}

functional_enrichment <- function(result, output_dir, organism = "mm", databases = "GO",
                                  ontology = "BP", p_value = 0.1, q_value = 0.1,
                                  gene_id = "ENSEMBL", background = "annotation",
                                  compare_dir = file.path(output_dir, "ecmp"),
                                  length_scheme = c("astk", "disjoint")) {
    length_scheme <- match.arg(length_scheme)
    species <- enrichment_species(organism)
    databases <- unique(match.arg(databases, c("GO", "KEGG", "Reactome"), several.ok = TRUE))
    ontology <- match.arg(ontology, c("BP", "CC", "MF", "ALL"))
    gene_id <- match.arg(gene_id, c("ENSEMBL", "ENTREZID", "SYMBOL"))
    background <- match.arg(background, c("annotation", "tested"))
    threshold <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x <= 1
    if (!threshold(p_value) || !threshold(q_value)) stop("Invalid enrichment cutoff.", call. = FALSE)
    packages <- c("AnnotationDbi", species$orgdb,
                  if (any(databases %in% c("GO", "KEGG"))) "clusterProfiler")
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Install the Bioconductor dependencies: ",
                             paste(missing, collapse = ", "), call. = FALSE)
    if ("Reactome" %in% databases && !requireNamespace("ReactomePA", quietly = TRUE)) {
        stop("Install ReactomePA with BiocManager::install('ReactomePA').", call. = FALSE)
    }
    db <- getExportedValue(species$orgdb, species$orgdb)
    clean <- function(x) {
        x <- unique(x[!is.na(x) & nzchar(x)])
        if (gene_id == "ENSEMBL") unique(sub("\\.[0-9]+$", "", x)) else x
    }
    d <- result$differential
    sig <- result$significant
    panels <- unique(d[c("group", "event_type")])
    groups <- unique(panels$group)
    panels$stem <- paste(make.unique(gsub("[^A-Za-z0-9_.-]+", "_", groups))[
        match(panels$group, groups)], panels$event_type, sep = "_")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    known <- AnnotationDbi::keys(db, keytype = gene_id)
    raw_ids <- clean(c(sig$gene_id, if (background == "tested") d$gene_id[d$tested]))
    valid <- intersect(raw_ids, known)
    need_entrez <- any(databases != "GO")
    mapping <- if (need_entrez && length(valid) && gene_id != "ENTREZID") {
        suppressMessages(AnnotationDbi::select(db, keys = valid, columns = "ENTREZID", keytype = gene_id))
    } else data.frame(key = valid, ENTREZID = if (gene_id == "ENTREZID") valid else
                                           rep(NA_character_, length(valid)))
    names(mapping)[1L] <- "input_id"
    entrez <- function(x) unique(stats::na.omit(mapping$ENTREZID[mapping$input_id %in% x]))
    comparisons <- list()
    if (!is.null(compare_dir)) {
        dir.create(compare_dir, recursive = TRUE, showWarnings = FALSE)
        sig$length_bp <- alternative_lengths(sig$event_id)
    }
    rows <- list()
    for (i in seq_len(nrow(panels))) {
        p <- panels[i, ]
        panel <- sig[sig$group == p$group & sig$event_type == p$event_type, , drop = FALSE]
        foreground <- clean(panel$gene_id)
        if (!is.null(compare_dir)) {
            cmp_folder <- file.path(compare_dir, paste0(p$stem, "_lc"))
            dir.create(cmp_folder, showWarnings = FALSE)
            bins <- length_clusters(panel$length_bp, length_scheme)
            for (bin in names(bins)) {
                utils::write.csv(panel[bins[[bin]], ], file.path(cmp_folder, paste0(bin, ".csv")),
                                 row.names = FALSE)
            }
        }
        universe <- if (background == "tested") {
            clean(d$gene_id[d$tested & d$group == p$group & d$event_type == p$event_type])
        } else NULL
        mapped <- intersect(foreground, known)
        if (!is.null(universe)) universe <- intersect(universe, known)
        folder <- file.path(output_dir, p$stem)
        dir.create(folder, showWarnings = FALSE)
        utils::write.csv(data.frame(input_id = foreground, mapped = foreground %in% known),
                         file.path(folder, "input_genes.csv"), row.names = FALSE)
        if (!is.null(universe)) {
            writeLines(universe, file.path(folder, "tested_background.txt"))
        }
        for (database in databases) {
            input <- if (database == "GO") mapped else entrez(mapped)
            bg <- if (database == "GO" || is.null(universe)) universe else entrez(universe)
            if (!is.null(bg)) input <- intersect(input, bg)
            stem <- paste0(database, if (database == "GO") paste0(".", ontology) else "",
                           ".qval", q_value, "_pval", p_value)
            # As in compareCluster, fit each list separately, using the same panel universe.
            fit_list <- function(input, foreground) {
                status <- if (!length(foreground)) "no_significant_genes" else
                          if (!length(input)) "no_mapped_genes" else "no_enriched_terms"
                detail <- ""
                terms <- empty_terms()
                if (length(input)) {
                    fit <- tryCatch({
                        switch(database,
                            GO = clusterProfiler::enrichGO(gene = input, OrgDb = db, keyType = gene_id,
                                 ont = ontology, pAdjustMethod = "BH", pvalueCutoff = p_value,
                                 qvalueCutoff = q_value, universe = bg, readable = TRUE, pool = FALSE),
                            KEGG = clusterProfiler::enrichKEGG(gene = input, organism = species$kegg,
                                   pAdjustMethod = "BH", pvalueCutoff = p_value, qvalueCutoff = q_value,
                                   universe = bg),
                            Reactome = ReactomePA::enrichPathway(gene = input, organism = species$reactome,
                                       pAdjustMethod = "BH", pvalueCutoff = p_value, qvalueCutoff = q_value,
                                       universe = bg, readable = FALSE))
                    }, error = identity)
                    if (inherits(fit, "error")) {
                        status <- "error"
                        detail <- conditionMessage(fit)
                    } else if (is.null(fit)) {
                        status <- "no_test_result"
                        detail <- "Backend returned NULL; check annotation coverage and gene-set size limits."
                    } else {
                        terms <- as.data.frame(fit)
                        if (nrow(terms)) status <- "ok"
                    }
                }
                list(terms = terms, status = status, detail = detail)
            }
            ora <- fit_list(input, foreground)
            terms <- ora$terms
            status <- ora$status
            detail <- ora$detail
            utils::write.csv(terms, file.path(folder, paste0(stem, ".csv")), row.names = FALSE)
            enrichment_plot(terms, file.path(folder, paste0(stem, ".png")), paste(p$stem, stem),
                            gsub("_", " ", status, fixed = TRUE))
            rows[[length(rows) + 1L]] <- data.frame(
                group = p$group, event_type = p$event_type, database = database,
                ontology = if (database == "GO") ontology else NA_character_,
                input_genes = length(foreground), mapped_input_ids = length(input),
                universe_ids = if (is.null(bg)) NA_integer_ else length(bg),
                terms = nrow(terms), status = status, detail = detail)
            if (!is.null(compare_dir)) {
                by_bin <- list()
                for (bin in names(bins)) {
                    genes <- clean(panel$gene_id[bins[[bin]]])
                    ids <- intersect(input, if (database == "GO") genes else entrez(genes))
                    fit <- fit_list(ids, genes)
                    if (nrow(fit$terms)) by_bin[[bin]] <- data.frame(Cluster = bin, fit$terms)
                    comparisons[[length(comparisons) + 1L]] <- data.frame(
                        group = p$group, event_type = p$event_type, database = database,
                        ontology = if (database == "GO") ontology else NA_character_,
                        Cluster = bin, events = sum(bins[[bin]]), input_genes = length(genes),
                        mapped_input_ids = length(ids), terms = nrow(fit$terms),
                        status = fit$status, detail = fit$detail)
                }
                cmp <- if (length(by_bin)) do.call(rbind, by_bin) else
                    data.frame(Cluster = character(), empty_terms())
                prefix <- file.path(cmp_folder, sub("[.]", ".cmp.", stem))
                utils::write.csv(cmp, paste0(prefix, ".csv"), row.names = FALSE)
                comparison_plot(cmp, names(bins), paste0(prefix, ".png"), paste(p$stem, database,
                    if (database == "GO") ontology else ""))
            }
        }
    }
    summary <- if (length(rows)) do.call(rbind, rows) else data.frame()
    if (!is.null(compare_dir)) {
        cmp_summary <- if (length(comparisons)) do.call(rbind, comparisons) else data.frame()
        utils::write.csv(cmp_summary, file.path(compare_dir, "comparison_summary.csv"), row.names = FALSE)
        writeLines(c(if (length_scheme == "astk")
            "ASTK multi-file lc: inclusive 1-51, 51-251, 251-1001 bp; shared endpoints count twice. Longer events only enter overall ORA."
            else "Disjoint event groups: 1-51, 52-250, 251 or more bp. Genes may occur in multiple groups.",
            "Length = absolute distance between the first two alternative sites + 1.",
            "Independent ORA per length group with the same panel background and BH within each list.",
            "This is not a test of differences between groups. See comparison_summary.csv for failures and empty groups."),
            file.path(compare_dir, "METHODS.txt"))
        if (any(cmp_summary$status == "error")) warning("See comparison_summary.csv for failed length groups.")
    }
    utils::write.csv(summary, file.path(output_dir, "enrichment_summary.csv"), row.names = FALSE)
    utils::write.csv(mapping, file.path(output_dir, "gene_mapping.csv"), row.names = FALSE)
    writeLines(c(paste("Organism:", organism, "| OrgDb:", species$orgdb,
                       as.character(utils::packageVersion(species$orgdb))),
                 paste("Background:", background),
                 paste("Input ID type:", gene_id, "| Ensembl version suffix removed when applicable."),
                 paste("P cutoff:", p_value, "| q cutoff:", q_value, "| BH adjustment."),
                 "Significant events are grouped by comparison and event type; gene IDs are deduplicated.",
                 "GO: enrichGO, unpooled ontologies; KEGG: enrichKEGG (online); Reactome: enrichPathway.",
                 "Input mapping counts refer to OrgDb/Entrez conversion, not database-specific annotation coverage.",
        "no_test_result means the backend returned NULL, not a completed test with zero enriched terms.",
                 paste("Packages:", paste(vapply(unique(c(packages, if ("Reactome" %in% databases)
                     "ReactomePA")), function(pkg) paste(pkg, utils::packageVersion(pkg)), character(1)),
                     collapse = "; "))), file.path(output_dir, "METHODS.txt"))
    if (any(summary$status == "error")) {
        warning("Some enrichment requests failed. See enrichment_summary.csv.", call. = FALSE)
    }
    invisible(summary)
}
