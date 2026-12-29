\name{functional_enrichment}
\alias{functional_enrichment}
\title{Run ASTK-style functional over-representation analysis}
\usage{
functional_enrichment(result, output_dir, organism = "mm", databases = "GO",
  ontology = "BP", p_value = 0.1, q_value = 0.1, gene_id = "ENSEMBL",
  background = "annotation", compare_dir = file.path(output_dir, "ecmp"),
  length_scheme = c("astk", "disjoint"))
}
\arguments{
  \item{result}{A \code{\link{run_astk}} result or its saved RDS.}
  \item{output_dir}{Directory for per-comparison tables, dot plots and status.}
  \item{compare_dir}{Directory for length-stratified event lists, enrichment tables, comparison plots and status. Set to \code{NULL} for overall ORA only.}
  \item{organism}{Mouse (\code{mm}) or human (\code{hs}).}
  \item{databases}{One or more of \code{GO}, \code{KEGG}, and \code{Reactome}.}
  \item{ontology}{GO ontology: \code{BP}, \code{CC}, \code{MF}, or \code{ALL}.}
  \item{p_value, q_value}{Cutoffs passed to the enrichment backends.}
  \item{gene_id}{Input ID type: \code{ENSEMBL}, \code{ENTREZID}, or \code{SYMBOL}.}
  \item{background}{\code{annotation} uses each backend's default annotation universe (as in ASTK); \code{tested} uses genes of tested events in the same comparison and event type.}
  \item{length_scheme}{Use the default ASTK bins described below, or \code{disjoint} for 1-51, 52-250 and 251 or more bp. Disjoint event groups may share genes.}
}
\description{Tests for over-represented terms among deduplicated genes from significant events, separately per comparison and event type. GO and KEGG use clusterProfiler, and Reactome uses ReactomePA.}
\details{Bioconductor dependencies must be installed the first time they are needed. KEGG queries the online database. Annotation versions and differing significant-event inputs can change terms. Empty results and database failures have distinct statuses. This does not implement NEASE, GSEA or GO term clustering. For user-provided gene sets, see \code{\link{enrich_results}}.}
\section{Length comparison}{Within each panel, genes are deduplicated separately for 1-51, 51-251 and 251-1001 bp. As in ASTK multi-file lc, both endpoints are included. Length is the absolute coordinate difference of the first two alternative sites plus one. Longer events remain in overall ORA only. Each list uses the same panel background with separate BH adjustment. The comparison plot shows the union of the top eight terms per list, not a test of between-group differences.}
\value{Invisibly returns the per-comparison, per-database status table.}
