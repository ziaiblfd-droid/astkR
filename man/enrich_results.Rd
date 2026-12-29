\name{enrich_results}
\alias{enrich_results}
\title{Perform gene-set over-representation analysis}
\usage{enrich_results(significant, gene_sets, output_dir = NULL,
  q_value = 0.1, universe = NULL)}
\arguments{
  \item{significant}{Data frame containing a \code{gene_id} column.}
  \item{gene_sets}{GMT file path or named list of gene IDs.}
  \item{output_dir}{Optional output directory.}
  \item{q_value}{Adjusted P-value threshold for the significant table.}
  \item{universe}{Background gene IDs; defaults to all IDs in the supplied gene sets.}
}
\description{Runs a hypergeometric over-representation test and BH adjustment using supplied gene sets.}
\value{A data frame with overlap counts, P values, adjusted P values, and hit genes.}
