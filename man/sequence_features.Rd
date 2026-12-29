\name{sequence_features}
\alias{sequence_features}
\title{Summarize simple event sequence features}
\usage{sequence_features(events, fasta, output_dir = NULL, flank = 20L,
  differential = NULL)}
\arguments{
  \item{events}{Named list of event data frames returned by \code{generate_events}.}
  \item{fasta}{Genome FASTA path, optionally gzip-compressed.}
  \item{output_dir}{Optional output directory.}
  \item{flank}{Number of bases on each side of parsed event coordinates.}
  \item{differential}{Optional differential-results data frame used to attach dPSI direction to events.}
}
\description{Calculates GC fraction in event-coordinate flanks and the genomic coordinate span. This is not a MaxEntScan splice-site score or ASTK exon/intron element length calculation.}
\value{A data frame of event-level sequence summaries.}
