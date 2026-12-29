\name{generate_events}
\alias{generate_events}
\title{Build a catalog of alternative splicing events}
\description{Matches exon and junction patterns between annotated transcripts from the same gene locus.}
\usage{generate_events(gtf, event_type = "ALL")}
\arguments{
  \item{gtf}{Path to a plain or gzip-compressed GTF with quoted gene and transcript IDs on exon records.}
  \item{event_type}{\code{ALL}, or one or more of SE, A5, A3, MX, RI, AF, AL.}
}
\value{A named list of event tables, with one table per requested event type. Each table includes the event ID, gene ID, sequence name, and comma-separated inclusion and total transcript sets.}
\seealso{\code{\link{run_astk}}}
