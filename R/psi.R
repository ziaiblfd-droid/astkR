calculate_psi <- function(events, tpm, min_tpm, psi_policy = "astk") {
    members <- function(column) {
        transcripts <- strsplit(column, ",", fixed = TRUE)
        list(event = rep(seq_along(transcripts), lengths(transcripts)),
             transcript = match(unlist(transcripts, use.names = FALSE), rownames(tpm)))
    }
    # Keep one row per event, including events with no quantified isoforms.
    aggregate <- function(indices) {
        values <- tpm[indices$transcript, , drop = FALSE]
        n <- nrow(events)
        count <- total <- matrix(0, n, ncol(tpm), dimnames = list(events$event_id, colnames(tpm)))
        if (n) {
            total[] <- rowsum(values, indices$event, reorder = FALSE, na.rm = TRUE)
            count[] <- rowsum(1L - is.na(values), indices$event, reorder = FALSE)
        }
        list(count = count, total = total)
    }
    incl <- aggregate(members(events$alternative_transcripts))
    all <- aggregate(members(events$total_transcripts))
    psi <- incl$total / all$total
    expected <- lengths(strsplit(events$total_transcripts, ",", fixed = TRUE))
    incomplete <- all$count < expected
    zero <- !incomplete & all$total == 0
    if (psi_policy == "strict") {
        psi[incomplete | zero] <- NA_real_
    } else {
        # ASTK reports negligible inclusion as zero, even for zero total TPM.
        psi[incl$total <= 0.0001] <- 0
    }
    below <- all$total < min_tpm * all$count
    psi[all$count == 0L | incl$count == 0L | below] <- NA_real_
    qc <- data.frame(path = colnames(tpm), events = nrow(events),
                     incomplete = colSums(incomplete), zero_total = colSums(zero),
                     below_min_tpm = colSums(!incomplete & all$total > 0 & below),
                     measured_zero = colSums(!incomplete & all$total > 0 &
                                             incl$total == 0 & is.finite(psi)),
                     missing_psi = colSums(!is.finite(psi)),
                     zero_as_zero = colSums(zero & psi == 0, na.rm = TRUE), row.names = NULL)
    list(psi = psi, abundance = all$total, qc = qc)
}
