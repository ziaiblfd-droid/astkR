# Match exon, junction and exon-triplet records within each gene locus.
generate_events <- function(gtf, event_type = "ALL") {
    types <- event_types(event_type)
    annotation <- read_exons(gtf)
    ex <- annotation$exons
    n <- nrow(ex)
    i <- seq_len(n - 1L)
    i <- i[ex$tx[i] == ex$tx[i + 1L]]
    j <- data.frame(locus = ex$locus[i], tx = ex$tx[i], a = ex$s[i], b = ex$e[i],
                    c = ex$s[i + 1L], d = ex$e[i + 1L])
    k <- i[i + 2L <= n]
    k <- k[ex$tx[k] == ex$tx[k + 2L]]
    tr <- data.frame(locus = ex$locus[k], tx = ex$tx[k], b = ex$e[k], c = ex$s[k + 1L],
                     d = ex$e[k + 1L], f = ex$s[k + 2L])
    first <- j[!duplicated(j$tx), , drop = FALSE]
    last <- j[!duplicated(j$tx, fromLast = TRUE), , drop = FALSE]
    key <- function(x, y) if (length(x)) paste(x, y, sep = "-") else character()
    pair <- function(x, y, xkey, ykey) {
        a <- cbind(x, anchor = xkey)
        b <- cbind(y, anchor = ykey)
        m <- merge(a, b, by = c("locus", "anchor"), sort = FALSE, suffixes = c(".in", ".out"))
        m[m$tx.in != m$tx.out, , drop = FALSE]
    }
    collect <- function(m, coords, type) {
        if (!nrow(m)) return(empty_events())
        loc <- annotation$locus[m$locus, , drop = FALSE]
        ids <- paste0(loc$gene_id, ";", type, ":", loc$seqname, ":", coords, ":", loc$strand)
        a <- unique(data.frame(id = ids, tx = m$tx.in))
        b <- unique(data.frame(id = ids, tx = m$tx.out))
        levels <- unique(ids)
        incl <- split(a$tx, factor(a$id, levels = levels))
        excl <- split(b$tx, factor(b$id, levels = levels))
        text <- function(tx) paste(annotation$transcripts[sort(unique(tx))], collapse = ",")
        keep <- match(levels, ids)
        data.frame(seqname = loc$seqname[keep], gene_id = loc$gene_id[keep], event_id = levels,
                   alternative_transcripts = vapply(incl, text, character(1), USE.NAMES = FALSE),
                   total_transcripts = vapply(Map(c, incl, excl), text, character(1), USE.NAMES = FALSE))
    }
    se <- function() {
        m <- pair(tr, j, key(tr$b, tr$f), key(j$b, j$c))
        m <- m[m$b.in < m$c.in & m$c.in < m$d.in & m$d.in < m$f, , drop = FALSE]
        collect(m, sprintf("%d-%d:%d-%d", m$b.in, m$c.in, m$d.in, m$f), "SE")
    }
    mx <- function() {
        m <- pair(tr, tr, key(tr$b, tr$f), key(tr$b, tr$f))
        m <- m[m$c.in < m$d.in & m$d.in < m$c.out, , drop = FALSE]
        collect(m, sprintf("%d-%d:%d-%d:%d-%d:%d-%d", m$b.in, m$c.in, m$d.in, m$f.in,
                           m$b.out, m$c.out, m$d.out, m$f.out), "MX")
    }
    ri <- function() {
        m <- pair(ex, j, key(ex$s, ex$e), key(j$a, j$d))
        m <- m[m$b < m$c, , drop = FALSE]
        collect(m, sprintf("%d:%d-%d:%d", m$a, m$b, m$c, m$d), "RI")
    }
    sites <- function(right, type) {
        side <- if ((type == "A5") == right) "+" else "-"
        z <- j[annotation$locus$strand[j$locus] == side, , drop = FALSE]
        anchor <- if (right) z$c else z$b
        m <- pair(z, z, anchor, anchor)
        keep <- if (right) m$a.in < m$b.out & m$b.out < m$b.in & m$b.in < m$c.in
                else m$b.in < m$c.in & m$c.in < m$c.out & m$c.out < m$d.in
        m <- m[keep, , drop = FALSE]
        collect(m, sprintf("%d-%d:%d-%d", m$b.in, m$c.in, m$b.out, m$c.out), type)
    }
    terminal <- function(left, type) {
        side <- if ((type == "AF") == left) "+" else "-"
        z <- if (left) first else last
        z <- z[annotation$locus$strand[z$locus] == side, , drop = FALSE]
        anchor <- if (left) z$c else z$b
        m <- pair(z, z, anchor, anchor)
        keep <- if (left) m$b.in < m$a.out & m$a.out < m$b.out & m$b.out < m$c.in
                else m$b.in < m$c.out & m$c.out < m$d.out & m$d.out < m$c.in
        m <- m[keep, , drop = FALSE]
        coords <- if (left) sprintf("%d:%d-%d:%d:%d-%d", m$a.in, m$b.in, m$c.in, m$a.out, m$b.out, m$c.out)
                  else sprintf("%d-%d:%d:%d-%d:%d", m$b.out, m$c.out, m$d.out, m$b.in, m$c.in, m$d.in)
        collect(m, coords, type)
    }
    setNames(lapply(types, function(type) {
        d <- switch(type, SE = se(), MX = mx(), RI = ri(),
                    A5 = , A3 = rbind(sites(TRUE, type), sites(FALSE, type)),
                    AF = , AL = rbind(terminal(TRUE, type), terminal(FALSE, type)))
        rownames(d) <- NULL
        d
    }), types)
}

empty_events <- function() {
    data.frame(seqname = character(), gene_id = character(), event_id = character(),
               alternative_transcripts = character(), total_transcripts = character())
}
