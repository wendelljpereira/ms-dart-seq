source(snakemake@input[["io"]])

marks <- read_bed(snakemake@input[["bed"]])
sites <- read_bed(snakemake@input[["sites"]])
sites <- sites[sites$strand == "+", , drop = FALSE]
counts <- read_counts(snakemake@input[["counts"]])
if (anyDuplicated(marks$id) || !setequal(marks$id, counts$Geneid)) {
    stop("Corrected BED and counts must describe the same tags.")
}

# Search both enzymes so that a nearer PstI cannot be skipped in favour of MspI.
# Keep exact boundary matches. A missing chromosome or neighbour stays NA.
by_chr <- split(seq_len(nrow(sites)), sites$chr)
mark_groups <- split(seq_len(nrow(marks)), marks$chr)
nearest <- rep(NA_integer_, nrow(marks))
for (chr in intersect(names(mark_groups), names(by_chr))) {
    idx <- mark_groups[[chr]]
    candidates <- by_chr[[chr]]
    plus <- idx[marks$strand[idx] == "+"]
    minus <- idx[marks$strand[idx] == "-"]
    forward <- candidates[order(sites$end[candidates])]
    reverse <- candidates[order(sites$start[candidates])]
    next_end <- findInterval(marks$end[plus] - 1L, sites$end[forward]) + 1L
    prev_start <- findInterval(marks$start[minus], sites$start[reverse])
    nearest[plus] <- forward[next_end]
    nearest[minus] <- c(NA_integer_, reverse)[prev_start + 1L]
}

keep <- which(sites$id[nearest] == "MspI")
tags <- marks[keep, , drop = FALSE]
matches <- sites[nearest[keep], , drop = FALSE]
fragments <- tags
plus <- tags$strand == "+"
fragments$end[plus] <- matches$end[plus]
fragments$start[!plus] <- matches$start[!plus]
fragments <- cbind(fragments, matches)
write_bed(fragments[order(fragments$chr, fragments$start, fragments$end), ],
          snakemake@output[["fragments"]])

# Report the two complementary cytosines of the inner CpG of each CCGG.
cytosines <- function(strand, offset) {
    x <- tags
    x$start <- matches$start + offset
    x$end <- x$start + 1L
    x$strand <- rep(strand, nrow(x))
    x
}
targets <- rbind(cytosines("+", 1L), cytosines("-", 2L))
targets <- targets[order(targets$chr, targets$start, targets$id, method = "radix"), ]
write_bed(targets, snakemake@output[["targets"]])
fwrite(counts[counts$Geneid %in% tags$id, , drop = FALSE], snakemake@output[["counts"]], sep = ",")
