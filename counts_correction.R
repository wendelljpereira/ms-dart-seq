source(snakemake@input[["io"]])

bed <- read_bed(snakemake@input[["bed"]], clustered = TRUE)
raw <- read_counts(snakemake@input[["counts"]], feature_counts = TRUE)
if (anyDuplicated(bed$id) || !setequal(bed$id, raw$Geneid)) {
    stop("BED features and featureCounts IDs do not match one-to-one.")
}
raw <- raw[match(bed$id, raw$Geneid), , drop = FALSE]
# SAF is one-based inclusive. Keep the original half-open BED for every output.
if (!all(raw$Chr == bed$chr & raw$Start == bed$start + 1L &
         raw$End == bed$end & raw$Strand == bed$strand)) {
    stop("featureCounts coordinates do not match the input BED.")
}

counts <- as.matrix(raw[, -(1:6), drop = FALSE])
colnames(counts) <- library_labels(snakemake@input[["labels"]], colnames(counts))
helper <- endsWith(bed$score, "_diff_frag")
overlap <- duplicated(bed$cluster) | duplicated(bed$cluster, fromLast = TRUE)
if (any(helper & !overlap)) stop("Counting interval without a parent tag.")
for (idx in split(which(overlap), bed$cluster[overlap])) {
    fail <- function(reason) stop("Cluster ", bed$cluster[idx[1]], ": ", reason)
    if (length(unique(bed$chr[idx])) != 1L || length(unique(bed$strand[idx])) != 1L ||
        length(unique(sub("_diff_frag$", "", bed$score[idx]))) != 1L) {
        fail("multiple chromosomes, strands or source clusters")
    }
    # Order tags and helpers from the most distal interval towards the anchor.
    plus <- bed$strand[idx[1]] == "+"
    distal <- if (plus) bed$end[idx] else -bed$start[idx]
    proximal <- if (plus) bed$start[idx] else -bed$end[idx]
    tags <- which(!helper[idx])
    gaps <- which(helper[idx])
    tags <- tags[order(distal[tags], decreasing = TRUE)]
    gaps <- gaps[order(distal[gaps], decreasing = TRUE)]
    if (length(tags) < 2L || length(gaps) != length(tags) - 1L ||
        any(distal[gaps] != head(distal[tags], -1L)) ||
        any(proximal[gaps] != tail(distal[tags], -1L)) ||
        max(proximal[tags]) >= min(distal[tags])) {
        fail("expected overlapping tags with one helper between each pair of ends")
    }

    # -O counts every read overlapping each extension. Successive differences
    # give exclusive counts. The shortest tag gets the remaining reads.
    tags <- idx[tags]
    cumulative <- rbind(counts[idx[gaps], , drop = FALSE], counts[tags[1], , drop = FALSE])
    exclusive <- cumulative - rbind(0, cumulative[-nrow(cumulative), , drop = FALSE])
    if (any(exclusive < 0)) fail("inconsistent extension counts would produce negative counts")
    counts[tags, ] <- exclusive
}

# Assign IDs once in BED order, using the identical row mask for the counts.
tags <- bed[!helper, 1:6, drop = FALSE]
tags$id <- paste0("MS-DArT_site_", seq_len(nrow(tags)))
tags$score <- 0L
write_bed(tags, snakemake@output[["bed"]])
corrected <- data.frame(Geneid = tags$id, counts[!helper, , drop = FALSE], check.names = FALSE)
fwrite(corrected, snakemake@output[["counts"]], sep = "\t")
