# Read only the six BED fields needed by this workflow. The source WGBS
# tracks can contain additional bigBed display fields.
read_cpg <- function(path) {
    if (!file.size(path)) {
        return(data.table(chr = character(), start = integer(), end = integer(),
                          label = character(), score = numeric(), strand = character()))
    }
    x <- fread(file = path, sep = "\t", header = FALSE, quote = "", select = 1:6,
               colClasses = list(character = c(1, 4, 6)), na.strings = NULL,
               col.names = c("chr", "start", "end", "label", "score", "strand"))
    if (anyNA(x) || !is.numeric(x$start) || !is.numeric(x$end) ||
        any(!is.finite(x$start) | x$start < 0 | x$start != floor(x$start) | x$end != x$start + 1L) ||
        any(!x$strand %in% c("+", "-"))) {
        stop("Expected one-base WGBS BED records with explicit strands in ", path)
    }
    if (anyDuplicated(x, by = c("chr", "start", "strand"))) {
        stop("Duplicate WGBS calls for the same chromosome, position and strand in ", path)
    }
    x
}

cpg_counts <- function(labels) {
    # Preserve the track's reported methylation percentage for the summary.
    if (!length(labels)) {
        return(data.table(methylated = integer(), coverage = integer(), percent = numeric()))
    }
    if (any(!grepl("^[^']*'[0-9]+/[0-9]+\\([0-9]+(\\.[0-9]+)?%\\)$", labels))) {
        stop("Expected labels such as C'7/8(87.5%) in the WGBS track.")
    }
    values <- tstrsplit(sub("^[^']*'", "", labels), "[/(%]", keep = 1:3)
    x <- data.table(methylated = as.numeric(values[[1]]), coverage = as.numeric(values[[2]]),
                    percent = as.numeric(values[[3]]))
    if (any(!is.finite(x$coverage) | x$coverage < 1 | x$methylated > x$coverage |
            !is.finite(x$percent) | x$percent > 100)) {
        stop("Invalid WGBS read counts or percentages.")
    }
    x
}

cpg_fdr <- function(counts) {
    # Same upper tail as binom.test(..., alternative = "greater"), then BH
    # across the whole CpG track, before any site or depth filtering.
    p <- pbinom(counts$methylated - 1, counts$coverage, prob = 0.06, lower.tail = FALSE)
    p.adjust(p, method = "BH")
}

cpg_status <- function(fdr) {
    ifelse(fdr <= 0.01, "Methylated", "Unmethylated")
}
