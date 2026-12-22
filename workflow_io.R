# Common readers and writers for workflow tables. Preserve chromosome and sample
# names literally, including leading zeroes, punctuation and numeric names.
if (exists("snakemake") && length(snakemake@log)) {
    job_log <- file(snakemake@log[[1]], open = "wt")
    sink(job_log, type = "message")
}
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)

read_bed <- function(path, clustered = FALSE) {
    bed <- data.frame(chr = character(), start = integer(), end = integer(),
                      id = character(), score = character(), strand = character())
    if (clustered) bed$cluster <- character()
    if (file.size(path) == 0L) return(bed)
    bed <- fread(file = path, header = FALSE, sep = "\t", quote = "", na.strings = NULL,
                 col.names = names(bed), colClasses = unname(vapply(bed, class, "")),
                 data.table = FALSE)
    if (anyNA(bed) || any(bed$start < 0 | bed$end <= bed$start) ||
        !all(bed$strand %in% c("+", "-"))) {
        stop("Invalid BED coordinate or strand in ", path)
    }
    bed
}

write_bed <- function(bed, path) {
    fwrite(bed, file = path, sep = "\t", col.names = FALSE, quote = FALSE)
}

read_counts <- function(path, sep = "\t", feature_counts = FALSE) {
    counts <- fread(file = path, header = TRUE, sep = sep, check.names = FALSE,
                    skip = if (feature_counts) "Geneid\t" else 0L,
                    colClasses = if (feature_counts) list(character = c(1, 2, 5)) else list(character = 1),
                    data.table = FALSE)
    first <- if (feature_counts) 7L else 2L
    if (names(counts)[1] != "Geneid" || ncol(counts) < first ||
        anyDuplicated(names(counts)) || anyNA(counts$Geneid) || anyDuplicated(counts$Geneid)) {
        stop("Expected unique Geneid values and sample columns in ", path)
    }
    for (i in first:ncol(counts)) {
        x <- counts[[i]]
        if (!length(x)) counts[[i]] <- integer()
        else if (!is.numeric(x) || any(!is.finite(x) | x < 0 | x != floor(x))) {
            stop("Expected non-negative integer counts for ", names(counts)[i])
        }
    }
    counts
}

# Emit one column per configured group, even if no group has a hit.
write_groups <- function(groups, path) {
    n <- max(lengths(groups))
    padded <- lapply(groups, function(ids) c(ids, rep(NA_character_, n - length(ids))))
    write.table(as.data.frame(padded, check.names = FALSE), path, sep = "\t",
                quote = FALSE, row.names = FALSE)
}

read_groups <- function(path) {
    groups <- read.delim(path, check.names = FALSE, colClasses = "character", quote = "")
    if (anyDuplicated(names(groups)) || any(!nzchar(names(groups)))) {
        stop("Expected distinct group names in ", path)
    }
    lapply(groups, function(ids) unique(ids[!is.na(ids) & nzchar(ids)]))
}

# The sample key maps a BAM (or its FASTQ ID) to a literal study label.
# Never treat data from this file as a sed pattern or shell command.
library_labels <- function(path, bams) {
    key <- fread(file = path, header = FALSE, sep = ",", colClasses = "character",
                 na.strings = NULL, data.table = FALSE)
    if (ncol(key) != 2L) stop("Expected a two-column library key.")
    if (identical(key[[1]][1], "bam_name") && identical(key[[2]][1], "sample_name")) {
        key <- key[-1, , drop = FALSE]
    }
    bam_id <- function(x) sub("_combined\\.bam$", "", basename(x))
    ids <- bam_id(key[[1]])
    targets <- bam_id(bams)
    labels <- key[[2]]
    if (anyDuplicated(ids) || anyDuplicated(targets) || !setequal(ids, targets) ||
        anyDuplicated(labels) || any(!grepl("^[A-Za-z0-9_.-]+$", labels))) {
        stop("Expected one distinct library label per input BAM. Check ", path)
    }
    labels[match(targets, ids)]
}

# The historical PCA and model code use the first three fields for sample
# metadata and the first two characters of field four for the enzyme.
library_info <- function(labels, tissues) {
    parts <- strsplit(labels, "_", fixed = TRUE)
    info <- lapply(parts, function(fields) {
        prefix <- head(fields, 3L)
        tissue <- intersect(tissues, prefix)
        enzyme <- substr(fields[4L], 1L, 2L)
        if (!"BRASUZ1" %in% prefix || length(tissue) != 1L ||
            !enzyme %in% c("ms", "hp") || any(!nzchar(prefix))) {
            stop("Expected BRASUZ1, one tissue and a fourth field starting with ms or hp in ",
                 paste(fields, collapse = "_"))
        }
        data.frame(tissue = tissue, enzyme = enzyme)
    })
    info <- do.call(rbind, info)
    rownames(info) <- labels
    if (any(table(factor(info$tissue, levels = tissues),
                  factor(info$enzyme, levels = c("ms", "hp"))) < 2L)) {
        stop("Each tissue needs replicated MspI and HpaII libraries.")
    }
    info
}
