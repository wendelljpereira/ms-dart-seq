source(snakemake@input[["io"]])

sites <- read_bed(snakemake@input[["sites"]])
plus <- sites[sites$strand == "+", , drop = FALSE]
minus <- sites[sites$strand == "-", , drop = FALSE]
if (anyDuplicated(plus$id) || anyDuplicated(minus$id) || !setequal(plus$id, minus$id)) {
    stop("Expected one pair of internal cytosines per merged MS-DArT site.")
}
minus <- minus[match(plus$id, minus$id), , drop = FALSE]
if (any(plus$chr != minus$chr | plus$start < 1L | plus$start + 1L != minus$start |
        plus$end != minus$start | minus$end != minus$start + 1L)) {
    stop("Invalid internal CpG coordinates in the merged BED.")
}

plus$start <- plus$start - 1L
plus$end <- plus$end + 2L
write_bed(plus, snakemake@output[[1]])
