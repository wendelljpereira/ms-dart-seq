# Empty BED and intersection files are valid when a category has no members.
context_rows <- function(path, width = 6L) {
    if (!file.size(path)) {
        return(as.data.frame(matrix(character(), nrow = 0L, ncol = width)))
    }
    rows <- read.delim(path, header = FALSE, colClasses = "character", quote = "",
                       na.strings = NULL, fill = FALSE)
    if (ncol(rows) < width) stop("Too few columns in ", path)
    rows
}

context_ids <- function(path) unique(context_rows(path)$V4)

# GFF3 attributes are semicolon-separated, and their order can vary.
gff_attribute <- function(attributes, name) {
    pattern <- paste0("(^|;)", name, "=([^;]*)")
    value <- sub(paste0("^.*?", pattern, ".*$"), "\\2", attributes, perl = TRUE)
    ifelse(grepl(pattern, attributes), value, NA_character_)
}

# Translate literal fragment IDs, including sites with more than two tags.
correct_sites <- function(sites_bed_file, data) {
    bed <- context_rows(sites_bed_file)
    sites <- unique(bed$V4)
    members <- strsplit(sites, "|", fixed = TRUE)
    fragments <- unlist(members, use.names = FALSE)
    if (anyDuplicated(fragments)) stop("Fragment assigned to multiple CpGs.")
    lookup <- setNames(rep(sites, lengths(members)), fragments)
    columns <- lapply(data, function(x) {
        ids <- x[!is.na(x) & nzchar(x)]
        if (!all(ids %in% fragments)) stop("Unknown tested fragment.")
        unique(unname(lookup[ids]))
    })
    size <- max(lengths(columns))
    as.data.frame(lapply(columns, function(x) c(x, rep(NA_character_, size - length(x)))),
                  check.names = FALSE)
}

gene_names <- function(attributes) {
    genes <- gff_attribute(attributes, "Name")
    missing <- is.na(genes) | !nzchar(genes)
    genes[missing] <- gff_attribute(attributes[missing], "ID")
    if (anyNA(genes) || any(!nzchar(genes))) stop("Gene features require Name or ID attributes.")
    as.character(genes)
}
