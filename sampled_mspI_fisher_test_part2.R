source(snakemake@input[["io"]])
source(snakemake@input[["context"]])
input <- snakemake@input
genome <- read_bed(input[["genome"]])
all_genes <- context_rows(input[["genomic_genes"]], 15L)
sampled_hits <- context_rows(input[["sampled_genes"]], 15L)
sites <- read_bed(input[["sampled"]])
sites <- sites[sites$strand == "+", , drop = FALSE]
methylated <- context_ids(input[["methylated"]])
tested <- readLines(input[["tested"]])

# Compare the same one-base interval in the genomic and sampled populations.
# A CpG with multiple gene hits or multiple tags remains a single site.
genome_keys <- paste(genome$chr, genome$start, sep = "\t")
gene_keys <- unique(paste(all_genes$V1, all_genes$V2, sep = "\t"))
if (!nrow(all_genes)) gene_keys <- character()
site_keys <- paste(sites$chr, sites$start, sep = "\t")
if (!nrow(sites)) site_keys <- character()
if (!nrow(genome) || anyDuplicated(genome_keys) || anyDuplicated(site_keys) ||
    !all(site_keys %in% genome_keys) || !all(gene_keys %in% genome_keys)) {
    stop("Expected distinct, matched genomic and sampled CpG positions.")
}
in_genes <- unique(sampled_hits$V4)
if (!setequal(in_genes, sites$id[site_keys %in% gene_keys])) {
    stop("Inconsistent gene assignments between sampled and genomic CpGs.")
}
members <- strsplit(sites$id, "|", fixed = TRUE)
fragments <- unlist(members, use.names = FALSE)
common <- unique(rep(sites$id, lengths(members))[fragments %in% tested])
if (!all(tested %in% fragments) || !all(methylated %in% common)) {
    stop("Inconsistent fragment and site IDs for the sampling test.")
}

# The publication reported 307 ambiguous sites. Derive the actual set in
# this run, and omit each ID once from the methylation comparison only.
excluded <- union(context_ids(input[["overlapping_genes"]]), context_ids(input[["overlapping_tes"]]))
if (!all(excluded %in% intersect(methylated, in_genes))) {
    stop("Ambiguous sites must be methylated sites overlapping a gene.")
}
writeLines(excluded, snakemake@output[["excluded"]])
genes <- gene_names(sampled_hits$V15)
writeLines(unique(as.character(genes)), snakemake@output[["names"]])

# Columns are selected and other sites. Rows are genic and intergenic.
compare <- function(label, population, genic, selected) {
    if (!all(selected %in% population)) stop("Selected sites outside population in ", label)
    a <- sum(selected %in% genic)
    b <- length(selected) - a
    c <- sum(population %in% genic) - a
    d <- length(population) - a - b - c
    tab <- matrix(c(a, b, c, d), nrow = 2)
    estimable <- all(rowSums(tab) > 0L) && all(colSums(tab) > 0L)
    p <- function(alt) if (estimable) fisher.test(tab, alternative = alt)$p.value else NA_real_
    data.frame(comparison = label, genic_selected = a, intergenic_selected = b,
               genic_other = c, intergenic_other = d, greater = p("greater"),
               two_sided = p("two.sided"))
}
results <- rbind(
    compare("sampled", genome_keys, gene_keys, site_keys),
    compare("shared", genome_keys, gene_keys, site_keys[sites$id %in% common]),
    compare("methylated", setdiff(common, excluded), in_genes, setdiff(methylated, excluded))
)
fwrite(results, snakemake@output[["tests"]], sep = "\t", na = "NA")
