source(snakemake@input[["io"]])
edge <- read_groups(snakemake@input[["edge"]])
deseq <- read_groups(snakemake@input[["deseq"]])
if (!setequal(names(edge), names(deseq))) {
    stop("edgeR and DESeq2 group names differ. Regenerate both result tables.")
}
deseq <- deseq[names(edge)]
# Require agreement on the same fragment within the same group before
# collapsing distinct fragments that happen to reach the same CpG.
consensus <- Map(intersect, edge, deseq)
sites <- unique(read_bed(snakemake@input[["sites"]])$id)
members <- strsplit(sites, "|", fixed = TRUE)
lookup <- split(rep(sites, lengths(members)), unlist(members, use.names = FALSE))
to_sites <- function(tags) {
    if (!all(tags %in% names(lookup))) stop("A reported fragment has no matching site in the BED.")
    unique(as.character(unlist(lookup[tags], use.names = FALSE)))
}
write_groups(consensus, snakemake@output[["fragments"]])
write_groups(lapply(consensus, to_sites), snakemake@output[["sites"]])

# Site-level overlap may include different fragments at the same site.
# Fixed-size circles also work for two empty sets and complete overlap.
columns <- min(3L, length(edge))
rows <- ceiling(length(edge) / columns)
svg(snakemake@output[["plot"]], width = 4.8 * columns, height = 3.8 * rows)
par(mfrow = c(rows, columns), mar = c(1, 1, 2, 1), cex = 1)
for (group in names(edge)) {
    a <- to_sites(edge[[group]])
    b <- to_sites(deseq[[group]])
    overlap <- length(intersect(a, b))
    plot.new()
    plot.window(xlim = c(-2, 2), ylim = c(-1.6, 1.5), asp = 1)
    title(main = group, cex.main = min(1.2, 30 / nchar(group)))
    symbols(c(-0.58, 0.58), c(0, 0), circles = c(1.12, 1.12), inches = FALSE,
            fg = c("#16656C", "#9A4817"), bg = c("#299D9C55", "#F3A45466"), add = TRUE)
    text(c(-1, 1), 1.31, c("edgeR", "DESeq2"), font = 2)
    text(c(-1.06, 0, 1.06), 0, c(length(a) - overlap, overlap, length(b) - overlap))
    text(0, -1.4, "Methylated sites (circles not to scale)", cex = 0.85)
}
dev.off()
