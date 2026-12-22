source(snakemake@input[["io"]])
sites <- read_bed(snakemake@input[["sites"]])
groups <- read_groups(snakemake@input[["consensus"]])
ids <- unique(unlist(groups, use.names = FALSE))
if (!all(ids %in% sites$id)) stop("Consensus contains unknown site IDs.")
selected <- sites[sites$id %in% ids, , drop = FALSE]
write_bed(selected, snakemake@output[[1]])
write_bed(selected[selected$strand == "+", , drop = FALSE], snakemake@output[[2]])
