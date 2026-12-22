source(snakemake@input[["io"]])
counts <- read_counts(snakemake@input[["counts"]])
positive <- lapply(counts[-1], function(column) counts$Geneid[column > 0])
write_groups(positive, snakemake@output[[1]])
