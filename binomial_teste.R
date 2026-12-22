source(snakemake@input[["io"]])
source(snakemake@input[["functions"]])

cpg <- read_cpg(snakemake@input[["bed"]])
cpg[["score"]] <- cpg_fdr(cpg_counts(cpg$label))
write_bed(cpg, snakemake@output[[1]])
