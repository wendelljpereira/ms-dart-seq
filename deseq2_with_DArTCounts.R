source(snakemake@input[["io"]])
source(snakemake@input[["models"]])
suppressPackageStartupMessages(library(DESeq2))

fit_deseq <- function(counts, enzyme) {
    columns <- data.frame(condition = enzyme, row.names = colnames(counts))
    data <- DESeqDataSetFromMatrix(counts, columns, design = ~ condition)
    tab <- results(DESeq(data), contrast = c("condition", "ms", "hp"))
    list(ids = rownames(tab), fdr = tab$padj, log2fc = tab$log2FoldChange, dispersion = NA_real_)
}
run_study(snakemake, fit_deseq, "DESeq2")
