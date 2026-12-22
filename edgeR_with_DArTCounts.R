source(snakemake@input[["io"]])
source(snakemake@input[["models"]])
suppressPackageStartupMessages(library(edgeR))

fit_edge <- function(counts, enzyme) {
    data <- estimateDisp(DGEList(counts = counts, group = enzyme))
    tags <- exactTest(data, pair = c("hp", "ms"))
    tab <- topTags(tags, n = Inf)$table
    list(ids = rownames(tab), fdr = tab$FDR, log2fc = tab$logFC,
         dispersion = data$common.dispersion)
}
run_study(snakemake, fit_edge, "edgeR")
