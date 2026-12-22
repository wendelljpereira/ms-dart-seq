"Usage: genes_with_GBM.R <input1> <input2> <input3> <input4> <input5> <input6> <input7> <input8>
-h --help    show this
genes_with_GBM.R -h | --help  show this message
" -> doc

# load the necessary packages
require(docopt)
opts <- docopt(doc)
source("context_io.R")

sampled <- unique(readLines(opts$`<input1>`))
annotation <- read.csv(opts$`<input2>`, colClasses = "character")
gbm <- unique(annotation$gene[annotation$class == "CG-gbm"])
message("Sampled genes with GbM: ", length(intersect(sampled, gbm)), " / ", length(sampled))

hits <- context_rows(opts$`<input3>`, 15L)
shared <- read.delim(opts$`<input4>`, colClasses = "character")
sites <- correct_sites(opts$`<input5>`, shared)
in_gbm <- hits$V4 %in% sites$BRASUZ1_leaf.ad & gene_names(hits$V15) %in% intersect(sampled, gbm)
message("Shared sampled sites in genes with GbM: ", length(unique(hits$V4[in_gbm])))
message("Genes with GbM and a shared site: ", length(unique(gene_names(hits$V15[in_gbm]))))

# Count distinct loci without a ten-column ceiling or NA padding.
loci <- lapply(c(opts$`<input6>`, opts$`<input7>`, opts$`<input8>`), function(path) {
    data <- read.delim(path, colClasses = "character")
    if (!all(c("locus", "gene_name") %in% names(data))) stop("Missing gene or locus column in ", path)
    unlist(strsplit(data$locus[data$gene_name %in% gbm], ",", fixed = TRUE), use.names = FALSE)
})
ids <- trimws(unique(unlist(loci, use.names = FALSE)))
message("Methylated sites in genes with GbM: ", length(unique(ids[!is.na(ids) & nzchar(ids)])))
