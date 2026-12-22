"Usage: id_part3.R (--out1 <O1>) (--out2 <O2>) (--out3 <O3>) <input1> <input2>
-h --help    show this
--out1   name1    specify the name for the first output file
--out2   name2    specify the name for the second output file
--out3   name3    specify the name for the third output file
id_part3.R -h | --help  show this message
" -> doc

# load the docopt library
require(docopt)
# retrieve the command-line arguments
opts <- docopt(doc)

source("context_io.R")
genes <- context_rows(opts$`<input1>`)
hits <- context_rows(opts$`<input2>`, 15L)
exons <- genes[genes$V4 %in% hits$V4, , drop = FALSE]
outside <- genes[!genes$V4 %in% hits$V4, , drop = FALSE]

# The E. grandis v2 exon IDs start with the gene locus, followed by .v2.0.
# Count genes once even when multiple transcript isoforms overlap the site.
ids <- gff_attribute(hits$V15, "ID")
if (anyNA(ids) || any(!grepl(".v2.0.", ids, fixed = TRUE))) {
    stop("Expected E. grandis v2 exon IDs containing .v2.0. in GFF3 column 9.")
}
by_site <- split(ids, hits$V4)
loci <- lapply(by_site[exons$V4], function(x) {
    transcript <- sub("\\.v2\\.0\\..*$", "", x)
    unique(sub("^(Eucgr\\.[^.]+)\\..*$", "\\1", transcript))
})
ambiguous <- lengths(loci) > 1L
exons$V7 <- vapply(loci, paste, character(1), collapse = ";")
exons$V8 <- vapply(by_site[exons$V4], function(x) {
    paste(unique(sub("^.*\\.v2\\.0\\.", "", x)), collapse = ";")
}, character(1))

write.table(exons[!ambiguous, , drop = FALSE], opts$O1, col.names = FALSE,
            row.names = FALSE, quote = FALSE, sep = "\t")
write.table(exons[ambiguous, , drop = FALSE], opts$O2, col.names = FALSE,
            row.names = FALSE, quote = FALSE, sep = "\t")
write.table(outside, opts$O3, col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
