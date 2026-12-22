source(snakemake@input[["io"]])
positive <- read_groups(snakemake@input[["positive"]])
tissues <- snakemake@params[["tissues"]]
info <- library_info(names(positive), tissues)
counts <- read_counts(snakemake@input[["counts"]], ",")
if (!setequal(names(positive), names(counts)[-1])) stop("Sample names differ between count tables.")

# As in the study, require positive counts in ALL MspI libraries. Keep only
# tags that actually have an associated MspI site before testing by tissue.
shared <- Reduce(intersect, positive[info$enzyme == "ms"])
tested <- counts$Geneid[counts$Geneid %in% shared]
groups <- setNames(rep(list(tested), length(tissues)), paste0("BRASUZ1_", tissues))
write_groups(groups, snakemake@output[["intersection"]])
writeLines(tested, snakemake@output[["tested"]])
