source(snakemake@input[["io"]])
source(snakemake@input[["functions"]])

sites <- read_bed(snakemake@input[["sites"]])
cpg <- read_cpg(snakemake@input[["cpg"]])
calls <- read_groups(snakemake@input[["consensus"]])
adult <- "BRASUZ1_leaf.ad"
if (!adult %in% names(calls)) stop("Missing BRASUZ1 adult-leaf consensus column.")
if (!all(calls[[adult]] %in% sites$id)) stop("Unknown adult-leaf sites in consensus.")
if (!is.numeric(cpg$score) || any(cpg$score < 0 | cpg$score > 1)) stop("Invalid WGBS FDR.")
if (any(sites$strand != "+" | sites$end - sites$start != 4L)) stop("Expected four-base CCGG sites.")

# Require both internal cytosines at their actual positions and strands.
# A neighbouring record or a second record on one strand cannot supply a pair.
pair_index <- function(offset, sense) {
    query <- data.table(chr = sites$chr, start = sites$start + offset,
                        strand = rep(sense, nrow(sites)))
    cpg[query, on = c("chr", "start", "strand"), which = TRUE]
}
i <- pair_index(1L, "+")
j <- pair_index(2L, "-")
both <- !is.na(i) & !is.na(j)
i <- i[both]
j <- j[both]
p <- cpg_counts(cpg$label[i])
m <- cpg_counts(cpg$label[j])
p_status <- cpg_status(cpg$score[i])
m_status <- cpg_status(cpg$score[j])
n_methylated <- (p_status == "Methylated") + (m_status == "Methylated")
status <- c("Unmethylated", "Hemi-methylated", "Full-methylated")[n_methylated + 1L]
level <- pmax(p$percent, m$percent)
hemi <- n_methylated == 1L
level[hemi] <- ifelse(p_status[hemi] == "Methylated", p$percent[hemi], m$percent[hemi])

details <- data.table(
    msdartseq = sites$id[both],
    CpG_plus.meth_level_CpG1 = p$percent,
    CpG_plus.n_of_reads_CpG_plus = p$coverage,
    CpG_plus_met_status = p_status,
    CpG_minus.meth_level_CpG2 = m$percent,
    CpG_minus.n_of_reads_CpG_minus = m$coverage,
    CpG_minus_met_status = m_status,
    restrict_site_status = status,
    most_methylated_CpG = level
)
details <- details[p$coverage >= 3 & m$coverage >= 3]
fwrite(details, snakemake@output[["details"]], sep = "\t", quote = FALSE)

validated <- details[msdartseq %in% calls[[adult]]]
validated[, classification_meth_CpG := cut(most_methylated_CpG, breaks = seq(0, 100, 10),
                                           include.lowest = TRUE, labels = FALSE)]
totals <- validated[, .(freq = .N), by = .(restrict_site_status, classification_meth_CpG)]
setorder(totals, restrict_site_status, classification_meth_CpG)
fwrite(totals, snakemake@output[["summary"]], sep = "\t", quote = FALSE)
