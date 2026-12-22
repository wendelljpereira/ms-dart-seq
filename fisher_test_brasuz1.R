# Exploratory agreement and co-occurrence, separate from the study's test
# of preferential sampling in genes. See MAINTENANCE.md for the populations.
source(snakemake@input[["io"]])
source(snakemake@input[["context"]])
input <- snakemake@input
groups <- snakemake@params[["groups"]]
sites <- read_bed(input[["sites"]])
sites <- sites[sites$strand == "+", , drop = FALSE]
members <- strsplit(sites$id, "|", fixed = TRUE)
tags <- unlist(members, use.names = FALSE)
if (anyDuplicated(tags) || anyDuplicated(sites$id)) stop("Non-unique tag or site in the merged BED.")
tag_to_site <- setNames(rep(sites$id, lengths(members)), tags)
to_sites <- function(ids) unique(unname(tag_to_site[ids]))

method_sets <- function(name) {
    eligible <- read_groups(input[[paste0(name, "_eligible")]])
    hits <- read_groups(input[[name]])
    if (!setequal(names(eligible), groups) || !setequal(names(hits), groups)) {
        stop("Unexpected tissue names in ", name, " input.")
    }
    for (group in groups) {
        if (!all(eligible[[group]] %in% tags) || !all(hits[[group]] %in% eligible[[group]])) {
            stop("Unknown eligible fragment or ineligible call in ", name, " for ", group)
        }
    }
    list(eligible = eligible[groups], hits = hits[groups])
}
edge <- method_sets("edge")
deseq <- method_sets("deseq")

# Record all associations at the representative inner + cytosine. A site
# can touch several features. Count a particular feature once per tissue.
gene_rows <- context_rows(input[["genes"]], 15L)
te_rows <- context_rows(input[["tes"]], 11L)
gene_ids <- gff_attribute(gene_rows$V15, "ID")
missing <- is.na(gene_ids) | !nzchar(gene_ids)
gene_ids[missing] <- gff_attribute(gene_rows$V15[missing], "Name")
if (anyNA(gene_ids) || any(!nzchar(gene_ids))) stop("A gene has neither ID nor Name.")
# TE labels can be shared by different records. Identify genomic loci by BED
# interval, strand (when supplied) and name rather than by family name alone.
te_ids <- character()
if (nrow(te_rows)) {
    strand <- if (ncol(te_rows) >= 13L) te_rows$V12 else "."
    te_ids <- paste(te_rows$V7, te_rows$V8, te_rows$V9, strand, te_rows$V10, sep = ":")
}
associations <- function(site, kind, id) {
    if (!all(site %in% sites$id)) stop("Unrecognized site in ", kind, " overlaps.")
    unique(data.table(site = site, type = rep(kind, length(site)), id = as.character(id)))
}
genes <- associations(gene_rows$V4, "gene", gene_ids)
tes <- associations(te_rows$V4, "TE_locus", te_ids)
outside <- setdiff(sites$id, union(genes$site, tes$site))
features <- rbind(genes, tes, associations(outside, "outside_gene_and_TE", outside))
setorder(features, site, type, id)
fwrite(features, snakemake@output[["features"]], sep = "\t", quote = FALSE)

# A tissue has an eligible tag only if both methods reported a finite
# adjusted P value and log2 fold change for it. Agreement is tag-specific.
populations <- function(ids) {
    sampled <- to_sites(ids)
    list(fragment = ids, site = sampled, outside_gene_and_TE = intersect(sampled, outside),
         gene = unique(genes$id[genes$site %in% sampled]),
         TE_locus = unique(tes$id[tes$site %in% sampled]))
}
eligible <- Map(function(a, b) populations(intersect(a, b)), edge$eligible, deseq$eligible)
hits <- Map(function(a, b) populations(intersect(a, b)), edge$hits, deseq$hits)

compare <- function(unit, first, second, universe, left, right, alternative) {
    ids <- sort(unique(universe), method = "radix")
    a <- ids %in% left
    b <- ids %in% right
    key <- paste(unit, first, second, sep = "__")
    tab <- matrix(c(sum(a & b), sum(a & !b), sum(!a & b), sum(!a & !b)), nrow = 2, byrow = TRUE)
    status <- if (!length(ids)) "empty" else if (any(rowSums(tab) == 0 | colSums(tab) == 0)) {
        "constant_margin"
    } else "ok"
    estimate <- p <- NA_real_
    if (status == "ok") {
        test <- fisher.test(tab, alternative = alternative)
        estimate <- unname(test$estimate)
        p <- test$p.value
    }
    list(
        test = data.table(comparison = key, unit = unit, first = first, second = second,
                          alternative = alternative, n_eligible = length(ids), both = tab[1, 1],
                          first_only = tab[1, 2], second_only = tab[2, 1], neither = tab[2, 2],
                          odds_ratio = estimate, p_value = p, status = status),
        ids = data.table(comparison = rep(key, length(ids)), id = ids,
                         first_called = as.integer(a), second_called = as.integer(b))
    )
}

out <- list()
for (pair in combn(groups, 2L, simplify = FALSE)) {
    left <- pair[1]
    right <- pair[2]
    for (unit in names(eligible[[left]])) {
        universe <- intersect(eligible[[left]][[unit]], eligible[[right]][[unit]])
        alternative <- if (unit %in% c("fragment", "outside_gene_and_TE")) "greater" else "two.sided"
        out[[length(out) + 1L]] <- compare(unit, left, right, universe,
                                         hits[[left]][[unit]], hits[[right]][[unit]], alternative)
    }
}
for (group in groups) {
    out[[length(out) + 1L]] <- compare("fragment", paste0("edgeR_", group), paste0("DESeq2_", group),
                                     eligible[[group]]$fragment, edge$hits[[group]],
                                     deseq$hits[[group]], "two.sided")
}
results <- rbindlist(lapply(out, "[[", "test"))
results$BH <- p.adjust(results$p_value, method = "BH", n = sum(!is.na(results$p_value)))
fwrite(results, snakemake@output[["tests"]], sep = "\t", na = "NA", quote = FALSE)
fwrite(rbindlist(lapply(out, "[[", "ids")), snakemake@output[["members"]], sep = "\t", quote = FALSE)
