# Synthetic WGBS tests. Run from the repository root.
source("workflow_io.R")
source("wgbs.R")
setClass("WgbsJob", slots = c(input = "list", output = "list"))
rule <- function(script, input, output) {
    input$io <- "workflow_io.R"
    input$functions <- "wgbs.R"
    snakemake <- new("WgbsJob", input = input, output = output)
    sys.source(script, envir = environment())
}
expect_error <- function(expr, part) {
    err <- tryCatch(expr, error = identity)
    stopifnot(inherits(err, "error"), grepl(part, conditionMessage(err), fixed = TRUE))
}

# The upper tail and global BH correction must agree with direct binomial tests.
counts <- data.frame(methylated = c(0, 1, 2, 5, 7, 9, 100), coverage = c(1, 3, 2, 8, 8, 100, 100))
p <- mapply(function(x, n) binom.test(x, n, p = 0.06, alternative = "greater")$p.value,
            counts$methylated, counts$coverage)
stopifnot(isTRUE(all.equal(cpg_fdr(counts), p.adjust(p, "BH"))))
stopifnot(identical(cpg_status(c(0.01, 0.01001)), c("Methylated", "Unmethylated")))
expect_error(cpg_counts("invalid"), "Expected labels")
expect_error(cpg_counts("C'6/5(100%)"), "Invalid WGBS")
expect_error(cpg_counts("C'0/0(0%)"), "Invalid WGBS")

# Two tissues deliberately precede the adult leaf column. One site is merged.
sites <- tempfile()
raw <- tempfile()
calls <- tempfile()
motifs <- tempfile()
adjusted <- tempfile()
outputs <- list(details = tempfile(), summary = tempfile())
ids <- c("site1", "site2|site3", "site4", "site5", "site6", "site7", "site8", "site9")
write_groups(list(BRASUZ1_wood = "site5", BRASUZ1_leaf.juv = "site4",
                  BRASUZ1_leaf.ad = ids[-4]), calls)
cytosines <- do.call(rbind, lapply(seq_along(ids), function(i) {
    position <- i * 20 + 1:2
    data.frame(chr = "001", start = position, end = position + 1,
               id = ids[i], score = 0, strand = c("+", "-"))
}))
write_bed(cytosines, sites)
recover <- function() rule("recover_the_restriction_site_of_each_dart_site.R", list(sites = sites), list(motifs))
recover()
stopifnot(all(read_bed(motifs)$start == seq_along(ids) * 20))
rows <- cytosines
rows$id <- c("C'8/8(100%)", "C'8/8(100%)",   # full
             "C'0/8(0%)", "C'7/8(87.5%)",    # hemi
             "C'1/10(10%)", "C'0/8(0%)",     # negative, exact bin boundary
             "C'7/8(87.5%)", "C'0/8(0%)",    # wood only
             "C'2/2(100%)", "C'8/8(100%)",   # insufficient coverage
             rep("C'8/8(100%)", 6L))
rows$strand[12] <- "+"                      # missing minus strand
rows$chr[14] <- "1"                        # a different chromosome from 001
rows$start[16] <- rows$start[16] + 1       # outer cytosine
rows$end[16] <- rows$end[16] + 1
write_bed(rows[rev(seq_len(nrow(rows))), ], raw)
test <- function() rule("binomial_teste.R", list(bed = raw), list(adjusted))
validate <- function() rule("cpgs_validation.R", list(sites = motifs, cpg = adjusted, consensus = calls), outputs)
test()
validate()
details <- read.delim(outputs$details)
summary <- read.delim(outputs$summary)
stopifnot(identical(details$msdartseq, ids[1:4]),
          identical(details$restrict_site_status, c("Full-methylated", "Hemi-methylated",
                                                   "Unmethylated", "Hemi-methylated")),
          identical(details$most_methylated_CpG, c(100, 87.5, 10, 87.5)),
          identical(summary$classification_meth_CpG, c(10L, 9L, 1L)), all(summary$freq == 1L))

rows$id[1:2] <- "C'0/8(0%)"
write_bed(rows, raw)
test()
validate()
stopifnot(read.delim(outputs$details)$restrict_site_status[1] == "Unmethylated")
write_bed(rbind(rows, rows[1, ]), raw)
expect_error(test(), "Duplicate WGBS")
write_bed(cytosines[-1, ], sites)
expect_error(recover(), "one pair")
write_bed(cytosines, sites)
recover()
writeLines(character(), raw)
test()
validate()
stopifnot(!nrow(read.delim(outputs$details)), !nrow(read.delim(outputs$summary)))
writeLines(character(), sites)
write_groups(list(BRASUZ1_leaf.ad = character()), calls)
recover()
validate()
stopifnot(!nrow(read.delim(outputs$details)), !nrow(read.delim(outputs$summary)))
cat("Synthetic WGBS tests passed.\n")
