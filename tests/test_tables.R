# Run from the project root with Rscript --vanilla tests/test_tables.R.
# Supply only the Snakemake slots used by these scripts.
source("workflow_io.R")
setClass("TestJob", slots = c(input = "list", output = "list", params = "list"))
rule <- function(script, input, output, params = list()) {
    input$io <- "workflow_io.R"
    snakemake <- new("TestJob", input = input, output = output, params = params)
    sys.source(script, envir = environment())
}
expect_error <- function(expr, part) {
    error <- tryCatch(expr, error = identity)
    stopifnot(inherits(error, "error"), grepl(part, conditionMessage(error), fixed = TRUE))
}

# Two libraries, opposite strands, shuffled featureCounts rows and BED records.
check_counts <- function(n, strand) {
    distal <- seq(10L * n, 10L, by = -10L)
    start <- c(rep(0L, n), distal[-1])
    end <- c(distal, head(distal, -1))
    if (strand == "-") {
        end <- 500L - start
        start <- 500L - c(distal, head(distal, -1))
    }
    bed <- data.frame(chr = "001", start, end, id = paste0("tag", seq_along(start)),
                      score = c(rep("7", n), rep("7_diff_frag", n - 1L)), strand, cluster = 42)
    expected <- seq_len(n)
    values <- c(rep(sum(expected), n), head(cumsum(expected), -1))
    raw <- data.frame(Geneid = bed$id, Chr = bed$chr, Start = start + 1L, End = end,
                      Strand = strand, Length = end - start, a = values, b = 3L * values)
    inputs <- list(bed = tempfile(), counts = tempfile(), labels = tempfile())
    writeLines(c("mapping/b_combined.bam,b", "a,a"), inputs$labels)
    outputs <- list(bed = tempfile(), counts = tempfile())
    write_bed(bed[rev(seq_len(nrow(bed))), ], inputs$bed)
    fwrite(raw, inputs$counts, sep = "\t")
    correct <- function() rule("counts_correction.R", inputs, outputs)
    correct()
    fixed <- read_bed(outputs$bed)
    result <- read_counts(outputs$counts)
    stopifnot(identical(fixed$id, result$Geneid), all(fixed$chr == "001"),
              identical(fixed$start, rev(head(start, n))), identical(fixed$end, rev(head(end, n))),
              identical(result$a, rev(expected)), identical(result$b, rev(3L * expected)))
    if (n == 2L) {
        writeLines(c("a,a", "a,different"), inputs$labels)
        expect_error(correct(), "distinct library")
        writeLines(c("a,a", "b,b"), inputs$labels)
        raw$a[3] <- 100L
        fwrite(raw, inputs$counts, sep = "\t")
        expect_error(correct(), "negative counts")
        write_bed(bed[1:2, ], inputs$bed)
        fwrite(raw[1:2, ], inputs$counts, sep = "\t")
        expect_error(correct(), "Cluster 42")
        fwrite(raw[1, ], inputs$counts, sep = "\t")
        expect_error(correct(), "one-to-one")
    }
}
for (strand in c("+", "-")) {
    for (n in c(1L, 2L, 3L, 4L, 5L, 8L)) check_counts(n, strand)
}

# Exact boundaries, missing neighbours, same coordinates on distinct scaffolds
# and an intervening PstI site that must block the more distant MspI.
inputs <- list(bed = tempfile(), sites = tempfile(), counts = tempfile())
outputs <- list(fragments = tempfile(), targets = tempfile(), counts = tempfile())
writeLines(c("01\t0\t34\ta\t0\t+", "01\t30\t60\tb\t0\t-",
             "01\t10\t15\tc\t0\t+", "01\t51\t80\td\t0\t+",
             "1\t0\t20\te\t0\t+", "01\t0\t18\tf\t0\t-"), inputs$bed)
writeLines(c("01\t30\t34\tMspI\t0\t+", "01\t16\t22\tPstI\t0\t+",
             "01\t30\t34\tMspI\t0\t-"), inputs$sites)
fwrite(data.frame(Geneid = letters[1:6], a = 5, b = 0), inputs$counts, sep = "\t")
search_sites <- function() rule("marks_closest_restriction_site_search.R", inputs, outputs)
search_sites()
targets <- read_bed(outputs$targets)
stopifnot(identical(targets$id, c("a", "b", "a", "b")),
          identical(targets$start, c(31L, 31L, 32L, 32L)),
          identical(targets$strand, c("+", "+", "-", "-")),
          identical(read_counts(outputs$counts, ",")$Geneid, c("a", "b")))
writeLines(character(), inputs$sites)
search_sites()
stopifnot(file.size(outputs$targets) == 0L, file.size(outputs$fragments) == 0L,
          !nrow(read_counts(outputs$counts, ",")))

# Different column orders, padding, a group empty in one method, literal tag
# matching and two methods calling different fragments of the same site.
inputs <- list(edge = tempfile(), deseq = tempfile(), sites = tempfile())
outputs <- list(fragments = tempfile(), sites = tempfile(), plot = tempfile(fileext = ".svg"))
compare <- function() rule("edger_vs_deseq2.R", inputs, outputs)
writeLines(c("chr\t1\t2\tt1|t2|t3\t0\t+", "chr\t2\t3\tt1|t2|t3\t0\t-",
             "chr\t20\t21\tt10|t11\t0\t+"), inputs$sites)
write_groups(list(A = c("t1", "t2"), B = "t10", C = character(), D = "t1"), inputs$edge)
write_groups(list(C = "t10", D = "t2", B = "t10", A = "t2"), inputs$deseq)
compare()
stopifnot(identical(read_groups(outputs$fragments),
                    list(A = "t2", B = "t10", C = character(), D = character())),
          identical(read_groups(outputs$sites),
                    list(A = "t1|t2|t3", B = "t10|t11", C = character(), D = character())),
          file.size(outputs$plot) > 0L)
write_groups(list(only = character()), inputs$edge)
expect_error(compare(), "group names differ")
write_groups(list(only = character()), inputs$deseq)
writeLines(character(), inputs$sites)
compare()
final <- list(tempfile(), tempfile())
rule("make_bed_methylated_sites.R",
     list(sites = inputs$sites, consensus = outputs$sites), final)
stopifnot(identical(read_groups(outputs$sites), list(only = character())),
          all(file.size(unlist(final)) == 0L), file.size(outputs$plot) > 0L)
cat("Count, coordinate, consensus and empty-table tests passed.\n")
