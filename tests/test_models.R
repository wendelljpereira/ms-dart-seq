# Exercise the shared filter, empty tissue and unestimable result paths.
source("workflow_io.R")
source("study_models.R")
setClass("ModelJob", slots = c(input = "list", output = "list", params = "list"))
tissues <- c("leaf.ad", "leaf.juv", "wood")
groups <- paste0("BRASUZ1_", tissues)
labels <- unlist(lapply(groups, function(group) paste(group, c("1_hp", "2_hp", "1_ms", "2_ms"), sep = "_")))
ids <- c("below", "boundary", "missing_fdr", "missing_effect", "negative")
x <- matrix(0L, nrow = 5L, ncol = length(labels), dimnames = list(ids, labels))
# Repeat the same counts in all groups, except for one tissue with no depth.
x[, 5:8] <- x[, 9:12] <- x[, 1:4] <- matrix(c(90, 90, 2, 2, 0, 0, 2, 4,
                                              5, 5, 3, 3, 1, 1, 5, 5, 20, 20, 5, 5),
                                            nrow = 5L, byrow = TRUE)
x[, 7:8] <- 1L
job <- new("ModelJob", input = list(intersection = tempfile(), counts = tempfile()),
           params = list(tissues = tissues, min_msp = 3, fdr = 0.05, log_fold_change = 2),
           output = list(marks = tempfile(), eligible = tempfile(), stats = tempfile(),
                         dispersions = tempfile(), passed = vapply(groups, function(g) tempfile(), "")))
write_groups(setNames(rep(list(ids), 3L), rev(groups)), job@input$intersection)
fwrite(data.frame(Geneid = ids, x, check.names = FALSE), job@input$counts, sep = ",")
mock <- function(counts, enzyme) {
    stopifnot(identical(rownames(counts), ids[-1]), all(as.character(enzyme) == c("hp", "hp", "ms", "ms")))
    list(ids = rownames(counts), log2fc = c(2, 8, NA, -5), fdr = c(0.05, NA, 0, 0), dispersion = 0.1)
}
run_study(job, mock, "edgeR")
hits <- read_groups(job@output$marks)
tested <- read_groups(job@output$eligible)
stopifnot(identical(hits[[1]], "boundary"), !length(hits[[2]]), identical(hits[[3]], "boundary"),
          identical(tested[[1]], c("boundary", "negative")), !length(tested[[2]]),
          identical(readLines(job@output$passed[1]), ids[-1]), file.size(job@output$passed[2]) == 0L)
stopifnot(count_summary(c(0, 0, 0))$IC95inf == 0, is.na(count_summary(3)$IC95inf),
          is.na(count_summary(numeric())$mean))
cat("Synthetic model filter and eligibility tests passed.\n")
