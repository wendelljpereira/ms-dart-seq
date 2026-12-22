# The two methods use the same input selection and output conventions.
# A zero-hit tissue stays in the tables so subsequent columns cannot shift.
count_summary <- function(x) {
    n <- length(x)
    avg <- if (n) mean(x) else NA_real_
    std <- sd(x)
    error <- if (n > 1L) std / sqrt(n) else NA_real_
    margin <- if (n > 1L) qt(0.975, n - 1L) * error else NA_real_
    q <- quantile(x, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
    data.frame(n = n, mean = avg, IC95inf = avg - margin, IC95sup = avg + margin,
               var = var(x), std.dev. = std, std.err. = error,
               CV = if (n && avg != 0) 100 * std / avg else NA_real_,
               min = q[1], max = q[5], Q1 = q[2], median = q[3], Q3 = q[4], sum.y. = sum(x))
}

run_study <- function(job, fit, method) {
    params <- job@params
    tissues <- params[["tissues"]]
    groups <- paste0("BRASUZ1_", tissues)
    eligible <- read_groups(job@input[["intersection"]])
    if (!setequal(names(eligible), groups)) stop("Intersection has unexpected tissue names.")
    counts <- read_counts(job@input[["counts"]], ",")
    rownames(counts) <- counts$Geneid
    matrix <- as.matrix(counts[, -1, drop = FALSE])
    info <- library_info(colnames(matrix), tissues)
    hits <- setNames(vector("list", length(groups)), groups)
    eligible_ids <- hits
    summaries <- vector("list", length(groups))
    dispersions <- setNames(rep(NA_real_, length(groups)), groups)

    for (i in seq_along(groups)) {
        columns <- info$tissue == tissues[i]
        enzyme <- factor(info$enzyme[columns], levels = c("hp", "ms"))
        x <- matrix[rownames(matrix) %in% eligible[[groups[i]]], columns, drop = FALSE]
        depth <- rowMeans(x[, enzyme == "ms", drop = FALSE])
        x <- x[depth >= params[["min_msp"]], , drop = FALSE]
        writeLines(as.character(rownames(x)), job@output[["passed"]][i])
        message(method, " ", groups[i], " passing tags: ", nrow(x))

        ids <- character()
        tested <- character()
        if (nrow(x)) {
            if (any(colSums(x) == 0)) {
                stop("Cannot estimate library sizes with a zero-total library in ", groups[i])
            }
            result <- fit(x, enzyme)
            estimable <- is.finite(result$fdr) & is.finite(result$log2fc)
            tested <- result$ids[estimable]
            keep <- estimable & result$fdr <= params[["fdr"]] &
                    result$log2fc >= params[["log_fold_change"]]
            ids <- result$ids[keep]
            dispersions[i] <- result$dispersion
        }
        hits[[i]] <- ids
        eligible_ids[[i]] <- tested
        summaries[[i]] <- do.call(rbind, lapply(colnames(x), function(name) {
            row <- count_summary(x[ids, name])
            rownames(row) <- name
            row
        }))
    }

    write_groups(hits, job@output[["marks"]])
    write_groups(eligible_ids, job@output[["eligible"]])
    write.table(do.call(rbind, summaries), job@output[["stats"]], quote = FALSE, sep = "\t")
    if (method == "edgeR") {
        write.table(data.frame(Common_dispersion = dispersions), job@output[["dispersions"]],
                    quote = FALSE, sep = "\t")
    }
}
