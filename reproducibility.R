source(snakemake@input[["io"]])
suppressPackageStartupMessages(library(ggplot2))

counts <- read_counts(snakemake@input[["counts"]])
sampled <- unique(readLines(snakemake@input[["sampled"]]))
hits <- unique(unlist(read_groups(snakemake@input[["hits"]]), use.names = FALSE))
if (!all(sampled %in% counts$Geneid) || !all(hits %in% sampled)) stop("Unknown or untested tag IDs.")
info <- library_info(names(counts)[-1], snakemake@params[["tissues"]])
info <- info[order(info$tissue, rownames(info), method = "radix"), ]
info$label <- c("leaf.ad" = "Adult leaf", "leaf.juv" = "Juvenile leaf", "wood" = "Xylem")[info$tissue]
info$short <- c("leaf.ad" = "AL", "leaf.juv" = "JL", "wood" = "XY")[info$tissue]
# Retain the actual replicate suffix if present. Use the full ID when it is not.
suffix <- sub("^.*_(ms|hp)[._-]?", "", rownames(info))
suffix[!nzchar(suffix)] <- rownames(info)[!nzchar(suffix)]

plot_density <- function() {
    svg(snakemake@output[["density"]], width = 16, height = 6)
    on.exit(dev.off())
    if (!length(sampled)) {
        plot.new()
        text(0.5, 0.5, "No tags passed the count filter")
        return(invisible(NULL))
    }
    long <- do.call(rbind, lapply(which(info$enzyme == "ms"), function(i) {
        data.frame(tissue = info$label[i], replicate = suffix[i],
                   counts = counts[counts$Geneid %in% sampled, rownames(info)[i]])
    }))
    p <- ggplot(long, aes(x = counts, colour = replicate)) +
        geom_freqpoly(bins = 30) + facet_wrap(~ tissue, nrow = 1) +
        geom_vline(xintercept = snakemake@params[["depth"]], colour = "#99332B", linetype = 2) +
        labs(x = "MspI read count", y = "Number of tags", colour = "Replicate") +
        theme_bw(base_size = 14)
    print(p)
}
plot_density()

correlations <- function(ids, enzyme, selection) {
    columns <- which(info$enzyme == enzyme)
    x <- as.matrix(counts[counts$Geneid %in% ids, rownames(info)[columns], drop = FALSE])
    n <- ncol(x)
    r <- p <- matrix(NA_real_, n, n, dimnames = list(colnames(x), colnames(x)))
    if (nrow(x) >= 3L) {
        variable <- which(apply(x, 2, sd) > 0)
        for (i in variable) {
            r[i, i] <- 1
            p[i, i] <- 0
            for (j in variable[variable > i]) {
                test <- cor.test(x[, i], x[, j], method = "pearson")
                r[i, j] <- r[j, i] <- test$estimate
                p[i, j] <- p[j, i] <- test$p.value
            }
        }
    }
    pairs <- which(upper.tri(r), arr.ind = TRUE)
    table <- data.frame(selection, enzyme, first = colnames(x)[pairs[, 1]],
                        second = colnames(x)[pairs[, 2]], n = nrow(x), r = r[pairs],
                        p_value = p[pairs])
    name <- if (enzyme == "ms") "MspI" else "HpaII"
    list(r = r, p = p, columns = columns, table = table, title = paste(selection, name))
}
panels <- list(correlations(sampled, "ms", "Sampled"), correlations(sampled, "hp", "Sampled"),
               correlations(hits, "ms", "Methylated"), correlations(hits, "hp", "Methylated"))
fwrite(rbindlist(lapply(panels, "[[", "table")), snakemake@output[["pairs"]], sep = "\t", na = "NA")

plot_panels <- function(selected, short, path) {
    rows <- length(selected) / 2
    svg(path, width = 16, height = 8 * rows)
    on.exit(dev.off())
    par(mfrow = c(rows, 2))
    for (panel in panels[selected]) {
        r <- panel$r
        p <- panel$p
        if (anyNA(r) || anyNA(p)) {
            plot.new()
            title(main = panel$title)
            text(0.5, 0.5, "Correlation requires three tags and nonconstant libraries")
            next
        }
        i <- panel$columns
        labels <- paste(if (short) info$short[i] else info$label[i], suffix[i])
        if (anyDuplicated(labels)) labels <- rownames(info)[i]
        dimnames(r) <- dimnames(p) <- list(labels, labels)
        corrplot::corrplot(r, method = "square", type = "upper", order = "hclust",
                           addCoef.col = "black", tl.col = "black", tl.srt = 45,
                           p.mat = p, sig.level = 0.01, insig = "blank",
                           title = panel$title, mar = c(0, 0, 2, 0))
    }
}
for (i in seq_len(6L)) {
    plot_panels(list(1:4, 1:2, 3:4)[[(i - 1L) %% 3L + 1L]], i > 3L,
                snakemake@output[["panels"]][i])
}
