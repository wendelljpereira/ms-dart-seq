source(snakemake@input[["io"]])
suppressPackageStartupMessages(library(ggplot2))

counts <- read_counts(snakemake@input[["counts"]], ",")
info <- library_info(names(counts)[-1], snakemake@params[["tissues"]])
shared <- read_groups(snakemake@input[["intersection"]])
consensus <- read_groups(snakemake@input[["consensus"]])
all_libraries <- rep(TRUE, nrow(info))

plot_pca <- function(ids, libraries, title, path) {
    # As in the study, observations are libraries and features are raw tag
    # counts, centred and scaled. Constant tags cannot be scaled.
    x <- t(as.matrix(counts[counts$Geneid %in% ids, -1, drop = FALSE]))
    x <- x[libraries, , drop = FALSE]
    variable <- vapply(seq_len(ncol(x)), function(k) sd(x[, k]) > 0, logical(1))
    svg(path, width = 10, height = 7, pointsize = 12)
    on.exit(dev.off())
    if (sum(variable) < 2L) {
        plot.new()
        title(main = title)
        text(0.5, 0.5, "PCA requires at least two variable tags")
        return(invisible(NULL))
    }
    fit <- prcomp(x[, variable, drop = FALSE], scale. = TRUE, center = TRUE)
    variance <- 100 * fit$sdev^2 / sum(fit$sdev^2)
    points <- cbind(info[libraries, , drop = FALSE], as.data.frame(fit$x[, 1:2]))
    p <- ggplot(points, aes(PC1, PC2, colour = tissue)) +
        geom_point(aes(shape = enzyme), size = 3) +
        scale_colour_manual(values = c("leaf.ad" = "#0072B2", "leaf.juv" = "#009E73", wood = "#D55E00")) +
        labs(title = title, x = sprintf("PC1 (%.1f%%)", variance[1]),
             y = sprintf("PC2 (%.1f%%)", variance[2]), colour = "Tissue", shape = "Library") +
        theme_bw(base_size = 14)
    if (all(table(points$tissue) > 3L)) {
        p <- p + stat_ellipse(aes(group = tissue), type = "norm", show.legend = FALSE)
    }
    print(p)
}

hits <- unique(unlist(consensus, use.names = FALSE))
plot_pca(Reduce(intersect, shared), all_libraries, "Shared MS-DArT tags", snakemake@output[[1]])
plot_pca(hits, all_libraries, "Consensus tags", snakemake@output[[2]])
plot_pca(hits, info$enzyme == "ms", "Consensus tags in MspI libraries", snakemake@output[[3]])
