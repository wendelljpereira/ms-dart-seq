require(GenomicRanges)
require(ggbio)
require(Gviz)
require(rtracklayer)
require(gdata)

source("context_io.R")

# Each plotting job owns its scratch files, even in a parallel run.
plot_data_path <- tempfile()
chromosomes_path <- tempfile(fileext = ".bed")

#####################################
# Creates the file in Grange format #
#####################################

data <- read.table(snakemake@input[[1]], header = F)
colnames(data) <- c("chr", "start", "end", "id", "score", "strand")

data <- data[data$strand == "+", ]

data_intersect <- read.table(snakemake@input[[2]], header = T)[1]

intersect_corrected <- correct_sites(sites_bed_file = snakemake@input[[1]], data = data_intersect)

data <- data[data$id %in% intersect_corrected[, 1], ]

bed <- with(data, GRanges(chr, IRanges(start + 1, end), strand, id = id))
bed_merged <- reduce(bed)

## configure the chr sizes
vezes <- seq(1, 360)
ini <- -249999
fim <- 0
cromo <- sprintf("%02d", 1:11)
for (i in vezes) {
    ini <- ini + 250000
    fim <- fim + 250000
    result <- restrict(bed_merged, start = ini, end = fim)
    for (j in cromo) {
        atual <- paste("Chr", j, sep = "")
        scor <- sum(as.character(seqnames(result)) == atual)
        line <- paste(atual, ini, fim, "*", scor, sep = "\t")
        write(line, file = plot_data_path, append = TRUE)
    }
}

###############################
# Creates the plot using Gviz #
###############################
data2 <- read.table(plot_data_path, header = F)
colnames(data2) <- c("chr", "start", "end", "strand", "score")
bed2 <- with(data2, GRanges(chr, IRanges(start, end), strand, score))

####################
# Sets X axis size #
####################
gtrack <- GenomeAxisTrack()
displayPars(gtrack)$size <- 1.2
displayPars(gtrack)$cex <- 6
displayPars(gtrack)$col.line <- "black"
displayPars(gtrack)$col <- "black"

pos <- rep("0", 11)
chr <- c("Chr01",
         "Chr02",
         "Chr03",
         "Chr04",
         "Chr05",
         "Chr06",
         "Chr07",
         "Chr08",
         "Chr09",
         "Chr10",
         "Chr11")

len <- c(40297282,
         64237462,
         80088348,
         41978404,
         74731017,
         53893726,
         52447651,
         74330457,
         39019482,
         39359118,
         45510589)

chr_file <- data.frame(chr, pos, len)

write.table(chr_file,
            chromosomes_path,
            col.names = F,
            row.names = F,
            quote = F,
            sep = "\t")

chr <- import.bed(chromosomes_path)
ncols <- 3
nrows <- 4
png(snakemake@output[[1]], width = 5000, height = 3000)
grid.newpage()

# Join the plots
pushViewport(viewport(layout = grid.layout(nrows, ncols)))
i <- 0
ii <- 0
k <- 1
for (j in cromo) {
    i <- i + 1
    ii <- ii + 1
    atual <- paste("Chr", j, sep = "")
    nome <- paste("Bands_distribution_in_", atual, sep = "")
    chr_idx <- levels(seqnames(chr)) == atual
    f <- 1
    t <- end(chr[chr_idx])
    dTrack <- DataTrack(bed2,
                        name = atual,
                        chromosome = atual,
                        ylim = c(0, 50),
                        fill.histogram = c("#EE7600", "#556B2F"),
                        cex.legend = 10)

    displayPars(dTrack)$cex.axis <- 4
    displayPars(dTrack)$fontsize.legend <- 4
    displayPars(dTrack)$cex <- 4
    displayPars(dTrack)$fontcolor.legend <- "black"
    pushViewport(viewport(layout.pos.col = ii, layout.pos.row = k))

    plotTracks(list(dTrack, gtrack),
               littleTicks = FALSE,
               add = TRUE,
               from = f,
               to = t,
               chromosome = atual,
               type = "histogram",
               col.axis = "black",
               background.panel = "transparent",
               showTitle = TRUE,
               fontcolor = "black",
               background.title = "transparent",
               main = atual,
               cex.main = 8,
               fontcolor.legend = "black",
               legend = FALSE)
    popViewport(1)
    if (i %% 3 == 0){
        k <- k + 1
        ii <- 0
    }
}
dev.off()
