# load libraries
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(reshape2)
    library(dplyr)
    library(RColorBrewer)
    library(ggh4x)
    library(ggpubr)
    library(grid)
    library(gridExtra)
    library(ChIPseeker)
    library(TxDb.Hsapiens.UCSC.hg19.knownGene)
    library(ComplexHeatmap)
    library(GenomicRanges)
    library(RColorBrewer)
    library(readxl)
    library(ggsignif)
})

source("utils/get_data.R")
source("utils/palettes.R")

set.seed(123)

# analysis = c(""50k", "all")
analysis <- "all"

###########################################################
# Load in data
###########################################################

# load in metadata
meta <- read.csv("data/rawdata/TCGA/TCGA_sourcefiles.csv")
meta$Sample.Name <- gsub("\\.", "-", meta$Sample.Name)

# get signature scores from NMF
mat <- get_arche_tcga()
mat$variable <- meta$Sample.Name[match(mat$variable, meta$ATAC.Seq.File.Name)]

###########################################################
# Load in BEDs
###########################################################

bg <- fread(paste0("data/procdata/ARCHEs/beds/Background.bed"))

sig1 <- fread(paste0("data/procdata/ARCHEs/beds/ARCHE1_", analysis, ".bed"))
sig2 <- fread(paste0("data/procdata/ARCHEs/beds/ARCHE2_", analysis, ".bed"))
sig3 <- fread(paste0("data/procdata/ARCHEs/beds/ARCHE3_", analysis, ".bed"))
sig4 <- fread(paste0("data/procdata/ARCHEs/beds/ARCHE4_", analysis, ".bed"))
sig5 <- fread(paste0("data/procdata/ARCHEs/beds/ARCHE5_", analysis, ".bed"))
sig6 <- fread(paste0("data/procdata/ARCHEs/beds/ARCHE6_", analysis, ".bed"))

###########################################################
# Compute number and size of peak regions
###########################################################

# compute total open peak region
sig1$diff <- sig1$chromEnd - sig1$chromStart
sig2$diff <- sig2$chromEnd - sig2$chromStart
sig3$diff <- sig3$chromEnd - sig3$chromStart
sig4$diff <- sig4$chromEnd - sig4$chromStart
sig5$diff <- sig5$chromEnd - sig5$chromStart
sig6$diff <- sig6$chromEnd - sig6$chromStart

# get peak information
num_windows <- c(nrow(sig1), nrow(sig2), nrow(sig3), nrow(sig4), nrow(sig5), nrow(sig6))
sum_peaks <- c(sum(sig1$diff), sum(sig2$diff), sum(sig3$diff), sum(sig4$diff), sum(sig5$diff), sum(sig6$diff))

# plot peak info
df <- data.frame(ARCHE = paste0("ARCHE", 1:6),
                num_windows = num_windows, sum_peaks = sum_peaks)

df$ARCHE <- factor(df$ARCHE, levels = paste0("ARCHE", 6:1))

filename <- paste0("data/results/figures/1-Signatures/suppfig1/ARCHE_", analysis, "_peakInfo.png")
p <- ggplot(df, aes(x = num_windows, y = ARCHE, fill = ARCHE)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = ARCHE_pal, guide = "none")+
    geom_text(data = df, aes(label = paste0(num_windows, " (", sum_peaks, "bp)"), x = 1.1e05), size = 3) +
    theme_classic() +
    theme(axis.title.y = element_blank()) +
    labs(x = "Number of 500bp Windows")
ggsave(filename, p, width = 4, height = 3)

###########################################################
# Compute number of overlapping regions
###########################################################

# create GRanges
grb <- GRanges(seqnames = paste0("chr", bg$chrom), ranges = IRanges(bg$chromStart, bg$chromEnd))

gr1 <- GRanges(seqnames = paste0("chr", sig1$chrom), ranges = IRanges(sig1$chromStart, sig1$chromEnd))
gr2 <- GRanges(seqnames = paste0("chr", sig2$chrom), ranges = IRanges(sig2$chromStart, sig2$chromEnd))
gr3 <- GRanges(seqnames = paste0("chr", sig3$chrom), ranges = IRanges(sig3$chromStart, sig3$chromEnd))
gr4 <- GRanges(seqnames = paste0("chr", sig4$chrom), ranges = IRanges(sig4$chromStart, sig4$chromEnd))
gr5 <- GRanges(seqnames = paste0("chr", sig5$chrom), ranges = IRanges(sig5$chromStart, sig5$chromEnd))
gr6 <- GRanges(seqnames = paste0("chr", sig6$chrom), ranges = IRanges(sig6$chromStart, sig6$chromEnd))

# create peak list for Upset plot
peak_list <- list(
    ARCHE1 = gr1, 
    ARCHE2 = gr2, 
    ARCHE3 = gr3, 
    ARCHE4 = gr4, 
    ARCHE5 = gr5, 
    ARCHE6 = gr6
)

# plot UPSET plot of overlapping peaks
m <- make_comb_mat(peak_list)
filter <- ifelse(analysis == "50k", 2000000, 8000000)
m <- m[comb_size(m) > filter]

filename <- paste0("data/results/figures/1-Signatures/suppfig1/ATAC_Upset_", analysis, ".png")
png(filename, width = 5, height = 3.5, res = 600, units = "in")
print(
    UpSet(m, set_order = c(paste0("ARCHE", 1:6)),
        comb_order = order(-comb_size(m)),
        bg_col = "gray", 
        right_annotation = upset_right_annotation(m),
        top_annotation = upset_top_annotation(m, add_numbers = TRUE))
)
dev.off()

###########################################################
# Annotate ARCHE peak sets
###########################################################

txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene

# helper function
annotateARCHE <- function(gr, arche) {
    anno <- annotatePeak(gr, tssRegion=c(-250, 250), TxDb=txdb, annoDb="org.Hs.eg.db")@annoStat
    anno$ARCHE <- arche
    return(anno)
}

# annotate peaks
anno1 <- annotateARCHE(gr1, "ARCHE1")
anno2 <- annotateARCHE(gr2, "ARCHE2")
anno3 <- annotateARCHE(gr3, "ARCHE3")
anno4 <- annotateARCHE(gr4, "ARCHE4")
anno5 <- annotateARCHE(gr5, "ARCHE5")
anno6 <- annotateARCHE(gr6, "ARCHE6")
annob <- annotateARCHE(grb, "Background")

# plot peakAnno results
toPlot <- rbind(anno1, anno2, anno3, anno4, anno5, anno6, annob)

filename <- paste0("data/results/figures/1-Signatures/suppfig1/annotatePeak_", analysis, ".png")
p <- ggplot(toPlot, aes(fill=Feature, y=Frequency, x=ARCHE)) +
    geom_bar(position="fill", stat="identity", color = "black", linewidth = 0.2) +
    scale_fill_manual(values = genfeat_pal) +
    theme_minimal() + 
    theme(
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 90, hjust=1, vjust=0.5),
        legend.key.size = unit(4, "mm")
    ) +
    labs(y = "Percentage (%)")
ggsave(filename, p, width = 4.5, height = 3.5)


tt <- toPlot
tt$ARCHE <- sub("ARCHE", "Subtype", tt$ARCHE)
colnames(tt)[3] <- "Subtype"


i <- 1
feature = unique(tt$Feature)[i]
tt[tt$Feature == feature,]
i <- i + 1