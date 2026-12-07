# load libraries
suppressPackageStartupMessages({
  library(ggplot2)
  library(circlize)
})

source("utils/get_data.R")

###########################################################
# Load in data
###########################################################

# load in metadata
meta <- read.csv("data/rawdata/TCGA/TCGA_sourcefiles.csv")

# load in ecotypes
ecotypes <- read.table("data/rawdata/tcga/TCGA_cell_state_assignments.tsv", header = TRUE)
ecotypes$TCGA_ID <- sub("^(TCGA\\.[^.]+\\.[^.]+).*", "\\1", ecotypes$TCGA_ID)
ecotypes <- ecotypes[ecotypes$TCGA_ID %in% meta$Sample.Name,]
ecotypes <- ecotypes[ecotypes$Tissue == "Tumor", ]
rownames(ecotypes) <- ecotypes$TCGA_ID

# get signature scores from NMF
mat <- get_arche_tcga()
mat_order <- mat$variable
mat$variable <- meta$Sample.Name[match(mat$variable, meta$ATAC.Seq.File.Name)]
mat <- mat[mat$variable %in% ecotypes$TCGA_ID,]

###########################################################
# Correlation between ARCHE scores and abundances
###########################################################

# helper function to correlation signature scores
corr_abundance <- function(arche) {
    subset_df <- mat[mat$ARCHE == arche,]
    subset_df <- subset_df[!subset_df$variable == subset_df$variable[duplicated(subset_df$variable)],]
    ecs <- ecotypes[match(subset_df$variable, ecotypes$TCGA_ID),grep("abundance", colnames(ecotypes))]

    res <- data.frame(Feature = colnames(ecs), Correlation = NA, pval = NA)
    for (col in colnames(ecs)) {
        corr <- cor.test(subset_df$value, ecs[[col]], method = "spearman") |> suppressWarnings()
        res$Correlation[res$Feature == col] <- corr$estimate
        res$pval[res$Feature == col] <- corr$p.value
    }
    res$ARCHE <- arche
    return(res)
}

corr_scores <- rbind(
    corr_abundance("ARCHE1"), corr_abundance("ARCHE2"),
    corr_abundance("ARCHE3"), corr_abundance("ARCHE4"),
    corr_abundance("ARCHE5"), corr_abundance("ARCHE6")
)
corr_scores$Feature <- factor(corr_scores$Feature, levels = unique(corr_scores$Feature))
corr_scores$ARCHE <- factor(corr_scores$ARCHE, levels = paste0("ARCHE", 6:1))

# make colour palette
cols <- colorRampPalette(c("#39066B", "#B18ED6", "#EBEBEB", "#75BFB2", "#008A8C"))(9)

# plot correlation
p <- ggplot(corr_scores, aes(x = Feature, y = ARCHE, fill = Correlation)) +
    geom_tile() +
    scale_fill_gradientn(colours = cols, limits = c(-1, 1)) +
    theme(
        axis.text.x = element_text(angle = 90, hjust=1, vjust=0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(3, "mm")
    )
ggsave("data/results/figures/3.5-ARCHE5/ecotypes/abundance_corr.png", p, width = 10, height = 4.5)
