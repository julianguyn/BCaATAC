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

# label dup
dup <- "TCGA.A2.A0T4"

###########################################################
# Label ecotypes and cell states
###########################################################

# ecotype labels
ce_labels <- c(
    CE1  = "CE1: Lymphocyte-deficient (POSTN+ CAF)",
    CE2  = "CE2: Lymphocyte-deficient (basal-like)",
    CE3  = "CE3: Myeloid-enriched",
    CE4  = "CE4: Myogenesis-associated",
    CE5  = "CE5: Smoking-associated",
    CE6  = "CE6: Normal tissue-like",
    CE7  = "CE7: Age-associated",
    CE8  = "CE8: Moderately favourable",
    CE9  = "CE9: Pro-inflammatory (IFN-γ)",
    CE10 = "CE10: Pro-inflammatory (B cell-rich)"
)

# cell state annotations
cs_annot <- readxl::read_excel("data/rawdata/tcga/NIHMS1740510-supplement-10.xlsx",
                               sheet = "S4A", skip = 9, col_names = FALSE)[, c(1, 2, 4, 5)]
colnames(cs_annot) <- c("CellType", "State", "Annotation", "Ecotype")
cs_annot <- cs_annot[!is.na(cs_annot$State),]
cs_annot$Ecotype <- trimws(cs_annot$Ecotype)
# match cell type names to EcoTyper output column names
cs_annot$CellType <- gsub("[ /]", ".", cs_annot$CellType)
cs_annot$CellType[cs_annot$CellType == "Monocytes.Macrophages"] <- "Monocytes.and.Macrophages"
cs_annot$CellType[cs_annot$CellType == "Plasma.cells"] <- "PCs"
cs_annot$CellType[cs_annot$CellType == "Neutrophils"] <- "PMNs"
cs_annot$Label <- ifelse(cs_annot$Ecotype == "NA", cs_annot$Annotation,
                         paste0(cs_annot$Annotation, " [", cs_annot$Ecotype, "]"))

# helper to get legend labels for one cell type
get_cs_labels <- function(celltype, states) {
    sub_annot <- cs_annot[cs_annot$CellType == celltype,]
    labs <- sub_annot$Label[match(states, sub_annot$State)]
    ifelse(is.na(labs), paste0("Not annotated (", states, ")"), labs)
}

###########################################################
# Ecotype assignment per assigned ARCHE
###########################################################

toPlot <- ecotypes[,grep("assignment", colnames(ecotypes))]
toPlot <- toPlot[!rownames(toPlot) == dup,]
toPlot$ARCHE <- mat$signature_assign[match(rownames(toPlot), mat$variable)]

toPlot$Ecotype_assignment <- factor(toPlot$Ecotype_assignment, levels = paste0("CE", 1:10))

# proportion labels (only shown if > 30%)
labs_df <- as.data.frame(table(ARCHE = toPlot$ARCHE, Ecotype_assignment = toPlot$Ecotype_assignment, useNA = "ifany"))
labs_df <- labs_df[!is.na(labs_df$ARCHE) & labs_df$Freq > 0,]
labs_df$prop <- labs_df$Freq / ave(labs_df$Freq, labs_df$ARCHE, FUN = sum)
labs_df$label <- ifelse(labs_df$prop > 0.3, paste0(round(labs_df$prop * 100), "%"), "")

p <- ggplot(toPlot, aes(x = ARCHE, fill = Ecotype_assignment)) +
    geom_bar(position = "fill", color = "black", linewidth = 0.2) +
    geom_text(data = labs_df, aes(y = Freq, label = label), position = position_fill(vjust = 0.5), size = 3) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    scale_fill_manual(values = RColorBrewer::brewer.pal(12, "Set3")[c(1:8, 11, 10)],
                      name = "Ecotype", na.value = "grey60", drop = FALSE,
                      labels = function(x) ifelse(is.na(x), "Unassigned", ce_labels[x])) +
    labs(y = "Proportion of samples") +
    theme_minimal() +
    theme(
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        legend.key.size = unit(5, "mm")
    )
ggsave("data/results/figures/3.5-ARCHE5/ecotypes/ecotype_prop.png", p, width = 6, height = 3.5)

###########################################################
# Cell State assignment per assigned ARCHE
###########################################################

for (col in colnames(toPlot)[grep("State_assignment", colnames(toPlot))]) {

    celltype <- sub("State_assignment\\.", "", col)

    # proportion labels for this cell type (only shown if > 30%)
    cs_labs <- as.data.frame(table(ARCHE = toPlot$ARCHE, state = toPlot[[col]], useNA = "ifany"))
    colnames(cs_labs)[2] <- col
    cs_labs <- cs_labs[!is.na(cs_labs$ARCHE) & cs_labs$Freq > 0,]
    cs_labs$prop <- cs_labs$Freq / ave(cs_labs$Freq, cs_labs$ARCHE, FUN = sum)
    cs_labs$label <- ifelse(cs_labs$prop > 0.3, paste0(round(cs_labs$prop * 100), "%"), "")

    p <- ggplot(toPlot, aes(x = ARCHE, fill = .data[[col]])) +
        geom_bar(position = "fill", color = "black", linewidth = 0.2) +
        geom_text(data = cs_labs, aes(y = Freq, label = label), position = position_fill(vjust = 0.5), size = 3) +
        scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
        scale_fill_manual(values = RColorBrewer::brewer.pal(12, "Set3")[c(1:8, 11, 10)],
                        name = "Cell State", na.value = "grey60", drop = FALSE,
                        labels = function(x) ifelse(is.na(x), "Unassigned", get_cs_labels(celltype, x))) +
        labs(y = "Proportion of samples") +
        theme_minimal() +
        theme(
            axis.title.x = element_blank(),
            axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
            legend.key.size = unit(5, "mm")
        )
    lab <- sub("State_assignment\\.", "", col)
    ggsave(paste0("data/results/figures/3.5-ARCHE5/ecotypes/cs_", lab, "_prop.png"), p, width = 6.5, height = 3.5)
}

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

###########################################################
# Cumulative abundance per ARCHE
###########################################################

# helper function to sum ec scores
sum_abundance <- function(arche) {
    subset_df <- mat[,c("variable", "signature_assign")] |> unique()
    subset_df <- subset_df[!subset_df$variable == subset_df$variable[duplicated(subset_df$variable)],]
    subset_df <- subset_df[subset_df$signature_assign == arche,]
    ecs <- ecotypes[rownames(ecotypes) %in% subset_df$variable,grep("abundance", colnames(ecotypes))]
    
    res <- colMeans(ecs) |> as.data.frame()
    colnames(res) <- "Score"
    res$Feature <- rownames(res)
    res$ARCHE <- arche
    return(res)
}

sum_scores <- rbind(
    sum_abundance("ARCHE1"), sum_abundance("ARCHE2"),
    sum_abundance("ARCHE3"), sum_abundance("ARCHE4"),
    sum_abundance("ARCHE5"), sum_abundance("ARCHE6")
)
sum_scores$Feature <- factor(sum_scores$Feature, levels = unique(sum_scores$Feature))
sum_scores$ARCHE <- factor(sum_scores$ARCHE, levels = paste0("ARCHE", 6:1))

# make colour palette
cols <- colorRampPalette(c("#F4EBBE", "#C5CEA6", "#A9C196", "#8AB198", "#5A878C"))(5)

# plot correlation
p <- ggplot(sum_scores, aes(x = Feature, y = ARCHE, fill = Score)) +
    geom_tile() +
    scale_fill_gradientn(colours = cols, limits = c(0, 0.6)) +
    theme(
        axis.text.x = element_text(angle = 90, hjust=1, vjust=0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(3, "mm")
    )
