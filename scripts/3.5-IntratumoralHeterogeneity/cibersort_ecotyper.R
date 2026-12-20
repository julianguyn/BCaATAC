# load libraries
suppressPackageStartupMessages({
  library(ggplot2)
  library(circlize)
})

source("utils/get_data.R")
source("utils/palettes.R")

###########################################################
# Load in data
###########################################################

# load in metadata
meta <- read.csv("data/rawdata/TCGA/TCGA_sourcefiles.csv")
meta <- meta[!meta$Sample.Name %in% get_tcga_rep(),]


# load in ecotypes
ecotypes <- read.table("data/rawdata/tcga/TCGA_cell_state_assignments.tsv", header = TRUE)
ecotypes$sample_id <- sub("^(TCGA\\.[^.]+\\.[^.]+).*", "\\1", ecotypes$TCGA_ID)
ecotypes <- ecotypes[ecotypes$sample_id %in% meta$Sample.Name,]
ecotypes <- ecotypes[ecotypes$Tissue == "Tumor", ]
rownames(ecotypes) <- ecotypes$sample_id

# load in cibersort
cibersort <- read.table("data/rawdata/tcga/TCGA.Kallisto.fullIDs.cibersort.relative.tsv", header = TRUE)
cibersort <- cibersort[cibersort$SampleID %in% ecotypes$TCGA_ID,]
cibersort$sample_id <- sub("^(TCGA\\.[^.]+\\.[^.]+).*", "\\1", cibersort$SampleID)

# get signature scores from NMF
mat <- get_arche_tcga()
mat_order <- mat$variable
mat$variable <- meta$Sample.Name[match(mat$variable, meta$ATAC.Seq.File.Name)]
mat <- mat[mat$variable %in% ecotypes$sample_id,]

###########################################################
# CIBERSORT immune cell counts
###########################################################

cibersort$ARCHE <- mat$signature_assign[match(cibersort$sample_id, mat$variable)]

# immune cell types to plot (relative fractions within the immune compartment)
ciber_cells <- c(
    "B.cells.naive"                = "Naive B cells",
    "B.cells.memory"               = "Memory B cells",
    "Plasma.cells"                 = "Plasma cells",
    "T.cells.CD8"                  = "CD8 T cells",
    "T.cells.CD4.naive"            = "CD4 naive",
    "T.cells.CD4.memory.resting"   = "CD4 memory resting",
    "T.cells.CD4.memory.activated" = "CD4 memory activated",
    "T.cells.follicular.helper"    = "T follicular helper",
    "T.cells.regulatory..Tregs."   = "Tregs",
    "T.cells.gamma.delta"          = "Gamma delta T cells",
    "NK.cells.resting"             = "NK resting",
    "NK.cells.activated"           = "NK activated",
    "Monocytes"                    = "Monocytes",
    "Macrophages.M0"               = "M0 macrophages",
    "Macrophages.M1"               = "M1 macrophages",
    "Macrophages.M2"               = "M2 macrophages",
    "Dendritic.cells.resting"      = "DC resting",
    "Dendritic.cells.activated"    = "DC activated",
    "Mast.cells.resting"           = "Mast resting",
    "Mast.cells.activated"         = "Mast activated",
    "Eosinophils"                  = "Eosinophils",
    "Neutrophils"                  = "Neutrophils"
)

toPlot <- do.call(rbind, lapply(names(ciber_cells), function(cell) {
    data.frame(sample_id = cibersort$sample_id, ARCHE = cibersort$ARCHE,
               CellType = ciber_cells[[cell]], Fraction = cibersort[[cell]])
}))
toPlot$CellType <- factor(toPlot$CellType, levels = ciber_cells)

# Kruskal-Wallis p-value per cell type
# (NA if a cell type is 0 in every sample, e.g. CD4 naive)
kw <- sapply(levels(toPlot$CellType), function(cell) {
    sub_df <- toPlot[toPlot$CellType == cell,]
    if (length(unique(sub_df$Fraction)) < 2) return(NA)
    kruskal.test(Fraction ~ ARCHE, data = sub_df)$p.value
})
fdr <- p.adjust(kw, method = "BH")
kw_labs <- data.frame(CellType = factor(names(kw), levels = ciber_cells),
                      label = ifelse(is.na(kw), "-",
                                     paste0("FDR = ", signif(fdr, 2))))

# helper function to plot boxplots for a set of cell types
plot_ciber <- function(cells, filename, ncol, width, height) {
    sub_df <- toPlot[toPlot$CellType %in% cells,]
    sub_df$CellType <- droplevels(sub_df$CellType)
    sub_labs <- kw_labs[kw_labs$CellType %in% cells,]

    p <- ggplot(sub_df, aes(x = ARCHE, y = Fraction, fill = ARCHE)) +
        geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
        geom_jitter(width = 0.15, height = 0, size = 0.6, alpha = 0.7) +
        geom_text(data = sub_labs, aes(x = -Inf, y = Inf, label = label),
                  inherit.aes = FALSE, hjust = -0.1, vjust = 1.5, size = 2.5) +
        facet_wrap(~ CellType, scales = "free_y", ncol = ncol) +
        scale_fill_manual(values = ARCHE_pal, guide = "none") +
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
        labs(y = "CIBERSORT\nrelative fraction") +
        theme_classic() +
        theme(
            axis.title.x = element_blank(),
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            panel.grid.minor = element_blank(),
            strip.background = element_blank(),
            strip.text = element_text(face = "bold"),
            axis.title.y = element_text(size = 10)
        )
    ggsave(paste0("data/results/figures/3.5-IntratumouralHeterogeneity/cibersort/", filename), p, width = width, height = height)
}

# only cell types with FDR < 0.1
sig_cells <- names(fdr)[!is.na(fdr) & fdr < 0.1]
plot_ciber(sig_cells, "cibersort_boxplots_fdr0.1.png", ncol = length(sig_cells), width = 9, height = 2.2)

# remaining 17 cell types
plot_ciber(ciber_cells[-which(ciber_cells %in% sig_cells)], "cibersort_boxplots_all.png", ncol = 6, width = 11, height = 4.5)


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
    scale_fill_manual(values = ecotype_pal,
                      name = "Ecotype", na.value = "grey60", drop = FALSE,
                      labels = function(x) ifelse(is.na(x), "Unassigned", ce_labels[x])) +
    labs(y = "Proportion of samples") +
    theme_minimal() +
    theme(
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        legend.key.size = unit(4, "mm"),
        legend.title = element_text(size = 10)
    )
ggsave("data/results/figures/3.5-IntratumouralHeterogeneity/ecotypes/ecotype_prop.png", p, width = 5.5, height = 3)
