# load libraries
suppressPackageStartupMessages({
    library(data.table)
    library(GSVA)
    library(GSEABase)
    library(msigdbr)
    library(ComplexHeatmap)
    library(circlize)
})

source("utils/get_data.R")
source("utils/palettes.R")

###########################################################
# Load in data
###########################################################

# load in meta
meta <- read.csv("data/rawdata/tcga/TCGA_sourcefiles.csv")
meta <- meta[!meta$Sample.Name %in% get_tcga_rep(),]

# load in tumour gene counts matrix (log2 RSEM)
t_counts <- get_tcga_rna()
t_counts <- t_counts[,-which(colnames(t_counts) %in% get_tcga_rep())]

###########################################################
# Get MSigDB signatures
###########################################################

# signatures
signature_groups <- list(
    mammary_lineage = c("LIM_MAMMARY_LUMINAL_MATURE_UP", "LIM_MAMMARY_LUMINAL_MATURE_DN"),
    wnt = c("WP_WNT_SIGNALING"),
    neural_crest = c(
        "GOBP_NEURAL_CREST_CELL_DIFFERENTIATION", "GOBP_NEURAL_CREST_CELL_FATE_COMMITMENT",
        "WP_NEURAL_CREST_DIFFERENTIATION", "WP_NEURAL_CREST_CELL_MIGRATION_DURING_DEVELOPMENT"
    ),
    motile_cilia = c("GOBP_CILIUM_MOVEMENT")
)
signatures <- unlist(signature_groups, use.names = FALSE)

msig <- rbind(
    msigdbr(species = "Homo sapiens", collection = "C2"),
    msigdbr(species = "Homo sapiens", collection = "C5")
)
msig <- msig[msig$gs_name %in% signatures,]
# remove duplicate genes per set
gene_sets <- lapply(split(msig$gene_symbol, msig$gs_name), unique)

###########################################################
# Single sample gsea
###########################################################

# ssgsea on tumour counts (signatures x samples)
t_es <- gsva(ssgseaParam(t_counts, gene_sets), verbose = FALSE)

# z-score each signature across tumours so signatures are on the same scale
t_es <- t(scale(t(t_es)))

# format data to plot
scores <- as.data.frame(t(t_es))
scores$ARCHE <- meta$ARCHE[match(rownames(scores), meta$Sample.Name)]
scores <- scores[!is.na(scores$ARCHE),]

# mean score of tumours in each ARCHE (signatures x ARCHEs)
arche_means <- aggregate(. ~ ARCHE, data = scores, FUN = mean)
rownames(arche_means) <- arche_means$ARCHE
arche_means <- t(as.matrix(arche_means[paste0("ARCHE", 1:6), -1]))

###########################################################
# Make signature anno
###########################################################

sig_anno <- data.frame(
    signature = c(
        "WP_WNT_SIGNALING",
        "GOBP_NEURAL_CREST_CELL_DIFFERENTIATION", "GOBP_NEURAL_CREST_CELL_FATE_COMMITMENT",
        "WP_NEURAL_CREST_DIFFERENTIATION", "WP_NEURAL_CREST_CELL_MIGRATION_DURING_DEVELOPMENT",
        "LIM_MAMMARY_LUMINAL_MATURE_UP", "LIM_MAMMARY_LUMINAL_MATURE_DN", "GOBP_CILIUM_MOVEMENT"
    ),
    anno = c(
        "WNT signaling",
        rep("Neural-crest", 4),
        rep("Luminal mature", 2),
        "Motile-cilia"
    )
)

arche_means <- arche_means[match(sig_anno$signature, rownames(arche_means)),]

###########################################################
# Plot signatures by ARCHE
###########################################################

col_fun <- colorRamp2(c(-1.5, 0, 1.5), c("#45425A", "#F7F7F7", "#20A39E"))

col_ha <- HeatmapAnnotation(
    'ARCHE' = colnames(arche_means),
    col = list('ARCHE' = ARCHE_pal),
    simple_anno_size = unit(3, "mm"),
    show_annotation_name = FALSE,
    show_legend = FALSE
)

row_ha <- rowAnnotation(
    Category = factor(sig_anno$anno, levels = unique(sig_anno$anno)),
    col = list(Category = msigdb_pal),
    annotation_name_gp = gpar(fontsize = 8),
    simple_anno_size = unit(3, "mm"),
    show_legend = TRUE,
    annotation_legend_param = list(
        Category = list(
            title_gp = gpar(fontsize = 8, fontface = "bold"),
            labels_gp = gpar(fontsize = 7),
            grid_width = unit(4, "mm"),
            grid_height = unit(4, "mm")
        )
    )
)

ht <- Heatmap(
    arche_means,
    name = "Mean\nZ-score",
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = factor(sig_anno$anno, levels = unique(sig_anno$anno)),
    row_order = seq_len(nrow(arche_means)),
    row_title = NULL,
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 8),
    row_names_max_width = max_text_width(rownames(arche_means), gp = gpar(fontsize = 8)),
    column_names_gp = gpar(fontsize = 8),
    rect_gp = gpar(col = "white", lwd = 0.5),
    right_annotation = row_ha,
    bottom_annotation = col_ha,
    heatmap_legend_param = list(
        title_gp = gpar(fontsize = 8, fontface = "bold"),
        labels_gp = gpar(fontsize = 7),
        grid_width = unit(3, "mm"),
        grid_height = unit(4, "mm"),
        legend_height = unit(10, "mm")
    )
)

filename <- paste0("data/results/figures/2-MolecularSigAnalysis/molecularsig/msigdb_heatmap.png")
png(filename, width = 6, height = 2.5, res = 600, units = "in")
draw(ht)
dev.off()

###########################################################
# Get IO signatures
###########################################################

# https://github.com/bhklab/SignatureSets/blob/main/data-raw/signature_information_io.csv
#   IFN_Ayers: IFN-gamma
#   CYT_Rooney, CYT_Davoli: cytolytic activity
#   Teff-IFNG_Fehrenbacher, Teff_McDermott: effector T cells / IFN-gamma
#   CD8_Sade-Feldman: memory-like CD8 T cells
#   T_cells_Danaher_et_al, CD8_T_cells_Danaher_et_al: T cell and CD8 T cell abundance
#   Tcell-inflamed_Ayers: Tumor Inflammation Signature (TIS) genes (Danaher et al. 2018)
#   GeparSixto_Karn: breast cancer immune activation
#   TGFB_Mariathasan: fibroblast TGF-beta / T cell exclusion
#   Exhausted_CD8_Danaher_et_al: exhausted CD8 T cells
#   Macrophage_Danaher, B_cells_Danaher_et_al: macrophage and B cell abundance

# helper function: mean z-score of signature genes across samples
# genes missing from the matrix or not expressed (zero variance) are dropped
score_signature <- function(expr, genes, name) {
    genes <- intersect(genes, rownames(expr))
    genes <- genes[apply(expr[genes, , drop = FALSE], 1, sd) > 0]
    message(name, ": ", length(genes), " genes used")
    z <- t(scale(t(expr[genes, , drop = FALSE])))
    colMeans(z)
}

sig_files <- list.files("data/rawdata/signatures/IO", pattern = ".csv$", full.names = TRUE)
scores <- data.frame(sample = colnames(t_counts))
for (file in sig_files) {
    sig <- read.csv(file)
    scores[[sig$signature_name[1]]] <- score_signature(t_counts, sig$gene_name, sig$signature_name[1])
}

###########################################################
# Plot immune signatures by ARCHE
###########################################################

scores$ARCHE <- meta$ARCHE[match(scores$sample, meta$Sample.Name)]
scores <- scores[!is.na(scores$ARCHE),]

# mean score of tumours in each ARCHE
toPlot <- aggregate(. ~ ARCHE, data = scores[, -1], FUN = mean)
rownames(toPlot) <- toPlot$ARCHE
toPlot <- t(as.matrix(toPlot[paste0("ARCHE", 1:6), -1]))

# rename signatures
rownames(toPlot) <- sub("_et_al", "", rownames(toPlot))
rownames(toPlot)[rownames(toPlot) == "CYT_Davoli"] <- "CYT-T-NK_Davoli"
rownames(toPlot) <- sub("_[^_]+$", "", rownames(toPlot))

col_fun <- colorRamp2(c(-1.5, 0, 1.5), c("#45425A", "#F7F7F7", "#20A39E"))

col_ha <- HeatmapAnnotation(
    'ARCHE' = colnames(toPlot),
    col = list('ARCHE' = ARCHE_pal),
    simple_anno_size = unit(2, "mm"),
    show_annotation_name = FALSE,
    show_legend = FALSE
)

ht <- Heatmap(
    toPlot,
    name = "Mean\nZ-score",
    col = col_fun,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_dend = FALSE,
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 8),
    rect_gp = gpar(col = "white", lwd = 0.5),
    bottom_annotation = col_ha,
    heatmap_legend_param = list(
        title_gp = gpar(fontsize = 8, fontface = "bold"),
        labels_gp = gpar(fontsize = 7),
        grid_width = unit(3, "mm"),
        grid_height = unit(2, "mm")
    )
)

filename <- "data/results/figures/2-MolecularSigAnalysis/molecularsig/immune_signatures_heatmap.png"
png(filename, width = 2.5, height = 2.5, res = 600, units = "in")
draw(ht)
dev.off()
