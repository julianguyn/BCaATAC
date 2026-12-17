# load libraries
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(clusterProfiler)
  library(msigdbr)
  library(fgsea)
})

source("utils/plots/deg_analysis.R")
source("utils/get_data.R")
source("utils/palettes.R")

###########################################################
# Load in data
###########################################################

# load in counts matrix
counts <- get_tcga_rna()
counts <- counts[,!colnames(counts) %in% get_tcga_rep()]

# save samples w rna data (for heatmap)
have_rna <- gsub("\\.", "-", colnames(counts))
saveRDS(have_rna, file = "data/procdata/TCGA/samples_w_rna.RDS")

# load in metadata file
meta <- read.csv("data/rawdata/tcga/TCGA_sourcefiles.csv")
meta <- meta[match(colnames(counts), meta$Sample.Name),]

###########################################################
# Un-log2 counts
###########################################################

# counts matrix was log2 normalized, undo that
counts <- round(2^counts - 1)

###########################################################
# Function for DEG
###########################################################

run_DEG <- function(counts, meta, arche = NA, subtype = NA) {

  # create colData
  colData <- data.frame(
    SampleID = meta$Sample.Name,
    ARCHE = ifelse(meta$ARCHE == arche, arche, "Other"),
    Subtype = ifelse(meta$Subtype == subtype, subtype, "Other")
  )
  
  if (!is.na(arche)) {  # if running ARCHEx vs all
    colData$ARCHE <- factor(colData$ARCHE, levels = c("Other", arche))
    dds <- DESeqDataSetFromMatrix(countData = counts,
                                colData = colData,
                                design= ~ ARCHE) |>
                                suppressMessages()
    label <- paste0("ARCHE_", arche, "_vs_Other")
  } else {            # if running Subtypex vs all
    colData$Subtype <- factor(colData$Subtype, levels = c("Other", subtype))
    dds <- DESeqDataSetFromMatrix(countData = counts,
                                colData = colData,
                                design= ~ Subtype) |>
                                suppressMessages()
    label <- paste0("Subtype_", subtype, "_vs_Other")
  }

  # DEG
  dds <- DESeq(dds) |> suppressMessages()
  res <- results(dds, name=label)
  write.csv(res, file = paste0("data/results/data/2-MolecularSigAnalysis/DEG/", label, ".csv"), quote = F, row.names = T)
  return(res)
}

###########################################################
# Run DEG of each ARCHE vs all
###########################################################

a1 <- run_DEG(counts, meta, arche = "ARCHE1")
a2 <- run_DEG(counts, meta, arche = "ARCHE2")
a3 <- run_DEG(counts, meta, arche = "ARCHE3")
a4 <- run_DEG(counts, meta, arche = "ARCHE4")
a5 <- run_DEG(counts, meta, arche = "ARCHE5")
a6 <- run_DEG(counts, meta, arche = "ARCHE6")

# ---------------------------------------------------------
# Load DEGs
# ---------------------------------------------------------

dir <- "data/results/data/2-MolecularSigAnalysis/DEG/"

a1 <- read.csv(paste0(dir, "ARCHE_ARCHE1_vs_Other.csv"))
a2 <- read.csv(paste0(dir, "ARCHE_ARCHE2_vs_Other.csv"))
a3 <- read.csv(paste0(dir, "ARCHE_ARCHE3_vs_Other.csv"))
a4 <- read.csv(paste0(dir, "ARCHE_ARCHE4_vs_Other.csv"))
a5 <- read.csv(paste0(dir, "ARCHE_ARCHE5_vs_Other.csv"))
a6 <- read.csv(paste0(dir, "ARCHE_ARCHE6_vs_Other.csv"))

# format for BETA
formatDEGforBETA <- function(deg, label) {

  deg <- deg[,c("X", "log2FoldChange", "padj")]
  colnames(deg) <- c("#Gene", "log2FC", "FDR")
  deg <- deg[!is.na(deg$FDR),]
  write.table(deg, file = paste0("data/results/data/2-MolecularSigAnalysis/DEGforBETA/", label, ".txt"), quote = FALSE, row.names = FALSE, sep = "\t")
}

formatDEGforBETA(a1, "ARCHE1")
formatDEGforBETA(a2, "ARCHE2")
formatDEGforBETA(a3, "ARCHE3")
formatDEGforBETA(a4, "ARCHE4")
formatDEGforBETA(a5, "ARCHE5")
formatDEGforBETA(a6, "ARCHE6")

###########################################################
# Subset and format DEGs
###########################################################

subset_sig <- function(deg) {
  sig <- deg[which(abs(deg$log2FoldChange) > 2 & deg$padj < 0.05),]
  return(sig)
}

a1 <- subset_sig(a1)
a2 <- subset_sig(a2)
a3 <- subset_sig(a3)
a4 <- subset_sig(a4)
a5 <- subset_sig(a5)
a6 <- subset_sig(a6)

sig_genes <- unique(c(a1$X, a2$X, a3$X, a4$X, a5$X, a6$X))

###########################################################
# Format data for heatmap of upregulated genes
###########################################################

# assign each upregulated gene to ARCHE where it is most upregulated
degs <- list(ARCHE1 = a1, ARCHE2 = a2, ARCHE3 = a3, ARCHE4 = a4, ARCHE5 = a5, ARCHE6 = a6)
up <- do.call(rbind, lapply(names(degs), function(a) {
  d <- degs[[a]][degs[[a]]$log2FoldChange > 0,]
  data.frame(gene = d$X, ARCHE = a, lfc = d$log2FoldChange)
}))
up <- up[order(-up$lfc),]
up <- up[!duplicated(up$gene),]

toPlot <- counts[up$gene,]
gene_group <- factor(up$ARCHE, levels = names(ARCHE_pal))

# order samples by ARCHE
meta <- meta[order(meta$ARCHE), ]
toPlot <- toPlot[, match(meta$Sample.Name, colnames(toPlot))]

# log2 and z-score each gene across samples
toPlot <- t(scale(t(log2(toPlot + 1))))

# order genes by ARCHE group
gene_order <- unlist(lapply(levels(gene_group), function(a) {
  idx <- which(gene_group == a)
  idx[hclust(dist(toPlot[idx,]))$order]
}))
toPlot <- toPlot[gene_order,]
gene_group <- gene_group[gene_order]

###########################################################
# Make heatmap
###########################################################

# make colour palette
cols <- colorRampPalette(c("#1F1636", "#30244E", "#50466B", "#9CC6C0", "#C2DFDB"))(9)
col_fun <- colorRamp2(
    seq(-2,2,
        length.out = 9),
    cols
)

ha <- HeatmapAnnotation(
  'ARCHE' = meta$ARCHE,
  col = list('ARCHE' = ARCHE_pal),
  annotation_name_side = "right",
  annotation_name_gp = gpar(fontsize = 9),
  simple_anno_size = unit(3, "mm")
)

# genes to label on heatmap
shortlist <- list(
  ARCHE1 = c("NPY1R", "RERG", "CITED1"),
  ARCHE2 = c("FOXC1", "NOTCH1", "WNT6", "ELF5", "VGLL1", "SOX10", "KRT5", "ACTR3B"),
  ARCHE3 = c("ERBB2", "C17orf37", "HSD3B2", "AKR1D1", "PRKAG3", "ENPP3", "ACADL"),
  ARCHE4 = c("IGF1R", "TRH"),
  ARCHE5 = c("SPIB", "CD274", "LAG3", "IDO1", "GZMB", "IFNG", "CXCL10", "VCAM1"),
  ARCHE6 = c("FOXJ1", "CDC20B", "IGFALS", "CXCL14")
)
label_idx <- which(rownames(toPlot) %in% unlist(shortlist))

row_ha <- rowAnnotation(
  'Genes' = anno_mark(
    at = label_idx,
    labels = rownames(toPlot)[label_idx],
    side = "left",
    labels_gp = gpar(fontsize = 9),
    link_width = unit(3, "mm"),
    link_gp = gpar(lwd = 0.75)
  ),
  'Gene ARCHE' = gene_group,
  col = list('Gene ARCHE' = ARCHE_pal),
  simple_anno_size = unit(3, "mm"),
  show_annotation_name = FALSE,
  show_legend = FALSE
)

ht <- Heatmap(
  toPlot,
  name = "Z-score",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = ha,
  left_annotation = row_ha
)

png("data/results/figures/2-MolecularSigAnalysis/deg/ARCHE_sig_genes_heatmap.png", width = 5, height = 7, res = 600, units = "in")
draw(ht, merge_legend = TRUE)

# diagonal boxes
row_ends <- cumsum(table(gene_group)) / nrow(toPlot)
col_ends <- cumsum(table(factor(meta$ARCHE, levels = levels(gene_group)))) / ncol(toPlot)
decorate_heatmap_body("Z-score", {
  for (i in seq_along(row_ends)) {
    x0 <- c(0, col_ends)[i]; y0 <- c(0, row_ends)[i]
    grid.rect(
      x = x0, y = 1 - y0, width = col_ends[i] - x0, height = row_ends[i] - y0,
      just = c("left", "top"), gp = gpar(fill = NA, col = "white", lwd = 1.5)
    )
  }
})

dev.off()

###########################################################
# Format data for heatmap of downregulated genes
###########################################################

# assign each downregulated gene to ARCHE where it is most downregulated
down <- do.call(rbind, lapply(names(degs), function(a) {
  d <- degs[[a]][degs[[a]]$log2FoldChange < 0,]
  data.frame(gene = d$X, ARCHE = a, lfc = d$log2FoldChange)
}))
down <- down[order(down$lfc),]
down <- down[!duplicated(down$gene),]

toPlot_down <- counts[down$gene,]
gene_group_down <- factor(down$ARCHE, levels = names(ARCHE_pal))

# order samples by ARCHE (meta already sorted above)
toPlot_down <- toPlot_down[, match(meta$Sample.Name, colnames(toPlot_down))]

# log2 and z-score each gene across samples
toPlot_down <- t(scale(t(log2(toPlot_down + 1))))

# order genes by ARCHE group
gene_order_down <- unlist(lapply(levels(gene_group_down), function(a) {
  idx <- which(gene_group_down == a)
  if (length(idx) < 2) return(idx)
  idx[hclust(dist(toPlot_down[idx,]))$order]
}))
toPlot_down <- toPlot_down[gene_order_down,]
gene_group_down <- gene_group_down[gene_order_down]

###########################################################
# Make heatmap of downregulated genes
###########################################################

# genes to label on heatmap
shortlist_down <- list(
  ARCHE1 = c("CA9", "S100A8"),
  ARCHE2 = c("ESR1", "FOXA1", "GATA3", "PGR", "AR", "TFF1", "MSMB"),
  ARCHE3 = c("SOX10", "KRT5", "PMAIP1", "BCL2"),
  ARCHE4 = c("CXCL1", "CCL20", "LTF", "SLPI", "ELF5", "PPARGC1A"),
  ARCHE5 = c("CRISP3", "DLK1"),
  ARCHE6 = c("PSAT1")
)
label_idx_down <- which(rownames(toPlot_down) %in% unlist(shortlist_down))

row_ha_down <- rowAnnotation(
  'Genes' = anno_mark(
    at = label_idx_down,
    labels = rownames(toPlot_down)[label_idx_down],
    side = "left",
    labels_gp = gpar(fontsize = 9),
    link_width = unit(3, "mm"),
    link_gp = gpar(lwd = 0.75)
  ),
  'Gene ARCHE' = gene_group_down,
  col = list('Gene ARCHE' = ARCHE_pal),
  simple_anno_size = unit(3, "mm"),
  show_annotation_name = FALSE,
  show_legend = FALSE
)

ht_down <- Heatmap(
  toPlot_down,
  name = "Z-score",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = ha,
  left_annotation = row_ha_down
)

png("data/results/figures/2-MolecularSigAnalysis/deg/ARCHE_sig_genes_down_heatmap.png", width = 5, height = 7, res = 600, units = "in")
draw(ht_down, merge_legend = TRUE)

# diagonal boxes
row_ends_down <- cumsum(table(gene_group_down)) / nrow(toPlot_down)
decorate_heatmap_body("Z-score", {
  for (i in seq_along(row_ends_down)) {
    x0 <- c(0, col_ends)[i]; y0 <- c(0, row_ends_down)[i]
    grid.rect(
      x = x0, y = 1 - y0, width = col_ends[i] - x0, height = row_ends_down[i] - y0,
      just = c("left", "top"), gp = gpar(fill = NA, col = "white", lwd = 1.5)
    )
  }
})

dev.off()

###########################################################
# GSEA per ARCHE (ranked by DESeq2 Wald statistic)
###########################################################

# gene sets (MSigDB): Hallmark, Reactome, GO biological process
gene_sets <- list(
  Hallmark = msigdbr(species = "Homo sapiens", collection = "H"),
  Reactome = msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME"),
  GOBP     = msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
)
gene_sets <- lapply(gene_sets, function(gs) unique(gs[, c("gs_name", "gene_symbol")]))


# gene set lists for fgsea (Hallmark + Reactome)
gsea_sets <- lapply(gene_sets[c("Hallmark", "Reactome")], function(gs) split(gs$gene_symbol, gs$gs_name))

gsea_res <- do.call(rbind, lapply(paste0("ARCHE", 1:6), function(a) {
  deg <- read.csv(paste0(dir, "ARCHE_", a, "_vs_Other.csv"))
  deg <- deg[!is.na(deg$stat), ]
  ranks <- setNames(deg$stat, deg$X)
  ranks <- sort(ranks[!duplicated(names(ranks))], decreasing = TRUE)

  do.call(rbind, lapply(names(gsea_sets), function(db) {
    set.seed(101)
    res <- fgsea(pathways = gsea_sets[[db]], stats = ranks, minSize = 15, maxSize = 500)
    res$leadingEdge <- sapply(res$leadingEdge, paste, collapse = ";")
    res$database <- db
    res$ARCHE <- a
    as.data.frame(res)
  }))
}))

write.csv(
  gsea_res[gsea_res$padj < 0.05, ],
  file = "data/results/data/2-MolecularSigAnalysis/DEG/ARCHE_DEG_GSEA.csv",
  row.names = FALSE
)

###########################################################
# Plot GSEA results
###########################################################

plot_gsea <- function(res, db, terms = NULL, n_top = 5, filename, width = 6, height = 7) {

  res <- res[res$database == db, ]
  if (is.null(terms)) {
    sig <- res[res$padj < 0.05, ]
    terms <- unique(unlist(lapply(split(sig, sig$ARCHE), function(d) {
      head(d$pathway[order(-abs(d$NES))], n_top)
    })))
  }

  toPlot <- res[res$pathway %in% terms, ]
  toPlot$term <- gsub("_", " ", sub("^(HALLMARK|REACTOME)_", "", toPlot$pathway))
  toPlot$ARCHE <- factor(toPlot$ARCHE, levels = paste0("ARCHE", 1:6))
  toPlot$sig <- toPlot$padj < 0.05

  # cluster terms by NES profile across ARCHEs
  nes_mat <- reshape(toPlot[, c("term", "ARCHE", "NES")], idvar = "term", timevar = "ARCHE", direction = "wide")
  rownames(nes_mat) <- nes_mat$term
  nes_mat <- as.matrix(nes_mat[, -1]); nes_mat[is.na(nes_mat)] <- 0
  toPlot$term <- factor(toPlot$term, levels = rownames(nes_mat)[hclust(dist(nes_mat))$order])

  lim <- max(abs(toPlot$NES))

  p <- ggplot(toPlot, aes(x = ARCHE, y = term)) +
    geom_point(data = subset(toPlot, sig), aes(size = -log10(padj), fill = NES),
               shape = 21, color = "black", stroke = 0.3) +
    # non-significant terms as small dots
    geom_point(data = subset(toPlot, !sig), aes(fill = NES),
               shape = 21, color = "grey60", stroke = 0.2, size = 1, alpha = 0.6) +
    scale_x_discrete(drop = FALSE) +
    scale_fill_gradient2(low = "#30244E", mid = "white", high = "#985E5E", midpoint = 0, limits = c(-lim, lim)) +
    scale_size_continuous(range = c(1.5, 5)) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 7),
      panel.grid = element_line(linewidth = 0.2),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7)
    ) +
    labs(x = NULL, y = NULL, fill = "NES", size = "-log10(FDR)")

  ggsave(filename, p, width = width, height = height)
  invisible(p)
}

# all Hallmarks significant in at least one ARCHE
hallmark_terms <- unique(gsea_res$pathway[gsea_res$database == "Hallmark" & gsea_res$padj < 0.05])
plot_gsea(gsea_res, "Hallmark", terms = hallmark_terms,
          filename = "data/results/figures/2-MolecularSigAnalysis/deg/ARCHE_DEG_GSEA_hallmark.png",
          width = 6, height = 8)
plot_gsea(gsea_res, "Reactome", n_top = 5,
          filename = "data/results/figures/2-MolecularSigAnalysis/deg/ARCHE_DEG_GSEA_reactome.png",
          width = 8, height = 8)
