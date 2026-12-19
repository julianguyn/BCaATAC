# load libraries
suppressPackageStartupMessages({
    library(data.table)
    library(readxl)
    library(ggplot2)
    library(matrixStats)
    library(patchwork)
    library(ggnewscale)
    library(dplyr)
})

source("utils/get_data.R")
source("utils/palettes.R")

# read in meta data file
meta <- read.csv("data/rawdata/TCGA/TCGA_sourcefiles.csv")
meta <- meta[!meta$Sample.Name %in% get_tcga_rep(),]

# load in pam50 subtyping
pam50 <- readRDS("data/procdata/TCGA/pam50_subtyping_full_cohort.rds")
pam50_scores <- as.data.frame(pam50$subtype.proba)
pam50_scores$assigned <- as.character(pam50$subtype)

meta$Subtype <- pam50_scores$assigned[match(meta$Sample.Name, rownames(pam50_scores))]

###########################################################
# Load in data
###########################################################

# load in tumour gene counts matrix
t_counts <- get_tcga_rna()
t_counts <- t_counts[,-which(colnames(t_counts) %in% get_tcga_rep())]

###########################################################
# Load in gene signatures
###########################################################
# source: https://www.nature.com/articles/s43018-024-00773-6

# read in lineage genes
genes <- read.csv("data/rawdata/lineages/43018_2024_773_MOESM2_ESM.xlsx - S5 Supplementary Table 5.csv", skip = 1)
genes$gene <- sub("\\..*", "", genes$gene)
#Basal_myoepithelial      Luminal_mature  Luminal_progenitor 
#               1213                1225                 927

# subset to top genes
genes <- genes[abs(genes$avg_log2FC) > 1,]
#Basal_myoepithelial      Luminal_mature  Luminal_progenitor 
#                138                 152                  94

genes$direction <- ifelse(genes$avg_log2FC > 0, "Upregulated", "Downregulated")
#table(genes$direction, genes$cluster)
#                Basal_myoepithelial Luminal_mature Luminal_progenitor
#  Downregulated                  64             87                 45
#  Upregulated                    74             65                 49


# get gene signatures
bm_up <- genes$gene[genes$cluster == "Basal_myoepithelial" & genes$direction == "Upregulated"]
bm_dn <- genes$gene[genes$cluster == "Basal_myoepithelial" & genes$direction == "Downregulated"]
lm_up <- genes$gene[genes$cluster == "Luminal_mature" & genes$direction == "Upregulated"]
lm_dn <- genes$gene[genes$cluster == "Luminal_mature" & genes$direction == "Downregulated"]
lp_up <- genes$gene[genes$cluster == "Luminal_progenitor" & genes$direction == "Upregulated"]
lp_dn <- genes$gene[genes$cluster == "Luminal_progenitor" & genes$direction == "Downregulated"]

###########################################################
# Helper function to score gene signatures
###########################################################

score_signature <- function(rna, up_genes, down_genes, label) {
  
  # missing genes
  up_present   <- intersect(up_genes, rownames(rna))
  down_present <- intersect(down_genes, rownames(rna))
  
  missing_up   <- setdiff(up_genes, rownames(rna))
  missing_down <- setdiff(down_genes, rownames(rna))
  
  if (length(missing_up) > 0) {
    warning(sprintf("%d up-genes not found in expression matrix: %s",
                     length(missing_up), paste(missing_up, collapse = ", ")))
  }
  if (length(missing_down) > 0) {
    warning(sprintf("%d down-genes not found in expression matrix: %s",
                     length(missing_down), paste(missing_down, collapse = ", ")))
  }
  if (length(up_present) == 0 | length(down_present) == 0) {
    stop("No overlapping up- or down-genes found in expression matrix.")
  }
  
  # z-score genes across samples (row-wise)
  gene_means <- rowMeans(rna, na.rm = TRUE)
  gene_sds <- rowSds(rna, na.rm = TRUE)
  gene_sds[gene_sds == 0] <- NA
  z_mat <- (rna - gene_means) / gene_sds
  
  # mean z-score per sample
  up_scores <- colMeans(z_mat[up_present,,drop = FALSE], na.rm = TRUE)
  down_scores <- colMeans(z_mat[down_present,,drop = FALSE], na.rm = TRUE)
  
  res <- data.frame(
    sample = colnames(rna),
    up_score = up_scores,
    down_score = down_scores,
    sig_score = up_scores - down_scores,
    label = label,
    row.names  = NULL
  )
  return(res)
}

###########################################################
# Score signatures
###########################################################

score <- rbind(
    score_signature(t_counts, bm_up, bm_dn, "Basal_myoepithelial"),
    score_signature(t_counts, lm_up, lm_dn, "Luminal_mature"),
    score_signature(t_counts, lp_up, lp_dn, "Luminal_progenitor")
)
score$ARCHE <- meta$ARCHE[match(score$sample, meta$Sample.Name)]
score$Subtype <- meta$Subtype[match(score$sample, meta$Sample.Name)]

###########################################################
# Wilcoxon signed-rank test
###########################################################

# get pvalues
pvals <- score %>%
    group_by(ARCHE, label) %>%
    summarise(
        n = sum(!is.na(sig_score)),
        median_score = median(sig_score, na.rm = TRUE),
        mean_score = mean(sig_score, na.rm = TRUE),
        p_value = wilcox.test(
            sig_score,
            mu = 0,
            alternative = "two.sided"
        )$p.value,
        .groups = "drop"
    ) %>%
    mutate(
        padj = p.adjust(p_value, method = "BH"),
        sig = case_when(
            padj < 0.01 ~ "**",
            padj < 0.05 ~ "*",
            TRUE ~ ""
        )
    ) |> as.data.frame()


###########################################################
# Plot scores
###########################################################

plot_lineage_score <- function(score, pvals, label) {

    toPlot <- score[score$label == label,]
    labs <- pvals[pvals$label == label,]
    labs$y <- max(toPlot$sig_score, na.rm = TRUE) + 0.3

    p <- ggplot(toPlot, aes(x = ARCHE, y = sig_score)) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        geom_boxplot(aes(fill = ARCHE), outlier.shape = NA) + 
        geom_text(
            data = labs,
            aes(x = ARCHE, y = y, label = sig),
            inherit.aes = FALSE,
            size = 5
        ) +
        scale_fill_manual(values = ARCHE_pal, guide = "none") +
        new_scale_fill() +
        geom_jitter(aes(fill = Subtype), 
                    shape = 21, colour = "black", size = 1.5, width = 0.3, alpha = 0.9
                    ) +
        scale_fill_manual("Subtype", values = subtype_pal, guide = guide_legend(override.aes = list(size = 2.5))) +
        theme_classic() +
        theme(
            axis.title.x = element_blank(),
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            axis.title.y = element_text(size = 10),
            plot.title = element_text(size = 11, hjust = 0.5, face = "bold"),
            legend.key.size = unit(4, "mm"),
            legend.title = element_text(size = 10)
        ) +
        labs(y = "Signature Score", title = sub("_", " ", label))
    return(p)
}

p1 <- plot_lineage_score(score, pvals, "Basal_myoepithelial")
p2 <- plot_lineage_score(score, pvals, "Luminal_mature")
p3 <- plot_lineage_score(score, pvals, "Luminal_progenitor")

p <- p1 + p2 + p3 + plot_layout(guides = "collect")

ggsave("data/results/figures/1-Signatures/ARCHE_lineages.png", p, width = 8, height = 3)