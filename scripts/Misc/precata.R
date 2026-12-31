# plot sc cfdna signature scores

suppressPackageStartupMessages({
    library(data.table)
    library(RColorBrewer)
    library(ComplexHeatmap)
    library(circlize)
})

set.seed(123)

###########################################################
# Load in data
###########################################################

mat <- read.table("data/rawdata/misc/precata_pengwei/rank_norm.full_atlas.scale_column.all_samples.score_matrix.tsv", header = TRUE, check.names = FALSE)
meta <- fread("data/rawdata/misc/precata_pengwei/sample_metadata.tsv", data.table = FALSE)

# add missing pancreatic samples
missing <- setdiff(colnames(mat), meta$sample)
stopifnot(all(grepl("^PCSI_", missing)))
missing_meta <- data.frame(
    sample = missing,
    cancer = rep("pancreatic_cancer", length(missing)),
    plot_group = rep("pancreatic_cancer", length(missing))
)
meta <- rbindlist(list(meta, missing_meta), fill = TRUE)
setDF(meta)

common <- intersect(colnames(mat), meta$sample)
mat <- mat[,match(common, colnames(mat))]
meta <- meta[match(common, meta$sample),]

###########################################################
# Set colour palettes
###########################################################

# score colours: blue = high, gray = 0, red = low
lim <- max(abs(mat))
col_fun <- colorRamp2(
    seq(-lim, lim, length.out = 7),
    c("#8E1B1B", "#C94A4A", "#E3A9A5", "#E6E6E6", "#A3BCDD", "#3F6FB5", "#123A7A")
)

# tumour fraction colours: light to dark gray (NA = white)
tf_col_fun <- colorRamp2(
    c(0, max(meta$TF, na.rm = TRUE)),
    c("#E6E6E6", "#262626")
)

cancer_type_pal <- c(
    # breast cancer cohorts
    "Breast cohort" = "#363E62",
    "REFLECT ER+" = "#B3B4D0",
    "REFLECT HER2+" = "#EED4D3",
    "REFLECT TNBC" = "#AF4C5B",
    # other cancer types
    "Prostate cohort" = "#C68A4B",
    "Colorectal cohort" = "#5C9386",
    "Pancreatic cohort" = "#D9A441",
    "Lung cohort" = "#785964",
    "B-ALL" = "#6B5B95",
    "AML" = "#B8A9D9",
    "Liver cohort" = "#5C9386"
)

breast_pal <- c(
    "Breast Cancer" = "#8CADBF",
    "Other Cancer Type" = "gray"
)

###########################################################
# Order samples and signatures
###########################################################

meta$plot_group <- sub("^([a-z])(.*)_cancer$", "\\U\\1\\E\\2 cohort", meta$plot_group, perl = TRUE)

# order samples by cancer type
stopifnot(all(meta$plot_group %in% names(cancer_type_pal)))
meta$plot_group <- factor(meta$plot_group, levels = names(cancer_type_pal))
meta <- meta[order(meta$plot_group), ]
mat <- as.matrix(mat[, meta$sample])

# label breast cancer cohorts vs other cancer types
breast_cohorts <- c("Breast cohort", "REFLECT ER+", "REFLECT HER2+", "REFLECT TNBC")
meta$cancer_group <- ifelse(meta$plot_group %in% breast_cohorts, "Breast Cancer", "Other Cancer Type")

# mean signature score per cancer type
group_means <- sapply(levels(meta$plot_group), function(group) {
    rowMeans(mat[, meta$plot_group == group, drop = FALSE])
})

# order signatures by the cancer type they peak in, then by how specific
peak <- max.col(group_means, ties.method = "first")
peak_mean <- group_means[cbind(seq_len(nrow(group_means)), peak)]
specificity <- peak_mean - (rowSums(group_means) - peak_mean) / (ncol(group_means) - 1)

# keep signatures enriched in at least one cancer type (mean z-score >= threshold)
enrich_threshold <- 1.5
row_order <- order(peak, -specificity)
row_order <- row_order[peak_mean[row_order] >= enrich_threshold]
mat <- mat[row_order, ]

###########################################################
# Plot heatmap
###########################################################

# gap between annotation bars and heatmap
ht_opt(COLUMN_ANNO_PADDING = unit(2.5, "mm"))

# compact legend style
legend_style <- list(
    title_gp = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 7),
    grid_height = unit(3, "mm"),
    grid_width = unit(3, "mm")
)
# white border matches the outline of the discrete legend squares (keeps widths equal)
colourbar_style <- c(legend_style, list(legend_height = unit(10, "mm"), border = "white"))

# subtype annotation
ha1 <- HeatmapAnnotation(
    'Cancer type' = meta$cancer_group,
    'Cohort' = meta$plot_group,
    'Tumour fraction' = meta$TF,
    col = list('Cancer type' = breast_pal, 'Cohort' = cancer_type_pal, 'Tumour fraction' = tf_col_fun),
    na_col = "white",
    annotation_legend_param = list(
        'Cancer type' = legend_style,
        'Cohort' = legend_style,
        'Tumour fraction' = c(colourbar_style, list(at = c(0, 0.4, 0.8)))
    ),
    simple_anno_size = unit(3, "mm"),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 9)
)

# heatmap
ht <- Heatmap(
    mat,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    name = "Column-scaled\nrank_norm score\n(z-score)",
    column_split = meta$plot_group,
    column_title = NULL,
    col = col_fun,
    row_names_gp = gpar(fontsize = 8),
    row_names_side = "left",
    show_column_names = FALSE,
    top_annotation = ha1,
    heatmap_legend_param = c(colourbar_style, list(at = c(-5, 0, 5))),
    border = "white"
)

filename <- "data/results/figures/Misc/precata_heatmap.png"
png(filename, width = 12, height = 4.25, res = 600, units = "in")
draw(ht, merge_legend = TRUE, legend_gap = unit(2, "mm"))
dev.off()