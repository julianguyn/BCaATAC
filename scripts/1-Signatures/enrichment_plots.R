# load libraries
suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
    library(ggplot2)
    library(viridis)
    library(patchwork)
    library(rrvgo)
})

source("utils/plots/signatures.R")
source("utils/palettes.R")

set.seed(123)

###########################################################
# Load in GREAT enrichment
###########################################################

INDIR <- "data/results/data/1-Signatures/GREAT/"

great1 <- fread(paste0(INDIR, "ARCHE1_50k.tsv"), data.table = FALSE)
great2 <- fread(paste0(INDIR, "ARCHE2_50k.tsv"), data.table = FALSE)
great3 <- fread(paste0(INDIR, "ARCHE3_50k.tsv"), data.table = FALSE)
great4 <- fread(paste0(INDIR, "ARCHE4_50k.tsv"), data.table = FALSE)
great5 <- fread(paste0(INDIR, "ARCHE5_50k.tsv"), data.table = FALSE)
great6 <- fread(paste0(INDIR, "ARCHE6_50k.tsv"), data.table = FALSE)

###########################################################
# Collapse by rrvgo
###########################################################

# helper function to reduce terms by rrvgo
run_rrvgo <- function(great, hfe_threshold = 1.5) {
    great <- great[
        great$Total_Genes_Annotated >= 10 &
        great$Total_Genes_Annotated <= 500 &
        great$Hyper_Fold_Enrichment >= hfe_threshold &
        great$Hyper_Adjp_BH < 0.05,
    ]

    # calculate similarity across terms
    sim <- calculateSimMatrix(
        unique(great$ID),
        orgdb = "org.Hs.eg.db",
        ont = "BP",
        method = "Rel"
    )

    # score by best FDR and reduce redundant terms
    scores <- tapply(-log10(great$Hyper_Adjp_BH), great$ID, max)[rownames(sim)]
    reduced <- reduceSimMatrix(sim, scores, threshold = 0.7, orgdb = "org.Hs.eg.db")

    # assign terms to rrvgo cluster
    great$cluster <- reduced$cluster[match(great$ID, reduced$go)]
    great$parentTerm <- reduced$parentTerm[match(great$ID, reduced$go)]
    great <- great[!is.na(great$parentTerm),] # terms without IC information in GO

    # summarise clusters
    clusters <- great %>%
        group_by(cluster, parentTerm, ARCHE) %>%
        summarise(
            n_terms = n_distinct(ID),
            total_gene_hits = sum(Hyper_Foreground_Gene_Hits),
            mean_gene_hits = mean(Hyper_Foreground_Gene_Hits),
            total_region_hits = sum(Hyper_Foreground_Region_Hits),
            mean_FE = mean(Hyper_Fold_Enrichment),
            best_FDR = min(Hyper_Adjp_BH),
            mean_annotated = mean(Total_Genes_Annotated),
            .groups = "drop"
        )
    clusters <- clusters[order(clusters$best_FDR),]

    return(clusters)
}

clusters1 <- run_rrvgo(great1)
clusters2 <- run_rrvgo(great2)
clusters3 <- run_rrvgo(great3)
clusters4 <- run_rrvgo(great4)
clusters5 <- run_rrvgo(great5)
clusters6 <- run_rrvgo(great6)

save(
    great1, great2, great3, great4, great5, great6,
    clusters1, clusters2, clusters3, clusters4, clusters5, clusters6,
    file = "data/results/data/1-Signatures/GREAT/outputs_dec162026.RData"
)


###########################################################
# Plot ARCHE-specific rrvgo clusters
###########################################################

# helper function to set thresholds
filter_clusters <- function(df) {

    df <- df[df$total_gene_hits > 20,] |> as.data.frame()
    return(df[1:3,])
}

toPlot <- rbind(
    filter_clusters(clusters1), filter_clusters(clusters2), filter_clusters(clusters3),
    filter_clusters(clusters4), filter_clusters(clusters5), filter_clusters(clusters6)
)
toPlot$parentTerm <- factor(toPlot$parentTerm, levels = rev(toPlot$parentTerm))
toPlot$ARCHE <- factor(toPlot$ARCHE, levels = paste0("ARCHE", 1:6))


p <- ggplot(toPlot, aes(x = ARCHE, y = parentTerm, color = mean_FE, size = -log10(best_FDR))) +
    geom_point() +
    ggh4x::facet_grid2(
        ARCHE ~ ., scales = "free_y", space = "free_y",
        strip = ggh4x::strip_themed(
            background_y = ggh4x::elem_list_rect(fill = ARCHE_pal)
        )
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_color_viridis_c("Mean Fold\nEnrichment", option = "mako", direction = 1, end = 0.9) +
    scale_size("-log10(FDR)", range = c(1.5, 6)) +
    theme_bw() +
    theme(
        axis.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text.y = element_text(size = 0, margin = margin(0, 1, 0, 1, "mm")), # narrow coloured strip, no label
        panel.spacing = unit(1, "mm"),
        legend.key.size = unit(0.3, "cm"),
        legend.title = element_text(size = 8)
    )
ggsave("data/results/figures/1-Signatures/GREAT/GREAT_50k_rrvgo_collapsed.png", p, width = 6, height = 3.75)
