# BETA results

# load libraries
suppressPackageStartupMessages({
    library(ggplot2)
    library(ggrepel)
    library(patchwork)
})

source("utils/palettes.R")

###########################################################
# Load BETA CDF data
###########################################################

dir <- "data/results/data/1-Signatures/BETA/"

read_BETA_ranks <- function(arche) {
    lines <- readLines(paste0(dir, arche, "_function_prediction.R"), warn = FALSE)
    vecs <- grep("^d <- as.numeric\\(c\\(", lines, value = TRUE)
    vecs <- lapply(vecs, function(l) {
        as.numeric(strsplit(sub("^d <- as.numeric\\(c\\((.*)\\)\\)\\s*$", "\\1", l), ",")[[1]])
    })
    names(vecs) <- c("Background", "Upregulated", "Downregulated")
    vecs <- lapply(vecs, function(v) v[!is.na(v)])

    # one-sided KS test vs background (copy from BETA)
    pvals <- sapply(c("Upregulated", "Downregulated"), function(g) {
        suppressWarnings(ks.test(vecs[[g]], vecs$Background, alternative = "greater")$p.value)
    })

    df <- do.call(rbind, lapply(names(vecs), function(g) {
        data.frame(ARCHE = arche, group = g, rank = vecs[[g]])
    }))
    list(df = df, pvals = pvals)
}

arches <- paste0("ARCHE", 1:6)
beta_cdf <- lapply(arches, read_BETA_ranks)
names(beta_cdf) <- arches

###########################################################
# Plot CDFs
###########################################################

cdf_pal <- c(
    "Upregulated" = "#9CC6C0",
    "Downregulated" = "#50466B",
    "Background" = "black"
)

plot_BETA_cdf <- function(arche) {
    df <- beta_cdf[[arche]]$df
    pvals <- beta_cdf[[arche]]$pvals
    df$group <- factor(df$group, levels = names(cdf_pal))

    # legend labels with KS p-values (ks.test returns 0 below machine precision)
    fmt_p <- function(p) ifelse(p < 2.2e-16, "p < 2.2e-16", paste0("p = ", format(p, digits = 3)))
    labs_pal <- c(
        "Upregulated" = paste0("Up (", fmt_p(pvals["Upregulated"]), ")"),
        "Downregulated" = paste0("Down (", fmt_p(pvals["Downregulated"]), ")"),
        "Background" = "Background"
    )

    ggplot(df, aes(x = rank, color = group, linetype = group)) +
        stat_ecdf(aes(y = after_stat(ecdf) * 100), linewidth = 0.6, pad = FALSE) +
        scale_color_manual(values = cdf_pal, labels = labs_pal) +
        scale_linetype_manual(
            values = c("Upregulated" = "solid", "Downregulated" = "solid", "Background" = "dashed"),
            labels = labs_pal
        ) +
        scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
        theme_classic() +
        theme(
            plot.title = element_text(hjust = 0.5, size = 11),
            axis.title = element_text(size = 9),
            legend.position = "inside",
            legend.position.inside = c(0.02, 0.98),
            legend.justification = c(0, 1),
            legend.text = element_text(size = 7),
            legend.key.size = unit(3, "mm"),
            legend.background = element_blank()
        ) +
        labs(
            x = "Rank by Regulatory Potential Score",
            y = "Cumulative Fraction\nof Genes (%)",
            title = arche,
            color = NULL, linetype = NULL
        )
}

cdf_plots <- lapply(arches, plot_BETA_cdf)
p <- wrap_plots(cdf_plots, ncol = 2)
ggsave("data/results/figures/1-Signatures/BETA/CDF.png", p, width = 5, height = 7)


# - old code

###########################################################
# Load in uptargets
###########################################################

dir <- "data/results/data/1-Signatures/BETA/"

a2 <- read.table(paste0(dir, "ARCHE2", "_uptarget.txt"), header = TRUE)
a3 <- read.table(paste0(dir, "ARCHE3", "_uptarget.txt"), header = TRUE)
a4 <- read.table(paste0(dir, "ARCHE4", "_uptarget.txt"), header = TRUE)
a5 <- read.table(paste0(dir, "ARCHE5", "_uptarget.txt"), header = TRUE)
a6 <- read.table(paste0(dir, "ARCHE6", "_uptarget.txt"), header = TRUE)


###########################################################
# Load in shortlist from deg_analysis.R (TODO: put this into a script)
###########################################################

deg_list <- list(
  ARCHE1 = c("NPY1R", "RERG", "CITED1"),
  ARCHE2 = c("FOXC1", "ELF5", "VGLL1", "EN1", "SOX10", "KRT5", "KRT17", "CRYAB", "ACTR3B"),
  ARCHE3 = c("ERBB2", "GRB7", "STARD3", "PPP1R1B", "PGAP3", "C17orf37", "GSDMB", "S100A8", "DMBT1"),
  ARCHE4 = c("IGF1R", "TRH"),
  ARCHE5 = c("SPIB", "CD274", "LAG3", "IDO1", "GZMB", "IFNG", "CXCL10", "VCAM1"),
  ARCHE6 = c("FOXJ1", "CDC20B", "IGFALS", "CXCL14")
)

beta_list <- list(
  ARCHE2 = c("FOXC1", "EN1", "SOX10", "NFIB", "NFIX", "SOX9", "BCL11A", "ZNF462", "EPHB3"),
  ARCHE3 = c("ERBB2", "GRB7", "STARD3", "PPP1R1B", "PGAP3"),
  ARCHE4 = c("SLC9A3R1", "LLGL2", "TOB1", "PLEKHF2", "RAB37", "WWP1"),
  ARCHE5 = c("TNF", "LTA", "LTB", "TNFRSF1B", "IL10RA", "IL12RB1"),
  ARCHE6 = c("NTN4", "STC2", "PDCD4", "BTG2")
)

##########################################################:#
# BETA plot
###########################################################

plot_BETA <- function(beta, arche) {
    deg_genes <- unlist(unname(deg_list[arche]))
    beta_genes <- unlist(unname(beta_list[arche]))
    toPlot <- beta[beta$padj < 0.05,]
    toPlot$label <- NA_character_

    # get deg_list genes
    toPlot$label[toPlot$GeneSymbol %in% deg_genes & toPlot$log2FC >= 1] <- "DEG"

    # assign top RP and overlap labels
    toPlot$label[toPlot$GeneSymbol %in% beta_genes &
                is.na(toPlot$label) & toPlot$log2FC >= 1] <- "Top RP"

    toPlot$label[toPlot$GeneSymbol %in% beta_genes &
                toPlot$GeneSymbol %in% deg_genes &
                toPlot$log2FC >= 1] <- "Overlap"

    p <- ggplot(toPlot, aes(x = reg_potential, y = log2FC)) +
        geom_point(aes(color = label), size = 0.8) +
        geom_hline(yintercept = 1, linetype = "dashed",
           color = "gray40", linewidth = 0.4) +
        geom_point(
            data = subset(toPlot, is.na(label)),
            color = "gray", size = 0.6
        ) +
        geom_label_repel(
            data = subset(toPlot, !is.na(label)),
            aes(label = GeneSymbol, color = label),
            show.legend = FALSE,
            size = 3,
            fill = alpha("white", 0.7),
            linewidth = 0,
            label.padding = unit(0.1, "lines"),
            max.overlaps = Inf,
            min.segment.length = 0,
            segment.size = 0.3,
            box.padding = 0.4
        ) +
        scale_color_manual(values = c(
            "DEG" = "#5E4C5A",
            "Top RP" = "#55917F",
            "Overlap" = "#D99B42"
        ), na.translate = FALSE) +
        theme_classic() +
        theme(
            plot.title = element_text(hjust = 0.5, size = 11),
            legend.key.size = unit(1, "mm"),
            axis.title.x = element_text(size = 9),
            axis.title.y = element_text(size = 9)
        ) +
        labs(
            x = "Regulatory Potential Score",
            y = "log2 Fold Change",
            title = paste(arche),
            color = NULL
        )

    return(p)
}

###########################################################
# Plot BETA results
###########################################################

p2 <- plot_BETA(a2, "ARCHE2")
p3 <- plot_BETA(a3, "ARCHE3") + theme(legend.position = "none")
p4 <- plot_BETA(a4, "ARCHE4") + theme(legend.position = "none")
p5 <- plot_BETA(a5, "ARCHE5") + theme(legend.position = "none")
p6 <- plot_BETA(a6, "ARCHE6") + theme(legend.position = "none")


p <- p2 / p3 / p4 / p5 / p6 + plot_layout(ncol = 1, guides = "collect")
ggsave("data/results/figures/1-Signatures/BETA/scatterplots.png", p, width = 3.5, height = 12)
