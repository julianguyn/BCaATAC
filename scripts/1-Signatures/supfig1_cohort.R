# make quick supplementary fig 1a
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
})

source("utils/palettes.R")

###########################################################
# Load in data
###########################################################

# load in metadata
meta <- read.csv("data/rawdata/TCGA/TCGA_sourcefiles.csv")
meta$Sample.Name <- gsub("\\.", "-", meta$Sample.Name)

# read in tcga clinical data
pheno <- read.table("data/rawdata/tcga/Human__TCGA_BRCA__MS__Clinical__Clinical__01_28_2016__BI__Clinical__Firehose.tsi", header = TRUE, row.names = 1)
pheno <- t(pheno) |> as.data.frame()
rownames(pheno) <- gsub("\\.", "-", rownames(pheno))
pheno$ATAC <- ifelse(rownames(pheno) %in% meta$Sample.Name, "ATAC\n(n=74)", "No ATAC\n(n=1,023)")

# load in TCGA PAM50 subtypes
pam50 <- readRDS("data/procdata/TCGA/pam50_subtyping_full_cohort.rds")
pam50 <- pam50$subtype |> as.data.frame()
rownames(pam50) <- gsub("\\.", "-", rownames(pam50))
colnames(pam50) <- "PAM50"

###########################################################
# Format toPlot
###########################################################

pheno$years_to_birth <- as.numeric(pheno$years_to_birth)
pheno$PAM50 <- pam50$PAM50[match(rownames(pheno), rownames(pam50))]

###########################################################
# Plots
###########################################################

p1 <- ggplot(pheno, aes(x = ATAC, fill = PAM50)) +
    geom_bar(position = "fill") +
    scale_fill_manual(values = subtype_pal, na.translate = FALSE, drop = TRUE) +
    scale_y_continuous(labels = scales::percent) +
    labs(y = "Proportion", fill = "PAM50") +
    theme_classic() +
    theme(
        axis.title.x = element_blank(),
        legend.key.size = unit(4, "mm")
    )

p2 <- ggplot(pheno, aes(x = ATAC, fill = pathologic_stage)) +
    geom_bar(position = "fill") +
    scale_fill_manual(values = stage_pal) +
    scale_y_continuous(labels = scales::percent) +
    labs(y = "Proportion",fill = "Stage") +
    theme_classic() +
    theme(
        axis.title.x = element_blank(),
        legend.key.size = unit(4, "mm")
    )

p3 <- ggplot(pheno, aes(x = ATAC, y = years_to_birth)) +
    geom_violin(fill = random_lightblue) +
    geom_boxplot(width = 0.3) +
    labs(y = "Age") +
    theme_classic() +
    theme(
        axis.title.x = element_blank()
    )

p <- p1 + p2 + p3 + plot_layout(widths = c(1,1,2))
filename <- "data/results/figures/1-Signatures/suppfig1a.png"
ggsave(filename, p, width = 8, height = 2.5)
