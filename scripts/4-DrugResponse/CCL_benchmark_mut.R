# benchmark ARCHE drug response associatiosn with mutation status

# load libraries
suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
    library(patchwork)
    library(matrixStats)
})

source("utils/get_data.R")
source("utils/palettes.R")
source("utils/mappings.R")
source("utils/plots/ARCHE_scores_heatmap.R")

###########################################################
# Prepare metadata
###########################################################

# read in sample metadata
meta <- read.csv("metadata/lupien_metadata.csv")

# remove nergiz dups
dups <- meta$sampleid[duplicated(meta$sampleid)]
meta <- meta[!(meta$sampleid %in% dups & meta$tech == "nergiz"), ]

# get cell lines
c_meta <- meta[meta$type == "cell_line", ]

###########################################################
# Load data
###########################################################

# load in ARCHE scores
zscore_cells <- get_arche_scores("data/rawdata/all_scoring/cell_tcga.Zscore.txt", c_meta)
zscore_cells_sumdev <- get_arche_sumdevs(zscore_cells, "zscore_cells")
normzs_cells_sumdev <- znorm(zscore_cells_sumdev)

# ARCHE drug response associations
load("data/results/data/4-DrugResponse/CCLs/ARCHE_CCLs_associations.RData")

# load in mutation data
gdsc_mut <- get_pset_mut("GDSC2")
ccle_mut <- get_pset_mut("CCLE")

# load in PAM50 subtyping
load("data/results/data/3-DataExploration/ccls_subtyping_scores.RData")

# get drug sensitivity data
load("data/procdata/CCLs/sensitivity_data.RData")

###########################################################
# Helper functions
###########################################################

min_group <- 3

# helper function to compute mutation drug response association
indiv_pset_mut_assoc <- function(mut, sen, drug, gene, label, mut_res) {
    if (drug %in% rownames(sen) & gene %in% rownames(mut)) {

        common <- intersect(colnames(sen), colnames(mut))
        df <- data.frame(
            Sample = common,
            Drug = as.numeric(sen[drug, common]),
            Mut = as.numeric(mut[gene, common])
        )
        df <- df[complete.cases(df),]

        aac_mut <- df$Drug[df$Mut == 1]
        aac_wt <- df$Drug[df$Mut == 0]
        n_mut <- length(aac_mut)
        n_wt <- length(aac_wt)

        mean_mut <- if (n_mut > 0) mean(aac_mut) else NA_real_
        mean_wt <- if (n_wt > 0) mean(aac_wt) else NA_real_
        mean_diff <- mean_mut - mean_wt # mean diff in AAC

        rbc <- pcc <- pval <- NA_real_
        if (n_mut > 0 & n_wt > 0) {
            res <- suppressWarnings(wilcox.test(aac_mut, aac_wt, alternative = "two.sided"))
            pval <- res$p.value
            rbc <- 2 * unname(res$statistic) / (n_mut * n_wt) - 1 # rank-biserial correlation
            pcc <- cor(df$Drug, df$Mut, method = "pearson") # point-biserial correlation
        }

        tobind <- data.frame(
            Gene = gene, Drug = drug, PSet = label,
            n_mut = n_mut, n_wt = n_wt,
            median_mut = median(aac_mut), median_wt = median(aac_wt),
            mean_mut = mean_mut, mean_wt = mean_wt, mean_diff = mean_diff,
            RBC = rbc, PCC = pcc, pval = pval,
            testable = n_mut >= min_group & n_wt >= min_group
        )
        mut_res <- rbind(mut_res, tobind)
    }
    return(mut_res)
}

###########################################################
# Pairs to evaluate
###########################################################

pairs <- c(
    "Alpelisib_PIK3CA",
    "Dactolisib_PIK3CA",
    "Pictilisib_PIK3CA",
    "Dactolisib_PTEN",
    "Pictilisib_PTEN",

    "Afatinib_ERBB2",
    "Erlotinib_EGFR",

    "Trametinib_NF1",
    "Trametinib_BRAF",
    "Trametinib_KRAS",
    "Trametinib_HRAS",
    "Trametinib_MAP2K1",
    "Selumetinib_NF1",
    "Selumetinib_BRAF",
    "Selumetinib_KRAS",
    "Selumetinib_HRAS",
    "Selumetinib_MAP2K1",
    "PD-0325901_NF1", # Mirdametinib
    "PD-0325901_BRAF", # Mirdametinib
    "PD-0325901_KRAS", # Mirdametinib
    "PD-0325901_HRAS", # Mirdametinib
    "PD-0325901_MAP2K1", # Mirdametinib

    "Carboplatinum_BRCA1",
    "Carboplatinum_BRCA2",
    "Gemcitabine_BRCA1",
    "Gemcitabine_BRCA2",

    "Carboplatinum_TP53",
    "Topotecan_TP53",
    "Gemcitabine_TP53",
    "Doxorubicin_TP53",
    "Epirubicin_TP53",
    "Docetaxel_TP53",
    "Paclitaxel_TP53"
)

###########################################################
# Evaluate pairs
###########################################################

# dataframe to store all results
mut_res <- data.frame()

for (pair in pairs) {
    drug <- sub("_.*", "", pair)
    gene <- sub(".*_", "", pair)

    mut_res <- indiv_pset_mut_assoc(gdsc_mut, gdsc_sen, drug, gene, "GDSC2", mut_res)
    mut_res <- indiv_pset_mut_assoc(ccle_mut, ccle_sen, drug, gene, "CCLE", mut_res)
    mut_res <- indiv_pset_mut_assoc(ccle_mut, ctrp_sen, drug, gene, "CTRP", mut_res)
}
mut_res$Drug[mut_res$Drug == "PD-0325901"] <- "Mirdametinib"
mut_res$FDR <- NA_real_
mut_res$FDR[mut_res$testable] <- p.adjust(mut_res$pval[mut_res$testable], method = "BH")

saveRDS(mut_res, file = "data/results/data/4-DrugResponse/CCLs/mut_benchmarks_dec26.rds")

###########################################################
# Get ARCHE pairs
###########################################################

estimates <- read.csv("data/results/data/4-DrugResponse/CCLs/meta_estimatesnormzscr_sumdev.csv")
ClassB <- estimates[which(abs(estimates$TE) > 0.25 & estimates$FDR < 0.05),]

# keep top 2 ARCHEs per pair
dups <- ClassB$drug[duplicated(ClassB$drug)] |> unique()
for (dup in dups) {
    tt <- ClassB[ClassB$drug == dup,]
    tt <- tt[order(abs(tt$TE), decreasing = TRUE),]
    ClassB <- ClassB[!ClassB$drug == dup,]
    ClassB <- rbind(ClassB, tt[1:2,])
}
ClassB <- ClassB[,c("signature", "drug", "pair")]

###########################################################
# Binarize ARCHE scores
###########################################################

# helper function to get PSet drug response and mutation data
get_pset_objs <- function(label) {
    switch(label,
        GDSC2 = list(sen = gdsc_sen, mut = gdsc_mut),
        CCLE = list(sen = ccle_sen, mut = ccle_mut),
        CTRP = list(sen = ctrp_sen, mut = ccle_mut)
    )
}

sen_drug_name <- function(drug) ifelse(drug == "Mirdametinib", "PD-0325901", drug)

# helper function to binarize ARCHE score into 0/1 with mutation ratio
binarize_arche <- function(arche, samples, n_high) {

    scores <- as.numeric(unlist(normzs_cells_sumdev[arche, samples]))

    bin <- rep(0, length(samples))
    bin[order(scores, decreasing = TRUE)[seq_len(n_high)]] <- 1

    df <- as.data.frame(matrix(bin, nrow = 1))
    colnames(df) <- samples
    rownames(df) <- arche
    return(df)
}

###########################################################
# Evaluate ARCHE associations
###########################################################

ARCHE_res <- data.frame()

for (i in 1:nrow(mut_res)) {

    hit <- mut_res[i,]
    objs <- get_pset_objs(hit$PSet)
    drug <- sen_drug_name(hit$Drug)

    # ARCHEs paired with this drug
    arches <- ClassB$signature[ClassB$drug == hit$Drug]
    if (length(arches) == 0) next

    # cell lines with drug response and mutation status
    common <- intersect(colnames(objs$sen), colnames(objs$mut))
    df <- data.frame(
        Sample = common,
        Drug = as.numeric(objs$sen[drug, common]),
        Mut = as.numeric(objs$mut[hit$Gene, common])
    )
    df <- df[complete.cases(df),]

    # keep samples with ARCHE
    samples <- intersect(df$Sample, colnames(normzs_cells_sumdev))
    n_high <- sum(df$Mut[match(samples, df$Sample)] == 1)
    if (n_high == 0 | n_high == length(samples)) next

    mut_matched <- indiv_pset_mut_assoc(
        objs$mut[, samples, drop = FALSE],
        objs$sen[, samples, drop = FALSE],
        drug, hit$Gene, hit$PSet, data.frame()
    )
    mut_matched <- mut_matched[, c("n_mut", "n_wt", "mean_diff", "RBC", "PCC", "pval")]
    names(mut_matched) <- paste0("Mut_", names(mut_matched))

    for (arche in arches) {
        tobind <- indiv_pset_mut_assoc(
            binarize_arche(arche, samples, n_high),
            objs$sen[, samples, drop = FALSE],
            drug, arche, hit$PSet, data.frame()
        )
        if (nrow(tobind) == 0) next
        tobind$Drug <- hit$Drug
        tobind$Mut_gene <- hit$Gene
        ARCHE_res <- rbind(ARCHE_res, cbind(tobind, mut_matched))
    }
}

names(ARCHE_res) <- sub("^Gene$", "ARCHE", names(ARCHE_res))
names(ARCHE_res) <- sub("^(n|median|mean)_mut$", "\\1_high", names(ARCHE_res))
names(ARCHE_res) <- sub("^(n|median|mean)_wt$", "\\1_low", names(ARCHE_res))
ARCHE_res <- ARCHE_res[, c("ARCHE", "Drug", "PSet", "Mut_gene", setdiff(names(ARCHE_res), c("ARCHE", "Drug", "PSet", "Mut_gene")))]

###########################################################
# Multiple testing correction
###########################################################

fdr_within <- function(p, ok) {
    out <- rep(NA_real_, length(p))
    out[ok] <- p.adjust(p[ok], method = "BH")
    return(out)
}

# FDR within each Mut_gene
ARCHE_res <- ARCHE_res |>
    group_by(Mut_gene) |>
    mutate(FDR = fdr_within(pval, testable)) |>
    ungroup()

# remove duplicate matched mutation tests
mut_fdr <- ARCHE_res |>
    distinct(Mut_gene, Drug, PSet, Mut_pval, testable) |>
    group_by(Mut_gene) |>
    mutate(Mut_FDR = fdr_within(Mut_pval, testable)) |>
    ungroup() |>
    select(Mut_gene, Drug, PSet, Mut_FDR)

ARCHE_res <- ARCHE_res |>
    left_join(mut_fdr, by = c("Mut_gene", "Drug", "PSet")) |>
    as.data.frame()

saveRDS(ARCHE_res, file = "data/results/data/4-DrugResponse/CCLs/arche_benchmarks_dec26.rds")

###########################################################
# Merge mutation and ARCHE results
###########################################################

arche_cols <- c("n_high", "n_low", "median_high", "median_low", "mean_high", "mean_low",
                "mean_diff", "RBC", "PCC", "pval", "FDR")
arche_tab <- ARCHE_res
names(arche_tab)[names(arche_tab) %in% arche_cols] <- paste0("ARCHE_", names(arche_tab)[names(arche_tab) %in% arche_cols])
names(arche_tab)[names(arche_tab) == "Mut_gene"] <- "Gene"

mut_tab <- mut_res[, c("Gene", "Drug", "PSet", "n_mut", "n_wt", "mean_diff", "RBC", "PCC", "pval", "FDR")]
names(mut_tab)[-(1:3)] <- paste0("All_", names(mut_tab)[-(1:3)])

# one row per mutation x drug x PSet x ARCHE
merged_res <- merge(mut_tab, arche_tab, by = c("Gene", "Drug", "PSet"), all = TRUE)
merged_res$pair <- paste0(merged_res$ARCHE, "_", merged_res$Drug)

saveRDS(merged_res, file = "data/results/data/4-DrugResponse/CCLs/mut_arche_benchmarks_dec26.rds")

###########################################################
# Plot PCC comparisons
###########################################################

toPlot <- merged_res[which(merged_res$testable), ]
toPlot$withBiomarker <- ifelse(
    paste0(toPlot$Drug, "_", toPlot$Gene) %in% c("Alpelisib_PIK3CA"),
    "FDA-Approved Biomarker", "No Biomarker"
)
toPlot$withBiomarker <- factor(toPlot$withBiomarker, levels = c("FDA-Approved Biomarker", "No Biomarker"))

drug_class_map <- data.frame(
    Drug = names(drug_class_pal),
    Class = c(
        rep("Endocrine / epigenetic", 2),
        rep("PI3K inhibitors", 3),
        rep("Ubiquitin-proteasome system", 2),
        rep("ErbB-family targeted", 4),
        rep("MEK inhibitors", 3),
        rep("Cytotoxics", 7)
    )
)

toPlot$Drug <- factor(toPlot$Drug, levels = names(drug_class_pal))
toPlot$DrugClass <- drug_class_map$Class[match(toPlot$Drug, drug_class_map$Drug)]
toPlot$DrugClass <- factor(toPlot$DrugClass, levels = unique(drug_class_map$Class))
toPlot <- droplevels(toPlot)

p <- ggplot(toPlot, aes(x = abs(ARCHE_PCC), y = abs(Mut_PCC), color = Drug, shape = withBiomarker)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.5) +
    geom_point(size = 3.5, alpha = 0.75) +
    scale_color_manual(values = drug_class_pal) +
    guides(color = "none") +
    scale_shape_manual(values = c("FDA-Approved Biomarker" = 17, "No Biomarker" = 16), drop = FALSE) +
    facet_wrap(~DrugClass, ncol = 3) +
    ylim(c(0, 1)) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.25), labels = c("0", "0.25", "0.5", "0.75", "1"), limits = c(0, 1)) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        legend.key.size = unit(4, "mm")
    ) +
    labs(shape = "Drug Biomarker Status", x = "Absolute PCC (ARCHEs)", y = "Absolute PCC (Mutation)")
filename <- "data/results/figures/4-DrugResponse/benchmarks/compiled/mut_all_markers.png"
ggsave(filename, p, width = 7.5, height = 2)
