# benchmark ARCHE drug response associatiosn with gene expression

# load libraries
suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
    library(patchwork)
    library(ggnewscale)
})

source("utils/get_data.R")
source("utils/palettes.R")
source("utils/mappings.R")

###########################################################
# Load data
###########################################################

# ARCHE drug response associations
load("data/results/data/4-DrugResponse/CCLs/ARCHE_CCLs_associations.RData")

# load in cell line RNA
ubr1 <- get_pset_rna("UBR1")
ubr2 <- get_pset_rna("UBR2")
gray <- get_pset_rna("GRAY")
gcsi <- get_pset_rna("gCSI")
gdsc <- get_pset_rna("GDSC2")
ccle <- get_pset_rna("CCLE")

# load in PAM50 subtyping
load("data/results/data/3-DataExploration/ccls_subtyping_scores.RData")

# get drug sensitivity data
load("data/procdata/CCLs/sensitivity_data.RData")

###########################################################
# Helper functions
###########################################################

# helper function to compute rna drug response association
indiv_pset_rna_corr <- function(pset, sen, drug, gene, label, pcc_res) {
    if (drug %in% rownames(sen)) {

        common <- intersect(colnames(sen), colnames(pset))
        pset <- pset[,match(common, colnames(pset))]
        sen <- sen[,match(common, colnames(sen))]

        df <- data.frame(Sample = common, Drug = as.numeric(sen[drug,]), Gene = as.numeric(pset[gene,]))
        res <- cor.test(df$Drug, df$Gene, method = "pearson")
        pcc <- res$estimate
        pval <- res$p.value

        tobind <- data.frame(Gene = gene, Drug = drug, PSet = label, PCC = pcc, pval = pval)
        pcc_res <- rbind(pcc_res, tobind)
    }
    return(pcc_res)
}

###########################################################
# Pairs to evaluate
###########################################################

pairs <- c(
    "Trastuzumab_ENSG00000141736", #ERBB2
    "Lapatinib_ENSG00000141736", #ERBB2
    "Afatinib_ENSG00000141736", #ERBB2
    "Bortezomib_ENSG00000141736", #ERBB2
    "Tamoxifen_ENSG00000091831", #ESR1
    "Erlotinib_ENSG00000146648", #EGFR
    "Erlotinib_ENSG00000118785", #osteopontin (SPP1)
    "Erlotinib_ENSG00000136826", #KLF4
    "Vorinostat_ENSG00000094631", #HDAC6
    "Pevonedistat_ENSG00000171862", #PTEN
    "Trametinib_ENSG00000196712", #NF1
    #"Trametinib_ENSG00000169032", #MAP2K1
    #"Trametinib_ENSG00000133703", #KRAS
    #"Trametinib_ENSG00000174775", #HRAS
    "Trametinib_ENSG00000157764", #BRAF
    "Selumetinib_ENSG00000196712", #NF1
    #"Selumetinib_ENSG00000169032", #MAP2K1
    #"Selumetinib_ENSG00000133703", #KRAS
    #"Selumetinib_ENSG00000174775", #HRAS
    "Selumetinib_ENSG00000157764", #BRAF
    "PD-0325901_ENSG00000196712", #NF1 - Mirdametinib
    #"PD-0325901_ENSG00000169032", #MAP2K1 - Mirdametinib
    #"PD-0325901_ENSG00000133703", #KRAS - Mirdametinib
    #"PD-0325901_ENSG00000174775", #HRAS - Mirdametinib
    "PD-0325901_ENSG00000157764", #BRAF - Mirdametinib
    #"Carboplatinum_ENSG00000012048", #BRCA1
    #"Carboplatinum_ENSG00000139618", #BRCA2
    "Topotecan_ENSG00000198900", #TOP1
    #"Gemcitabine_ENSG00000012048", #BRCA1
    "Gemcitabine_ENSG00000167325", #RRM1
    "Gemcitabine_ENSG00000112759", #SLC29A1
    "Gemcitabine_ENSG00000012061", #ERCC1
    "Doxorubicin_ENSG00000131747", #TOP2A
    "Epirubicin_ENSG00000131747", #TOP2A
    "Docetaxel_ENSG00000258947", #TUBB3
    "Paclitaxel_ENSG00000258947", #TUBB3
    "Alpelisib_ENSG00000121879", #PIK3CA
    "Dactolisib_ENSG00000121879", #PIK3CA
    #"Dactolisib_ENSG00000171862" #PTEN,
    "Pictilisib_ENSG00000121879" #PIK3CA
    #"Pictilisib_ENSG00000171862", #PTEN
)

###########################################################
# Evaluate pairs
###########################################################

# dataframe to store all results
pcc_res <- data.frame(matrix(nrow=0, ncol=5))

for (pair in pairs) {
    drug <- sub("_.*", "", pair)
    gene <- sub(".*_", "", pair)

    pcc_res <- indiv_pset_rna_corr(ubr1, ubr1_sen, drug, gene, "UBR1", pcc_res)
    pcc_res <- indiv_pset_rna_corr(ubr2, ubr2_sen, drug, gene, "UBR2", pcc_res)
    pcc_res <- indiv_pset_rna_corr(gray, gray_sen, drug, gene, "GRAY", pcc_res)
    pcc_res <- indiv_pset_rna_corr(gcsi, gcsi_sen, drug, gene, "gCSI", pcc_res)
    pcc_res <- indiv_pset_rna_corr(gdsc, gdsc_sen, drug, gene, "GDSC2", pcc_res)
    pcc_res <- indiv_pset_rna_corr(ccle, ccle_sen, drug, gene, "CCLE", pcc_res)
    pcc_res <- indiv_pset_rna_corr(ccle, ctrp_sen, drug, gene, "CTRP", pcc_res)
}
pcc_res$Drug[pcc_res$Drug == "PD-0325901"] <- "Mirdametinib"

saveRDS(pcc_res, file = "data/results/data/4-DrugResponse/CCLs/rna_benchmarks_dec20.rds")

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
# Merge results
###########################################################

sig_map <- unique(ClassB[, c("signature", "drug", "pair")])
names(sig_map)[names(sig_map) == "drug"] <- "Drug"

# join on Drug col
toPlot <- merge(pcc_res, sig_map, by = "Drug", all.x = TRUE)

# get other values
toPlot$pset_pair <- paste0(toPlot$pair, "_", toPlot$PSet)
pc_normzs_cells_sumdev$pset_pair <- paste0(pc_normzs_cells_sumdev$pairs, "_", pc_normzs_cells_sumdev$pset)

toPlot$ARCHE_PCC <- pc_normzs_cells_sumdev$pc[match(toPlot$pset_pair, pc_normzs_cells_sumdev$pset_pair)]
toPlot$ARCHE_pval <- pc_normzs_cells_sumdev$pvalue[match(toPlot$pset_pair, pc_normzs_cells_sumdev$pset_pair)]
toPlot$ARCHE <- sub("_.*", "", toPlot$pair)

toPlot$withBiomarker <- ifelse(toPlot$Drug %in% c("Trastuzumab", "Lapatinib", "Alpelisib", "Tamoxifen"), "FDA-Approved\nBiomarker", "No Biomarker")
toPlot$Drug <- factor(toPlot$Drug, levels = names(drug_class_pal))

###########################################################
# Plot PCC comparisons
###########################################################

drug_class_pal <- c(
    # PI3K inhibitors
    "Alpelisib" = "#0B507D",
    "Pictilisib" = "#81C9DC",
    "Dactolisib" = "#6D8EA0",

    # ERBB-family targeted
    "Trastuzumab" = "#394366",
    "Lapatinib" = "#B39ED3",
    "Afatinib" = "#9B598F",
    "Erlotinib" = "#7A5991",

    # MEKi
    "Mirdametinib" = "#386736",
    "Selumetinib" = "#ADCB9B",
    "Trametinib" = "#70917F",

    # Cytotoxics
    "Epirubicin" = "#C2B9AE",
    "Doxorubicin" = "#DD5B5B",
    "Paclitaxel" = "#9A050A",
    "Docetaxel" = "#8B6B8E",
    "Carboplatinum" = "#F08716",
    "Topotecan" = "#4C1112",
    "Gemcitabine" = "#F1BEC5",

    # Endocrine / epigenetic
    "Tamoxifen" = "#644007",
    "Vorinostat" = "#E8CF90",

    # Ubiquitin-proteasome system
    "Bortezomib"   = "#806E6E",
    "Pevonedistat" = "#BFB8AD"
)

drug_class_map <- data.frame(
    Drug = names(drug_class_pal),
    Class = c(
        rep("PI3K inhibitors", 3),
        rep("ERBB-family targeted", 4),
        rep("MEK inhibitors", 3),
        rep("Cytotoxics", 7),
        rep("Endocrine / epigenetic", 2),
        rep("Ubiquitin-proteasome system", 2)
    )
)

toPlot$DrugClass <- drug_class_map$Class[match(toPlot$Drug, drug_class_map$Drug)]
toPlot$DrugClass <- factor(toPlot$DrugClass, levels = unique(drug_class_map$Class))

## TO FIX: remove GDSC2
toPlot <- toPlot[!toPlot$PSet == "GDSC2",]

p <- ggplot(toPlot, aes(x = abs(ARCHE_PCC), y = abs(PCC), color = Drug, shape = withBiomarker)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.5) +
    geom_point(size = 3, alpha = 0.75) +
    scale_color_manual(values = drug_class_pal) +
    scale_shape_manual(values = c(17, 16)) +
    facet_wrap(~DrugClass) +
    xlim(c(0, 1)) + ylim(c(0, 1)) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
        legend.key.size = unit(4, "mm")
    ) +
    labs(shape = "Drug Biomarker Status", x = "Absolute PCC (ARCHEs)", y = "Absolute PCC (Gene Expression)")
filename <- "data/results/figures/4-DrugResponse/benchmarks/compiled/rna_all_markers.png"
ggsave(filename, p, width = 9, height = 4.5)
