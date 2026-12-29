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

# load in PAM50 subtyping
load("data/results/data/3-DataExploration/ccls_subtyping_scores.RData")

# get drug sensitivity data
load("data/procdata/CCLs/sensitivity_data.RData")

###########################################################
# Helper functions
###########################################################

# helper function to compute rna drug response association
indiv_pset_corr <- function(sen, drug, pam50, label, pcc_res) {
    if (drug %in% rownames(sen)) {

        pam50 <- pam50[,-which(colnames(pam50) == "Subtype")]
        pam50 <- as.data.frame(t(pam50))

        common <- intersect(colnames(sen), colnames(pam50))
        pam50 <- pam50[,match(common, colnames(pam50))]
        sen <- sen[,match(common, colnames(sen))]

        pam50_res <- data.frame()

        for (subtype in rownames(pam50)) {
            df <- data.frame(Sample = common, Drug = as.numeric(sen[drug,]), Subtype = as.numeric(pam50[subtype,]))
            res <- cor.test(df$Drug, df$Subtype, method = "pearson")
            pcc <- res$estimate
            pval <- res$p.value

            tobind <- data.frame(Subtype = subtype, Drug = drug, PSet = label, PCC = pcc, pval = pval)
            pam50_res <- rbind(pam50_res, tobind)

            # keep top 2
            pam50_res <- pam50_res[order(abs(pam50_res$PCC), decreasing = TRUE),]
            pam50_res <- pam50_res[1:2,]
        }
        pcc_res <- rbind(pcc_res, pam50_res)
    }
    return(pcc_res)
}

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
# Evaluate pairs
###########################################################

# dataframe to store all results
pcc_res <- data.frame(matrix(nrow=0, ncol=5))

for (drug in unique(ClassB$drug)) {

    pcc_res <- indiv_pset_corr(ubr1_sen, drug, ubr1_pam50, "UBR1", pcc_res)
    pcc_res <- indiv_pset_corr(ubr2_sen, drug, ubr2_pam50, "UBR2", pcc_res)
    pcc_res <- indiv_pset_corr(gray_sen, drug, gray_pam50, "GRAY", pcc_res)
    pcc_res <- indiv_pset_corr(gcsi_sen, drug, gcsi_pam50, "gCSI", pcc_res)
    pcc_res <- indiv_pset_corr(gdsc_sen, drug, gdsc_pam50, "GDSC2", pcc_res)
    pcc_res <- indiv_pset_corr(ccle_sen, drug, ccle_pam50, "CCLE", pcc_res)
    pcc_res <- indiv_pset_corr(ctrp_sen, drug, ccle_pam50, "CTRP", pcc_res)
}
pcc_res$Drug[pcc_res$Drug == "PD-0325901"] <- "Mirdametinib"

saveRDS(pcc_res, file = "data/results/data/4-DrugResponse/CCLs/pam50_benchmarks_dec29.rds")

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

toPlot$withBiomarker <- ifelse(toPlot$Drug %in% c("Trastuzumab", "Lapatinib", "Alpelisib", "Tamoxifen"), "FDA-Approved Biomarker", "No Biomarker")
toPlot$Drug <- factor(toPlot$Drug, levels = names(drug_class_pal))

###########################################################
# Plot PCC comparisons
###########################################################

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

toPlot$DrugClass <- drug_class_map$Class[match(toPlot$Drug, drug_class_map$Drug)]
toPlot$DrugClass <- factor(toPlot$DrugClass, levels = unique(drug_class_map$Class))

## TO FIX: remove GDSC2
toPlot <- toPlot[!toPlot$PSet == "GDSC2",]

p <- ggplot(toPlot, aes(x = abs(ARCHE_PCC), y = abs(PCC), color = Drug, shape = withBiomarker)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.5) +
    geom_point(size = 3.5, alpha = 0.75) +
    scale_color_manual(values = drug_class_pal) +
    scale_shape_manual(values = c(17, 16)) +
    facet_wrap(~DrugClass, ncol = 2) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.25), labels = c("0", "0.25", "0.5", "0.75", "1"), limits = c(0, 1)) +
    ylim(c(0, 1)) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        legend.key.size = unit(4, "mm")
    ) +
    labs(shape = "Drug Biomarker Status", x = "Absolute PCC (ARCHEs)", y = "Absolute PCC (PAM50)")
filename <- "data/results/figures/4-DrugResponse/benchmarks/compiled/pam50_all_markers.png"
ggsave(filename, p, width = 6, height = 5)

