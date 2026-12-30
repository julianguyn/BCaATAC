#' Helper function to compile pam50 scores
format_pam50 <- function(pam50, label) {
    pam50$Label <- label
    pam50$Sample <- rownames(pam50)
    rownames(pam50) <- NULL
    return(pam50)
}

#' Helper function to compile gene expression
format_rna <- function(rna, label, gene_list) {
    rna <- rna[names(gene_list),]
    rownames(rna) <- gene_list[rownames(rna)]
    rna <- as.data.frame(t(rna))
    rna$PSet <- label
    rna$Sample <- rownames(rna)
    rownames(rna) <- NULL
    return(rna)
}

#' Subfunction to get all drug response
compile_AAC <- function(drug) {

    # set up dataframe to store results
    all_drug_sen <- data.frame(matrix(nrow=0, ncol=3))
    colnames(all_drug_sen) <- c("Sample", "AAC", "PSet")

    # subset to keep only drug of interest
    all_drug_sen <- get_doiAAC(ubr1_sen, drug, all_drug_sen, "UBR1")
    all_drug_sen <- get_doiAAC(ubr2_sen, drug, all_drug_sen, "UBR2")
    all_drug_sen <- get_doiAAC(gray_sen, drug, all_drug_sen, "GRAY")
    all_drug_sen <- get_doiAAC(gcsi_sen, drug, all_drug_sen, "gCSI")
    all_drug_sen <- get_doiAAC(gdsc_sen, drug, all_drug_sen, "GDSC2")
    all_drug_sen <- get_doiAAC(ccle_sen, drug, all_drug_sen, "CCLE")
    all_drug_sen <- get_doiAAC(ctrp_sen, drug, all_drug_sen, "CTRP")
    return(all_drug_sen)
}

#' Subfunction to compile all_drug_sen
get_all_drug_sen <- function(pair, signature_scores, label, meta) {

    feature <- gsub("_.*", "", pair)
    drug <- gsub(paste0(feature, "_"), "", pair)

    # subset to keep only drug of interest
    all_drug_sen <- compile_AAC(drug)

    # get signature scores
    all_drug_sen$Score <- NA
    if (label == "ARCHE") {
        signature_scores <- signature_scores[rownames(signature_scores) == feature,]
        all_drug_sen <- all_drug_sen[all_drug_sen$Sample %in% colnames(signature_scores),]
        for (i in 1:nrow(all_drug_sen)) { 
            all_drug_sen$Score[i] <-  signature_scores[,colnames(signature_scores) == all_drug_sen$Sample[i]]
        }
        all_drug_sen$Subtype <- meta$subtype[match(all_drug_sen$Sample, meta$sampleid)]
    } else if (label == "PAM50") {
        all_drug_sen$Subtype <- NA
        all_drug_sen <- all_drug_sen[all_drug_sen$Sample %in% signature_scores$Sample,]
        for (i in 1:nrow(all_drug_sen)) {
            pset <- all_drug_sen$PSet[i]
            cell <- all_drug_sen$Sample[i]
            tt <- signature_scores[signature_scores$Sample == cell & signature_scores$Label == pset,]
            if (nrow(tt) > 0) {
                all_drug_sen$Score[i] <- tt[[feature]]
                all_drug_sen$Subtype[i] <- tt$Subtype
            }
        }
        all_drug_sen <- all_drug_sen[!is.na(all_drug_sen$Score), ]
    } else if (label == "RNA") {
        all_drug_sen <- all_drug_sen[all_drug_sen$Sample %in% signature_scores$Sample,]
        for (i in 1:nrow(all_drug_sen)) {
            pset <- all_drug_sen$PSet[i]
            cell <- all_drug_sen$Sample[i]
            tt <- signature_scores[signature_scores$Sample == cell & signature_scores$PSet == pset,]
            if (nrow(tt) > 0) {
                all_drug_sen$Score[i] <- tt[[feature]]
            }
        }
        all_drug_sen <- all_drug_sen[!is.na(all_drug_sen$Score), ]
        all_drug_sen$Subtype <- meta$subtype[match(all_drug_sen$Sample, meta$sampleid)]
    }
    return(all_drug_sen)
}

#' Subfunction to plot faceted scatter plots
#' 
#' @param scales string. facet_wrap scales ("free_x" for a separate x range per PSet)
#' 
plot_scatter <- function(pair, all_drug_sen, label, scales = "fixed") {

    feature <- gsub("_.*", "", pair)
    drug <- gsub(paste0(feature, "_"), "", pair)

    all_drug_sen$PSet <- factor(all_drug_sen$PSet, levels = names(PSet_pal))
    if ("GDSC2" %in% all_drug_sen$PSet) all_drug_sen <- all_drug_sen[!all_drug_sen$PSet == "GDSC2",]

    # Pearson's correlation per PSet, shown in the facet titles (markdown, PSet in bold)
    pset_labels <- sapply(levels(droplevels(all_drug_sen$PSet)), function(pset) {
        subset <- all_drug_sen[all_drug_sen$PSet == pset,]
        if (nrow(subset) < 3) return(paste0("**", pset, "**<br>(n = ", nrow(subset), ")"))
        pc <- cor.test(subset$Score, subset$AAC, method = "pearson")
        sprintf("**%s**<br>(r = %.2f, p = %.2g, n = %d)", pset, pc$estimate, pc$p.value, nrow(subset))
    })

    p <- ggplot(all_drug_sen, aes(x = Score, y = AAC, fill = Subtype)) + 
        geom_point(size = 2.5, shape = 21) + 
        facet_wrap(~PSet, ncol = length(unique(all_drug_sen$PSet)), scales = scales, labeller = labeller(PSet = pset_labels)) +
        geom_smooth(method = "lm", se=TRUE, color = "black", aes(group = 1), show.legend = FALSE) + 
        scale_fill_manual(values = subtype_pal) +
        guides(fill = guide_legend(override.aes = list(size = 3))) +
        theme_bw() + 
        theme(
            strip.background = element_blank(),
            strip.text = ggtext::element_markdown(lineheight = 1.2),
            legend.key.size = unit(4, 'mm'),
            axis.title.y = element_text(size = 10, margin = margin(r = 10)),
            axis.title.x = element_text(size = 10)
        ) +
        #xlim(-x, x) + 
        ylim(0, 1) + 
        labs(
            x = label, 
            y = paste0(drug, "\nResponse (AAC)")
        )
    return(p)
}

#' Get individual associations across PSets
#' 
#' @param pair string. In format "<Feature>_<Drug>"
#' @param all_drug_sen data.frame from get_all_drug_sen
#' @param label string.
#' 
get_pcc <- function(pair, all_drug_sen, pcc) {

    for (pset in unique(all_drug_sen$PSet)) {
        subset <- all_drug_sen[all_drug_sen$PSet == pset,]
        if (nrow(subset) < 3) next
        pc <- cor.test(subset$Score, subset$AAC, method = "pearson", alternative = "two.sided")

        pcc <- rbind(pcc, data.frame(
            Feature_Drug = pair,
            PSet = pset,
            PCC = round(pc$estimate, 4),
            pvalue = round(pc$p.value, 4)
        ))
    }
    return(pcc)

}

#' Plot all RNA associations for given drug
#' 
#' @param arche string. ARCHE name
#' @param pam50 string. PAM50 subtype name
#' @param drug string. Drug
#' @param arche_scores dataframe. ARCHE scores
#' @param gene_list vector of gene
#' 
plot_rna_associations <- function(arche, pam50, drug, arche_scores, gene_list) {

    #dir.create(paste0("data/results/figures/4-DrugResponse/benchmarks/", arche, "_", drug))

    # compile gene expression
    gene_df <- rbind(
        format_rna(ubr1, "UBR1", gene_list),
        format_rna(ubr2, "UBR2", gene_list),
        format_rna(gray, "GRAY", gene_list),
        format_rna(gcsi, "gCSI", gene_list),
        #format_rna(gdsc, "GDSC2", gene_list), 
        format_rna(ccle, "CCLE", gene_list),
        format_rna(ccle, "CTRP", gene_list)
    )

    # create dataframe to store results
    pcc <- data.frame(matrix(nrow=0, ncol=5))
    colnames(pcc) <- c("Feature_Drug", "Label", "PSet", "PCC", "pvalue")

    # get ARCHE associations
    arche_sen <- get_all_drug_sen(paste0(arche, "_", drug), arche_scores, "ARCHE", c_meta)

    # get PAM50 associations
    pam50_label <- paste(pam50, "PAM50 score")
    pam50_sen <- get_all_drug_sen(paste0(pam50, "_", drug), pam50_scores, "PAM50", c_meta)
    
    # get gene associations
    gene <- unname(gene_list)
    gene_label <- paste(gene, "gene expression")
    gene_sen <- get_all_drug_sen(paste0(gene, "_", drug), gene_df, "RNA", c_meta)
    
    # get pcc
    pcc <- get_pcc(paste0(arche, "_", drug), arche_sen, pcc)
    pcc <- get_pcc(paste0(pam50, "_", drug), pam50_sen, pcc)
    pcc <- get_pcc(paste0(gene, "_", drug), gene_sen, pcc)

    # plot scatter plots
    p1 <- plot_scatter(paste0(arche, "_", drug), arche_sen, "ARCHE")
    p2 <- plot_scatter(paste0(pam50, "_", drug), pam50_sen, pam50_label) + theme(legend.position = "none")
    p3 <- plot_scatter(paste0(gene, "_", drug), gene_sen, gene_label, scales = "free_x") + theme(legend.position = "none")
    p <- p1 / p2 / p3 +
        plot_layout(guides = "collect")
    filename <- paste0("data/results/figures/4-DrugResponse/benchmarks/", arche, "_", drug, "/indiv_benchmarks.png")
    ggsave(filename, p, width = 12, height = 6)

    #rownames(pcc) <- NULL
    #return(pcc)
}

#' Helper function to plot scatter plot
#' 
plot_scatter_drug_association <- function(toPlot, feature, feature_type, drug, arche = "ARCHE4") {

    corr <- cor.test(toPlot$AAC, toPlot[[feature]], method = "pearson")
    estimate <- round(corr$estimate, 2)
    pval <- round(corr$p.value, 2)

    colnames(toPlot)[colnames(toPlot) == feature] <- "toPlot"
    if (feature == "Score") feature <- arche

    if (drug == "PD-0325901") drug <- "Mirdametinib"

    p <- ggplot(toPlot, aes(x = toPlot, y = AAC, fill = Subtype)) +
        geom_smooth(method = "lm", se = TRUE, color = "black", aes(group = 1), show.legend = FALSE) +
        geom_point(size = 2.5, shape = 21) +
        scale_fill_manual(values = subtype_pal) +
        theme_bw() +
        theme(
            legend.position = "none",
            axis.title.y = element_text(size = 9, margin = margin(r = 10)),
            axis.title.x = element_text(size = 9),
            plot.title = element_text(hjust = 0.5, size = 7)
        ) +
        ylim(0, 0.5) +
        labs(y = paste(drug, "Response (AAC)"), x = paste(feature, feature_type)) +
        ggtitle(paste0("Corr: ", estimate, " | pval: ", pval))
    return(p)
}


#' Helper function
plot_mut <- function(arche, drug, genes, pset, arche_sen) {

    mut_df <- switch(
        pset,
        GDSC2 = gdsc_mut,
        CCLE = ccle_mut,
        CTRP = ccle_mut,
        GRAY = NA,
        gCSI = NA
    )

    rna_df <- switch(
        pset,
        GDSC2 = gdsc,
        CCLE = ccle,
        CTRP = ccle,
        GRAY = gray,
        gCSI = gcsi
    )

    # Plot RNA
    rna_df <- as.data.frame(t(rna_df[unname(genes),]))
    colnames(rna_df) <- names(genes)
    subset <- arche_sen[arche_sen$PSet == pset & arche_sen$Sample %in% rownames(rna_df),]
    subset[[names(genes)[1]]] <- rna_df[[names(genes)[1]]][match(subset$Sample, rownames(rna_df))]
    subset[[names(genes)[2]]] <- rna_df[[names(genes)[2]]][match(subset$Sample, rownames(rna_df))]

    p5 <- plot_scatter_drug_association(subset, names(genes)[1], "Expression", drug = drug)
    p6 <- plot_scatter_drug_association(subset, names(genes)[2], "Expression", drug = drug) + theme(axis.title.y = element_blank())

    # Plot mutation
    if (class(mut_df) == "data.frame") {
        mut_df <- as.data.frame(t(mut_df[names(genes),]))
        subset <- arche_sen[arche_sen$PSet == pset & arche_sen$Sample %in% rownames(mut_df),]
        subset$Mut <- rowSums(mut_df)[match(subset$Sample, names(rowSums(mut_df)))]
        subset <- subset[!is.na(subset$Mut),]
        subset$Mut <- ifelse(subset$Mut > 0, 1, 0)
        for (gene in names(genes)) {
            subset[[gene]] <- mut_df[[gene]][match(subset$Sample, rownames(mut_df))]
        }
    } else {
        subset <- arche_sen[arche_sen$PSet == pset,]
        for (gene in names(genes)) {
            subset[[gene]] <- NA
        }
    }

    subset <- subset[order(subset$AAC, decreasing = TRUE),]
    subset$Sample <- factor(subset$Sample, levels = unique(subset$Sample))
    subset$dummy <- c("BRAF", "NF1", rep("WT", nrow(subset)-2))

    p1 <- ggplot(subset, aes(x = Sample, y = AAC, fill = Score)) +
        geom_col(color = "black") +
        scale_fill_gradientn(colors = c("#BC4749", "#F8F1F8", "#077293"), limits = c(-2, 2)) +
        theme_void() +
        theme(
            axis.text.x = element_blank(),
            plot.title = element_text(hjust = 0.5, size = 11),
            axis.title.y = element_text(angle = 90, size = 8),
            legend.position = "none"
        ) + 
        labs(title = pset, fill = paste(arche, "\nScore"))
    
    p2 <- ggplot(subset, aes(x = Sample, y = 1, fill = as.character(BRAF))) +
        geom_tile(color = "black") + 
        scale_fill_manual(values = c("0" = "#F1F1F1", "1" = random_blue), na.value = "grey80") +
        theme_void() +
        theme(
            legend.position = "none",
            axis.title.y = element_text(size = 8, hjust=1)
        ) +
        labs(y = "BRAF")

    p3 <- ggplot(subset, aes(x = Sample, y = 1, fill = as.character(NF1))) +
        geom_tile(color = "black") + 
        scale_fill_manual(values = c("0" = "#F1F1F1", "1" = random_blue), na.value = "grey80") +
        theme_void() +
        theme(
            legend.position = "none",
            axis.title.y = element_text(size = 8, hjust=1)
        ) +
        labs(y = "NF1")

        corr <- cor.test(subset$AAC, subset$Score, method = "pearson")
        estimate <- round(corr$estimate, 2)
        pval <- round(corr$p.value, 2)
        subset$Subtype <- factor(subset$Subtype, levels = names(subtype_pal))

    if (class(mut_df) == "data.frame") {
        p4 <- ggplot(subset, aes(x = Score, y = AAC, fill = Subtype)) +
            geom_smooth(method = "lm", se = TRUE, color = "black", aes(group = 1), show.legend = FALSE) +
            geom_point(size = 2.5, shape = 21) +
            scale_fill_manual(values = subtype_pal) +
            new_scale_color() +
            geom_point(data = subset[subset$BRAF == 1,], aes(x = Score, y = AAC), size = 4, shape = 0) +
            geom_point(data = subset[subset$NF1 == 1,], aes(x = Score, y = AAC), size = 4, shape = 5) +
            # for the legend
            geom_point(data = subset, aes(x = Score, y = AAC, shape = dummy), size = 0, alpha = 0) +
            scale_shape_manual("Mutation", values = c("BRAF" = 0, "NF1" = 5, "WT" = 1)) +
            guides(
                fill = guide_legend(override.aes = list(size = 4, shape = 21)),
                shape = guide_legend(override.aes = list(size = 4, alpha = 1))
            ) +
            theme_bw() +
            theme(
                #legend.key = element_blank(),
                #legend.key.size = unit(0.5, 'cm'),
                legend.position = "none",
                axis.title.y = element_blank(),
                axis.title.x = element_text(size = 9),
                plot.title = element_text(hjust = 0.5, size = 7)
            ) +
            ylim(0, 0.5) +
            labs(y = paste(drug, "Response (AAC)"), x = paste(arche, "Score")) +
        ggtitle(paste0("Corr: ", estimate, " | pval: ", pval))
    } else { # ---------- Without mutation data
        p4 <- plot_scatter_drug_association(subset, "Score", "Score", drug) + theme(axis.title.y = element_blank())
    }

    p <- p1 / p2 / p3 / p4 / p5 / p6 + plot_layout(height = c(3, 1, 1, 7, 7, 7))
    return(p)
}


#' Plot mutation and gene associations
plot_mut_associations <- function(arche, drug, genes, arche_scores, pset1, pset2, pset3) {
    arche_sen <- get_all_drug_sen(paste0(arche, "_", drug), arche_scores, "ARCHE", c_meta)

    p1 <- plot_mut(arche, drug, genes, pset1, arche_sen) + theme(legend.position = "none")
    p2 <- plot_mut(arche, drug, genes, pset2, arche_sen) + theme(legend.position = "none")
    p3 <- plot_mut(arche, drug, genes, pset3, arche_sen) + theme(axis.title.y = element_blank())

    p <- wrap_elements(p1) + wrap_elements(p2) + wrap_elements(p3) + 
        #plot_layout(width = c(1.05,1,1.3))
        plot_layout(width = c(1,1,1))
    filename <- paste0("data/results/figures/4-DrugResponse/benchmarks/", arche, "_", drug, "/mut_compiled.png")
    ggsave(filename, p, width = 8, height = 6)
}
