# plotting thresholds of NMF for 50,000 sites

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
})

source("utils/palettes.R")

###########################################################
# Load in data
###########################################################

mixture <- fread("data/procdata/NMF/rank6Mixture.csv", data.table = FALSE)
rownames(mixture) <- paste0("ARCHE", 1:6)
mixture <- as.data.frame(t(mixture))

###########################################################
# Helper function to rank and plot each ARCHE
###########################################################

plot_weights <- function(arche) {
    toPlot <- mixture[,arche, drop = FALSE]
    toPlot$ARCHE <- arche
    colnames(toPlot)[1] <- "Weight"
    toPlot <- toPlot[order(toPlot$Weight, decreasing = TRUE),]
    toPlot$rank <- 1:nrow(toPlot)
    toPlot <- toPlot[!toPlot$Weight == 0,]


    toPlot <- toPlot[1:100000,]
    p <- ggplot(toPlot, aes(x = rank, y = Weight)) +
        geom_line(linewidth = 2, color = ARCHE_pal[arche]) +
        geom_vline(xintercept = 50000, linetype = "dashed") +
        theme_classic() +
        theme(plot.title = element_text(face = "bold", size = 10)) +
        labs(x = "Ranked Peaks", y = "Peak NMF Weight") +
        ggtitle(arche)
    return(p)
}

p1 <- plot_weights("ARCHE1")
p2 <- plot_weights("ARCHE2")
p3 <- plot_weights("ARCHE3")
p4 <- plot_weights("ARCHE4")
p5 <- plot_weights("ARCHE5")
p6 <- plot_weights("ARCHE6")


p <- p1 + p2 + p3 + p4 + p5 + p6 +
  plot_layout(ncol = 3, nrow = 2)
filename <- "data/results/figures/1-Signatures/suppfig1/ARCHE_thresholds.png"
ggsave(filename, p, width = 8, height = 5.5)
