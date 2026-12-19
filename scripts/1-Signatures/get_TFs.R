# helper script to grab TFs for chromvar

suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
    library(ComplexHeatmap)
    library(circlize)
    library(RColorBrewer)
    library(ComplexHeatmap)
    library(circlize)
    library(ggh4x)
})

source("utils/palettes.R")

set.seed(101)

###########################################################
# Load in metadata
###########################################################

# load in metadata file
meta <- read.csv("data/rawdata/tcga/TCGA_sourcefiles.csv")
meta <- meta[match(colnames(counts), meta$Sample.Name),]

###########################################################
# Load in HOMER results
###########################################################

homer <- data.frame(matrix(nrow=0, ncol=13))

for (arche in paste0("ARCHE", 1:6)) {
  filename <- paste0("data/results/data/1-Signatures/findMotifsGenome/", arche, "/knownResults.txt")
  df <- read_tsv(filename, show_col_types = FALSE)
  colnames(df) <- c(
    "motif_name", "consensus", "pvalue", "log_pvalue", "qvalue",
    "num_target_seqs", "pct_target_seqs",
    "num_bg_seqs", "pct_bg_seqs"
  )

  df <- df %>%
    mutate(
      pct_target_seqs = as.numeric(gsub("%", "", pct_target_seqs)),
      pct_bg_seqs     = as.numeric(gsub("%", "", pct_bg_seqs)),
      pct_diff        = pct_target_seqs - pct_bg_seqs,
      fold_enrichment = pct_target_seqs / pct_bg_seqs
    )

  df <- df %>%
    mutate(tf_name = sub("\\(.*", "", motif_name))

  df$ARCHE <- arche
  #df <- df[df$qvalue < 0.05,]
  homer <- rbind(homer, df) |> as.data.frame()
}

###########################################################
# Get motifs of interest
###########################################################

patterns <- c(
  # immune / interferon
  'PU.1' = '^PU[.]1[(]', 'SpiB' = '^SpiB[(]', 'ETS:RUNX' = 'ETS:RUNX',
  'IRF8' = '^IRF8[(]',   'IRF1' = '^IRF1[(]', 'IRF2' = '^IRF2[(]',
  'ISRE' = '^ISRE[(]',   'T1ISRE' = '^T1ISRE[(]', 'NF-kB p52' = '^NFkB2',
  'PRDM1 (BLIMP1)' = '^PRDM1[(]',  'IRF4' = '^IRF4[(]',
  # quiescent / chromatin architecture (ARCHE1)
  'Ronin (THAP11)' = '^Ronin[(]', 'YY1' = '^YY1[(]',
  'BACH2' = '^Bach2[(]',   'GABPA' = '^GABPA[(]',
  # lineage + proliferation
  'Sox10' = '^Sox10[(]', 'Sox4' = '^Sox4[(]', 'Sox9' = '^Sox9[(]',
  'GRHL2' = '^GRHL2[(]', 'LEF1' = '^LEF1[(]',
  # luminal / ER
  'FOXA1' = '^FOXA1[(]', 'Foxa2' = '^Foxa2[(]', 'FOXM1' = '^FOXM1[(]',
  'GATA3' = '^GATA3[(]Zf[)]', 'AP-2a' = '^AP-2alpha',
  'Foxa3' = '^Foxa3[(]', 'GATA6' = '^Gata6[(]',
  # NE
  'ASCL1' = '^Ascl1[(]', 'AP-1' = '^AP-1[(]', 'CTCF' = '^CTCF[(]Zf[)]'
)

###########################################################
# Format plot
###########################################################

# get canonical motif string per label
sel <- imap_dfr(patterns, function(pat, lab) {
  hits <- homer %>% filter(str_detect(motif_name, pat))
  best <- hits %>% slice_min(log_pvalue, n = 1, with_ties = FALSE) %>% pull(motif_name)
  hits %>%
    filter(motif_name == best) %>%
    group_by(ARCHE) %>% slice_head(n = 1) %>% ungroup() %>%
    mutate(Label = lab)
})

sel <- sel %>%
  mutate(neglogQ = -log10(pmax(qvalue, 1e-40)),
         sig     = qvalue < 0.05,
         ARCHE   = factor(ARCHE, levels = paste0('ARCHE', 1:6)))

# z-score FE per motif across ARCHEs
plot_z <- sel %>%
  group_by(Label) %>%
  mutate(z = (log2(fold_enrichment) - mean(log2(fold_enrichment))) /
             sd(log2(fold_enrichment))) %>%
  ungroup()
lim_z <- max(abs(plot_z$z), na.rm = TRUE)

# assign each motif to the ARCHE with its highest z
motif_group <- plot_z %>%
  group_by(Label) %>%
  slice_max(z, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(Label, group = ARCHE, top_z = z) %>%
  arrange(group, desc(top_z))

ord <- motif_group$Label

toPlot <- plot_z %>%
  left_join(motif_group %>% select(Label, group), by = 'Label') %>%
  mutate(Label = factor(Label, levels = ord),
         group = factor(group, levels = paste0('ARCHE', 1:6)))

###########################################################
# Dotplot
###########################################################

p <- ggplot(toPlot, aes(Label, fct_rev(ARCHE), fill = z, size = neglogQ)) +
  geom_point(shape = 21, alpha = 0.95, stroke = 0.35) +
  geom_point(data = filter(toPlot, !sig),
             aes(Label, fct_rev(ARCHE)),
             shape = 21, fill = 'grey88', colour = 'grey70',
             size = 1.4, stroke = 0.3, inherit.aes = FALSE) +
  ggh4x::facet_grid2(
        . ~ group, scales = "free_x", space = "free_x",
        strip = ggh4x::strip_themed(
            background_x = ggh4x::elem_list_rect(fill = ARCHE_pal[levels(droplevels(toPlot$group))])
        )
    ) +
  scale_fill_gradient2(low = '#30244E', mid = '#F4F2ED', high = '#2E7F6E',
                       midpoint = 0, limits = c(-lim_z, lim_z), oob = scales::squish,
                       name = 'Z-score\nlog2 FE') +
  scale_size(limits = c(0, 40), breaks = c(10, 20, 40),
             labels = c('1e-10','1e-20','>=1e-40'), name = '-log10(q)') +
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(), axis.title.y = element_blank(),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8.5),
    axis.ticks = element_line(colour = 'gray30', linewidth = 0.3),
    axis.ticks.length = unit(3, 'pt'),
    legend.position = 'right',
    legend.key.size = unit(4, "mm"),
    strip.text.x = element_text(size = 0, colour = NA, margin = margin(t = 5, b = 5))
  ) +
  labs(x = "Transcription factor motif")

filename <- 'data/results/figures/1-Signatures/TF_dotplot.png'
ggsave(filename, p, width = 8.5, height = 3.5)
