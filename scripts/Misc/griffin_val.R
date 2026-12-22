# validate results from Griffin

# load libraries
suppressPackageStartupMessages({
    library(readxl)
    library(dplyr)
})

###########################################################
# Load data
###########################################################

griffin_peaks <- read_excel("data/rawdata/signatures/ER-status/41467_2022_35076_MOESM15_ESM.xlsx", sheet = 1) |> as.data.frame()

###########################################################
# Make BED files for Griffin
###########################################################

region_sets <- split(
    griffin_peaks,
    griffin_peaks$site_type
)

for (group in names(region_sets)) {

    bed <- region_sets[[group]] %>%
        select(Chrom, Start, End)
    bed$position <- bed$End - (bed$End - bed$Start)

    write.table(
        bed,
        file = paste0("data/procdata/Misc/GriffinSites/", group, ".bed"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = TRUE
    )
}

# ---------------------------------------------------------
# From here, run sites on REFLECT and CICADA on H4H

###########################################################