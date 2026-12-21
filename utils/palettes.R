# commonly used colour palettes

ARCHE_pal <- c(
    "ARCHE1" = "#046C9A", 
    "ARCHE2" = "#BA9B9B",
    "ARCHE3" = "#E1D5DF", 
    "ARCHE4" = "#7294D4", 
    "ARCHE5" = "#985E5E",
    "ARCHE6" = "#B4C7D8"
)

PSet_pal <- c(
    "UBR1" = "#567995", 
    "UBR2" = "#738BCE", 
    "GRAY" = "#BEB2C8", 
    "gCSI" = "#D6CA98", 
    "GDSC2" = "#414073", 
    "CCLE" = "#BF9E95", 
    "CTRP" = "#785964"
)

subtype_pal <- c(
    "Basal" = "#AF4C5B",
    "Her2" = "#EED4D3", 
    "LumA" = "#B3B4D0", 
    "LumB" = "#363E62", 
    "Normal" = "#6365AF", 
    "TNBC" = "#AF4C5B",
    "ER" = "#363E62",
    "ER+" = "#363E62",
    "HER2" = "#EED4D3",
    "TPBC" = "#B3B4D0",
    "Basal/TNBC" = "#AF4C5B",
    "Luminal/ER+" = "#363E62",
    "Not Available" = "#eFeBF7",
    "unknown" = "gray"
)

sample_type_pal <- c(
    "cell_line" = "#D3A78C",
    "PDO" = "#C68A4B",
    "PDX" = "#8C7568",
    "tumour" = "#FFEAD4"
)

sample_type_shapes <- c(
    "cell_line" = 16,
    "PDO" = 15,
    "PDX" = 17,
    "tumour" = 3
)

cfDNA_subtype_pal <- c(
    "TNBC" = "#E4ABAB",
    "ER+" = "#71B1C6",
    "HER2" = "#3E673D"
)

binary_pal <- c(
    "#899DA4", 
    "#BC4749"
)

binary_pal2 <- c(
    "#1E4076", 
    "#A94745"
)

binary_pal3 <- c(
    "#899DA4", 
    "#D77375"
)

cohort_pal <- c(
    "Baseline" = "#D07C7B", 
    "On treatment control" = "#F5C6C6",
    "Progression" = "#8E2C2C"
)

cohort_pal2 <- c(
    "Baseline" = "#FDDD7D", 
    "Progression" = "#A64253",
    "On treatment control" = "#B89085"
)

preclinical_pal <- c(
    # organoids
    "BPTO95" = "#4B4E6D",
    "DCBTO66" = "#6A8D92",
    "BXTO64" = "#9AB2BF",
    # xenograft
    "CAMA1_xeno" = "#493548",
    # BCa cell lines
    "CAMA1" = "#A7636F",
    "MCF7" = "#FFA5AB",
    # other cell lines
    "A549" = "#8C775F", # lung
    "HCT116" = "#BB816D", # colorectal
    "SUDHL6" = "#E1B48D" # lymphoma
)

cancer_type_pal <- c(
    "brca" = "#EBDCCB",
    "coad" = "#2D4A33",
    "esca" = "#386150",
    "stad" = "#5C9386",
    "luad" = "#91818A",
    "lusc" = "#B2A3B5"
)

drug_class_pal <- c(
    # Endocrine / epigenetic
    "Tamoxifen" = "#644007",
    "Vorinostat" = "#E8CF90",
    # PI3K inhibitors
    "Alpelisib" = "#0B507D",
    "Pictilisib" = "#81C9DC",
    "Dactolisib" = "#6D8EA0",
    # Ubiquitin-proteasome system
    "Bortezomib"   = "#806E6E",
    "Pevonedistat" = "#BFB8AD",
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
    "Gemcitabine" = "#F1BEC5"
)

genfeat_pal <- c(
    "Promoter" = "#97859D",
    "5' UTR" = "#47718A",
    "3' UTR" = "#A6CEE3",
    "1st Exon" = "#51745C",
    "Other Exon" = "#9ABB9F",
    "1st Intron" = "#B36A5E",
    "Other Intron" = "#D6B5B3",
    "Downstream (<=300)" = "#DDB47E",
    "Distal Intergenic" = "#EED7C5"
)

mrecist_pal <- c(
    "CR" = "#136F63",
    "PR" = "#9DCBBA",
    "SD" = "#FFADA1",
    "PD" = "#B02E0C"
)

dmp_pal <- c(
    "Island" = "#134611",
    "N_Shore" = "#3E8914",
    "S_Shore" = "#9CC5A1",
    "N_Shelf" = "#7AC1D8",
    "S_Shelf" = "#39A0ED",
    "OpenSea" = "#29339B"
)

stage_pal <- c(
    "stagei" = "#ADB38D",
    "stageii" = "#E8E1D9",
    "stageiii" = "#D6BE94",
    "stageiv" = "#A97360"
)

ecotype_pal <- c(
    "CE1" = "#BDE2DB",
    "CE2" = "#FFEEB1",
    "CE3" = "#B4B2C4",
    "CE4" = "#799DB6",
    "CE5" = "#BCD3B7",
    "CE6" = "#FFD3A1",
    "CE7" = "#90AB87",
    "CE8" = "#F0CFCF",
    "CE9" = "#D1877F",
    "CE10" = "#8D748E"
)

two_pal <- c(
    "#A9654F", 
    "#BFB0AB"
)

tech_pal <- c(
    "nergiz" = "#474056",
    "tina" = "#8A95A5",
    "komal" = "#BAC4D0",
    "sasha" = "#596D80"
)

replicate_pal <- c(
    "technical replicate" = "#596D80",
    "paired-end replicate" = "#8A95A5",
    "single-end replicate" = "#474056",
    "biological replicate" = "#BAC4D0"
)

random_blue <- "#3E517A"
random_lightblue <- "#88A0A8"
na_value <- "#eFeBF7"
na_stage <- "#FAF8F3"

REF052_pal <- c(
    "REF052" = "#444054",
    "Other" = "#BEBBBB"
)

# cfDNA-ATAC pals:

res_pal <- c(
    "Parental" = "#626878",
    "Resistant" = "#999FB0"
)

model_pal <- c(
    "CCL" = "#494F70",
    "PDO" = "#7D8CA3",
    "PDX" = "#94B7D3"
)

preclinical_pal2 <- c( 
  "BPTO95" = "#4B4E6D",
  "DCBXTO66" = "#6A8D92",
  "CAMA1_xeno-Rep1" = "#493548",
  "CAMA1_xeno-Rep2" = "#806B80",
  "CAMA1-Rep1" = "#B2A1C2",
  "CAMA1-Rep2" = "#D6CBE1",
  "HCC1428-Rep1" = "#E0A458",
  "HCC1428-Rep2" = "#FFDBB5",
  "MCF7-Rep1" = "#CF5C36",
  "MCF7-Rep2" = "#D08E78",
  "T47D-Rep1" = "#8E3847",
  "T47D-Rep2" = "#A7636F",
  "ZR751-Rep1" = "#DA627D",
  "ZR751-Rep2" = "#FFA5AB"
)

hallmark_pal <- c(
    "Development" = "#355070",
    "Immune" = "#B56576",
    "Hormone Response" = "#C297B8",
    "Cellular Stress" = "#90AEC2",
    "Metabolism" = "#CB866A",
    "DNA Damage" = "#E4D5AA",
    "Proliferation" = "#7D6157",
    "Signaling" = "#EBC4C6",
    "Motile cilia" = "#F0C987"
)

msigdb_pal <- c(
    "WNT signaling" = "#C297B8",
    "Neural-crest" = "#A07171",
    "Luminal mature" = "#6278A0",
    "Motile-cilia" = "#F0C987"
)

histo_pal <- c(
    "Infiltrating Ductal Carcinoma" = "#9498bb",
    "Infiltrating Lobular Carcinoma" = "#613F75",
    "Metaplastic Carcinoma" = "#efb787",
    "Mixed Histology" = "#E5C3D1",
    "Other" = na_value
)

sbs_pal <- c(
  "Clock-like"             = "#999999",
  "APOBEC"                 = "#EBC4C6",
  "Immune"                 = "#B56576",
  "HRD"                    = "#377EB8",
  "MMR_deficiency"         = "#4a8caf",
  "BER_deficiency"         = "#4e66a3",
  "POLE_deficiency"        = "#28a0a6",
  "Pol_eta_SHM"            = "#81e1f7",
  "UV"                     = "#E4D5AA",
  "Tobacco"                = "#654321",
  "Environmental_chemical" = "#c59872",
  "Treatment_related"      = "#FC8D62",
  "ROS_oxidative"          = "#8DA0CB",
  "Unknown"                = "#D3D3D3",
  "Artifact"               = "#FFFFFF"
)

te_pal <- c(
    "SINE" = "#355070",
    "LINE" = "#E4D5AA",
    "HERV / LTR" = "#EBC4C6",
    "DNA Transposon" = "#7D6157",
    "Other" = "#969695"
)

lehmann_pal <- c(
    "ER" = "#f0f2f5",
    "HER2" = "#EED4D3",
    "BL1" = "#7c3f3f",
    "M" = "#AB92BF",
    "LAR" = "#655A7C",
    "IM" = "#B56576",
    "BL2" = "#655151"
)

a2va5_drug_pal <- c(
    "Dasatinib" = "#8E3B46",
    # Antimetabolites
    "Clofarabine" = "#DDBDD5",
    "Cytarabine" = "#AC9FBB",
    "Gemcitabine" = "#A784BA",
    "decitabine:navitoclax (2:1 mol/mol)" = "#4A468A",
    "navitoclax:gemcitabine (1:1 mol/mol)" = "#767DAB",
    "tanespimycin:gemcitabine (1:1 mol/mol)" = "#626A8E",
    # TopIi
    "SN-38" = "#FCE694",
    "Topotecan" = "#F4E9CD"
)

border_col = "#686868"
