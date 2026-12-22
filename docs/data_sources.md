# Data Sources

## Raw Data

Includes all data from `data/rawdata/`

### data/rawdata/tcga

```markdown
## BCa_binary.2.matrix (Internal)

- **Name**: Binary peak matrix from 75 BCa TCGA tumours (input into NMF)
- **Creation Date**: 2023-10-12
- **Creation Method**: Lupien Lab binary matrix pipeline
- **Input Data**: TCGA BCa tumour summit and narrowpeak files
- **Processing Scripts**: todo
```

```markdown
## Human__TCGA_BRCA__UNC__RNAseq__HiSeq_RNA__01_28_2016__BI__Gene__Firehose_RSEM_log2.cct

- **Name**: TCGA BCa Tumours Gene Counts Matrix
- **Version**: Dataset created 2016-01-28
- **URL**: https://linkedomics.org/data_download/TCGA-BRCA/
- **Access Method**: Download from url
```

```markdown
## Human__TCGA_BRCA__MS__Clinical__Clinical__01_28_2016__BI__Clinical__Firehose.tsi

- **Name**: TCGA BCa Tumours metadata
- **Version**: Dataset created 2016-01-28
- **URL**: https://linkedomics.org/data_download/TCGA-BRCA/
- **Access Method**: Download from url
```

```markdown
## TCGA-ATAC_DataS1_DonorsAndStats_v4.xlsx

- **Name**: TCGA BCa Tumours sample ID mapping file
- **Version**: 
- **URL**: https://portal.gdc.cancer.gov/v1/annotations
- **Access Method**: Download from url
```

```markdown
## TCGA_sourcefiles.csv

- **Name**: TCGA BCa Tumours sources of files 
- **Notes**: Manually mapped ATAC-Seq and SNV filenames to BCa TCGA samples
```

```markdown
## /maf and /idat

- **Name**: .maf and .idat files
- **Version**: 
- **URL**: https://portal.gdc.cancer.gov/projects/TCGA-BRCA
```

```markdown
## TCGA_cell_state_assignments.tsv

- **Name**: TCGA Cell State Assignments from Ecotyper
- **Download date**: December 7, 2026
- **URL**: https://ecotyper.stanford.edu/carcinoma/
```

```markdown
## NIHMS1740510-supplement-10.xlsx

- **Name**: Annotation of Cell State
- **URL**: https://pmc.ncbi.nlm.nih.gov/articles/PMC8526411/#SM1 Table S4
```

```markdown
## TCGA.Kallisto.fullIDs.cibersort.relative.tsv

- **Name**: CIBERSORT immune fractions
- **URL**: https://gdc.cancer.gov/about-data/publications/panimmune
```

### data/rawdata/ccls

```markdown
## bca_sign.Zscore.txt (Internal)

- **Name**: BCa cell line ARCHE scores
- **Creation Date**: 
- **Creation Method**: Lupien Lab consensus peaks and scoring pipeline
- **Input Data**: BCa cell line summit and narrowpeak files
- **Processing Scripts**: [Github](https://github.com/julianguyn/bca_arche_scoring)
```

```markdown
## bcacell_lines (Internal) - not used anymore

- **Name**: Binary peak matrix from BCa cell lines
- **Creation Date**: 
- **Creation Method**: Lupien Lab binary matrix pipeline
- **Input Data**: BCa cell line summit and narrowpeak files
- **Processing Scripts**: todo
```

```markdown
## cells_50k.consensus.Binarymat.rds

- **Name**: Binary peak matrix from BCa cell lines
- **Creation Date**: Dec2025
- **Creation Method**: Lupien Lab binary matrix pipeline
```

### data/rawdata/psets

```markdown
## CCLE.rds

- **Name**: CCLE PSet
- **Version**: Dataset created 2020-06-24
- **Dataset DOI**: 10.5281/zenodo.3905461
- **URL**: https://orcestra.ca/pset/5ef3659e785cc307d861e79c
- **Access Method**: Download from url
- **Citation**: See url
- **License**: [Creative Commons Attribution 4.0 license](https://creativecommons.org/licenses/by/4.0/)
```

```markdown
## CTRP.rds

- **Name**: CTRPv2 PSet
- **Version**: Dataset created 2020-06-24
- **Dataset DOI**: 10.5281/zenodo.7826870
- **URL**: https://orcestra.ca/pset/5ef3659e785cc307d861e79b
- **Access Method**: Download from url
- **Citation**: See url
- **License**: [Creative Commons Attribution 4.0 license](https://creativecommons.org/licenses/by/4.0/)
```

```markdown
## gCSI.rds

- **Name**: gCSI PSet
- **Version**: Dataset created 2021-06-11
- **Dataset DOI**: 10.5281/zenodo.7829857
- **URL**: https://orcestra.ca/pset/60c3dc783940cf1de1bbc298
- **Access Method**: Download from url
- **Citation**: See url
- **License**: [Creative Commons Attribution 4.0 license](https://creativecommons.org/licenses/by/4.0/)
```

```markdown
## GDSC2-8.2.rds

- **Name**: GDSC_2020(v2-8.2) PSet
- **Version**: Dataset created 2021-12-16
- **Dataset DOI**: 10.5281/zenodo.5787145
- **URL**: https://orcestra.ca/pset/61bb751a308ac5003a648fbe
- **Access Method**: Download from url
- **Citation**: See url
- **License**: 
```

```markdown
## PharmacoSet.RDS (Internal)

- **Name**: BHKLab Unreleased UHNBreast2 PSet
- **Creation Date**: 2024-03-18
- **Creation Method**: RNA-Seq processed using Kallisto
- **Input Data**: Drug response data from archive/PharmacoGxCards, RNA-Seq data from [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73526)
- **Processing Scripts**: todo
```

```markdown
## PSet_GRAY2017.rds

- **Name**: GRAY_2017
- **Version**: Dataset created 2021-02-23
- **Dataset DOI**: 10.5281/zenodo.7826847
- **URL**: https://orcestra.ca/pset/5ef3659e785cc307d861e795
- **Access Method**: Download from url
- **Citation**: See url
- **License**: [CC0 1.0 Universal (CC0 1.0) Public Domain Dedication](https://creativecommons.org/publicdomain/zero/1.0/)
```

```markdown
## PSet_GRAY2017.rds

- **Name**: GRAY_2017
- **Version**: Dataset created 2021-02-23
- **Dataset DOI**: 10.5281/zenodo.7826847
- **URL**: https://orcestra.ca/pset/5ef3659e785cc307d861e795
- **Access Method**: Download from url
- **Citation**: See url
- **License**: [CC0 1.0 Universal (CC0 1.0) Public Domain Dedication](https://creativecommons.org/publicdomain/zero/1.0/)
```

```markdown
## TDXd Cell Line Response Data.xlsx (Internal)
- **Name**: TDXd cell line IC50 values
- **Creation Date**: 2025-02-21
- **Source**: Cescon Lab (M.E.), via google drive
```

### data/rawdata/pdx

```markdown
## Xeva_PDXE.rds

- **Name**: PDXE RNA-seq
- **Access Date**: 2026-11-13
- **Source**: https://www.orcestra.ca/xevaset/69cbe00a7a099594465dcf9b
```

```markdown
## HER2TROP2_TNBC_PDX_models_2026-06-02.xlsx (Internal)

- **Name**: IHC data
- **Access Date**: 2026-07-17
- **Source**: Cescon Lab (M.E.)
```


```markdown
## merged_analysis_dataset.csv (Internal)

- **Name**: Updated PDX response data
- **Access Date**: 2026-07-17
- **Source**: Cescon Lab (M.E.)
```


```markdown
## gene_tpm_normalized_matrix.xlsx (Internal)

- **Name**: PDX TPM counts
- **Access Date**: 2025-11-28
- **Source**: Cescon Lab (M.E.)
```

```markdown
## chromvar-Nov132025/ (Internal - no longer used)

- **Name**: PDX ARCHE scoring outputs on 20k sites
- **Creation Date**: 2025-11-13
- **Source**: BHK Lab (J.N.)
```

```markdown
## auc.xlsx (Internal - no longer used)

- **Name**: PDX drug response data (AUC)
- **Creation Date**: 2025-07-23
- **Source**: Cescon Lab (G.F.)
```

```markdown
## mRECIST.xlsx (Internal - no longer used)

- **Name**: PDX drug response data (mRECIST)
- **Creation Date**: 2025-07-23
- **Source**: Cescon Lab (G.F.)
```

```markdown
## PDX_BR_BAR_grouped_Julia_8205_TAX_selectedmodels.xlsx (Internal - no longer used)

- **Name**: PDX drug response data (BR and BAR)
- **Creation Date**: 2025-07-23
- **Source**: Cescon Lab (G.F.)
```

```markdown
## DrugResponse_PDX.xlsx (Internal - no longer used)

- **Name**: PDX drug response data 
- **Creation Date**: 
- **Source**: Cescon Lab (S.E.G.)
```

```markdown
## PDX_Response_Sept2025.csv (Internal)

- **Name**: PDX drug response data 
- **Creation Date**: 2025-09-??
- **Source**: Cescon Lab (M.E.)
```

```markdown
## PDX_BR_BAR_grouped.csv (Internal - CANNOT PUBLISH)

- **Name**: PDX drug response data with all drugs
- **Source**: Cescon Lab (M.E. on Jan 15, 2026)
```

```markdown
## PDXs_50k.consensus.Binarymat.rds

- **Name**: Binary peak matrix from BCa PDXs
- **Creation Date**: Dec2025
- **Creation Method**: Lupien Lab binary matrix pipeline
```

### data/rawdata/cfdna

```markdown
## CICADA-unfiltered/ (Internal)

- **Name**: CICADA ARCHE scores (rerun with new ARCHE subsets)
- **Creation Date**: 2025-11-28
- **Creation Method**: Bratman Lab 6Base-Seq Griffin pipeline
- **Input Data**: 6Base-seq bam files
- **Processing Scripts**: /cluster/projects/bhklab/projects/BCaATAC/Griffin
```

```markdown
## CICADA-BloodvsER-25/ (Internal)

- **Name**: CICADA ARCHE scores after filtering for 25% overlap of BloodvsER sites
- **Creation Date**: 2025-11-28
- **Creation Method**: Bratman Lab 6Base-Seq Griffin pipeline
- **Input Data**: 6Base-seq bam files
- **Processing Scripts**: /cluster/projects/bhklab/projects/BCaATAC/Griffin
```

```markdown
## CICADA-ARCHE/ (Internal)

- **Name**: CICADA ARCHE scores (old, archive)
- **Creation Date**: 2025-09-09
- **Creation Method**: Bratman Lab 6Base-Seq Griffin pipeline (S.M.)
- **Input Data**: 6Base-seq bam files
- **Processing Scripts**: /cluster/projects/bhklab/projects/BCaATAC/Griffin
```

```markdown
## preclinical-ARCHE/ (Internal)

- **Name**: Preclinical model ARCHE scores
- **Creation Date**: 2025-09-09
- **Creation Method**: Bratman Lab Griffin pipeline
- **Processing Scripts**: /cluster/projects/bhklab/projects/BCaATAC/Griffin
```

```markdown
## REFLECT-unfiltered/ (Internal)

- **Name**: REFLECT ARCHE scores
- **Creation Date**: 2026-02-18
- **Creation Method**: Bratman Lab 6Base-Seq Griffin pipeline (J.N.)
- **Input Data**: 6Base-seq bam files
- **Processing Scripts**: /cluster/projects/bhklab/projects/BCaATAC/Griffin/REFLECT

Includes: REFLECT-6B_metadata.xlsx
- **Source**: Bratman Lab (S.M.)
- **Date**: Feb 10, 2026
```

```markdown
## REFLECT-filtered/ (Internal)

- **Name**: REFLECT ARCHE scores (filtered for ER and TNBC PBMC peaks)
- **Creation Date**: 2026-02-26
- **Creation Method**: Bratman Lab 6Base-Seq Griffin pipeline (J.N.)
- **Input Data**: 6Base-seq bam files
- **Processing Scripts**: /cluster/projects/bhklab/projects/BCaATAC/Griffin/REFLECT

```markdown
## Collaboration_w_Tina_Griffin_Reference/ (Internal)

- **Name**: 
- **Creation Date**: 2025-07-24
- **Creation Method**: Lupien & Bratman Lab (T.K. and S.M.)
- **Access Date**: Downloaded 2025-10-09
- **url**: in log.txt
```

### data/rawdata/cfDNA-ATAC

```markdown
## chromvar-samplesOnly

- **Source**: BHK Lab (J.N.)
- **Name**: ARCHE 20k scores on samples only
- **Creation Date**: Feb 11, 2026
```

```markdown
## chromvar-allSamples

- **Source**: BHK Lab (J.N.)
- **Name**: ARCHE 20k scores on all CCLs + cfDNA samples
- **Creation Date**: Feb 12, 2026
```


### data/rawdata/gmt

```markdown
## h.all.v2025.1.Hs.symbols.gmt 

- **Name**: Hallmark Gene Set
- **Download Date**: 2025-10-20
- **URL**: https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H
- **Access Method**: Download from url
```

```markdown
## All_MYC_Target_Signatures.gmt (Internal)

- **Name**: Additional MYC Gene Signatures
- **Creation Date**: 2025-10-22
- **Source**: Penn Lab (P.L.)
```

### data/rawdata/tracks

```markdown
## Oth.Brs.05.NFE2L2.AllCell.bed

- **Name**: NRF2 (NFE2L2) TF binding sites
- **Download Date**: 2026-01-16
- **URL**: https://chip-atlas.org/peak_browser
- **Species**: H. sapiens (hg38)
- **Track type class**: ChIP: TFs and others
- **Cell tyle Class**: Breast
- **Threshold for Significance**: 50
- **Track type**: NFE2L2
- **Cell type**: All
```

### data/rawdata/cfdna-ichorCNA

```markdown
## TF

- **Name**: Tumour Fraction parameters for REFLECT
- **Download Date**: 2026-03-13
- **Source**: Bratman lab cluster (S.M.)
```

### data/rawdata/all_scoring

```markdown
## cell_pdx_tcga

Includes chromvar output for ARCHE scores when pooling cells, PDX, and BCa TCGA tumours together (scored on June 4th, 2026)
```

```markdown
## cell_pdx_pdo_tcga

Includes chromvar output for ARCHE scores when pooling cells, PDX, PDOs, and BCa TCGA tumours together (scored on June 10th, 2026)
```

```markdown
## tcga_pancancer

Includes chromvar output for ARCHE scores for TCGA pan-cancer (BRCA, COAD, ESCA, STAD, LUAD, and LUSC) - to be expanded to other cohorts (scored on June 5th, 2026)
```

### data/rawdata/TEs

```markdown
## cd-23-0331

Enriched TEs from https://aacrjournals.org/cancerdiscovery/article/13/11/2470/729834/Transposable-Elements-Are-Co-opted-as-Oncogenic?__cf_chl_f_tk=4omAvm9lu6fbZxh_B85DbYCmcShigvheiimTDFpFSSo-1783086474-1.0.1.1-ATbd5SjULCqnwib9lRNOputz7xym.xeW0cs7rL2njUw
```
```markdown
## hg38_only_TEs

TE regions from Lupien Lab (A.N.)
```
### data/rawdata/lineages

```markdown
## Lineage Associated Genes

File: 43018_2024_773_MOESM2_ESM.xlsx - S5 Supplementary Table 5.csv
Source: https://www.nature.com/articles/s43018-024-00773-6

```
```markdown
## Stemness Scores TCGA

File: 1-s2.0-S0092867418303581-mmc1.xlsx
Source: https://pubmed.ncbi.nlm.nih.gov/29625051/

```

### data/rawdata/metabric

```markdown
## Metabric Clinical and Genomics Data

Date: October 23, 2026
Source: https://www.cbioportal.org/study/summary?id=brca_metabric

```

### data/rawdata/signatures/IO

```markdown
## BHKLab Compiled IO Gene Signatures

Date: October 28, 2026
Source: https://github.com/bhklab/SignatureSets/blob/main/data-raw/signature_information_io.csv

```

```markdown
### ER-status

File: 41467_2022_35076_MOESM15_ESM.xlsx
Date: December 22, 2026
Source: Supplementary File (Dataset) 12 from https://www.nature.com/articles/s41467-022-35076-w#Sec54

```