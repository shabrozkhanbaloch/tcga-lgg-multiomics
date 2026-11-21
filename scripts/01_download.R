# =============================================================================
# Step 2: Download the data
# =============================================================================
# What this script does:
#   Downloads four things for the TCGA-LGG project and saves them on disk.
#     1) RNA-seq raw counts        (how active each gene is)
#     2) DNA methylation beta values (how methylated each CpG site is)
#     3) Clinical and subtype tables (age, grade, IDH/codel group)
#     4) TCGA-CDR table              (clean survival data)
#
# What you need before running:
#   - scripts/00_setup.R finished without errors
#   - Internet connection
#   - About 15 GB of free disk space
#
# What you get after running (all inside data/raw/):
#   rna_se.rds, met_se.rds, clinical.rds, subtype.rds,
#   TCGA-CDR-SupplementalTableS1.xlsx, and the folder GDCdata/
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   Part 2 (methylation) is the slow one. It can take 1 to 3 hours.
#   If a download stops, just run the same part again. Files that are
#   already downloaded are skipped.
# =============================================================================

# Load the shared settings first (use all 16 cores, long download timeout).
source("scripts/00_config.R")

library(TCGAbiolinks)           # talks to the GDC server
library(SummarizedExperiment)   # the object type that holds the data

# Folder where the raw GDC files are stored.
gdc_dir <- "data/raw/GDCdata"


# ---- Part 1: RNA-seq raw counts (about 10 to 20 minutes) --------------------

# GDCquery() only asks the server which files exist. It does not download.
q_rna <- GDCquery(
  project       = "TCGA-LGG",
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

# GDCdownload() downloads the files found by the query (one file per sample).
GDCdownload(q_rna, directory = gdc_dir)

# GDCprepare() reads all the files and joins them into one object.
# Rows are genes, columns are samples.
rna <- GDCprepare(q_rna, directory = gdc_dir)

# Save the object now, so we never have to download it again.
saveRDS(rna, "data/raw/rna_se.rds")

# Check: expect about 60,000 genes (rows) and about 530 samples (columns).
dim(rna)


# ---- Part 2: Methylation beta values (about 1 to 3 hours) -------------------

# Same three steps as RNA: query, download, prepare.
q_met <- GDCquery(
  project       = "TCGA-LGG",
  data.category = "DNA Methylation",
  data.type     = "Methylation Beta Value",
  platform      = "Illumina Human Methylation 450"
)

# files.per.chunk = 50 downloads 50 files at a time.
# Small chunks are safer: if the connection drops, we lose less work.
GDCdownload(q_met, directory = gdc_dir, files.per.chunk = 50)

# This step needs a lot of memory and a few minutes. That is normal.
# It uses the packages sesameData and sesame to look up where each CpG probe
# sits in the genome. The first run downloads that lookup table (internet
# needed) and keeps a copy, so later runs are faster.
# If you see "sesameData package is needed", install both packages by typing
# this in the Console, then run this part again:
#   BiocManager::install(c("sesameData", "sesame"), update = FALSE)
#
# The lookup table is stored in a cache folder in your home directory.
# By default R stops and asks "create directory? (yes/no)". The two lines
# below answer yes in advance, so the script does not stop to ask.
ExperimentHub::setExperimentHubOption("ASK", FALSE)
AnnotationHub::setAnnotationHubOption("ASK", FALSE)

met <- GDCprepare(q_met, directory = gdc_dir)

saveRDS(met, "data/raw/met_se.rds")

# Check: expect about 485,000 CpG sites (rows) and about 530 samples (columns).
dim(met)


# ---- Part 3: Clinical and subtype tables (about 1 minute) -------------------

# Clinical table: one row per patient (age, grade, vital status, follow-up).
clin <- GDCquery_clinic("TCGA-LGG", type = "clinical")

# Subtype table: the molecular groups from the TCGA glioma paper.
# This is where the IDH/codel group of each patient comes from.
subtype <- TCGAquery_subtype("lgg")

saveRDS(clin,    "data/raw/clinical.rds")
saveRDS(subtype, "data/raw/subtype.rds")

# Check: expect about 515 rows in each table.
dim(clin)
dim(subtype)

# Check: find the name of the group column.
# We expect to see "IDH.codel.subtype" in this list.
grep("IDH|codel|patient", colnames(subtype), value = TRUE)

# Check: how many patients are in each group?
table(subtype$IDH.codel.subtype, useNA = "ifany")


# ---- Part 4: TCGA-CDR survival table (less than 1 minute) -------------------

# TCGA-CDR is the cleaned survival table from Liu et al. 2018 (Cell),
# Supplementary Table S1. The GDC hosts it as a public Excel file.
cdr_file <- "data/raw/TCGA-CDR-SupplementalTableS1.xlsx"

# Download only if the file is not there yet.
# mode = "wb" is needed because Excel files are binary, not text.
if (!file.exists(cdr_file)) {
  download.file(
    url      = "https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81",
    destfile = cdr_file,
    mode     = "wb"
  )
}

# Read the sheet that holds the main table.
#   na = ...          the file uses the text "#N/A" for missing values.
#   guess_max = 20000 lets read_excel() look at all rows before it decides
#                     if a column holds numbers or text. Without this, R
#                     prints over 1,000 harmless warnings.
cdr <- readxl::read_excel(cdr_file, sheet = "TCGA-CDR",
                          na = c("", "NA", "#N/A"), guess_max = 20000)

# Check: the table covers all 33 cancer types, so expect about 11,000 rows.
dim(cdr)

# Check: the LGG rows. Expect about 515 patients.
sum(cdr$type == "LGG")

# Check: the survival columns we need must all be present (expect TRUE).
all(c("bcr_patient_barcode", "OS", "OS.time", "PFI", "PFI.time") %in% colnames(cdr))


# ---- Part 5: Final check ----------------------------------------------------

# All five files must exist. Every line of the result should say TRUE.
files <- c("data/raw/rna_se.rds", "data/raw/met_se.rds",
           "data/raw/clinical.rds", "data/raw/subtype.rds", cdr_file)
data.frame(file = files, exists = file.exists(files))
