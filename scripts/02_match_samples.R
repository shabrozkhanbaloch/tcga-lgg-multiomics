# =============================================================================
# Step 3: Match the samples
# =============================================================================
# What this script does:
#   Keeps only the patients we can use in every later step:
#     - the sample is a primary tumor
#     - one sample per patient
#     - the patient is present in all four tables
#       (RNA, methylation, subtype, survival)
#
# Why:
#   MOFA+ and DIABLO need the same patients, in the same order, in both
#   data layers. Recurrent tumors have different biology, and a patient with
#   two samples would be counted twice.
#
# What you need before running:
#   - scripts/01_download.R finished (five files in data/raw/)
#
# What you get after running:
#   data/processed/rna_matched.rds      RNA, matched patients only
#   data/processed/met_matched.rds      methylation, matched patients only
#   data/processed/patients_matched.rds the list of matched patient IDs
#   results/sample_flow.csv             how many patients are left after each
#                                       filter (used for Figure 1 of the report)
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about 2 to 4 minutes. Most of that time is
#   reading and writing the large methylation file.
# =============================================================================

# Load the shared settings first (use all 16 cores).
source("scripts/00_config.R")

library(SummarizedExperiment)   # the object type that holds the data


# ---- Part 1: Read the four tables --------------------------------------------

rna     <- readRDS("data/raw/rna_se.rds")   # genes x samples
met     <- readRDS("data/raw/met_se.rds")   # CpGs x samples (takes ~1 minute)
subtype <- readRDS("data/raw/subtype.rds")  # one row per patient, with group

# The survival table.
#   na = ...          the file uses the text "#N/A" for missing values, so we
#                     tell read_excel() to treat that text as missing (NA).
#   guess_max = 20000 read_excel() looks at the first rows to guess if a
#                     column holds numbers or text. Some columns are empty at
#                     the top, so we let it look at all rows before deciding.
#                     Without this, R prints over 1,000 harmless warnings.
cdr <- readxl::read_excel("data/raw/TCGA-CDR-SupplementalTableS1.xlsx",
                          sheet = "TCGA-CDR",
                          na = c("", "NA", "#N/A"),
                          guess_max = 20000)

# Check: both layers should have 534 samples (columns).
dim(rna)
dim(met)


# ---- Part 2: How to read a TCGA barcode --------------------------------------

# Every sample name (barcode) looks like this:
#
#   TCGA-TQ-A7RI-01A-11R-A33Z-07
#   |----------| ||
#   characters   characters 14-15 = sample type
#   1-12         01 = primary tumor
#   = patient    02 = recurrent tumor
#                11 = normal tissue
#
# So substr(name, 1, 12) gives the patient, and substr(name, 14, 15) gives
# the sample type.

# Check: look at one barcode and count the sample types.
# Expect 516 samples of type "01" and 18 of type "02" in both layers.
colnames(rna)[1]
table(substr(colnames(rna), 14, 15))
table(substr(colnames(met), 14, 15))

# We write down the number of patients at each filter. This small table
# becomes Figure 1 of the report (the patient flow).
flow <- data.frame(step = character(), rna = integer(), met = integer())

# Small helper: count the different patients in a list of barcodes.
n_patients <- function(x) length(unique(substr(x, 1, 12)))

flow[1, ] <- list("Downloaded (all samples)", ncol(rna), ncol(met))


# ---- Part 3: Keep primary tumors only ----------------------------------------

# Keep the columns whose sample type is "01".
rna <- rna[, substr(colnames(rna), 14, 15) == "01"]
met <- met[, substr(colnames(met), 14, 15) == "01"]

flow[2, ] <- list("Primary tumor only", ncol(rna), ncol(met))

# Check: expect 516 samples in both layers.
ncol(rna)
ncol(met)


# ---- Part 4: Keep one sample per patient -------------------------------------

# Sort the samples by name first. Then, if a patient has two samples, we
# always keep the same one (the first by name), no matter the file order.
rna <- rna[, order(colnames(rna))]
met <- met[, order(colnames(met))]

# duplicated() marks the second, third, ... sample of the same patient.
# The "!" in front means "not", so we keep only the first one.
rna <- rna[, !duplicated(substr(colnames(rna), 1, 12))]
met <- met[, !duplicated(substr(colnames(met), 1, 12))]

flow[3, ] <- list("One sample per patient", ncol(rna), ncol(met))

# Before we shorten the names, keep the full barcode inside the object.
# Step 4 needs it later: the plate (batch) is the 6th part of the barcode.
rna$full_barcode <- colnames(rna)
met$full_barcode <- colnames(met)

# Now use the 12-character patient ID as the column name in both layers.
# After this, the same patient has the same name in RNA and methylation.
colnames(rna) <- substr(colnames(rna), 1, 12)
colnames(met) <- substr(colnames(met), 1, 12)

# Check: no patient appears twice (expect 0 and 0).
sum(duplicated(colnames(rna)))
sum(duplicated(colnames(met)))


# ---- Part 5: Keep patients that are in all four tables -----------------------

# intersect() gives the items that two lists share.
# Reduce() applies it across all four lists, one after the other.
common <- Reduce(intersect, list(
  colnames(rna),              # patients with RNA
  colnames(met),              # patients with methylation
  subtype$patient,            # patients in the subtype table
  cdr$bcr_patient_barcode     # patients in the survival table
))

# Sort the IDs so the order is always the same.
common <- sort(common)

# Keep those patients, in that order, in both layers.
rna <- rna[, common]
met <- met[, common]

flow[4, ] <- list("Present in all four tables", ncol(rna), ncol(met))

# Check: expect 515 patients.
length(common)

# Check: the two layers have the same patients in the same order.
# This must say TRUE. If it says FALSE, stop and do not go on.
identical(colnames(rna), colnames(met))

# Note: 3 of these patients have no IDH/codel group in the subtype table.
# We keep them for now. Step 6 (clinical table) removes them.
table(subtype$IDH.codel.subtype[match(common, subtype$patient)], useNA = "ifany")


# ---- Part 6: Save the results ------------------------------------------------

# compress = FALSE writes a bigger file but is several times faster to
# write and to read. We have plenty of disk space, so speed wins.
saveRDS(rna,    "data/processed/rna_matched.rds", compress = FALSE)
saveRDS(met,    "data/processed/met_matched.rds", compress = FALSE)
saveRDS(common, "data/processed/patients_matched.rds")

# Save the patient flow table as a small text file.
write.csv(flow, "results/sample_flow.csv", row.names = FALSE)

# Show the patient flow. Expect 534 -> 516 -> 516 -> 515 in both columns.
flow


# ---- Part 7: Final check -----------------------------------------------------

# All four files must exist. Every line of the result should say TRUE.
files <- c("data/processed/rna_matched.rds",
           "data/processed/met_matched.rds",
           "data/processed/patients_matched.rds",
           "results/sample_flow.csv")
data.frame(file = files, exists = file.exists(files))
