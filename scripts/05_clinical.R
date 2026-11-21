# =============================================================================
# Step 6: Clean the clinical data
# =============================================================================
# What this script does:
#   Builds one clean table with one row per patient. The table holds the
#   IDH/codel group, survival, age, gender and grade.
#
#   This table never goes INTO the models. It is used around them:
#     - the group is the label that DIABLO learns to predict
#     - survival is used in Step 11
#     - age and grade are used to adjust the survival analysis
#
# What you need before running:
#   - scripts/02_match_samples.R finished (the matched patient list)
#   - scripts/01_download.R finished (subtype table and TCGA-CDR file)
#
# What you get after running:
#   data/processed/meta.rds        the clean clinical table (one row per patient)
#   results/patient_flow.csv       patients left after every filter, from
#                                  download to the final number (for Figure 1)
#   results/clinical_summary.csv   patients, deaths, age and grade per group
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes a few seconds.
# =============================================================================

# Load the shared settings first.
source("scripts/00_config.R")


# ---- Part 1: Read the inputs -------------------------------------------------

# The 515 patients that have RNA, methylation, subtype and survival data.
common <- readRDS("data/processed/patients_matched.rds")

# The subtype table: IDH/codel group of each patient.
subtype <- readRDS("data/raw/subtype.rds")

# TCGA-CDR: the cleaned survival table for all TCGA cancers.
# (na and guess_max are explained in scripts/02_match_samples.R.)
cdr <- readxl::read_excel("data/raw/TCGA-CDR-SupplementalTableS1.xlsx",
                          sheet = "TCGA-CDR",
                          na = c("", "NA", "#N/A"),
                          guess_max = 20000)

# Check: expect 515 patients.
length(common)


# ---- Part 2: Line up both tables with our patient list -----------------------

# match(common, x) gives, for every patient in "common", the row where that
# patient sits in table x. Using it as a row index puts both tables in
# exactly the same order as "common".
cdr_lgg <- cdr[match(common, cdr$bcr_patient_barcode), ]
sub     <- subtype[match(common, subtype$patient), ]

# Check: both tables are now in the same order as our list.
# Both lines must say TRUE.
identical(cdr_lgg$bcr_patient_barcode, common)
identical(as.character(sub$patient), common)


# ---- Part 3: Build the clinical table ----------------------------------------

# Why TCGA-CDR for survival?
#   In the raw GDC clinical table, death and follow-up are spread over
#   several columns that sometimes disagree. In TCGA-CDR, experts already
#   checked them and combined them into one event and one time per endpoint.
#
# Survival words:
#   OS       overall survival. Event = death from any cause.
#   PFI      progression-free interval. Event = the tumor grew or came back.
#   event    1 = it happened, 0 = censored.
#   censored the patient was fine at the last contact; we do not know what
#            happened after that. The time still counts, the event is 0.
#   time     days from diagnosis to the event or to the last contact.
meta <- data.frame(
  sample   = common,
  age      = cdr_lgg$age_at_initial_pathologic_diagnosis,   # years
  gender   = cdr_lgg$gender,
  grade    = cdr_lgg$histological_grade,                    # G2 or G3
  OS       = cdr_lgg$OS,         # 1 = died, 0 = censored
  OS.time  = cdr_lgg$OS.time,    # days
  PFI      = cdr_lgg$PFI,        # 1 = progression, 0 = censored
  PFI.time = cdr_lgg$PFI.time,   # days
  group    = as.character(sub$IDH.codel.subtype)
)

# Check: the first rows of the table.
head(meta)

# Check: missing values per column.
# Expect 1 in OS.time, 1 in PFI.time and 3 in group. All others 0.
colSums(is.na(meta))


# ---- Part 4: Tidy the columns -------------------------------------------------

# Grade: one patient has the value "[Discrepancy]". It means the records
# did not agree on the grade. That is not a real grade, so we set it to
# missing (NA). The patient stays in the table.
table(meta$grade, useNA = "ifany")
meta$grade[!meta$grade %in% c("G2", "G3")] <- NA
table(meta$grade, useNA = "ifany")

# Turn grade, gender and group into factors.
# A factor is R's way to store a category. The order of the levels matters:
# the first level is the reference that models compare the others against.
meta$grade  <- factor(meta$grade,  levels = c("G2", "G3"))
meta$gender <- factor(meta$gender, levels = c("FEMALE", "MALE"))

# Groups, ordered from best to worst expected survival.
meta$group <- factor(meta$group,
                     levels = c("IDHmut-codel", "IDHmut-non-codel", "IDHwt"))


# ---- Part 5: Remove patients we cannot use ------------------------------------

# We write down the number of patients at each filter. We start from the
# table that Step 3 saved and add the new filters below it.
flow <- read.csv("results/sample_flow.csv")
flow <- data.frame(step = flow$step, patients = flow$rna)

# Filter 1: the patient must have a group.
# Without a group, DIABLO has no label to learn from.
meta <- meta[!is.na(meta$group), ]
flow <- rbind(flow, data.frame(step = "Has an IDH/codel group", patients = nrow(meta)))

# Check: expect 512 patients.
nrow(meta)

# Filter 2: the patient must have a survival time above 0.
# A time of 0 means there was no follow-up at all, so the patient cannot
# tell us anything about survival.
meta <- meta[!is.na(meta$OS.time) & meta$OS.time > 0, ]
flow <- rbind(flow, data.frame(step = "Has a survival time above 0 days", patients = nrow(meta)))

# Check: expect 508 patients. This is the final number for the project.
nrow(meta)

# Give the rows the patient ID as name. That makes look-ups easy later,
# for example meta["TCGA-CS-4938", ].
rownames(meta) <- meta$sample


# ---- Part 6: Look at the final table ------------------------------------------

# Patients per group.
# Expect IDHmut-codel 166, IDHmut-non-codel 248, IDHwt 94.
table(meta$group)

# Deaths per group (0 = censored, 1 = died). Expect 123 deaths in total.
# Note how few deaths there are in the two IDH-mutant groups. LGG grows
# slowly, so many patients were still alive at the last contact. This is
# why we also look at PFI, which has more events.
table(meta$group, meta$OS)
sum(meta$OS)
sum(meta$PFI)

# Follow-up time in years.
summary(meta$OS.time / 365.25)

# A summary table per group. It can become Table 1 of the report.
clinical_summary <- data.frame(
  group       = levels(meta$group),
  patients    = as.vector(table(meta$group)),
  deaths      = as.vector(tapply(meta$OS,  meta$group, sum)),
  progression = as.vector(tapply(meta$PFI, meta$group, sum)),
  median_age  = as.vector(tapply(meta$age, meta$group, median)),
  grade_G2    = as.vector(table(meta$group, meta$grade)[, "G2"]),
  grade_G3    = as.vector(table(meta$group, meta$grade)[, "G3"]),
  female      = as.vector(table(meta$group, meta$gender)[, "FEMALE"]),
  male        = as.vector(table(meta$group, meta$gender)[, "MALE"])
)
clinical_summary


# ---- Part 7: Save the results ------------------------------------------------

saveRDS(meta, "data/processed/meta.rds")
# unique() drops repeated rows. They appear if a part above was run twice.
flow <- unique(flow)
write.csv(flow, "results/patient_flow.csv", row.names = FALSE)
write.csv(clinical_summary, "results/clinical_summary.csv", row.names = FALSE)

# Show the full patient flow. Expect 534 -> 516 -> 516 -> 515 -> 512 -> 508.
flow

# Note for the next step:
#   The RNA and methylation matrices still hold 515 patients. Step 7 keeps
#   only the 508 patients of this table when it reads them, so all three
#   will hold the same patients.


# ---- Part 8: Final check -----------------------------------------------------

# Every patient of the clinical table must be in the RNA matrix
# (expect TRUE).
rna_vst <- readRDS("data/processed/rna_vst.rds")
all(meta$sample %in% colnames(rna_vst))

# All three files must exist. Every line of the result should say TRUE.
files <- c("data/processed/meta.rds",
           "results/patient_flow.csv",
           "results/clinical_summary.csv")
data.frame(file = files, exists = file.exists(files))
