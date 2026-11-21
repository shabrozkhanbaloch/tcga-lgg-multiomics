# =============================================================================
# Step 5: Methylation preprocessing
# =============================================================================
# What this script does:
#   Turns the methylation beta values into a clean matrix that a model can use.
#     1) keep CpG probes only (names that start with "cg")
#     2) remove probes with too many missing values
#     3) remove probes on the sex chromosomes (chrX, chrY)
#     4) fill in the remaining missing values (KNN imputation)
#     5) convert beta values to M-values
#
#   The top 2,000 CpGs are NOT chosen here. That happens in Step 7,
#   after the train/test split.
#
# What you need before running:
#   - scripts/02_match_samples.R finished (files in data/processed/)
#
# What you get after running:
#   data/processed/met_m.rds            clean matrix of M-values: CpGs x patients
#   data/processed/met_probe_info.rds   chromosome, position and gene per CpG
#   results/met_probe_flow.csv          how many probes are left after each filter
#   results/figures/working/met_beta_hist.png   check plot: beta values of one patient
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about 3 to 5 minutes.
#   Part 5 (imputation) is the slow one. Run it on its own and wait for it.
# =============================================================================

# Load the shared settings first (use all 16 cores).
source("scripts/00_config.R")

library(SummarizedExperiment)   # the object type that holds the data
library(ggplot2)                # plots


# ---- Part 1: Read the matched methylation data -------------------------------

# This file is large (2 GB). Reading it takes a few seconds.
met <- readRDS("data/processed/met_matched.rds")

# The beta value matrix: rows are probes, columns are patients.
# A beta value is the share of methylated copies at one CpG site:
#   0 = not methylated at all, 1 = fully methylated.
beta <- assay(met)

# Check: expect 485,577 probes (rows) and 515 patients (columns).
dim(beta)

# Check: a small corner of the matrix. NA means "no value".
beta[1:4, 1:3]

# Check: how much of the whole matrix is missing? Expect about 0.146 (14.6%).
# These values were removed on purpose by the GDC pipeline (see Part 3).
mean(is.na(beta))

# We write down the number of probes at each filter (for the Methods section).
probe_flow <- data.frame(step = "Downloaded (all probes)", probes = nrow(beta))


# ---- Part 2: Keep CpG probes only --------------------------------------------

# The chip has three kinds of probes. The first two letters of the name tell
# us which kind:
#   cg = a CpG site. This is what we want.
#   ch = a non-CpG site (C followed by another letter). Rare in most tissues.
#   rs = a SNP probe. It measures a DNA difference between people, not
#        methylation. It is on the chip only for quality control.

# Check: count the three kinds. Expect cg 482,421, ch 3,091, rs 65.
table(substr(rownames(beta), 1, 2))

# grepl("^cg", ...) is TRUE for names that start with "cg".
is_cg <- grepl("^cg", rownames(beta))
beta  <- beta[is_cg, ]

probe_flow <- rbind(probe_flow,
                    data.frame(step = "CpG probes only (cg)", probes = nrow(beta)))

# Check: expect 482,421 probes.
nrow(beta)


# ---- Part 3: Remove probes with too many missing values ----------------------

# Why are values missing?
#   The GDC pipeline (a program called SeSAMe) sets unreliable values to NA.
#   This is called masking. It masks:
#     - probes that sit on a SNP
#     - probes that stick to more than one place in the genome
#       (cross-reactive probes)
#     - values where the signal was too weak
#   So a probe with many NA values is a probe we cannot trust.
#
# Rule: remove a probe if more than 20% of the patients have no value.
#   is.na(beta)      is TRUE where a value is missing
#   rowMeans(...)    gives the share of missing values per probe
na_share <- rowMeans(is.na(beta))

# Check: how many probes are missing in every patient? Expect 63,573.
# These are the probes that are always masked.
sum(na_share == 1)

beta <- beta[na_share <= 0.2, ]

probe_flow <- rbind(probe_flow,
                    data.frame(step = "Missing in <= 20% of patients", probes = nrow(beta)))

# Check: expect 408,743 probes.
nrow(beta)


# ---- Part 4: Remove probes on chrX and chrY ----------------------------------

# Why: women have two X chromosomes and one of them is switched off by
# methylation. Men have one X and one Y. So X and Y methylation differs
# between men and women for natural reasons. If we keep these probes, the
# model finds the sex of the patient instead of the tumor biology.

# The object already knows where each probe sits in the genome.
# rowRanges() gives that table, and seqnames() gives the chromosome.
# Note: the positions are for the genome version hg38, the same version the
# GDC used for this data.
ranges <- rowRanges(met)[rownames(beta)]
chr    <- as.character(seqnames(ranges))

# Check: how many of the kept probes are on X and on Y?
# Expect 9,293 on chrX and 1 on chrY. (Most chrY probes were already
# removed in Part 3, because they are missing in all female patients.)
table(chr)[c("chrX", "chrY")]

on_sex_chr <- chr %in% c("chrX", "chrY")
beta   <- beta[!on_sex_chr, ]
ranges <- ranges[!on_sex_chr]

probe_flow <- rbind(probe_flow,
                    data.frame(step = "Not on chrX or chrY", probes = nrow(beta)))

# Check: expect 399,449 probes.
nrow(beta)

# Check: all kept probes are on chromosomes 1 to 22 (expect TRUE).
all(as.character(seqnames(ranges)) %in% paste0("chr", 1:22))

# Check: how much is still missing? Expect about 0.0046 (less than 0.5%).
mean(is.na(beta))

# Check plot: beta values of the first patient.
# A good sample has two peaks: one near 0 (not methylated) and one near 1
# (fully methylated), with few values in the middle.
hist_df <- data.frame(beta = beta[, 1])

p_hist <- ggplot(hist_df, aes(beta)) +
  geom_histogram(bins = 100, fill = "steelblue", na.rm = TRUE) +
  labs(title = paste("Beta values of one patient:", colnames(beta)[1]),
       x = "Beta value (0 = not methylated, 1 = fully methylated)",
       y = "Number of CpG probes") +
  theme_bw()
p_hist

ggsave("results/figures/working/met_beta_hist.png", p_hist, width = 8, height = 5, dpi = 300)


# ---- Part 5: Fill in the missing values (about 2 to 5 minutes) ---------------

# Why: DIABLO and the variance calculation in Step 7 do not work well with
# empty cells. Less than 0.5% of the values are still missing, so we fill
# them in with a good guess. This is called imputation.
#
# How KNN imputation works (KNN = k nearest neighbors):
#   For a probe with a missing value in one patient, find the 10 probes that
#   behave most like it in the other patients. Then use the average of those
#   10 probes in that patient as the guess.

# Remember which cells are missing now. We need this for the check below.
was_na <- is.na(beta)

# The average of each probe over the patients that do have a value.
# This is our backup guess (see "Repair" below).
probe_mean <- rowMeans(beta, na.rm = TRUE)

# impute.knn() prints "Cluster size ..." and "Done cluster ..." many times.
# That is normal: it splits the big matrix into small groups to work faster.
#
# Run this line on its own and wait until the ">" comes back.
beta <- impute::impute.knn(beta)$data

# Repair: impute.knn() has a known weak spot. When it splits the matrix,
# a probe sometimes ends up in a group with no usable neighbors. The
# function then fills the cell with exactly 0 instead of a real guess.
# A false 0 looks like "not methylated at all", and it would make the
# probe look very variable in Step 7. So we find these cells and use the
# average of the probe instead.
bad <- was_na & beta == 0

# Check: how many cells need the repair? Expect 1,552 (out of 943,694
# filled cells), spread over 106 probes.
sum(bad)
sum(rowSums(bad) > 0)

# which(bad, arr.ind = TRUE) gives the row and column of every bad cell.
# We replace each bad cell with the average of its own probe (its row).
bad_cells <- which(bad, arr.ind = TRUE)
beta[bad_cells] <- probe_mean[bad_cells[, "row"]]

# Check: no missing values are left (expect 0).
sum(is.na(beta))

# Check: all values are between 0 and 1, and none is exactly 0 any more.
# Expect about 0.0044 to 0.9956.
range(beta)

# Free some memory. We do not need these helper objects any more.
rm(was_na, bad, bad_cells)


# ---- Part 6: Convert beta values to M-values ---------------------------------

# Why: beta values are stuck between 0 and 1 and are squeezed together near
# the two ends. Statistics work better on M-values, which are open on both
# sides:
#
#   M = log2( beta / (1 - beta) )
#
#   M = 0        means half methylated (beta = 0.5)
#   M positive   means more methylated
#   M negative   means less methylated
#
# A beta of exactly 0 or 1 would give minus or plus infinity. To avoid that,
# we first pull the values into the range 0.001 to 0.999.
#   pmax(beta, 0.001) raises anything below 0.001 up to 0.001
#   pmin(..., 0.999)  lowers anything above 0.999 down to 0.999
beta  <- pmin(pmax(beta, 0.001), 0.999)
met_m <- log2(beta / (1 - beta))

# Check: same size as before (399,449 x 515), and values roughly
# between -7.8 and 7.8.
dim(met_m)
summary(as.vector(met_m))


# ---- Part 7: Save the results ------------------------------------------------

# The clean M-value matrix. compress = FALSE makes writing and reading
# much faster.
saveRDS(met_m, "data/processed/met_m.rds", compress = FALSE)

# A small table that describes each kept probe. Later steps use it to link
# a CpG to its chromosome and gene.
probe_info <- data.frame(
  probe = rownames(met_m),
  chr   = as.character(seqnames(ranges)),
  pos   = start(ranges),
  gene  = ranges$gene_HGNC
)
saveRDS(probe_info, "data/processed/met_probe_info.rds")

# unique() drops repeated rows. They appear if a part above was run twice.
probe_flow <- unique(probe_flow)
write.csv(probe_flow, "results/met_probe_flow.csv", row.names = FALSE)

# Show the probe flow. Expect 485,577 -> 482,421 -> 408,743 -> 399,449.
probe_flow


# ---- Part 8: Final check -----------------------------------------------------

# The patients must be the same, in the same order, as in the RNA matrix.
# This must say TRUE.
rna_vst <- readRDS("data/processed/rna_vst.rds")
identical(colnames(met_m), colnames(rna_vst))

# All four files must exist. Every line of the result should say TRUE.
files <- c("data/processed/met_m.rds",
           "data/processed/met_probe_info.rds",
           "results/met_probe_flow.csv",
           "results/figures/working/met_beta_hist.png")
data.frame(file = files, exists = file.exists(files))
