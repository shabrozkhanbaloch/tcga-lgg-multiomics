# =============================================================================
# Step 7: Train/test split and top 2,000 features
# =============================================================================
# What this script does:
#   1) keeps the 508 final patients in all three tables
#   2) splits them into 70% training and 30% test, balanced by group
#   3) picks the 2,000 most variable genes and the 2,000 most variable CpGs,
#      using the TRAINING patients only (genes on chrX and chrY are left out)
#   4) scales every feature, using the mean and sd of the TRAINING patients
#
# The key rule of this step:
#   The test patients must stay hidden. Nothing about them may be used to
#   choose features or to scale the data. If test information reaches the
#   training side, the test result looks better than it really is. This
#   mistake is called data leakage.
#
# What you need before running:
#   - scripts/02_match_samples.R finished   (rna_matched.rds)
#   - scripts/03_preprocess_rna.R finished  (rna_vst.rds)
#   - scripts/04_preprocess_met.R finished  (met_m.rds)
#   - scripts/05_clinical.R finished        (meta.rds)
#
# What you get after running:
#   data/processed/split.rds      training and test data, ready for the models
#   results/split_summary.csv     patients per group in training and test
#   results/selected_genes.csv    the 2,000 genes that were picked
#   results/selected_cpgs.csv     the 2,000 CpGs that were picked
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about 15 seconds.
#   Run Part 2 in one go, from set.seed() to the end of the part. The seed
#   only gives the same split if the lines after it run in the same order.
# =============================================================================

# Load the shared settings first (use all 16 cores).
source("scripts/00_config.R")

library(SummarizedExperiment)   # to read the chromosome of each gene
library(matrixStats)            # fast row statistics for big matrices


# ---- Part 1: Read the data and keep the 508 final patients -------------------

rna_vst <- readRDS("data/processed/rna_vst.rds")   # genes x patients
met_m   <- readRDS("data/processed/met_m.rds")     # CpGs x patients
meta    <- readRDS("data/processed/meta.rds")      # one row per patient

# The matrices still hold 515 patients. The clinical table holds the 508
# patients that have a group and a survival time. Keep those 508, in the
# order of the clinical table, in both matrices.
rna_vst <- rna_vst[, meta$sample]
met_m   <- met_m[, meta$sample]

# Check: expect 16,587 x 508 and 399,449 x 508.
dim(rna_vst)
dim(met_m)

# Check: all three now hold the same patients in the same order.
# Both lines must say TRUE.
identical(colnames(rna_vst), meta$sample)
identical(colnames(met_m),   meta$sample)


# ---- Part 2: Stratified 70/30 split ------------------------------------------

# Why split at all?
#   A model always looks good on the data it was built on, because it has
#   partly memorized that data. The honest test is on patients the model
#   has never seen.
#
# Why "stratified"?
#   Stratified means: split each group on its own, so that training and test
#   both get the same mix of groups. Without this, the smallest group
#   (IDHwt) could by bad luck end up almost entirely on one side.
#
# Why a seed?
#   sample() picks patients at random. set.seed() fixes the random numbers,
#   so the same seed always gives the same split. Anyone can repeat it.

set.seed(2026)

# split(meta$sample, meta$group) makes three lists of patients, one per group.
# For each group, sample() picks 70% of its patients for training.
train_id <- unlist(lapply(
  split(meta$sample, meta$group),
  function(x) sample(x, round(0.7 * length(x)))
))

# Put the training patients back in the order of the clinical table.
train_id <- meta$sample[meta$sample %in% train_id]

# Everyone who is not in training is in the test set.
test_id <- meta$sample[!meta$sample %in% train_id]

# Check: expect 356 training and 152 test patients.
length(train_id)
length(test_id)

# Check: no patient is on both sides (expect 0).
length(intersect(train_id, test_id))

# Check: patients per group on each side.
# Expect training 116 / 174 / 66 and test 50 / 74 / 28.
meta$set <- ifelse(meta$sample %in% train_id, "train", "test")
split_summary <- as.data.frame.matrix(table(meta$group, meta$set))[, c("train", "test")]
split_summary

# Check: share of each group inside training and inside test (in %).
# The two columns should be almost the same. That is what stratified means.
round(100 * prop.table(table(meta$group, meta$set), margin = 2), 1)


# ---- Part 3: Leave out genes on chrX and chrY --------------------------------

# Why: genes on the sex chromosomes differ between men and women for
# natural reasons. Genes on chrY are only expressed in men, so they vary a
# lot between patients and would be picked as "most variable". The model
# would then learn the sex of the patient, not the tumor biology.
#
# Step 5 already removed the chrX and chrY probes from the methylation data
# for the same reason. Here we apply the same rule to RNA, so that both
# layers are treated the same way.
#
# Note: we only leave these genes out of the feature selection. The full
# RNA matrix on disk keeps them, because the pathway analysis in Step 12
# needs all genes.

# The chromosome of each gene is stored in the matched RNA object.
rna_se   <- readRDS("data/processed/rna_matched.rds")
gene_chr <- as.character(seqnames(rowRanges(rna_se)))
names(gene_chr) <- rownames(rna_se)
rm(rna_se)   # free the memory, we only needed the chromosomes

# Look up the chromosome of every gene in our matrix.
gene_chr   <- gene_chr[rownames(rna_vst)]
on_sex_chr <- gene_chr %in% c("chrX", "chrY")

# Check: expect 615 genes on chrX and 12 on chrY.
table(gene_chr)[c("chrX", "chrY")]

# The genes that can be picked as model features.
rna_auto <- rna_vst[!on_sex_chr, ]

# Check: expect 15,960 genes.
nrow(rna_auto)


# ---- Part 4: Pick the top 2,000 features from the training patients ----------

# Why the most variable features?
#   A feature that is the same in every patient cannot tell patients apart.
#   Fewer features also means a faster model and less noise.
#
# Why 2,000 from each layer?
#   Taking the same number from RNA and from methylation stops one layer
#   from dominating the model just because it has more features.
#
# Why from training only?
#   If we used all patients here, the test patients would help to choose
#   the features. That is data leakage.

# This helper returns the names of the n features with the largest variance.
#   mat[, train_id]   use the training patients only
#   rowVars()         variance of each row (each feature); fast, from matrixStats
#   order(..., decreasing = TRUE)   positions from largest to smallest
top_var <- function(mat, n = 2000) {
  v <- rowVars(mat[, train_id])
  rownames(mat)[order(v, decreasing = TRUE)[1:n]]
}

rna_feat <- top_var(rna_auto)   # RNA: without chrX and chrY genes
met_feat <- top_var(met_m)      # methylation: chrX and chrY already removed

# Check: expect 2,000 and 2,000.
length(rna_feat)
length(met_feat)

# Check: the first few names. Genes are Ensembl IDs, CpGs start with "cg".
head(rna_feat, 3)
head(met_feat, 3)

# Check: none of the picked genes is on chrX or chrY (expect 0).
sum(gene_chr[rna_feat] %in% c("chrX", "chrY"))


# ---- Part 5: Scale the features with the training mean and sd ----------------

# Why scale?
#   RNA values run from about 5 to 23 and M-values from about -8 to 8.
#   After scaling, every feature has mean 0 and sd 1 in the training set,
#   so every feature gets the same weight in the model.
#     scaled value = (value - mean) / sd
#
# Why with the training mean and sd?
#   The same reason again: the test patients must not influence anything.
#   We learn the mean and sd from training, then apply those same numbers
#   to the test patients.

scale_by_train <- function(mat, feat) {
  mu <- rowMeans(mat[feat, train_id])   # mean of each feature, training only
  s  <- rowSds(mat[feat, train_id])     # sd of each feature, training only
  list(train = (mat[feat, train_id] - mu) / s,
       test  = (mat[feat, test_id]  - mu) / s)
}

rna_s <- scale_by_train(rna_vst, rna_feat)
met_s <- scale_by_train(met_m,   met_feat)

# Collect the two layers. Rows are features, columns are patients.
train <- list(RNA = rna_s$train, Methylation = met_s$train)
test  <- list(RNA = rna_s$test,  Methylation = met_s$test)

# Check: sizes. Expect 2,000 x 356 for training and 2,000 x 152 for test,
# in both layers.
sapply(train, dim)
sapply(test, dim)

# Check: in training, every feature has mean 0 and sd 1.
# Expect a range of about 0 to 0 for the means, and 1 to 1 for the sds.
range(rowMeans(train$RNA))
range(rowSds(train$RNA))
range(rowMeans(train$Methylation))
range(rowSds(train$Methylation))

# Check: in test, the means are close to 0 but NOT exactly 0, and the sds
# are close to 1 but not exactly 1. That is correct: the test set was
# scaled with numbers from training, not with its own.
summary(rowMeans(test$RNA))
summary(rowSds(test$RNA))


# ---- Part 6: Save the results ------------------------------------------------

# Everything the models need, in one file.
saveRDS(list(train    = train,
             test     = test,
             train_id = train_id,
             test_id  = test_id,
             rna_feat = rna_feat,
             met_feat = met_feat),
        "data/processed/split.rds")

# The split summary, with the group as its own column.
write.csv(data.frame(group = rownames(split_summary), split_summary),
          "results/split_summary.csv", row.names = FALSE)

# The picked genes, with their gene names and chromosomes.
gene_info <- readRDS("data/processed/rna_gene_info.rds")
write.csv(data.frame(gene_id   = rna_feat,
                     gene_name = gene_info$gene_name[match(rna_feat, gene_info$gene_id)],
                     chr       = unname(gene_chr[rna_feat])),
          "results/selected_genes.csv", row.names = FALSE)

# The picked CpGs, with their chromosome, position and gene.
probe_info <- readRDS("data/processed/met_probe_info.rds")
write.csv(probe_info[match(met_feat, probe_info$probe), ],
          "results/selected_cpgs.csv", row.names = FALSE)

# An honest note for the report (Limitations section):
#   VST (Step 4) and KNN imputation (Step 5) were run on all patients,
#   before this split. So a little test information did reach those two
#   steps. The effect is small, but it must be written down.


# ---- Part 7: Final check -----------------------------------------------------

# All four files must exist. Every line of the result should say TRUE.
files <- c("data/processed/split.rds",
           "results/split_summary.csv",
           "results/selected_genes.csv",
           "results/selected_cpgs.csv")
data.frame(file = files, exists = file.exists(files))
