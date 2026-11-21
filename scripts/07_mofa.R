# =============================================================================
# Step 8: MOFA+ (patterns shared by RNA and methylation, without labels)
# =============================================================================
# What this script does:
#   1) trains a MOFA+ model with 10 factors on the TRAINING patients
#   2) shows how much of each layer every factor explains
#   3) checks which factors separate the IDH/codel groups
#   4) lists the genes and CpGs that build each factor
#   5) works out the factor scores of the TEST patients from the training
#      weights
#   6) checks that the main factors come back when the model starts from
#      other random numbers
#
# What is MOFA+?
#   Think of the marks of a class in 20 subjects. Behind the 20 marks there
#   are only a few hidden things: skill in maths, skill in language, effort.
#   MOFA+ looks for such hidden things. Here the "subjects" are 2,000 genes
#   and 2,000 CpGs, and the hidden things are called factors.
#
#   MOFA+ is unsupervised: it never sees the group or the survival of a
#   patient. Whatever it finds, it finds from the data alone.
#
# What you need before running:
#   - scripts/05_clinical.R finished        (meta.rds)
#   - scripts/06_split_features.R finished  (split.rds)
#
# What you get after running:
#   results/mofa_train.hdf5              the trained model (MOFA's own format)
#   data/processed/mofa_factors.rds      factor scores, training and test,
#                                        and the weights
#   results/mofa_variance_explained.csv  % of each layer explained per factor
#   results/mofa_factor_links.csv        how each factor is linked to group,
#                                        age and grade
#   results/mofa_top_weights.csv         top 20 genes and CpGs per factor
#   results/mofa_seed_check.csv          result of the check in Part 8
#   results/figures/working/mofa_variance.png        variance explained
#   results/figures/working/mofa_factors_group.png   factors 1 to 3, by group
#   results/figures/working/mofa_scatter_f1_f2.png   factor 1 against factor 2
#   results/figures/working/mofa_weights_rna_f1.png  top genes of factor 1
#   results/figures/working/mofa_weights_met_f1.png  top CpGs of factor 1
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about 2 to 4 minutes.
#   Part 2 ends with run_mofa(), the slow line. Run that line on its own and
#   wait until the ">" comes back.
#
#   MOFA+ does its math in Python. R starts Python by itself (through a
#   package called basilisk), so you do not have to install anything.
# =============================================================================

# Load the shared settings first (use all 16 cores).
source("scripts/00_config.R")

library(MOFA2)     # MOFA+
library(ggplot2)   # plots


# ---- Part 1: Read the data ---------------------------------------------------

split <- readRDS("data/processed/split.rds")   # made in Step 7
meta  <- readRDS("data/processed/meta.rds")    # clinical table

train <- split$train   # a list of two matrices: RNA and Methylation
test  <- split$test    # the same features, for the test patients

# Check: expect 2,000 x 356 in both layers. Rows are features, columns are
# patients. This is the shape MOFA+ wants.
sapply(train, dim)

# Check: both layers hold the same patients in the same order (expect TRUE).
identical(colnames(train$RNA), colnames(train$Methylation))


# ---- Part 2: Set up and train the model --------------------------------------

# create_mofa() wraps the two matrices into a MOFA object.
# In MOFA+ a data layer is called a "view".
mofa <- create_mofa(train)

# Data options. We leave them at the defaults.
#   scale_views = FALSE: do not rescale the layers. Step 7 already gave
#   every feature mean 0 and sd 1, so both layers are on the same scale.
data_opts <- get_default_data_options(mofa)
data_opts$scale_views

# Model options: the number of factors. The plan fixes it at 10.
model_opts <- get_default_model_options(mofa)
model_opts$num_factors <- 10

# Training options.
#   seed              fixes the random start, so the result can be repeated
#   convergence_mode  how strict MOFA+ is before it says "finished".
#                     "medium" is stricter than the default "fast" and still
#                     takes under a minute here.
train_opts <- get_default_training_options(mofa)
train_opts$seed <- 2026
train_opts$convergence_mode <- "medium"

mofa <- prepare_mofa(mofa,
                     data_options     = data_opts,
                     model_options    = model_opts,
                     training_options = train_opts)

# Train the model. Run this line on its own and wait for the ">".
# It prints a block of text from Python and ends with "Saved model in ...".
# The trained model is also written to a file, so it can be loaded again
# later with load_model("results/mofa_train.hdf5").
mofa <- run_mofa(mofa, outfile = "results/mofa_train.hdf5", use_basilisk = TRUE)

# Check: a short description of the model.
# Expect 2 views, 1 group, 356 samples and 10 factors.
mofa

# About the warning "Factor(s) 1, 2 are strongly correlated with the
# average expression of features":
#   You can ignore it here. MOFA+ warns when a factor follows the overall
#   level of a layer, because that is SOMETIMES a sign of bad normalization.
#   In glioma it is real biology: IDH-mutant tumors have more methylation
#   across the whole genome than IDH-wildtype tumors (this is called
#   G-CIMP). Factor 1 picks that up, as Part 5 will show.


# ---- Part 3: Add the clinical table to the model -----------------------------

# The model does not use the clinical data. We attach it only so that the
# plots can color the patients by group.
#
# MOFA+ already uses the column name "group" for its own purpose (it allows
# several patient sets in one model; we have one). So we rename our
# IDH/codel column to "idh_group".
md <- meta[match(samples_metadata(mofa)$sample, meta$sample), ]
names(md)[names(md) == "group"] <- "idh_group"
md$group <- samples_metadata(mofa)$group
samples_metadata(mofa) <- md

# Check: the patients per group in the model.
# Expect 116 / 174 / 66.
table(samples_metadata(mofa)$idh_group)


# ---- Part 4: How much does each factor explain? ------------------------------

# "Variance explained" (R-squared, in %) says how much of the differences
# between patients in one layer a factor accounts for.
#
# How to read it:
#   - A factor that explains a lot in BOTH layers is a shared factor. That
#     is what this project is looking for.
#   - A factor that explains something in one layer only is a pattern of
#     that layer alone.
#   - A factor that explains less than 1% in every layer is ignored.

r2 <- get_variance_explained(mofa)

# Total: how much of each layer do all 10 factors explain together (%)?
# Expect about 64 for RNA and 59 for Methylation.
round(r2$r2_total[[1]], 1)

# Per factor and layer (%).
var_tab <- as.data.frame(round(r2$r2_per_factor[[1]], 2))
var_tab <- data.frame(factor = rownames(var_tab), var_tab)

# A label for each factor, following the rules above.
in_rna <- var_tab$RNA >= 1
in_met <- var_tab$Methylation >= 1
var_tab$kind <- ifelse(in_rna & in_met, "shared",
                ifelse(in_rna, "RNA only",
                ifelse(in_met, "Methylation only", "ignore (< 1%)")))

# Expect:
#   Factor 1  RNA about 13%, Methylation about 49%   shared
#   Factor 2  RNA about 22%, Methylation under 1%    RNA only
#   Factor 3  RNA about 6%,  Methylation about 6%    shared
#   Factors 4 to 10 are smaller, and all but Factor 8 are RNA only.
# So two factors are shared by both layers: Factor 1 and Factor 3.
var_tab

# The same numbers as a picture. Darker = more variance explained.
p_var <- plot_variance_explained(mofa) +
  labs(title = "MOFA+: variance explained per factor and layer")
p_var

ggsave("results/figures/working/mofa_variance.png", p_var, width = 6, height = 6, dpi = 300)

# Check: are the factors independent of each other?
# The plot shows the correlation between every pair of factors. Expect
# pale colors outside the diagonal. Two strongly linked factors would mean
# the model used two factors for one pattern.
plot_factor_cor(mofa)


# ---- Part 5: Do the factors separate the groups? -----------------------------

# The factor scores: one row per patient, one column per factor.
# The score says where a patient stands on that factor.
Z_train <- get_factors(mofa)[[1]]

# Check: expect 356 x 10.
dim(Z_train)

# For every factor: how much of it is explained by the IDH/codel group,
# by age and by grade? (R-squared, from 0 = nothing to 1 = all.)
# Remember: the model never saw these. A high number here means the factor
# found that piece of biology on its own.
r2_by <- function(score, by) summary(lm(score ~ by))$r.squared
md <- samples_metadata(mofa)

links <- data.frame(
  factor      = colnames(Z_train),
  r2_group    = apply(Z_train, 2, r2_by, by = md$idh_group),
  r2_age      = apply(Z_train, 2, r2_by, by = md$age),
  r2_grade    = apply(Z_train, 2, r2_by, by = md$grade),
  r2_gender   = apply(Z_train, 2, r2_by, by = md$gender)
)
links[, -1] <- round(links[, -1], 2)
rownames(links) <- NULL

# Expect r2_group of about 0.90 for Factor 1 and 0.83 for Factor 3, and
# under 0.10 for all other factors. The two shared factors are the two
# that know the groups. No factor is linked to gender (all about 0).
links

# Plot: factors 1 to 3, one dot per patient, colored by group.
# Expect:
#   Factor 1  IDHwt sits high (around 4), both IDH-mutant groups sit low.
#             This factor is "IDH-mutant or not".
#   Factor 2  all three groups overlap. It is something other than the group.
#   Factor 3  IDHmut-codel sits high, IDHmut-non-codel sits low.
#             This factor is "codel or not".
p_fac <- plot_factor(mofa, factors = 1:3, color_by = "idh_group",
                     dodge = TRUE, add_violin = TRUE, dot_size = 1.5) +
  labs(title = "MOFA+ factors 1 to 3 by IDH/codel group", color = "Group", fill = "Group")
p_fac

ggsave("results/figures/working/mofa_factors_group.png", p_fac, width = 10, height = 5, dpi = 300)

# Plot: factor 1 against factor 2. Each dot is a patient.
# Expect the IDHwt patients as their own cloud on the right.
p_sc <- plot_factors(mofa, factors = c(1, 2), color_by = "idh_group", dot_size = 2) +
  labs(title = "MOFA+ factor 1 against factor 2", color = "Group", fill = "Group")
p_sc

ggsave("results/figures/working/mofa_scatter_f1_f2.png", p_sc, width = 8, height = 6, dpi = 300)


# ---- Part 6: Which genes and CpGs build each factor? -------------------------

# The weights: one row per feature, one column per factor, for each layer.
# A large positive or negative weight means the feature is important for
# that factor. The sign tells the direction:
#   positive weight = the feature is HIGH in patients with a high score
#   negative weight = the feature is LOW in patients with a high score
W <- get_weights(mofa)

# Check: expect 2,000 x 10 in both layers.
sapply(W, dim)

# Tables that turn IDs into names.
gene_info  <- readRDS("data/processed/rna_gene_info.rds")
probe_info <- readRDS("data/processed/met_probe_info.rds")

# This helper returns the n features with the largest weights (by absolute
# value) for one factor in one layer.
top_weights <- function(view, k, n = 20) {
  w   <- W[[view]][, k]
  top <- order(abs(w), decreasing = TRUE)[1:n]
  ids <- names(w)[top]
  data.frame(
    view    = view,
    factor  = colnames(W[[view]])[k],
    rank    = 1:n,
    feature = ids,
    # For a gene: its gene name. For a CpG: the gene it sits in or next to.
    gene    = if (view == "RNA") gene_info$gene_name[match(ids, gene_info$gene_id)]
              else probe_info$gene[match(ids, probe_info$probe)],
    weight  = round(w[top], 3)
  )
}

# Top 20 features of every factor in both layers, in one table.
top_tab <- do.call(rbind, lapply(names(W), function(v)
  do.call(rbind, lapply(1:ncol(W[[v]]), function(k) top_weights(v, k)))))
rownames(top_tab) <- NULL

# Look at factor 1.
# Expect genes such as AQP5, RBP1, EMP3 and PDPN with positive weights
# (high in IDHwt), and CpGs with negative weights only (less methylated in
# IDHwt). That is the G-CIMP pattern again.
top_tab[top_tab$factor == "Factor1" & top_tab$view == "RNA", ]
top_tab[top_tab$factor == "Factor1" & top_tab$view == "Methylation", ]

# The same as plots. For the RNA plot we show gene names, not Ensembl IDs.
# (features_names() changes the labels only, not the model.)
mofa_named <- mofa
features_names(mofa_named)$RNA <-
  make.unique(gene_info$gene_name[match(features_names(mofa)$RNA, gene_info$gene_id)])

p_w_rna <- plot_top_weights(mofa_named, view = "RNA", factor = 1, nfeatures = 20) +
  labs(title = "Factor 1: top 20 genes")
p_w_rna

p_w_met <- plot_top_weights(mofa, view = "Methylation", factor = 1, nfeatures = 20) +
  labs(title = "Factor 1: top 20 CpGs")
p_w_met

ggsave("results/figures/working/mofa_weights_rna_f1.png", p_w_rna, width = 7, height = 6, dpi = 300)
ggsave("results/figures/working/mofa_weights_met_f1.png", p_w_met, width = 7, height = 6, dpi = 300)


# ---- Part 7: Factor scores for the test patients -----------------------------

# MOFA+ has no function to score new patients. But the model is simple:
#
#   data  =  scores x weights  (+ noise)
#
# The weights are known from training. So for a new patient we look for the
# scores that fit that patient's data best, given those weights. This is a
# least-squares fit, and it has a direct formula:
#
#   Z = X' W (W'W)^-1
#
# The test patients were never used to learn the weights. They only get
# scored. That keeps the test set honest for Step 11 (survival).

# Stack the weights of both layers: 4,000 features x 10 factors.
W_all <- rbind(W$RNA, W$Methylation)

# This helper scores a set of patients.
#   x        a list with the RNA and the Methylation matrix
#   solve()  gives the inverse of a matrix
#   %*%      is matrix multiplication
project <- function(x) {
  X <- rbind(x$RNA, x$Methylation)[rownames(W_all), ]
  t(X) %*% W_all %*% solve(t(W_all) %*% W_all)
}

Z_test <- project(test)

# Check: expect 152 x 10.
dim(Z_test)

# Check: does the formula work? Score the TRAINING patients with it and
# compare with the scores MOFA+ itself gave them. Expect 0.98 or more for
# every factor.
Z_train_proj <- project(train)
round(diag(cor(Z_train, Z_train_proj)), 3)

# Check: do the factors separate the groups in the test set as well?
# Compare with the r2_group column of Part 5. Similar numbers mean the
# pattern is real and not something the model only memorized.
# Expect about 0.84 for Factor 1 and 0.83 for Factor 3 in the test set.
test_group <- meta[rownames(Z_test), "group"]
links$r2_group_test <- round(apply(Z_test, 2, r2_by, by = test_group), 2)
links[, c("factor", "r2_group", "r2_group_test")]


# ---- Part 8: Do the factors come back with another random start? -------------

# MOFA+ starts from random numbers. A real pattern should be found from
# any start. So we train the model two more times with other seeds and
# look for each of our factors in the new models.
#
# For every factor of our model we take the best matching factor of the
# new model and write down their correlation (0 = not found, 1 = the same).
# The sign does not matter: a factor can come back flipped.
#
# This part takes about 1 to 2 minutes. The two extra models are written to
# a temporary folder and are not kept.

fit_with_seed <- function(seed) {
  m <- create_mofa(train)
  o <- get_default_training_options(m)
  o$seed <- seed
  o$convergence_mode <- "medium"
  m <- prepare_mofa(m, model_options = model_opts, training_options = o)
  m <- run_mofa(m, outfile = tempfile(fileext = ".hdf5"), use_basilisk = TRUE)
  get_factors(m)[[1]]
}

Z_a <- fit_with_seed(1)
Z_b <- fit_with_seed(2)

best_match <- function(Z_other) apply(abs(cor(Z_train, Z_other)), 1, max)

seed_check <- data.frame(
  factor      = colnames(Z_train),
  RNA         = var_tab$RNA,           # variance explained, from Part 4
  Methylation = var_tab$Methylation,
  seed_1      = round(best_match(Z_a), 2),
  seed_2      = round(best_match(Z_b), 2)
)
rownames(seed_check) <- NULL

# Expect 1 (or very close to 1) for all ten factors: the model finds the
# same factors from every start. A factor with a low value here would not
# be stable and should not be interpreted.
seed_check


# ---- Part 9: Save the results ------------------------------------------------

# Factor scores and weights in one file, for Steps 10, 11 and 12.
saveRDS(list(Z_train = Z_train,
             Z_test  = Z_test,
             W       = W),
        "data/processed/mofa_factors.rds")

write.csv(var_tab,    "results/mofa_variance_explained.csv", row.names = FALSE)
write.csv(links,      "results/mofa_factor_links.csv",       row.names = FALSE)
write.csv(top_tab,    "results/mofa_top_weights.csv",        row.names = FALSE)
write.csv(seed_check, "results/mofa_seed_check.csv",         row.names = FALSE)


# ---- Part 10: Final check ----------------------------------------------------

# All files must exist. Every line of the result should say TRUE.
files <- c("results/mofa_train.hdf5",
           "data/processed/mofa_factors.rds",
           "results/mofa_variance_explained.csv",
           "results/mofa_factor_links.csv",
           "results/mofa_top_weights.csv",
           "results/mofa_seed_check.csv",
           "results/figures/working/mofa_variance.png",
           "results/figures/working/mofa_factors_group.png",
           "results/figures/working/mofa_scatter_f1_f2.png",
           "results/figures/working/mofa_weights_rna_f1.png",
           "results/figures/working/mofa_weights_met_f1.png")
data.frame(file = files, exists = file.exists(files))
