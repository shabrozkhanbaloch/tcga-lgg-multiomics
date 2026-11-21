# =============================================================================
# Step 10: Compare MOFA+ and DIABLO
# =============================================================================
# What this script does:
#   Puts the results of Step 8 (MOFA+) and Step 9 (DIABLO) side by side.
#   No new model is trained here.
#
#   The two methods are not rivals. They answer different questions:
#
#                      MOFA+                      DIABLO
#     kind             unsupervised               supervised
#     sees the groups  no                         yes
#     looks for        the biggest differences    only the differences that
#                      between patients, of       separate the groups
#                      any cause
#     features         gives every feature a      keeps only a few
#                      weight
#     best output      variance explained per     list of marker features,
#                      layer                      prediction accuracy
#
#   This script asks three things:
#     1) Do the MOFA+ factors change with the group?
#     2) Are the MOFA+ factors and the DIABLO components the same axes?
#     3) Did both methods call the same genes and CpGs important?
#   And one more:
#     4) Which MOFA+ factors are NOT about the group? These are the things
#        only an unsupervised method can find.
#
# What you need before running:
#   - scripts/07_mofa.R finished    (mofa_factors.rds)
#   - scripts/08_diablo.R finished  (diablo.rds)
#
# What you get after running:
#   results/compare_factor_group.csv      test of every factor against group
#   results/compare_correlation.csv       factors against components
#   results/compare_feature_overlap.csv   shared top genes and CpGs
#   results/compare_other_factors.csv     factors that are not about the group
#   results/figures/working/compare_correlation.png   heatmap, factors x components
#   results/figures/working/compare_scatter.png       Factor 1 against component 1,
#                                             Factor 3 against component 2
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes a few seconds.
# =============================================================================

# Load the shared settings first.
source("scripts/00_config.R")

library(mixOmics)   # to read the chosen features from the DIABLO model
library(ggplot2)    # plots


# ---- Part 1: Read the results of both methods --------------------------------

mofa   <- readRDS("data/processed/mofa_factors.rds")   # from Step 8
diablo <- readRDS("data/processed/diablo.rds")         # from Step 9
meta   <- readRDS("data/processed/meta.rds")           # clinical table

# MOFA+ factor scores: patients x 10 factors.
Z_train <- mofa$Z_train
Z_test  <- mofa$Z_test

# DIABLO scores ("variates"): patients x 2 components, once per layer.
# We put the four columns next to each other and give them clear names.
bind_variates <- function(v) {
  out <- cbind(v$RNA[, 1:2], v$Methylation[, 1:2])
  colnames(out) <- c("RNA comp 1", "RNA comp 2", "Methylation comp 1", "Methylation comp 2")
  out
}
D_train <- bind_variates(diablo$variates_train)
D_test  <- bind_variates(diablo$variates_test)

# Check: same patients in the same order in both results.
# All four lines must say TRUE.
identical(rownames(Z_train), rownames(D_train))
identical(rownames(Z_test),  rownames(D_test))
identical(rownames(Z_train), rownames(diablo$model$X$RNA))
all(rownames(Z_train) %in% meta$sample)

# The clinical data of the training and of the test patients.
md_train <- meta[rownames(Z_train), ]
md_test  <- meta[rownames(Z_test), ]


# ---- Part 2: Check 1: do the MOFA+ factors change with the group? ------------

# The Kruskal-Wallis test asks: is a value higher or lower in some groups
# than in others? It works on ranks, so a few extreme patients cannot
# drive the result.
#   p value   small = the factor differs between the groups
#   r2        share of the factor that the group explains (0 to 1).
#             The p value says "is there a difference", r2 says "how big".
factor_group <- data.frame(
  factor = colnames(Z_train),
  kruskal_p = apply(Z_train, 2, function(z) kruskal.test(z ~ md_train$group)$p.value),
  r2_group  = apply(Z_train, 2, function(z) summary(lm(z ~ md_train$group))$r.squared)
)
factor_group$kruskal_p <- signif(factor_group$kruskal_p, 2)
factor_group$r2_group  <- round(factor_group$r2_group, 2)
rownames(factor_group) <- NULL

# Expect very small p values and r2 of 0.90 and 0.83 for Factor 1 and
# Factor 3. Some other factors also have a small p value, but their r2 is
# under 0.10: with 356 patients even a tiny difference gives a small p.
# That is why we look at r2 as well.
factor_group

# The two factors as box plots. Each box is one group.
boxplot(Z_train[, "Factor1"] ~ md_train$group,
        xlab = "", ylab = "Factor 1 score", main = "MOFA+ Factor 1 by group")
boxplot(Z_train[, "Factor3"] ~ md_train$group,
        xlab = "", ylab = "Factor 3 score", main = "MOFA+ Factor 3 by group")


# ---- Part 3: Check 2: are the axes of both methods the same? -----------------

# We correlate every MOFA+ factor with every DIABLO component, patient by
# patient. Correlation runs from -1 to +1.
#   close to +1 or -1 = the two axes order the patients the same way
#   close to 0        = they have nothing to do with each other
# The sign does not matter: an axis can point either way.

cor_train <- cor(Z_train, D_train)
cor_test  <- cor(Z_test,  D_test)

# Training patients.
# Expect Factor 1 to match component 1 (0.94 for RNA, 0.98 for
# methylation) and Factor 3 to match component 2 (0.92 and 0.94).
# All other factors stay below 0.4.
round(cor_train, 2)

# Test patients. Neither method used them for training, so this is the
# stronger evidence. Expect the same picture: 0.94 and 0.97 for the first
# pair, 0.88 and 0.94 for the second.
round(cor_test, 2)

# One long table with both, for the report.
cor_tab <- rbind(
  data.frame(set = "train", factor = rownames(cor_train), round(cor_train, 3), check.names = FALSE),
  data.frame(set = "test",  factor = rownames(cor_test),  round(cor_test, 3),  check.names = FALSE)
)
rownames(cor_tab) <- NULL

# Plot 1: the training correlations as a heatmap.
# Dark red or dark blue = strong link, white = no link.
heat_df <- as.data.frame(as.table(cor_train))
names(heat_df) <- c("factor", "component", "cor")
heat_df$factor <- factor(heat_df$factor, levels = rev(colnames(Z_train)))

p_heat <- ggplot(heat_df, aes(component, factor, fill = cor)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", cor)), size = 3.5) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       limits = c(-1, 1), name = "Correlation") +
  labs(title = "MOFA+ factors against DIABLO components",
       subtitle = "Training patients",
       x = "DIABLO component", y = "MOFA+ factor") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
p_heat

ggsave("results/figures/working/compare_correlation.png", p_heat, width = 7, height = 6, dpi = 300)

# Plot 2: the two matching pairs as scatter plots, training and test
# patients together. Each dot is a patient.
# For the DIABLO score we take the average of the RNA and the methylation
# score of that component.
scatter_df <- rbind(
  data.frame(pair   = "Factor 1 and component 1",
             mofa   = c(Z_train[, "Factor1"], Z_test[, "Factor1"]),
             diablo = c(rowMeans(D_train[, c(1, 3)]), rowMeans(D_test[, c(1, 3)])),
             group  = c(md_train$group, md_test$group),
             set    = rep(c("Training", "Test"), c(nrow(Z_train), nrow(Z_test)))),
  data.frame(pair   = "Factor 3 and component 2",
             mofa   = c(Z_train[, "Factor3"], Z_test[, "Factor3"]),
             diablo = c(rowMeans(D_train[, c(2, 4)]), rowMeans(D_test[, c(2, 4)])),
             group  = c(md_train$group, md_test$group),
             set    = rep(c("Training", "Test"), c(nrow(Z_train), nrow(Z_test))))
)
scatter_df$set <- factor(scatter_df$set, levels = c("Training", "Test"))

p_scatter <- ggplot(scatter_df, aes(mofa, diablo, color = group, shape = set)) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_shape_manual(values = c(Training = 16, Test = 2)) +
  facet_wrap(~ pair, scales = "free") +
  labs(title = "The same axes, found in two ways",
       x = "MOFA+ factor score (no labels used)",
       y = "DIABLO component score (labels used)",
       color = "Group", shape = "Set") +
  theme_bw()
p_scatter

ggsave("results/figures/working/compare_scatter.png", p_scatter, width = 11, height = 5, dpi = 300)


# ---- Part 4: Check 3: did both methods pick the same features? ---------------

# DIABLO kept a few features per component. MOFA+ gives every feature a
# weight. We take the 100 features with the largest MOFA+ weights and count
# how many of the DIABLO features are among them.
#
# What would chance give?
#   Each layer has 2,000 features. The MOFA+ top 100 is 5% of them. So a
#   random pick of 50 features would hit about 50 x 5% = 2.5 of them.

# This helper does the count for one layer, one factor and one component.
overlap <- function(block, k_factor, k_comp, n_top = 100) {
  diablo_feat <- selectVar(diablo$model, block = block, comp = k_comp)[[block]]$name
  w           <- mofa$W[[block]][, k_factor]
  mofa_top    <- names(sort(abs(w), decreasing = TRUE))[1:n_top]
  data.frame(
    layer            = block,
    mofa_factor      = k_factor,
    diablo_component = k_comp,
    diablo_features  = length(diablo_feat),
    in_mofa_top_100  = length(intersect(diablo_feat, mofa_top)),
    expected_by_chance = round(length(diablo_feat) * n_top / length(w), 1)
  )
}

# We compare the pairs that matched in Part 3:
# Factor 1 with component 1, and Factor 3 with component 2.
overlap_tab <- rbind(overlap("RNA", 1, 1), overlap("Methylation", 1, 1),
                     overlap("RNA", 3, 2), overlap("Methylation", 3, 2))

# Expect 50 of 50, 42 of 50, 25 of 25 and 50 of 50, against 1 to 3 by
# chance. Almost every feature DIABLO kept is in the MOFA+ top 100.
# A gene or CpG that both methods call important is a strong candidate.
overlap_tab

# The genes that both methods picked for the first pair (IDHwt or not).
gene_info <- readRDS("data/processed/rna_gene_info.rds")
both_c1 <- intersect(
  selectVar(diablo$model, block = "RNA", comp = 1)$RNA$name,
  names(sort(abs(mofa$W$RNA[, 1]), decreasing = TRUE))[1:100])
gene_info$gene_name[match(both_c1, gene_info$gene_id)]


# ---- Part 5: Which factors are NOT about the group? --------------------------

# DIABLO can only find what the labels describe. MOFA+ has no such limit.
# A factor that explains a lot but does not follow the group is something
# DIABLO could never show us. Here we look at what these factors follow
# instead.
#
#   variance explained   from Step 8 (%)
#   r2_group             share explained by the group (Part 2)
#   cor_age              correlation with age
#   grade_p              Wilcoxon test, grade 2 against grade 3
#   r2_grade_in_group    share explained by grade AFTER taking the group out
#
# Why "after taking the group out"? Grade and group are linked: most IDHwt
# tumors are grade 3. So a factor could follow grade only because it
# follows the group. We compare a model with group alone to a model with
# group and grade; the extra share is what grade adds on its own.

var_tab <- read.csv("results/mofa_variance_explained.csv")

has_grade <- !is.na(md_train$grade)   # one patient has no grade

other <- data.frame(
  factor      = colnames(Z_train),
  RNA         = var_tab$RNA,
  Methylation = var_tab$Methylation,
  r2_group    = factor_group$r2_group,
  cor_age     = round(apply(Z_train, 2, cor, y = md_train$age), 2),
  grade_p     = signif(apply(Z_train, 2, function(z)
                  wilcox.test(z ~ md_train$grade)$p.value), 2),
  r2_grade_in_group = round(apply(Z_train[has_grade, ], 2, function(z) {
                  g   <- md_train$group[has_grade]
                  gr  <- md_train$grade[has_grade]
                  summary(lm(z ~ g + gr))$r.squared - summary(lm(z ~ g))$r.squared
                }), 3)
)
rownames(other) <- NULL

# Look at the factors with r2_group under 0.10.
#   Factor 2  is the biggest: about 22% of the RNA layer, almost nothing
#             of methylation, and it is not the group.
#   Factor 6  follows the grade inside the groups (r2_grade_in_group
#             about 0.14) and goes down with age (about -0.26).
#   Factor 4  also follows the grade a little (about 0.08).
# Step 11 tests whether these factors are linked to survival, and Step 12
# looks at their genes.
other


# ---- Part 6: Save the results ------------------------------------------------

write.csv(factor_group, "results/compare_factor_group.csv",    row.names = FALSE)
write.csv(cor_tab,      "results/compare_correlation.csv",     row.names = FALSE)
write.csv(overlap_tab,  "results/compare_feature_overlap.csv", row.names = FALSE)
write.csv(other,        "results/compare_other_factors.csv",   row.names = FALSE)


# ---- Part 7: Final check -----------------------------------------------------

# All files must exist. Every line of the result should say TRUE.
files <- c("results/compare_factor_group.csv",
           "results/compare_correlation.csv",
           "results/compare_feature_overlap.csv",
           "results/compare_other_factors.csv",
           "results/figures/working/compare_correlation.png",
           "results/figures/working/compare_scatter.png")
data.frame(file = files, exists = file.exists(files))
