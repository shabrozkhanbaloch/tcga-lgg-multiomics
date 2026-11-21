# =============================================================================
# Step 9: DIABLO (predict the three groups from both layers together)
# =============================================================================
# What this script does:
#   1) tunes the model: how many genes and CpGs should it keep?
#   2) trains DIABLO on the TRAINING patients
#   3) shows the patients, the chosen genes and CpGs, and how the two
#      layers agree
#   4) tests the model on the TEST patients, which it has never seen
#   5) checks that a high accuracy is not caused by data leakage
#
# What is DIABLO?
#   MOFA+ (Step 8) looked for patterns without knowing the groups.
#   DIABLO is the opposite: we TELL it the group of every training patient.
#   It then looks for a small set of genes and CpGs that, together, tell
#   the three groups apart. Because it knows the answer during training,
#   it is called a supervised method.
#
#   DIABLO builds new axes called components. A component is a weighted sum
#   of a few chosen features. It is the same idea as a MOFA+ factor, but
#   built to separate the groups.
#
# What you need before running:
#   - scripts/05_clinical.R finished        (meta.rds)
#   - scripts/06_split_features.R finished  (split.rds)
#
# What you get after running:
#   data/processed/diablo.rds              the trained model and the scores
#                                          of the training and test patients
#   results/diablo_tuning.csv              the error of every setting tried
#   results/diablo_selected_features.csv   the chosen genes and CpGs
#   results/diablo_confusion_test.csv      true group against predicted group
#   results/diablo_performance.csv         accuracy and error rates
#   results/figures/working/diablo_samples.png     patients on the two components
#   results/figures/working/diablo_agreement.png   RNA against methylation, component 1
#   results/figures/working/diablo_loadings_c1.png chosen features of component 1
#   results/figures/working/diablo_loadings_c2.png chosen features of component 2
#   results/figures/working/diablo_circos.png      links between genes and CpGs
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about 1 to 2 minutes.
#   Part 2 (tuning) is the slow one. Run it on its own and wait for the ">".
# =============================================================================

# Load the shared settings first (use all 16 cores).
source("scripts/00_config.R")

library(mixOmics)   # DIABLO lives in this package


# ---- Part 1: Read the data and put it in the shape DIABLO wants --------------

split <- readRDS("data/processed/split.rds")   # made in Step 7
meta  <- readRDS("data/processed/meta.rds")    # clinical table

# In split.rds the rows are features and the columns are patients.
# DIABLO wants it the other way round: patients in rows. t() flips a matrix.
X_train <- lapply(split$train, t)
X_test  <- lapply(split$test,  t)

# The group of every patient. This is the label DIABLO learns to predict.
# meta has the patient ID as row name, so we can look patients up by ID.
Y_train <- meta[rownames(X_train$RNA), "group"]
Y_test  <- meta[rownames(X_test$RNA),  "group"]

# Check: expect 356 x 2,000 for training and 152 x 2,000 for test.
sapply(X_train, dim)
sapply(X_test, dim)

# Check: patients per group. Expect 116 / 174 / 66 and 50 / 74 / 28.
table(Y_train)
table(Y_test)

# The design matrix tells DIABLO how hard it should try to make the two
# layers agree with each other.
#   near 0  = focus on separating the groups
#   near 1  = focus on the link between RNA and methylation
# We use 0.1: the groups come first.
design <- matrix(0.1, 2, 2, dimnames = list(names(X_train), names(X_train)))
diag(design) <- 0
design

# How many components? Three groups need two components: one line cannot
# split three groups, two lines can.
ncomp <- 2


# ---- Part 2: Tuning: how many features to keep? (the slow part) --------------

# DIABLO is "sparse": it sets the weight of most features to zero and keeps
# only a few. keepX is the number of features kept per layer on each
# component. We do not know the best number, so we try several.
#
# How the best number is found (cross-validation):
#   The training patients are cut into 5 parts (folds). The model is built
#   on 4 parts and checked on the 5th, and this is done for every part in
#   turn. The whole thing is repeated 5 times with new cuts. The setting
#   with the lowest error wins.
#
#   Only training patients are used here. The test patients stay hidden.
#
# What "error" means here:
#   BER = balanced error rate: the error of each group, averaged. A big
#   group cannot hide a bad result in a small group.
#
# We try 10, 25 and 50 features per layer. That makes 9 combinations per
# component, each checked 25 times, on all 16 cores.

tune <- tune.block.splsda(
  X_train, Y_train,
  ncomp      = ncomp,
  design     = design,
  test.keepX = list(RNA = c(10, 25, 50), Methylation = c(10, 25, 50)),
  validation = "Mfold", folds = 5, nrepeat = 5,
  dist       = "centroids.dist",
  # seed makes the random cuts the same on every run. It must be given
  # here: set.seed() does not reach the 16 worker processes.
  seed       = 2026,
  BPPARAM    = BiocParallel::MulticoreParam(workers = n_cores)   # all cores
)

# The winner: features to keep per layer, for component 1 and component 2.
# Expect RNA 50 and 25, Methylation 50 and 50.
tune$choice.keepX

# The error (BER) of every combination that was tried. Rows are the
# combinations (RNA_Methylation), columns are the components.
# How to read it:
#   comp1  the error with component 1 alone. It is high (about 0.2 to 0.3),
#          because one component can only split off one group.
#   comp2  the error with both components. It is about 0.02 for every
#          combination. These groups are easy to tell apart, so the exact
#          number of features matters little.
round(tune$error.rate, 4)

tune_tab <- data.frame(keepX = rownames(tune$error.rate), round(tune$error.rate, 4))
rownames(tune_tab) <- NULL


# ---- Part 3: Train the final model -------------------------------------------

# Train DIABLO on all training patients with the winning numbers.
diablo <- block.splsda(X_train, Y_train,
                       ncomp  = ncomp,
                       keepX  = tune$choice.keepX,
                       design = design)

# Check: the number of features the model kept.
diablo$keepX

# The chosen features. selectVar() gives the names and the weights
# ("loadings") of the features kept on one component of one layer.
gene_info  <- readRDS("data/processed/rna_gene_info.rds")
probe_info <- readRDS("data/processed/met_probe_info.rds")

get_selected <- function(block, comp) {
  sv <- selectVar(diablo, block = block, comp = comp)[[block]]
  data.frame(
    block     = block,
    component = comp,
    feature   = sv$name,
    # For a gene: its gene name. For a CpG: the gene it sits in or next to.
    gene      = if (block == "RNA") gene_info$gene_name[match(sv$name, gene_info$gene_id)]
                else probe_info$gene[match(sv$name, probe_info$probe)],
    loading   = round(sv$value$value.var, 4)
  )
}

selected <- rbind(get_selected("RNA", 1), get_selected("Methylation", 1),
                  get_selected("RNA", 2), get_selected("Methylation", 2))

# Check: features per layer and component.
# Expect Methylation 50 and 50, RNA 50 and 25.
table(selected$block, selected$component)

# The chosen genes of component 1 and of component 2.
# Expect AQP5, RBP1, PINLYP, SH2D4A and EMP3 at the top of component 1.
# These are the same genes that led MOFA+ Factor 1 in Step 8.
# Expect TRIM67 and HS3ST1 at the top of component 2.
selected[selected$block == "RNA" & selected$component == 1, ]
selected[selected$block == "RNA" & selected$component == 2, ]


# ---- Part 4: Look at the model -----------------------------------------------

# For the plots we show gene names, not Ensembl IDs.
gene_names <- gene_info$gene_name[match(colnames(X_train$RNA), gene_info$gene_id)]
var_names  <- list(RNA = gene_names, Methylation = colnames(X_train$Methylation))

# Each plot is drawn twice: once on screen, and once into a file.
# png() opens a file, the plot goes into it, and dev.off() closes it.

# Plot 1: the patients on the two components, once per layer.
# Each dot is a patient. Expect three separate clouds in both panels:
# component 1 splits one group from the rest, component 2 splits the
# other two.
plotIndiv(diablo, legend = TRUE, ellipse = TRUE, ind.names = FALSE,
          title = "DIABLO: training patients")

png("results/figures/working/diablo_samples.png", width = 3000, height = 1500, res = 300)
plotIndiv(diablo, legend = TRUE, ellipse = TRUE, ind.names = FALSE,
          title = "DIABLO: training patients")
dev.off()

# Plot 2: do the two layers agree?
# It plots the RNA score of component 1 against the methylation score of
# component 1. The number in the corner is their correlation. Close to 1
# means: RNA and methylation tell the same story about these patients.
plotDiablo(diablo, ncomp = 1)

png("results/figures/working/diablo_agreement.png", width = 2000, height = 2000, res = 300)
plotDiablo(diablo, ncomp = 1)
dev.off()

# The same number for both components, without a plot.
# Expect about 0.96 and 0.89.
round(c(component_1 = cor(diablo$variates$RNA[, 1], diablo$variates$Methylation[, 1]),
        component_2 = cor(diablo$variates$RNA[, 2], diablo$variates$Methylation[, 2])), 3)

# Plot 3: the chosen features and their weights.
# The color of a bar shows the group in which that feature is highest.
# Expect: on component 1 most genes are highest in IDHwt, and all CpGs
# have a negative weight (less methylated in IDHwt).
plotLoadings(diablo, comp = 1, contrib = "max", method = "median",
             name.var = var_names, size.name = 0.6)

png("results/figures/working/diablo_loadings_c1.png", width = 3600, height = 2400, res = 300)
plotLoadings(diablo, comp = 1, contrib = "max", method = "median",
             name.var = var_names, size.name = 0.6)
dev.off()

png("results/figures/working/diablo_loadings_c2.png", width = 3600, height = 2400, res = 300)
plotLoadings(diablo, comp = 2, contrib = "max", method = "median",
             name.var = var_names, size.name = 0.6)
dev.off()

# Plot 4: the circos plot. It links genes and CpGs that go up and down
# together across patients. Only links with a correlation above 0.7
# (or below -0.7) are drawn.
circosPlot(diablo, cutoff = 0.7, var.names = var_names, size.variables = 0.5)

png("results/figures/working/diablo_circos.png", width = 2700, height = 2700, res = 300)
circosPlot(diablo, cutoff = 0.7, var.names = var_names, size.variables = 0.5)
dev.off()


# ---- Part 5: The honest test: predict the test patients ----------------------

# predict() gives the model the RNA and methylation of the test patients,
# but NOT their group. The model has to guess the group.
#
# We write stats::predict(), not just predict(). The MOFA2 package has its
# own function called predict(). If MOFA2 is still loaded from Step 8, R
# would pick that one and stop with "unused argument (newdata = X_test)".
# stats:: tells R exactly which one we mean.
pred <- stats::predict(diablo, newdata = X_test)

# Each layer makes its own guess. "WeightedVote" combines the two guesses;
# the layer that fits the groups better gets more say. We use the guess
# after both components (column 2).
pred_class <- factor(pred$WeightedVote$centroids.dist[, 2], levels = levels(Y_test))

# The confusion matrix: guessed group (rows) against true group (columns).
# Correct guesses are on the diagonal.
# Expect 50, 72 and 28 on the diagonal and one cell with 2 outside it:
# two IDHmut-non-codel patients are guessed as IDHmut-codel.
confusion <- table(Predicted = pred_class, Actual = Y_test)
confusion

# Accuracy: the share of test patients that were guessed correctly.
# Expect 0.987 (150 of 152).
accuracy <- mean(pred_class == Y_test)
round(accuracy, 3)

# Error per group, and their average (BER).
err_group <- 1 - diag(confusion) / colSums(confusion)
round(err_group, 3)
ber <- mean(err_group)
round(ber, 3)

# How good is each layer on its own?
# Expect RNA 0.954, Methylation 0.987, both 0.987.
acc_rna <- mean(pred$class$centroids.dist$RNA[, 2] == Y_test)
acc_met <- mean(pred$class$centroids.dist$Methylation[, 2] == Y_test)
round(c(RNA_only = acc_rna, Methylation_only = acc_met, both = accuracy), 3)

# Which test patients were guessed wrong?
wrong <- data.frame(patient   = rownames(X_test$RNA),
                    actual    = Y_test,
                    predicted = pred_class)[pred_class != Y_test, ]
wrong


# ---- Part 6: Is the result too good to be true? Leakage checks ---------------

# These groups are very clear in LGG, so a very high accuracy is expected.
# But a very high accuracy is also what data leakage looks like. So we
# check.

# Check 1: no patient is in both training and test (expect 0).
length(intersect(rownames(X_train$RNA), rownames(X_test$RNA)))

# Check 2: train on shuffled labels.
#   We mix up the groups of the training patients at random, so that the
#   labels mean nothing. Then we train and predict again. A sound pipeline
#   must now fail on the test set. If it still scored high, test
#   information would be leaking in somewhere.
#
#   What to expect: guessing "the biggest group" for everyone is right for
#   74 of 152 test patients, which is 0.49. So expect a value of about 0.5
#   or lower, far below the real accuracy. In the test run it was 0.26.
set.seed(2026)
Y_shuffled <- sample(Y_train)

diablo_shuffled <- block.splsda(X_train, Y_shuffled, ncomp = ncomp,
                                keepX = tune$choice.keepX, design = design)
pred_shuffled <- stats::predict(diablo_shuffled, newdata = X_test)

accuracy_shuffled <- mean(pred_shuffled$WeightedVote$centroids.dist[, 2] == Y_test)
round(accuracy_shuffled, 3)


# ---- Part 7: Save the results ------------------------------------------------

# The scores ("variates") of every patient on the two components, for each
# layer. Step 10 compares them with the MOFA+ factors.
saveRDS(list(model          = diablo,
             variates_train = diablo$variates[c("RNA", "Methylation")],
             variates_test  = pred$variates,
             pred_class     = pred_class,
             Y_train        = Y_train,
             Y_test         = Y_test),
        "data/processed/diablo.rds")

write.csv(tune_tab, "results/diablo_tuning.csv",            row.names = FALSE)
write.csv(selected, "results/diablo_selected_features.csv", row.names = FALSE)
write.csv(as.data.frame.matrix(confusion), "results/diablo_confusion_test.csv")

performance <- data.frame(
  measure = c("Test accuracy, both layers",
              "Test balanced error rate (BER)",
              "Test accuracy, RNA only",
              "Test accuracy, Methylation only",
              "Test accuracy with shuffled training labels",
              "Test patients",
              "Test patients guessed wrong"),
  value   = round(c(accuracy, ber, acc_rna, acc_met, accuracy_shuffled,
                    length(Y_test), sum(pred_class != Y_test)), 3)
)
write.csv(performance, "results/diablo_performance.csv", row.names = FALSE)
performance


# ---- Part 8: Final check -----------------------------------------------------

# All files must exist. Every line of the result should say TRUE.
files <- c("data/processed/diablo.rds",
           "results/diablo_tuning.csv",
           "results/diablo_selected_features.csv",
           "results/diablo_confusion_test.csv",
           "results/diablo_performance.csv",
           "results/figures/working/diablo_samples.png",
           "results/figures/working/diablo_agreement.png",
           "results/figures/working/diablo_loadings_c1.png",
           "results/figures/working/diablo_loadings_c2.png",
           "results/figures/working/diablo_circos.png")
data.frame(file = files, exists = file.exists(files))
