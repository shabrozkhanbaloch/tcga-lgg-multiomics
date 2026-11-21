# =============================================================================
# Step 12: Pathway analysis (what biology is behind the factors?)
# =============================================================================
# What this script does:
#   A factor is a list of weights. That is hard to read. This script turns
#   the important factors into sentences about biology:
#     1) RNA: which pathways go up or down with each factor? (GSEA)
#     2) RNA: are the genes of some chromosome arm lower? (for the codel
#        factor, where two chromosome arms are lost)
#     3) Methylation: which direction do the CpGs go, and which kinds of
#        genes do the top CpGs belong to? (gometh)
#
# The factors we explain, and why (from Steps 8 to 11):
#   Factor 1   shared by both layers; IDH-wildtype or not; linked to survival
#   Factor 3   shared by both layers; codel or not
#   Factor 6   not about the group; linked to better survival
#   Factor 2   the biggest factor that is not about the group (RNA only)
#
# Words:
#   pathway    a group of genes that work together on one job, for example
#              cell division.
#   gene set   a ready-made list of genes. A pathway is stored as a gene set.
#   MSigDB     the best known database of gene sets.
#   Hallmark   50 clean, well-defined gene sets from MSigDB. A good start.
#   GSEA       gene set enrichment analysis. All genes are put in one long
#              ranked list. GSEA asks: do the genes of a set pile up at the
#              top or at the bottom of that list?
#   NES        normalized enrichment score, the result of GSEA.
#                positive = the genes of the set go UP with the factor
#                negative = the genes of the set go DOWN with the factor
#   padj       the p value after correcting for the many gene sets tested.
#              Below 0.05 we call a gene set "found".
#   GO         Gene Ontology: a large dictionary of gene functions.
#
# What you need before running:
#   - scripts/03_preprocess_rna.R finished  (rna_vst.rds, rna_gene_info.rds)
#   - scripts/04_preprocess_met.R finished  (met_m.rds)
#   - scripts/07_mofa.R finished            (mofa_factors.rds)
#   - internet, the first time (the gene sets are downloaded once)
#
# What you get after running:
#   results/pathways_gsea_hallmark.csv    Hallmark result, four factors
#   results/pathways_gsea_position.csv    chromosome band result, Factor 3
#   results/pathways_met_direction.csv    direction of the CpGs per factor
#   results/pathways_gometh.csv           GO result for the top CpGs
#   results/figures/working/pathways_gsea_hallmark.png   top pathways per factor
#   results/figures/working/pathways_position_f3.png     chromosome bands, Factor 3
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about 3 minutes.
#   Part 5 (gometh) is the slow one, about 30 seconds per factor.
# =============================================================================

# Load the shared settings first (use all 16 cores).
source("scripts/00_config.R")

library(fgsea)       # fast GSEA
library(msigdbr)     # the MSigDB gene sets
library(missMethyl)  # gometh: pathway test made for methylation chips
library(ggplot2)     # plots


# ---- Part 1: Read the data ---------------------------------------------------

rna_vst   <- readRDS("data/processed/rna_vst.rds")         # ALL 16,587 genes
met_m     <- readRDS("data/processed/met_m.rds")           # ALL 399,449 CpGs
mofa      <- readRDS("data/processed/mofa_factors.rds")    # factors and weights
gene_info <- readRDS("data/processed/rna_gene_info.rds")   # gene ID to gene name

# The factor scores of the training patients. We use the training patients
# only, so that the test set stays untouched here too.
Z        <- mofa$Z_train
train_id <- rownames(Z)

# Why ALL genes, and not the 2,000 genes of the model?
#   GSEA needs the full ranked list. A pathway has 100 to 200 genes. If we
#   gave it only our 2,000 model genes, most genes of most pathways would
#   be missing and the result would be weak.

# Check: expect 16,587 genes, 399,449 CpGs and 356 training patients.
nrow(rna_vst)
nrow(met_m)
length(train_id)


# ---- Part 2: Rank all genes by their link with each factor -------------------

# For every gene we compute its correlation with the factor score across
# the 356 training patients.
#   close to +1 = the gene is high in patients with a high factor score
#   close to -1 = the gene is low in patients with a high factor score
#
# cor() does this for all genes and all 10 factors at once. It wants
# patients in rows, so we flip the matrix with t().
gene_cor <- cor(t(rna_vst[, train_id]), Z)

# The gene sets use gene names (like EGFR), not Ensembl IDs, so we rename
# the rows. Two genes share a name with another gene; we keep the first.
rownames(gene_cor) <- gene_info$gene_name[match(rownames(gene_cor), gene_info$gene_id)]
gene_cor <- gene_cor[!duplicated(rownames(gene_cor)), ]

# Check: expect 16,585 genes and 10 factors.
dim(gene_cor)

# Check: the genes at the two ends of the Factor 1 list.
head(sort(gene_cor[, "Factor1"], decreasing = TRUE), 5)
head(sort(gene_cor[, "Factor1"]), 5)


# ---- Part 3: GSEA with the Hallmark gene sets --------------------------------

# Get the 50 Hallmark gene sets. The first time, msigdbr downloads them
# (a few seconds). split() turns the long table into a list: one entry per
# gene set, holding its gene names.
hall      <- msigdbr(species = "Homo sapiens", collection = "H")
hall_sets <- split(hall$gene_symbol, hall$gs_name)

# Check: expect 50 gene sets.
length(hall_sets)

# This helper runs GSEA for one factor.
#   stats   the ranked list: all genes, sorted by their correlation
#   eps = 0 lets fgsea compute very small p values exactly
#   set.seed() makes the result the same on every run (GSEA uses random
#   shuffles), and nproc = 1 keeps those random numbers in one process.
run_gsea <- function(k, sets, min_size = 15) {
  ranks <- sort(gene_cor[, k], decreasing = TRUE)
  set.seed(2026)
  res <- fgsea(pathways = sets, stats = ranks, minSize = min_size, eps = 0, nproc = 1)
  res <- res[order(res$padj), ]
  data.frame(factor = k, pathway = res$pathway, NES = round(res$NES, 2),
             padj = signif(res$padj, 2), size = res$size)
}

explain <- c("Factor1", "Factor3", "Factor6", "Factor2")
gsea_hall <- do.call(rbind, lapply(explain, run_gsea, sets = hall_sets))

# Shorter names for reading: drop "HALLMARK_" from the front.
gsea_hall$pathway <- sub("^HALLMARK_", "", gsea_hall$pathway)

# How many of the 50 gene sets are found (padj below 0.05) per factor?
# Expect Factor 1: 31, Factor 3: 11, Factor 6: 28, Factor 2: 26.
table(gsea_hall$factor[gsea_hall$padj < 0.05])[explain]

# Factor 1 (high = IDH-wildtype).
# Expect positive NES for immune and inflammation sets (INTERFERON_GAMMA_
# RESPONSE, INFLAMMATORY_RESPONSE, TNFA_SIGNALING_VIA_NFKB) and for
# EPITHELIAL_MESENCHYMAL_TRANSITION. In words: IDH-wildtype tumors show
# more inflammation and a more invasive, mesenchymal-like state.
head(gsea_hall[gsea_hall$factor == "Factor1", ], 10)

# Factor 3 (high = codel).
# Expect fewer and weaker sets here, mostly immune sets with negative NES.
# The real story of this factor is in Part 4.
head(gsea_hall[gsea_hall$factor == "Factor3", ], 10)

# Factor 6 (high = better survival, not about the group).
# Expect E2F_TARGETS and G2M_CHECKPOINT at the top with strongly negative
# NES (about -3.6). Both are cell division sets. In words: a high Factor 6
# score means a tumor that divides LESS. That fits its link with better
# survival in Step 11, and it explains why it follows the grade.
head(gsea_hall[gsea_hall$factor == "Factor6", ], 10)

# Factor 2 (RNA only, not about the group).
# Expect immune sets and cell division sets, all with negative NES.
head(gsea_hall[gsea_hall$factor == "Factor2", ], 10)

# Plot: the 8 strongest gene sets of each factor.
# Bars to the right (red) go up with the factor, bars to the left (blue)
# go down.
top_hall <- do.call(rbind, lapply(explain, function(k)
  head(gsea_hall[gsea_hall$factor == k & gsea_hall$padj < 0.05, ], 8)))
top_hall$factor <- factor(top_hall$factor, levels = explain)
# A separate label per factor, so that each panel has its own order.
top_hall$label  <- paste(top_hall$pathway, top_hall$factor, sep = "___")
top_hall$label  <- reorder(top_hall$label, top_hall$NES)

p_hall <- ggplot(top_hall, aes(NES, label, fill = NES > 0)) +
  geom_col() +
  geom_vline(xintercept = 0) +
  scale_fill_manual(values = c("TRUE" = "#b2182b", "FALSE" = "#2166ac"),
                    labels = c("TRUE" = "up with the factor", "FALSE" = "down with the factor"),
                    name = NULL) +
  scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
  facet_wrap(~ factor, scales = "free_y") +
  labs(title = "Hallmark gene sets linked to the MOFA+ factors",
       subtitle = "GSEA on all 16,585 genes, training patients. All bars have padj below 0.05",
       x = "Normalized enrichment score (NES)", y = NULL) +
  theme_bw() +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
p_hall

ggsave("results/figures/working/pathways_gsea_hallmark.png", p_hall, width = 12, height = 7, dpi = 300)


# ---- Part 4: Factor 3 and the chromosome arms 1p and 19q ---------------------

# "Codel" means: the tumor has lost one copy of the short arm of
# chromosome 1 (written 1p) and of the long arm of chromosome 19 (19q).
# With one copy missing, the genes on those arms should be expressed less.
#
# So here is a strong test of Factor 3. MOFA+ never saw the group, and it
# never saw where a gene sits in the genome. If Factor 3 is really the
# codel factor, the genes on 1p and 19q should go DOWN with it.
#
# MSigDB has gene sets for this: the "C1" collection holds one gene set per
# chromosome band (for example chr1p36 = band 36 on the short arm of
# chromosome 1). We run the same GSEA with these sets.
c1       <- msigdbr(species = "Homo sapiens", collection = "C1")
pos_sets <- split(c1$gene_symbol, c1$gs_name)

gsea_pos <- run_gsea("Factor3", pos_sets)

# Mark the bands that lie on 1p or 19q.
gsea_pos$arm <- ifelse(grepl("^chr1p", gsea_pos$pathway), "1p",
                ifelse(grepl("^chr19q", gsea_pos$pathway), "19q", "other"))

# Expect the top of the list to be chr19q13 and chr1p36, chr1p34, chr1p13,
# chr1p35 ..., all with strongly negative NES (about -3).
head(gsea_pos, 12)

# Count: of the bands that are found (padj below 0.05), how many go down,
# per arm? Expect all 9 bands on 1p and the 1 band on 19q to go down,
# while most other bands (26 of 29) go up.
found <- gsea_pos[gsea_pos$padj < 0.05, ]
table(arm = found$arm, direction = ifelse(found$NES < 0, "down", "up"))

# Plot: the 20 strongest bands. 1p and 19q are colored.
top_pos <- head(gsea_pos, 20)
top_pos$pathway <- reorder(top_pos$pathway, top_pos$NES)

p_pos <- ggplot(top_pos, aes(NES, pathway, fill = arm)) +
  geom_col() +
  geom_vline(xintercept = 0) +
  scale_fill_manual(values = c("1p" = "#1b7837", "19q" = "#762a83", "other" = "grey70"),
                    name = "Chromosome arm") +
  labs(title = "Factor 3: genes on 1p and 19q go down",
       subtitle = "GSEA with chromosome band gene sets. MOFA+ did not know the groups or the gene positions",
       x = "Normalized enrichment score (NES)", y = "Chromosome band") +
  theme_bw()
p_pos

ggsave("results/figures/working/pathways_position_f3.png", p_pos, width = 8, height = 6, dpi = 300)


# ---- Part 5: Methylation (the slow part, about 90 seconds) -------------------

# 5a) Which direction do the CpGs go?
#
# What we expect for Factor 1: IDH-mutant tumors gain methylation at
# thousands of CpGs (this is called G-CIMP). A high Factor 1 score means
# IDH-wildtype, so the CpGs should go DOWN with Factor 1: negative weights.
#
# We count, for each factor, the CpGs of the model with a clear weight
# (in the top 500 by size), and how many of them are negative.
W_met   <- mofa$W$Methylation
met_fac <- c("Factor1", "Factor3", "Factor6")

top_cpgs <- lapply(met_fac, function(k)
  names(sort(abs(W_met[, k]), decreasing = TRUE))[1:500])
names(top_cpgs) <- met_fac

met_direction <- data.frame(
  factor          = met_fac,
  top_cpgs        = 500,
  negative_weight = sapply(met_fac, function(k) sum(W_met[top_cpgs[[k]], k] < 0)),
  positive_weight = sapply(met_fac, function(k) sum(W_met[top_cpgs[[k]], k] > 0))
)
rownames(met_direction) <- NULL

# Expect Factor 1: all 500 negative. That is G-CIMP, seen from the
# IDH-wildtype side. Factor 3 and Factor 6 are mixed (161 and 367
# negative).
met_direction

# 5b) Which kinds of genes do the top CpGs belong to? (gometh)
#
# Why gometh and not a normal enrichment test?
#   Some genes have 5 probes on the chip and others have 200. A gene with
#   many probes is more likely to be hit by chance, so a normal test calls
#   those big genes important for the wrong reason. gometh takes the number
#   of probes per gene into account.
#
#   sig.cpg   the top 500 CpGs of the factor
#   all.cpg   the background: every CpG that could have been picked. The
#             enrichment is measured against this.
#
# Each call takes about 30 seconds and prints a few messages.
run_gometh <- function(k) {
  go <- gometh(sig.cpg = top_cpgs[[k]], all.cpg = rownames(met_m),
               collection = "GO", array.type = "450K")
  go <- go[order(go$P.DE), ]
  data.frame(factor = k, go_id = rownames(go), ontology = go$ONTOLOGY, term = go$TERM,
             genes_in_term = go$N, genes_hit = go$DE,
             p = signif(go$P.DE, 3), FDR = signif(go$FDR, 3))
}

go_list <- lapply(met_fac, run_gometh)
names(go_list) <- met_fac

# How many GO terms are found (FDR below 0.05) per factor?
# Expect Factor 1: 0, Factor 3: 3, Factor 6: 0.
sapply(go_list, function(g) sum(g$FDR < 0.05))

# The top terms of each factor.
# Expect development terms for Factor 3 (animal organ morphogenesis,
# gastrulation, embryonic morphogenesis). For Factor 1 and Factor 6
# nothing passes the FDR.
#
# How to read this honestly:
#   The methylation layer gives a clear DIRECTION (5a) but no clear
#   PATHWAY. That is a common result for methylation. For Factor 1 it even
#   makes sense: G-CIMP hits CpGs all over the genome, not the genes of
#   one pathway, so no single GO term stands out. Do not hide this in the
#   report. Write it down as it is.
lapply(go_list, head, 8)

# Keep the 20 best terms per factor for the report.
gometh_tab <- do.call(rbind, lapply(go_list, head, 20))
rownames(gometh_tab) <- NULL


# ---- Part 6: Save the results ------------------------------------------------

write.csv(gsea_hall,     "results/pathways_gsea_hallmark.csv", row.names = FALSE)
write.csv(gsea_pos,      "results/pathways_gsea_position.csv", row.names = FALSE)
write.csv(met_direction, "results/pathways_met_direction.csv", row.names = FALSE)
write.csv(gometh_tab,    "results/pathways_gometh.csv",        row.names = FALSE)

# The summary of this step, as sentences for the report:
#
#   Factor 1 explains 13% of the RNA layer and 49% of the methylation
#   layer. It is high in IDH-wildtype tumors. It goes up with inflammation
#   and mesenchymal gene sets and down with methylation at all of its top
#   500 CpGs (G-CIMP). Patients with a high score have about twice the
#   risk of death, but not beyond what the IDH/codel group already tells.
#
#   Factor 3 explains 6% of each layer. It is high in codel tumors. Genes
#   on chromosome arms 1p and 19q go down with it, which is the codeletion
#   itself, seen in the RNA.
#
#   Factor 6 explains 5% of the RNA layer. It is not about the group. It
#   goes down with cell division gene sets (E2F targets, G2M checkpoint).
#   Patients with a high score, whose tumors divide less, have about half
#   the risk of death, also after age, grade and group are taken into
#   account.
#
# One thing differs from what the plan expected: the plan expected the
# cell division sets on the IDH-wildtype side (Factor 1). In this data,
# cell division is its own factor (Factor 6), separate from the IDH status.


# ---- Part 7: Final check -----------------------------------------------------

# All files must exist. Every line of the result should say TRUE.
files <- c("results/pathways_gsea_hallmark.csv",
           "results/pathways_gsea_position.csv",
           "results/pathways_met_direction.csv",
           "results/pathways_gometh.csv",
           "results/figures/working/pathways_gsea_hallmark.png",
           "results/figures/working/pathways_position_f3.png")
data.frame(file = files, exists = file.exists(files))
