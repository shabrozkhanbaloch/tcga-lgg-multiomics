# =============================================================================
# Step 4: RNA preprocessing
# =============================================================================
# What this script does:
#   Turns the raw RNA counts into a clean matrix that a model can use.
#     1) keep protein-coding genes only
#     2) remove genes with very low expression
#     3) normalize and stabilize the variance (VST)
#     4) check for batch effects with PCA
#
#   The top 2,000 genes are NOT chosen here. That happens in Step 7,
#   after the train/test split.
#
# What you need before running:
#   - scripts/02_match_samples.R finished (files in data/processed/)
#
# What you get after running:
#   data/processed/rna_vst.rds          clean matrix: genes x patients
#   data/processed/rna_gene_info.rds    gene ID, gene name and type per gene
#   results/rna_gene_flow.csv           how many genes are left after each filter
#   results/figures/working/rna_pca_group.png   PCA colored by IDH/codel group
#   results/figures/working/rna_pca_plate.png   PCA colored by lab plate (batch)
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about 1 to 2 minutes.
# =============================================================================

# Load the shared settings first (use all 16 cores).
source("scripts/00_config.R")

library(SummarizedExperiment)   # the object type that holds the data
library(DESeq2)                 # normalization and VST
library(ggplot2)                # plots


# ---- Part 1: Read the matched RNA data ---------------------------------------

rna <- readRDS("data/processed/rna_matched.rds")

# The object holds several versions of the data ("assays").
# "unstranded" is the raw count: how many reads fell on each gene.
assayNames(rna)
counts <- assay(rna, "unstranded")

# rowData() is the table that describes each gene (name, type, ...).
info <- as.data.frame(rowData(rna))

# Check: expect 60,660 genes (rows) and 515 patients (columns).
dim(counts)

# Check: a small corner of the matrix. Rows are Ensembl gene IDs,
# columns are patient IDs, values are whole numbers (counts).
counts[1:4, 1:3]

# We write down the number of genes at each filter (for the Methods section).
gene_flow <- data.frame(step = "Downloaded (all genes)", genes = nrow(counts))


# ---- Part 2: Keep protein-coding genes only ----------------------------------

# Why: the other ~40,000 genes (long non-coding RNA, pseudogenes, ...) are
# mostly expressed at very low levels and are hard to interpret.

# Check: how many genes of each type are there? Look at the biggest groups.
head(sort(table(info$gene_type), decreasing = TRUE), 5)

is_coding <- info$gene_type == "protein_coding"
counts <- counts[is_coding, ]
info   <- info[is_coding, ]

gene_flow <- rbind(gene_flow,
                   data.frame(step = "Protein-coding only", genes = nrow(counts)))

# Check: expect 19,962 genes.
nrow(counts)


# ---- Part 3: Remove genes with very low expression ---------------------------

# Why: if a gene has 0 or 3 reads in almost every patient, the differences
# between patients are only noise.
#
# Rule: keep a gene if it has 10 or more reads in at least 10% of patients.
#   counts >= 10           gives TRUE/FALSE for every gene in every patient
#   rowSums(...)           counts the TRUE values per gene
#   0.1 * ncol(counts)     is 10% of the patients (51.5 here)
keep <- rowSums(counts >= 10) >= 0.1 * ncol(counts)

counts <- counts[keep, ]
info   <- info[keep, ]

gene_flow <- rbind(gene_flow,
                   data.frame(step = "Expressed (>= 10 reads in >= 10% of patients)",
                              genes = nrow(counts)))

# Check: expect 16,587 genes.
nrow(counts)

# Check: library size = total reads per patient, in millions.
# The patients differ a lot. This is why we must normalize.
summary(colSums(counts) / 1e6)


# ---- Part 4: Normalize and stabilize the variance (VST) ----------------------

# Two problems with raw counts:
#   1) Some samples were sequenced deeper than others (library size).
#      Normalization removes this technical difference.
#   2) Highly expressed genes have a much larger variance just because their
#      numbers are bigger. VST puts all genes on a similar, log-like scale,
#      so a highly expressed gene does not dominate the analysis.
#
# vst() from DESeq2 does both in one step. It takes about 30 seconds.
rna_vst <- DESeq2::vst(counts)

# Check: same size as before (16,587 x 515), and values on a log-like
# scale (roughly between 5 and 23).
dim(rna_vst)
summary(as.vector(rna_vst))

# Save the clean matrix and the gene description table.
# compress = FALSE makes writing and reading much faster.
saveRDS(rna_vst, "data/processed/rna_vst.rds", compress = FALSE)
saveRDS(info[, c("gene_id", "gene_name", "gene_type")],
        "data/processed/rna_gene_info.rds")
# unique() drops repeated rows. They appear if a part above was run twice.
gene_flow <- unique(gene_flow)
write.csv(gene_flow, "results/rna_gene_flow.csv", row.names = FALSE)

gene_flow


# ---- Part 5: Batch check with PCA --------------------------------------------

# What is a batch effect?
#   A difference that comes from the lab (day, plate, machine) and not from
#   biology. If samples group by plate, a model could learn the lab
#   difference instead of the tumor biology.
#
# What is PCA?
#   It squeezes thousands of genes into a few new axes (PC1, PC2, ...).
#   PC1 is the direction along which the patients differ the most.

# prcomp() wants patients in rows, so we flip the matrix with t().
pca <- prcomp(t(rna_vst))

# How much of the total variance does each of the first 5 axes explain (%)?
# Expect about 19.5% for PC1 and 13.3% for PC2.
var_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
var_pct[1:5]

# Build one table with everything we need for the plots.
subtype <- readRDS("data/raw/subtype.rds")

pca_df <- data.frame(
  patient = colnames(rna_vst),
  PC1     = pca$x[, 1],
  PC2     = pca$x[, 2],
  # The plate is the 6th part of the full barcode, for example "A33Z".
  plate   = sapply(strsplit(rna$full_barcode, "-"), `[`, 6),
  # The IDH/codel group of each patient, from the subtype table.
  group   = subtype$IDH.codel.subtype[match(colnames(rna_vst), subtype$patient)]
)

# Check: how many plates are there, and how many patients on each?
# Expect 19 plates.
length(unique(pca_df$plate))
table(pca_df$plate)

# Plot 1: color by IDH/codel group. This is the biology we hope to see.
# Expect three clouds: IDHwt at the top left, IDHmut-codel at the right,
# IDHmut-non-codel in the middle. They overlap a little, which is normal.
p_group <- ggplot(pca_df, aes(PC1, PC2, color = group)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(title = "RNA PCA, colored by IDH/codel group",
       x = paste0("PC1 (", var_pct[1], "%)"),
       y = paste0("PC2 (", var_pct[2], "%)"),
       color = "Group") +
  theme_bw()
p_group

# Plot 2: color by plate. This is the lab effect we hope NOT to see.
# Expect the colors to be mixed all over the plot, with no plate sitting
# in its own corner.
p_plate <- ggplot(pca_df, aes(PC1, PC2, color = plate)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(title = "RNA PCA, colored by plate (batch)",
       x = paste0("PC1 (", var_pct[1], "%)"),
       y = paste0("PC2 (", var_pct[2], "%)"),
       color = "Plate") +
  theme_bw()
p_plate

# Save both plots as image files.
ggsave("results/figures/working/rna_pca_group.png", p_group, width = 8, height = 6, dpi = 300)
ggsave("results/figures/working/rna_pca_plate.png", p_plate, width = 8, height = 6, dpi = 300)

# A number to go with the plots: how much of PC1 and PC2 is explained by
# group, and how much by plate? (R-squared, from 0 = nothing to 1 = all.)
# Good sign: group explains a lot, plate explains much less.
# Expect about 0.27 and 0.42 for group, and 0.05 and 0.08 for plate.
# Note: this is a rough check. Plates and groups are not fully independent,
# because some plates happen to hold more patients of one group.
r2 <- function(pc, by) summary(lm(pc ~ by))$r.squared
has_group <- !is.na(pca_df$group)

round(c(
  PC1_by_group = r2(pca_df$PC1[has_group], pca_df$group[has_group]),
  PC1_by_plate = r2(pca_df$PC1, pca_df$plate),
  PC2_by_group = r2(pca_df$PC2[has_group], pca_df$group[has_group]),
  PC2_by_plate = r2(pca_df$PC2, pca_df$plate)
), 2)


# ---- Part 6: Final check -----------------------------------------------------

# All five files must exist. Every line of the result should say TRUE.
files <- c("data/processed/rna_vst.rds",
           "data/processed/rna_gene_info.rds",
           "results/rna_gene_flow.csv",
           "results/figures/working/rna_pca_group.png",
           "results/figures/working/rna_pca_plate.png")
data.frame(file = files, exists = file.exists(files))
