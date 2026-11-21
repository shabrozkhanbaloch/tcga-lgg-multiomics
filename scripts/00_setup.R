# =============================================================================
# Step 1: Set up the environment
# =============================================================================
# What this script does:
#   Installs every R package this project needs, checks that each one loads,
#   and then locks the package versions.
#
# What you need before running:
#   - R 4.4 or newer (this computer has R 4.6.2)
#   - Internet connection
#
# What you get after running:
#   - All packages installed
#   - A file called renv.lock that records the exact version of each package
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   You only need to run this script once. Running it again is safe:
#   packages that are already installed are simply installed again.
#
# Two words you will see below:
#   CRAN         = the main store for general R packages.
#   Bioconductor = the store for biology R packages.
# =============================================================================

# Load the shared settings first.
# This makes R build packages on all 16 CPU cores, so installs are much faster.
source("scripts/00_config.R")


# ---- Part A: CRAN packages (about 5 to 15 minutes) --------------------------

# install.packages() downloads packages from CRAN and installs them.
install.packages(c(
  "BiocManager",   # the tool that installs Bioconductor packages
  "tidyverse",     # data handling and plots (dplyr, ggplot2, and more)
  "survival",      # survival analysis: Cox regression, Kaplan-Meier
  "survminer",     # nice-looking Kaplan-Meier plots
  "renv",          # locks package versions for this project
  "readxl",        # reads Excel files (for the TCGA-CDR table)
  "msigdbr",       # gene sets for pathway analysis
  "patchwork",     # puts several plots together into one figure
  "ggrepel",       # plot labels that do not overlap
  "igraph"         # network math and layouts
))


# ---- Part B: Bioconductor packages (about 30 to 60 minutes) -----------------

# BiocManager::install() does the same job for Bioconductor packages.
# update = FALSE means: do not ask to update other packages. This avoids
# the question "Update all/some/none? [a/s/n]" in the Console.
#
# Many of these packages are built from source code on Linux.
# That is why this part is slow, and why the Console prints a lot of red text.
# Red text here is normally just build messages, not an error.
# A real error has the word "Error" or "had non-zero exit status" in it.
BiocManager::install(c(
  # Download
  "TCGAbiolinks",          # downloads TCGA data from the GDC server
  "SummarizedExperiment",  # the object type that holds data + sample info

  # RNA
  "DESeq2",                # normalizes RNA counts (the VST step)
  "edgeR",                 # more tools for RNA count data

  # Methylation
  "minfi",                 # reads the CpG annotation table
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",  # the annotation itself:
                           # which chromosome and gene each CpG belongs to
  "impute",                # fills in missing values (KNN imputation)
  "sesameData", "sesame",  # needed by TCGAbiolinks to build the methylation
                           # object: they give the position of each CpG probe

  # Integration
  "MOFA2",                 # MOFA+, the unsupervised method
  "mixOmics",              # DIABLO, the supervised method

  # Pathways
  "fgsea",                 # gene set enrichment analysis (GSEA)
  "missMethyl",            # pathway analysis made for methylation data
  "org.Hs.eg.db",          # converts between human gene ID types

  # Networks
  "RCy3"                   # lets R talk to the Cytoscape program
), update = FALSE)


# ---- Part C: Check that every package loads (about 1 minute) ----------------

# library() loads a package into the current R session.
# If a package failed to install, its line stops with an error.
# Every line below must run without the word "Error".
# Yellow or red "masked from" messages are normal. They only say that two
# packages have a function with the same name.
library(tidyverse)
library(survival)
library(survminer)
library(readxl)
library(msigdbr)
library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(edgeR)
library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
library(impute)
library(sesameData)
library(sesame)
library(MOFA2)
library(mixOmics)
library(fgsea)
library(missMethyl)
library(org.Hs.eg.db)
library(patchwork)
library(ggrepel)
library(igraph)
library(RCy3)

# If you reach this line, everything is installed correctly.
cat("All packages loaded correctly.\n")

# Print the versions. You will write these in the Methods section later.
cat("R version    :", R.version.string, "\n")
cat("Bioconductor :", as.character(BiocManager::version()), "\n")


# ---- Part D: Lock the package versions with renv ----------------------------

# What renv does:
#   It gives this project its own private package folder and writes the
#   exact version of every package into a file called renv.lock.
#
# Why we want that:
#   Packages change over time, and a new version can give a slightly
#   different result. With renv.lock, you (or anyone else) can rebuild the
#   same setup later and get the same numbers. This is called
#   reproducibility.
#
# How renv decides which packages to record:
#   It reads the scripts in this project and looks for library() lines.
#   The library() lines in Part C are how it finds all our packages.
#
# What happens when you run it:
#   - It copies the packages into the project. This takes a few minutes.
#   - RStudio restarts R by itself at the end. This is normal.
#   - Three new things appear in the project: renv.lock, the folder renv/,
#     and a file called .Rprofile.
#
# How to run it:
#   Type the line below in the Console (without the # sign) and press Enter.
#   Run it once, after Part C has finished without errors.
#
# renv::init()
#
# Later, when a new package is added to the project, update the lock file by
# typing this in the Console:
#
# renv::snapshot()
