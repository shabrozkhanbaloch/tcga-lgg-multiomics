# =============================================================================
# Shared settings: use the full power of this computer
# =============================================================================
# What this script does:
#   Tells R to use all CPU cores instead of only one.
#   Every other script runs this file first with:  source("scripts/00_config.R")
#
# This computer has:
#   - 16 CPU threads (Intel i9-11950H, 8 cores x 2 threads)
#   - 125 GB of RAM
#   - NVIDIA RTX 3080 GPU with 16 GB
#   - Fast NVMe disks
#
# Why this is needed:
#   R uses only ONE core by default. The other 15 sit idle unless we ask.
# =============================================================================

# Count the CPU threads on this machine (16 here).
n_cores <- parallel::detectCores()

# 1) Package installs: build up to 16 packages at the same time,
#    and let each package compile its C/C++ code on 16 threads.
options(Ncpus = n_cores)
Sys.setenv(MAKEFLAGS = paste0("-j", n_cores))

# 2) Base R parallel functions (mclapply and friends) use 16 cores.
options(mc.cores = n_cores)

# 3) Bioconductor packages (DESeq2, mixOmics, fgsea, missMethyl) use
#    BiocParallel. Register 16 workers so they all pick it up.
if (requireNamespace("BiocParallel", quietly = TRUE)) {
  BiocParallel::register(BiocParallel::MulticoreParam(workers = n_cores))
}

# 4) data.table (used when reading big tables) uses all threads.
if (requireNamespace("data.table", quietly = TRUE)) {
  data.table::setDTthreads(n_cores)
}

# 5) Allow slow downloads. The default limit is 60 seconds, which is too short.
options(timeout = 3600)

# 6) Make sure the output folders exist.
#    working/  one plot per result, straight from each script. For checking.
#    main/     the finished multi-panel figures for the report.
#    network/  node and edge tables of the networks.
for (folder in c("results/figures/working", "results/figures/main", "results/network")) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}

# Show which math library R is using.
# "openblas" in the path is the fast, multi-core one.
# "blas/libblas" is the slow, single-core one.
blas_path <- sessionInfo()$BLAS
blas_fast <- grepl("openblas|mkl|blis", blas_path, ignore.case = TRUE)

cat("Cores in use :", n_cores, "\n")
cat("Math library :", blas_path, "\n")
if (!blas_fast) {
  cat("NOTE: this is the slow math library. Install OpenBLAS in a terminal:\n",
      "      sudo apt install libopenblas-dev\n",
      "      then restart R.\n")
}
