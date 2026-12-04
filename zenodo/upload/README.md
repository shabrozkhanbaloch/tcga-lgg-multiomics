# Processed data for "Shared RNA and methylation patterns in lower grade glioma: a multi-omics analysis of TCGA-LGG"

Shabroz Khan Baloch and Muhammad Aammar Tufail

- DOI of this record: 10.5281/zenodo.24845847
- Code: https://github.com/shabrozkhanbaloch/tcga-lgg-multiomics

This record holds the processed data of the project. With these files and the code, you can run the analysis again on your own computer, from the feature selection to the final figures. You do not need to download or clean the raw data.

This README has five parts:

1. What the data is
2. The files, and which ones you need
3. How to run the analysis again, step by step
4. How to check that your results are the same
5. Where the raw data came from

---

## 1. What the data is

RNA-seq and DNA methylation (450k array) data of the same patients with lower grade glioma, from The Cancer Genome Atlas (project TCGA-LGG). The raw files were downloaded from the Genomic Data Commons (GDC) and cleaned with the scripts `01` to `05` of the code.

- 515 patients have both RNA and methylation data.
- 508 of them also have an IDH/codel group. These are used in the analysis: 356 for training and 152 for testing.

---

## 2. The files, and which ones you need

All `.rds` files are R objects. R reads them with `readRDS()`.

### The six input files: you need all of them

| File | Size | What it holds |
| --- | --- | --- |
| `rna_vst.rds` | 66 MB | RNA matrix after filtering and variance-stabilising transformation. 16,587 genes (rows) by 515 patients (columns). |
| `met_m.rds` | 1.6 GB | Methylation matrix as M-values, after filtering and filling of missing values. 399,449 CpGs (rows) by 515 patients (columns). |
| `meta.rds` | 7 KB | Table of the 508 patients: sample, age, gender, grade, overall survival (`OS`, `OS.time`), progression-free interval (`PFI`, `PFI.time`), and IDH/codel group. |
| `rna_gene_info.rds` | 208 KB | Table of the 16,587 genes: gene ID, gene name, gene type. |
| `met_probe_info.rds` | 3.3 MB | Table of the 399,449 CpGs: probe, chromosome, position, gene. |
| `rna_matched.rds` | 1.1 GB | RNA data of the 515 patients before filtering (60,660 genes, raw counts and TPM), with the place of each gene on the genome. The analysis reads the gene positions from it. |

### The three result files: you do not need them to run the analysis

The scripts make these files again. They are here so that you can compare your results with ours (part 4).

| File | Size | What it holds |
| --- | --- | --- |
| `split.rds` | 15 MB | The training and test patients, the 2,000 chosen genes and 2,000 chosen CpGs, and the scaled matrices. |
| `mofa_factors.rds` | 233 KB | MOFA+ factor scores of the training and test patients, and the feature weights. |
| `diablo.rds` | 11 MB | The trained DIABLO model, its component scores, and the predicted group of each test patient. |

### The three text files

| File | What it holds |
| --- | --- |
| `README.md` | This file. |
| `MD5SUMS.txt` | The md5 checksum of each of the nine `.rds` files. Use it to check that your download is complete. |
| `gdc_manifest.tsv` | The list of the 1,068 raw GDC files this data was made from (534 RNA, 534 methylation): GDC file ID, file name, md5 checksum, size. |

---

## 3. How to run the analysis again, step by step

### What you need

| Item | Needed |
| --- | --- |
| R | Version 4.6 (we used 4.6.2). |
| RStudio | Not needed, but it makes the work easier. |
| git | To get the code. You can also download the code as a ZIP file from GitHub. |
| Memory (RAM) | 16 GB or more should be enough. We tested on a computer with 125 GB. |
| Free disk space | About 10 GB (3 GB data, the rest for R packages). |
| Internet | Needed for the R packages, and once each for three things the scripts fetch by themselves: the Python part of MOFA+, the MSigDB gene sets, and the STRING network. |
| Operating system | We tested on Linux (Linux Mint 22). Other systems were not tested. |

On Linux, R builds the packages from source. Install these system libraries first:

```bash
sudo apt install r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev \
  libhdf5-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
  libfreetype-dev libpng-dev libtiff5-dev libjpeg-dev cmake libopenblas-dev
```

### Step 1. Get the code

Open a terminal and type:

```bash
git clone https://github.com/shabrozkhanbaloch/tcga-lgg-multiomics
cd tcga-lgg-multiomics
```

You now have a folder `tcga-lgg-multiomics`. This is the project folder. All later steps happen inside it.

### Step 2. Install the R packages

1. Open the file `tcga-lgg-multiomics.Rproj` in RStudio. (Without RStudio: start R inside the project folder.)
2. R may ask to install the package `renv`. Say yes.
3. In the R Console, type:

   ```r
   renv::restore()
   ```

4. Say yes when it asks. This installs the same version of every package that we used. The versions are listed in the file `renv.lock`. On Linux this can take an hour or more, because there are about 300 packages.

You do not need to run `scripts/00_setup.R`. That script was used to make `renv.lock`.

### Step 3. Download the six input files

1. From this Zenodo record, download the six input files named in part 2, and `MD5SUMS.txt`.
2. Put all seven files into the folder `data/processed/` of the project.

Do not put the three result files there.

### Step 4. Check the downloaded files

In a terminal, inside the project folder, type:

```bash
cd data/processed
md5sum -c --ignore-missing MD5SUMS.txt
cd ../..
```

You should see six lines, each ending in `OK`. If a line says `FAILED`, download that file again.

If your computer does not have `md5sum`, do the same check in R:

```r
sums <- read.table("data/processed/MD5SUMS.txt", col.names = c("md5", "file"))
sums <- sums[file.exists(file.path("data/processed", sums$file)), ]
data.frame(file = sums$file,
           ok   = tools::md5sum(file.path("data/processed", sums$file)) == sums$md5,
           row.names = NULL)
```

Every line should say `TRUE`.

### Step 5. Run the scripts

Run these eight scripts, in this order. They are in the folder `scripts/`.

| Order | Script | What it does | Time on our computer |
| --- | --- | --- | --- |
| 1 | `06_split_features.R` | Splits the patients into training and test, and chooses 2,000 genes and 2,000 CpGs | 12 seconds |
| 2 | `07_mofa.R` | MOFA+, the method that does not see the groups | 2 minutes |
| 3 | `08_diablo.R` | DIABLO, the method that learns the groups | 35 seconds |
| 4 | `08b_compare.R` | Compares MOFA+ and DIABLO | 3 seconds |
| 5 | `09_survival.R` | Survival analysis | 9 seconds |
| 6 | `10_pathways.R` | Pathway analysis | 3 minutes |
| 7 | `11_network.R` | Networks (see the note below) | 11 seconds |
| 8 | `12_figures.R` | The six main figures | 26 seconds |

Our computer has 16 CPU cores. The scripts use all the cores they find, so the times will differ on your computer. The first run takes longer, because `07_mofa.R` sets up Python and `10_pathways.R` downloads the gene sets. R does both by itself.

There are two ways to run a script.

**In RStudio (recommended).** Open the script. Each script is split into parts. Select the lines of one part and press Ctrl+Enter. After each part there are check lines that say which result to expect. This way you see every step.

**In a terminal.** Inside the project folder, type this for each script, one after the other:

```bash
Rscript -e 'source("scripts/06_split_features.R", print.eval = TRUE)'
```

**Note on `11_network.R`.** Parts 1 to 5 of this script need only R. Part 6 sends the networks to the program Cytoscape and makes two extra pictures. You can leave Part 6 out: every table and every main figure is made without it. In RStudio, run Parts 1 to 5 and stop. In a terminal, the script stops with an error at Part 6 if Cytoscape is not open. This is expected, and everything you need is already saved by then. Go on with `12_figures.R`.

### What you get

- Tables (CSV files) in `results/` and `results/network/`
- Pictures in `results/figures/working/`
- The six main figures in `results/figures/main/` (PDF and PNG)

The file `results/README.md` of the code explains every figure and every table.

---

## 4. How to check that your results are the same

### Check 1: the tables

The code from GitHub already contains our result tables. So after your run, git can tell you if anything changed. In a terminal, inside the project folder, type:

```bash
git status --short -- "results/*.csv" "results/network/*.csv"
```

If nothing is printed, all your tables are the same as ours. On our computer, all 32 tables came out the same.

Pictures may be listed as changed if you ask git about them. This is normal: a PDF file stores the date it was made, and in three pictures the place of some points and labels is random. The numbers behind the pictures are the same.

On another computer, a number can differ in its last decimal places. This comes from the way computers do arithmetic, not from the analysis.

### Check 2: the main numbers

| Result | Value | Where to find it |
| --- | --- | --- |
| Training and test patients | 356 and 152 | printed by `06_split_features.R` |
| MOFA+ Factor 1, variance explained | RNA 13.3%, methylation 49.0% | `results/mofa_variance_explained.csv` |
| DIABLO, test patients in the right group | 150 of 152 (98.7%) | `results/diablo_performance.csv` |
| Factor 1 and survival, hazard ratio | 2.24 in training, 2.31 in test | `results/survival_cox.csv` |
| Factor 6 and survival, hazard ratio | 0.51 in training, 0.48 in test | `results/survival_cox.csv` |

### Check 3: the three result files

1. Download `split.rds`, `mofa_factors.rds` and `diablo.rds` from this record into a new folder. Here we call it `zenodo_results/`, inside the project folder.
2. Run this in R:

   ```r
   for (f in c("split.rds", "mofa_factors.rds", "diablo.rds")) {
     mine <- readRDS(file.path("data/processed", f))
     ours <- readRDS(file.path("zenodo_results", f))
     cat(f, ":", isTRUE(all.equal(mine, ours)), "\n")
   }
   ```

Every line should say `TRUE`.

---

## 5. Where the raw data came from

- Source: Genomic Data Commons (GDC), project TCGA-LGG, open access.
- GDC data release: 46.0 (released 10 August 2026).
- Downloaded: 21 November 2026, with the R package TCGAbiolinks.
- RNA: data type "Gene Expression Quantification", workflow "STAR - Counts".
- Methylation: data type "Methylation Beta Value", platform "Illumina Human Methylation 450".
- Survival data: the TCGA Pan-Cancer Clinical Data Resource (Liu et al., Cell 2018, https://doi.org/10.1016/j.cell.2018.02.052).
- IDH/codel groups: the TCGA glioma subtype table (Ceccarelli et al., Cell 2016, https://doi.org/10.1016/j.cell.2015.12.028), read with TCGAbiolinks.

The raw files are not in this record, because the GDC keeps them. The file `gdc_manifest.tsv` names every raw file, so the same files can be found again.

To start from the raw data instead, run the scripts `01` to `05` of the code first. They download about 11 GB from the GDC and make the six input files of this record. If the GDC has changed its data since release 46.0, the result can differ.

---

## Licence

The files of this record are shared under the Creative Commons Attribution 4.0 International licence (CC BY 4.0). The code has its own licence (MIT), which is in the code repository.

## How to cite

Please cite this record with the DOI given at the top of this file.

## Acknowledgement

The results shown here are in whole or part based upon data generated by the TCGA Research Network: https://www.cancer.gov/tcga.
