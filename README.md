# TCGA-LGG Multi-omics Mini Project

[![Data DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24845847.svg)](https://doi.org/10.5281/zenodo.24845847)

This project joins two kinds of data from the same brain tumor patients, RNA-seq and DNA methylation, and asks what patterns they share. It uses public data from TCGA lower grade glioma (LGG).

All code is in R and is run step by step in RStudio.

## Authors

| Author | GitHub | Role |
| --- | --- | --- |
| Shabroz Khan Baloch | [@shabrozkhanbaloch](https://github.com/shabrozkhanbaloch) | Analysis, code and report |
| Muhammad Aammar Tufail | [@AammarTufail](https://github.com/AammarTufail) | Teaching and guidance |

To cite this project, use the "Cite this repository" button on GitHub. It reads the file `CITATION.cff`.

## The question

> In lower grade glioma, what patterns are shared between RNA and methylation, do these patterns separate the IDH/codel groups, and are they linked to survival?

The question has three parts, and each part uses a different method.

| Part | Question | Method |
| --- | --- | --- |
| 1 | Which patterns exist in both layers, without using any labels? | MOFA+ (unsupervised) |
| 2 | Can both layers together predict the three groups, and which genes and CpGs drive that? | DIABLO (supervised) |
| 3 | Are the patterns linked to survival, and what biology is behind them? | Cox regression, Kaplan-Meier, GSEA |

The three groups are IDH-mutant codel, IDH-mutant non-codel, and IDH-wildtype.

## Workflow

![Workflow of the project in thirteen steps: download, match, clean, split, MOFA+ and DIABLO, then compare, survival, pathways and the report](docs/workflow.svg)

How to read it:

- **Read from top to bottom.** Each card is one step of the plan, and the number in the circle is the step number.
- **Blue is RNA and purple is methylation.** They start as two separate lanes and join at Step 7, where both layers go into the models together.
- **Yellow is clinical data.** It is used for group labels and survival only, never as model input.
- **The 30% test set is held back at Step 7.** MOFA+ and DIABLO learn from the training set only, and the test set is used to check them.
- **The row of circles at the top shows progress.** Green is done, white is running, an empty circle is not started. It is updated when a step is finished.

## Locked decisions

These choices are fixed for the whole project.

| Item | Decision |
| --- | --- |
| Cancer | TCGA-LGG |
| Data layers | RNA-seq (STAR counts) and DNA methylation (450k array) |
| Clinical data | Age, grade, survival, IDH/codel group. Used for labels and survival only, never inside the models |
| Features | Top 2,000 most variable features from each layer. Features on chrX and chrY are left out in both layers |
| Validation | 70% training, 30% test, stratified by group |
| Random seed | 2026 |
| Survival endpoint | Overall survival (OS), with progression-free interval (PFI) as a check |
| Write-up | IMRaD (Introduction, Methods, Results, and Discussion) |

## Folder layout

```
TCGA-LGG multi-omics/
├── README.md                    this file
├── HANDOVER.md                  current status and how to continue the work
├── CITATION.cff                 the authors and how to cite this project
├── .zenodo.json                 what Zenodo writes about the code when it archives a release
├── LICENSE                      the licence of the code (MIT)
├── zenodo/                      the Zenodo data record: files to upload, and the upload guide
├── tcga-lgg-multiomics.Rproj    open this file to start RStudio in the project
├── renv.lock                    exact version of every R package
├── renv/                        private package library for this project
├── docs/                        the workflow diagram shown in this file
├── scripts/                     all R scripts, numbered in run order
├── data/
│   ├── raw/                     downloaded data, never edited by hand
│   └── processed/               cleaned data made by the scripts
├── results/
│   ├── README.md                explains every figure and table
│   ├── figures/
│   │   ├── main/                the finished figures for the report (PDF and PNG)
│   │   └── working/             one plot per result, as each script made it
│   └── network/                 node and edge tables, Cytoscape session
└── report/                      the IMRaD write-up
```

## Requirements

| Item | Needed | This computer |
| --- | --- | --- |
| R | 4.4 or newer | 4.6.2 |
| RStudio | any recent version | 2026.11.0+203 |
| Bioconductor | matches the R version | 3.23 |
| RAM | 16 GB or more | 125 GB |
| Free disk | 30 GB or more | 1.2 TB |
| Internet | needed for the download step | |

On Linux, R packages are built from source and need these system libraries:

```bash
sudo apt install r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev \
  libhdf5-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
  libfreetype-dev libpng-dev libtiff5-dev libjpeg-dev cmake libopenblas-dev
```

`libopenblas-dev` is the fast math library. It lets R use all CPU cores for matrix work.

## How to start

1. Open `tcga-lgg-multiomics.Rproj` in RStudio.
2. If the packages are not installed yet, type `renv::restore()` in the Console. This installs the exact versions listed in `renv.lock`.
3. Open the scripts in `scripts/` and run them in number order.

Each script is split into parts. Select the lines of one part and press Ctrl+Enter. After each part there are check lines that say which result to expect.

## Run the analysis again from the processed data

There are two ways to run this project.

| Way | Start at | What you need |
| --- | --- | --- |
| Short way | `06_split_features.R` | The processed data from Zenodo (2.7 GB) |
| Full way | `01_download.R` | The raw data from the GDC (11 GB, a long download) |

The short way gives the same data to everyone, so it is the best way to check the results.

1. Do steps 1 and 2 of "How to start" above.
2. Download the six input files from the Zenodo record [10.5281/zenodo.24845847](https://doi.org/10.5281/zenodo.24845847) and put them into `data/processed/`. They are `rna_vst.rds`, `met_m.rds`, `meta.rds`, `rna_gene_info.rds`, `met_probe_info.rds` and `rna_matched.rds`.
3. Check the files: copy `MD5SUMS.txt` from the Zenodo record into the same folder and run `md5sum -c --ignore-missing MD5SUMS.txt` there in a terminal. The six input files should say "OK".
4. Run the scripts `06` to `12` in number order.

Part 6 of `11_network.R` needs the program Cytoscape. It only makes two extra pictures and can be left out. All tables and all main figures are made without it.

The same steps, with more detail and with ways to check the results, are in `zenodo/upload/README.md`. That file is also the README of the Zenodo record.

The folder `zenodo/upload/` holds the text files of the Zenodo record: its README, the checksums, and `gdc_manifest.tsv`, the list of all 1,068 raw GDC files (data release 46.0) that the processed data was made from. The data files of the record are in the same folder on the owner's computer, but they are too large for git. `zenodo/UPLOAD_GUIDE.md` says how to upload the record.

## Scripts

Every script starts with a header that says what it does, what it needs, and what it produces.

| Script | Plan step | What it does | Status |
| --- | --- | --- | --- |
| `00_config.R` | | Shared settings: use all CPU cores, long download timeout. Loaded by every other script | Done |
| `00_setup.R` | 1 | Installs all packages, checks they load, locks versions with renv | Done |
| `01_download.R` | 2 | Downloads RNA counts, methylation beta values, clinical tables, and the TCGA-CDR survival table | Done |
| `02_match_samples.R` | 3 | Keeps primary tumors and the patients present in every table | Done |
| `03_preprocess_rna.R` | 4 | Protein-coding genes, low-expression filter, VST, batch check | Done |
| `04_preprocess_met.R` | 5 | Probe filters, KNN imputation, M-values | Done |
| `05_clinical.R` | 6 | Builds one clean table with group, survival, age, grade | Done |
| `06_split_features.R` | 7 | 70/30 split, top 2,000 features and scaling from training only | Done |
| `07_mofa.R` | 8 | MOFA+ with 10 factors, test scores from the training weights, seed check | Done |
| `08_diablo.R` | 9 | DIABLO tuning, fit, test accuracy, and a leakage check | Done |
| `08b_compare.R` | 10 | Puts MOFA+ and DIABLO side by side: same axes, same features | Done |
| `09_survival.R` | 11 | Cox regression and Kaplan-Meier, training and test, OS and PFI | Done |
| `10_pathways.R` | 12 | GSEA on RNA (Hallmark and chromosome bands), gometh on methylation | Done |
| `11_network.R` | Add-on | Two networks (DIABLO genes and CpGs; Factor 6 genes in STRING), sent to Cytoscape | Done |
| `12_figures.R` | Add-on | Draws the six main figures in one publication style, from the saved tables | Done |

Plan step 13 (the write-up) does not have a script. It is the document `report/report.md`, which is written. A PDF copy of it, `report/report.pdf` (14 pages, under 1 MB), is for sharing.

**To understand the results, read `results/README.md`.** It explains every figure and every table for a reader who has not followed the analysis.

## Data sources

| Data | Source | How it is fetched |
| --- | --- | --- |
| RNA-seq counts | GDC, project TCGA-LGG, workflow "STAR - Counts" | `TCGAbiolinks` in `01_download.R` |
| Methylation beta values | GDC, project TCGA-LGG, platform "Illumina Human Methylation 450" | `TCGAbiolinks` in `01_download.R` |
| Clinical table | GDC | `GDCquery_clinic()` |
| IDH/codel groups | TCGA glioma subtype table | `TCGAquery_subtype("lgg")` |
| Survival (TCGA-CDR) | Liu et al. 2018, *Cell*, Supplementary Table S1 | Direct download from the GDC in `01_download.R` |

The data was downloaded on 21 November 2026 from GDC data release 46.0 (released 10 August 2026).

The data is public and has no access restrictions. Raw data is not edited by hand. Every change is made by a script, so the whole analysis can be run again from the start.

## What was downloaded

These numbers were checked after the download on 21 November 2026.

| Data | Size | Notes |
| --- | --- | --- |
| RNA-seq | 60,660 genes × 534 samples | 19,962 protein-coding genes |
| Methylation | 485,577 probes × 534 samples | 14.6% of values are missing (masked by the GDC pipeline) |
| Clinical | 516 patients × 90 columns | |
| Subtype | 516 patients × 51 columns | IDHmut-non-codel 250, IDHmut-codel 169, IDHwt 94, unknown 3 |
| TCGA-CDR | 11,160 patients, 33 cancer types | 515 LGG patients, 125 deaths (OS), 192 progression events (PFI) |

The 534 samples are 516 primary tumors and 18 recurrent tumors, from 516 patients.

## Patients after matching

Step 3 keeps the patients that can be used in every later step. The table is saved in `results/sample_flow.csv`.

| Filter | Samples left |
| --- | --- |
| Downloaded | 534 |
| Primary tumor only | 516 |
| One sample per patient | 516 |
| Present in all four tables (RNA, methylation, subtype, survival) | 515 |

Of these 515 patients, 3 have no IDH/codel group. They are removed in Step 6.

## RNA after preprocessing

Step 4 gives a clean matrix of 16,587 genes × 515 patients. The table is saved in `results/rna_gene_flow.csv`.

| Filter | Genes left |
| --- | --- |
| Downloaded | 60,660 |
| Protein-coding only | 19,962 |
| 10 or more reads in at least 10% of patients | 16,587 |

After VST the values are on a log-like scale, from about 5 to 23.

The batch check found no sign of a plate effect. In the PCA, the first two axes explain 19.5% and 13.3% of the variance. The IDH/codel group explains 27% of PC1 and 42% of PC2, while the lab plate explains 5% and 8%. The plots are `results/figures/working/rna_pca_group.png` and `results/figures/working/rna_pca_plate.png`.

## Methylation after preprocessing

Step 5 gives a clean matrix of M-values, 399,449 CpGs × 515 patients. The table is saved in `results/met_probe_flow.csv`.

| Filter | Probes left |
| --- | --- |
| Downloaded | 485,577 |
| CpG probes only (names starting with "cg") | 482,421 |
| Missing in at most 20% of patients | 408,743 |
| Not on chrX or chrY | 399,449 |

After these filters, 0.46% of the values were still missing and were filled in with KNN imputation. `impute.knn()` filled 1,552 of those cells (in 106 probes) with exactly 0, which is a known weak spot of the function. These cells were replaced with the average of their probe. The M-values run from about -7.8 to 7.8.

## Final patients

![Flow diagram: 534 samples become 508 patients, split into 356 training and 152 test patients](results/figures/main/Figure1_patient_flow.png)

Step 6 builds the clinical table and gives the final number of patients: 508. The full flow is saved in `results/patient_flow.csv`, and the table below is saved in `results/clinical_summary.csv`.

| Filter | Patients left |
| --- | --- |
| Present in all four tables | 515 |
| Has an IDH/codel group | 512 |
| Has a survival time above 0 days | 508 |

| Group | Patients | Deaths (OS) | Progression (PFI) | Median age | Grade 2 | Grade 3 |
| --- | --- | --- | --- | --- | --- | --- |
| IDHmut-codel | 166 | 21 | 39 | 45 | 91 | 75 |
| IDHmut-non-codel | 248 | 52 | 86 | 36 | 132 | 115 |
| IDHwt | 94 | 50 | 65 | 57 | 21 | 73 |
| Total | 508 | 123 | 190 | | 244 | 263 |

One patient has no usable grade (the records disagreed), so the grade columns add up to 507.

## Training and test sets

Step 7 splits the 508 patients into 70% training and 30% test, group by group, with seed 2026. The table is saved in `results/split_summary.csv`.

| Group | Training | Test |
| --- | --- | --- |
| IDHmut-codel | 116 | 50 |
| IDHmut-non-codel | 174 | 74 |
| IDHwt | 66 | 28 |
| Total | 356 | 152 |

The 2,000 most variable genes and the 2,000 most variable CpGs were picked from the training patients only. For RNA, the 627 genes on chrX and chrY were left out first, so 15,960 genes could be picked. Every feature was then scaled with the mean and sd of the training patients. The picked features are listed in `results/selected_genes.csv` and `results/selected_cpgs.csv`, and the model-ready data is in `data/processed/split.rds`.

## MOFA+ result

![MOFA+ result: variance explained, the patients on Factor 1 and Factor 3 in three clouds, the link of each factor with the group, and a heatmap of the top features](results/figures/main/Figure2_mofa.png)

Step 8 trained MOFA+ with 10 factors on the 356 training patients, without any labels. Together the factors explain 63.8% of the RNA layer and 59.4% of the methylation layer. The full tables are `results/mofa_variance_explained.csv` and `results/mofa_factor_links.csv`.

| Factor | RNA explained | Methylation explained | Kind | Explained by group, training | Explained by group, test |
| --- | --- | --- | --- | --- | --- |
| 1 | 13.3% | 49.0% | Shared | 0.90 | 0.84 |
| 2 | 21.5% | 0.3% | RNA only | 0.07 | 0.06 |
| 3 | 6.4% | 5.9% | Shared | 0.83 | 0.83 |

Two factors are shared by both layers, and they are the two that know the groups. Factor 1 separates IDH-wildtype from the two IDH-mutant groups. Factor 3 separates codel from non-codel. The other factors are smaller, are mostly seen in RNA only, and are not linked to the group. No factor is linked to gender.

The test patients were scored with the training weights, and the two factors separate the groups there almost as well. All ten factors came back when the model was trained again with two other seeds (`results/mofa_seed_check.csv`). The figures are in `results/figures/working/` and start with `mofa_`.

## DIABLO result

![DIABLO result: the patients on the two components, the test confusion matrix, test accuracy, and the agreement with MOFA+](results/figures/main/Figure3_diablo.png)

Step 9 trained DIABLO on the 356 training patients, with the group as the label. Tuning (5-fold cross-validation, 5 repeats) chose 50 and 25 genes and 50 and 50 CpGs for components 1 and 2. The chosen features are in `results/diablo_selected_features.csv`.

The model was then tested on the 152 test patients, which it had never seen.

| Predicted | Actual IDHmut-codel | Actual IDHmut-non-codel | Actual IDHwt |
| --- | --- | --- | --- |
| IDHmut-codel | 50 | 2 | 0 |
| IDHmut-non-codel | 0 | 72 | 0 |
| IDHwt | 0 | 0 | 28 |

| Measure | Value |
| --- | --- |
| Test accuracy, both layers | 98.7% (150 of 152) |
| Test balanced error rate | 0.9% |
| Test accuracy, RNA only | 95.4% |
| Test accuracy, methylation only | 98.7% |
| Test accuracy with shuffled training labels | 26.3% |

The last row is a leakage check. When the training labels are mixed up at random, the model fails on the test set, as it should. So the high accuracy is not caused by test information leaking in. The figures are in `results/figures/working/` and start with `diablo_`.

## MOFA+ and DIABLO side by side

Step 10 compares the two methods. MOFA+ did not see the groups and DIABLO did, and both found the same two axes.

| Pair | Correlation, training | Correlation, test | DIABLO features in the MOFA+ top 100 |
| --- | --- | --- | --- |
| MOFA+ Factor 1 and DIABLO component 1 (IDH-wildtype or not) | 0.94 (RNA), 0.98 (methylation) | 0.94, 0.97 | 50 of 50 genes, 42 of 50 CpGs |
| MOFA+ Factor 3 and DIABLO component 2 (codel or not) | 0.92, 0.94 | 0.88, 0.94 | 25 of 25 genes, 50 of 50 CpGs |

By chance, only 1 to 3 features would be shared.

MOFA+ also found patterns that are not about the group, which DIABLO cannot show. Factor 2 explains 21.5% of the RNA layer and is not linked to the group. Factor 6 follows the tumor grade inside the groups. These factors are tested against survival in Step 11. The tables are in `results/` and start with `compare_`.

## Survival result

![Survival result: Kaplan-Meier curves for Factor 1 and Factor 6 in training and test, and hazard ratios of all ten factors](results/figures/main/Figure4_survival.png)

Step 11 tests every MOFA+ factor against overall survival (OS) with Cox regression. Hazard ratios are per one standard deviation of the factor. The training set has 86 deaths and the test set has 37. The full table, with all ten factors and with PFI, is `results/survival_cox.csv`.

| Factor | Model | Training HR (95% CI) | Test HR (95% CI) |
| --- | --- | --- | --- |
| 1 | Factor alone | 2.24 (1.85 to 2.70) | 2.31 (1.64 to 3.24) |
| 1 | With age and grade | 1.87 (1.54 to 2.27) | 1.90 (1.31 to 2.75) |
| 1 | With age, grade and group | 2.18 (1.14 to 4.20) | 0.86 (0.33 to 2.22) |
| 6 | Factor alone | 0.51 (0.41 to 0.62) | 0.48 (0.35 to 0.66) |
| 6 | With age and grade | 0.61 (0.49 to 0.77) | 0.59 (0.41 to 0.85) |
| 6 | With age, grade and group | 0.63 (0.50 to 0.81) | 0.67 (0.47 to 0.95) |

Factor 1 and Factor 6 are the only factors with an FDR below 0.05 when tested alone, and both come back in the test patients.

- **Factor 1** (IDH-wildtype or not) is strongly linked to worse survival. Once the IDH/codel group is in the model, it adds nothing in the test set. It carries the same information as the group.
- **Factor 6** is linked to better survival and is not about the group. It keeps its link after age, grade and group are taken into account, with the same size in training and test. In the test set alone this is not firm (p = 0.026, FDR 0.22), because there are only 37 deaths.
- **PFI** shows the same directions for both factors. For Factor 6 the link beyond age, grade and group is weaker for PFI (0.80 in training, 0.76 in test).
- **The proportional hazards check fails for Factor 1** (p = 0.004). Its effect is largest in the first years, so its hazard ratio is an average over time.

The Kaplan-Meier curves and the forest plot are in `results/figures/working/` and start with `survival_`.

## Pathway result

![Pathway result: gene sets linked to the factors, Factor 3 along the genome with dips at 1p and 19q, Factor 6 against MKI67, and methylation by group](results/figures/main/Figure5_biology.png)

Step 12 asks what biology is behind the factors. All 16,585 genes were ranked by their correlation with each factor in the training patients, and GSEA was run on the 50 Hallmark gene sets. The tables are in `results/` and start with `pathways_`.

| Factor | What it is | RNA: strongest gene sets (NES) | Methylation |
| --- | --- | --- | --- |
| 1 | High in IDH-wildtype | Up: interferon gamma response (2.96), epithelial mesenchymal transition (2.85), inflammatory response (2.48) | All 500 top CpGs have a negative weight (less methylation in IDH-wildtype, the G-CIMP pattern) |
| 3 | High in codel | Down: genes on chromosome bands 19q13 (-3.45) and 1p36 (-3.57). All 9 bands found on 1p and the band on 19q go down | Three GO terms about development (FDR below 0.05) |
| 6 | Linked to better survival, not about the group | Down: E2F targets (-3.69), G2M checkpoint (-3.58). Both are cell division sets | No GO term found |
| 2 | RNA only, not about the group | Down: interferon gamma response (-3.39), E2F targets (-3.12) | Not tested (the factor is not seen in methylation) |

Three things to note.

- **Factor 3 is the codeletion itself.** MOFA+ did not know the groups or where a gene sits in the genome, and still found that the genes on 1p and 19q go down together.
- **Factor 6 is cell division.** A high score means a tumor that divides less, which fits its link with better survival in Step 11.
- **The methylation layer gives a clear direction but no clear pathway.** The GO test (gometh) found nothing for Factors 1 and 6.

The plan expected the cell division gene sets on the IDH-wildtype side (Factor 1). In this data they form a separate factor (Factor 6).

## Network result

![Two networks: genes and CpGs chosen by DIABLO in two clusters, and the Factor 6 genes in the STRING protein network](results/figures/main/Figure6_networks.png)

`11_network.R` turns two results into networks. The tables and a Cytoscape session are in `results/network/`.

| Network | Nodes | Links | What it shows |
| --- | --- | --- | --- |
| Genes and CpGs chosen by DIABLO | 149 of 175 features have a link | 383 (311 negative, 72 positive correlations) | Two separate clusters: the IDH pattern around *AQP5* and *RAB34*, and the codeletion pattern around *TRIM67* |
| The 80 top genes of Factor 6, linked through the STRING protein database | 56 have a link | 694, against 26 expected by chance | 47 of the 50 genes that go down with Factor 6 form one cell division cluster (*CDK1*, *CDC20*, *AURKB*, *BUB1*, *TOP2A*) |

No CpG in the first network lies in or next to a gene of that network. The links show features that change together, not CpGs that switch single genes off.

The figures in this file are explained panel by panel in `results/README.md`.

## Main package versions

The full list of 310 packages is in `renv.lock`. The main ones are below.

| Package | Version | Used for |
| --- | --- | --- |
| TCGAbiolinks | 2.40.0 | Download |
| SummarizedExperiment | 1.42.0 | Data container |
| DESeq2 | 1.52.0 | RNA normalization (VST) |
| sesame, sesameData | 1.30.1, 1.30.0 | Needed by TCGAbiolinks to build the methylation object |
| minfi | 1.58.0 | CpG annotation (installed, not used so far) |
| impute | 1.86.0 | KNN imputation |
| MOFA2 | 1.22.1 | MOFA+ |
| mixOmics | 6.36.0 | DIABLO |
| survival | 3.8.12 | Cox regression, Kaplan-Meier |
| survminer | 0.5.2 | Survival plots |
| fgsea | 1.38.0 | GSEA |
| missMethyl | 1.46.0 | Methylation pathway analysis |
| msigdbr | 26.1.1 | Gene sets |
| igraph, RCy3 | 2.3.4, 2.32.0 | Networks, link to Cytoscape |
| patchwork | 1.3.2 | Multi-panel figures |
| renv | 1.3.1 | Version locking |

## Acknowledgements

### Special thanks

Special thanks to my teacher, **Dr Aammar Tufail**, who runs [Codanics](https://codanics.com) and its YouTube channel. I learned bioinformatics in his one-year course [Bioinformatics Ka Chilla](https://codanics.com/bioinformatics-ka-chilla/), which covers 40 topics, from the command line and R to multi-omics. The skills used in this project come from that course.

### Data

The results shown here are in whole or part based upon data generated by the TCGA Research Network: https://www.cancer.gov/tcga. Thanks go to the patients who gave their samples, and to the people who made the data and the resources below public.

| Resource | Used for | Link |
| --- | --- | --- |
| TCGA, project TCGA-LGG | RNA-seq and methylation data of the tumors | https://www.cancer.gov/tcga |
| Genomic Data Commons (GDC) | Hosts the data and the processing pipelines | https://gdc.cancer.gov |
| TCGA glioma subtype table (Ceccarelli et al. 2016) | The IDH/codel group of each patient | https://doi.org/10.1016/j.cell.2015.12.028 |
| TCGA Clinical Data Resource (Liu et al. 2018) | Survival data | https://doi.org/10.1016/j.cell.2018.02.052 |
| MSigDB | Hallmark and chromosome band gene sets | https://www.gsea-msigdb.org |
| Gene Ontology | Gene functions for the methylation pathway test | https://geneontology.org |
| STRING | Protein links for the Factor 6 network | https://string-db.org |

### Software and tools

This project stands on free and open tools. Thanks to the people who build and maintain them. The list follows the order of the work.

| Step | Tool | Used for |
| --- | --- | --- |
| Environment | [R](https://www.r-project.org) and [RStudio](https://posit.co) | The language and the editor for all analysis |
| Environment | [Bioconductor](https://bioconductor.org) and BiocManager | Home and installer of the genomics packages |
| Environment | [renv](https://rstudio.github.io/renv) | Locking the version of every package |
| Environment | OpenBLAS, BiocParallel | Fast math and use of all CPU cores |
| Environment | [Linux Mint](https://linuxmint.com) | The operating system |
| Download | [TCGAbiolinks](https://bioconductor.org/packages/TCGAbiolinks) | Downloading the TCGA data from the GDC |
| Download | sesame, sesameData, ExperimentHub, AnnotationHub | Building the methylation object and placing each CpG in the genome |
| Download | readxl | Reading the survival table |
| Data handling | SummarizedExperiment, GenomicRanges | Holding the data together with gene and patient information |
| Data handling | matrixStats | Fast statistics on large matrices |
| Preprocessing | [DESeq2](https://bioconductor.org/packages/DESeq2) | Normalizing the RNA counts (VST) |
| Preprocessing | [impute](https://bioconductor.org/packages/impute) | Filling in missing methylation values |
| Integration | [MOFA2](https://biofam.github.io/MOFA2), with mofapy2 (Python) and basilisk | MOFA+, the unsupervised method |
| Integration | [mixOmics](http://mixomics.org) | DIABLO, the supervised method |
| Survival | [survival](https://cran.r-project.org/package=survival), survminer | Cox regression and Kaplan-Meier curves |
| Pathways | [fgsea](https://bioconductor.org/packages/fgsea), msigdbr | Gene set enrichment analysis |
| Pathways | [missMethyl](https://bioconductor.org/packages/missMethyl), with the Illumina 450k annotation and org.Hs.eg.db | Pathway test made for methylation chips |
| Networks (add-on) | [Cytoscape](https://cytoscape.org) and RCy3 | Network pictures and the saved network session |
| Networks (add-on) | [igraph](https://igraph.org) | Network layout |
| Figures (add-on) | [ggplot2](https://ggplot2.tidyverse.org), patchwork, ggrepel | All figures, multi-panel layout, labels that do not overlap |
| Version history | [Git](https://git-scm.com) and [GitHub](https://github.com) | Keeping every version of the work |
| References | [Crossref](https://www.crossref.org) | Checking the references of the report |

The papers behind the main methods are cited in `report/report.md`. The exact version of every package is in `renv.lock`.

## Licence

The code is shared under the MIT licence (see `LICENSE`). The documents, figures and processed data are shared under the Creative Commons Attribution 4.0 licence (CC BY 4.0).

## More information

`HANDOVER.md` has the current status, what was changed from the original plan, known issues, and the next steps.
