# TCGA-LGG Multi-omics Mini Project

This project joins two kinds of data from the same brain tumor patients, RNA-seq and DNA methylation, and asks what patterns they share. It uses public data from TCGA lower grade glioma (LGG).

All code is in R and is run step by step in RStudio.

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

The diagram shows how the data moves through the project, from download to the report. Each box is one step of the plan.

```mermaid
flowchart TD
    SETUP["Steps 0 and 1 · Question and environment<br/>R 4.6.2, 19 packages, renv.lock"]

    subgraph DL["Step 2 · Download from GDC"]
        RNA0["RNA-seq raw counts<br/>about 60,000 genes"]
        MET0["Methylation beta values<br/>about 485,000 CpGs"]
        CLIN0["Clinical, subtype and<br/>TCGA-CDR survival tables"]
    end

    MATCH["Step 3 · Match samples<br/>primary tumors only, patients present in every table<br/>about 500 patients"]

    RNA1["Step 4 · RNA preprocessing<br/>protein-coding genes, low-expression filter, VST"]
    MET1["Step 5 · Methylation preprocessing<br/>probe filters, KNN imputation, M-values"]
    CLIN1["Step 6 · Clinical table<br/>IDH/codel group, survival, age, grade"]

    SPLIT["Step 7 · Split and select features<br/>70% training, 30% test, stratified by group<br/>top 2,000 features per layer, chosen from training only"]

    MOFA["Step 8 · MOFA+<br/>unsupervised, 10 factors<br/>finds shared patterns without labels"]
    DIABLO["Step 9 · DIABLO<br/>supervised<br/>predicts the three groups, tested on the 30%"]

    CMP["Step 10 · Compare MOFA+ and DIABLO<br/>do both find the same biology?"]
    SURV["Step 11 · Survival<br/>Cox regression, Kaplan-Meier<br/>training and test"]
    PATH["Step 12 · Pathways<br/>GSEA on RNA, gometh on methylation"]

    REPORT["Step 13 · IMRaD report<br/>six figures, limitations, package versions"]

    SETUP --> DL
    RNA0 --> MATCH
    MET0 --> MATCH
    CLIN0 --> MATCH
    MATCH --> RNA1
    MATCH --> MET1
    MATCH --> CLIN1
    RNA1 --> SPLIT
    MET1 --> SPLIT
    CLIN1 -. "groups for the split" .-> SPLIT
    SPLIT --> MOFA
    SPLIT --> DIABLO
    CLIN1 -. "group labels" .-> DIABLO
    MOFA --> CMP
    DIABLO --> CMP
    MOFA --> SURV
    MOFA --> PATH
    CLIN1 -. "survival times" .-> SURV
    CMP --> REPORT
    SURV --> REPORT
    PATH --> REPORT

    classDef done fill:#2e7d32,stroke:#1b5e20,color:#ffffff
    classDef progress fill:#f9a825,stroke:#c17900,color:#000000
    classDef todo fill:#eceff1,stroke:#90a4ae,color:#263238

    class SETUP done
    class RNA0,MET0,CLIN0 progress
    class MATCH,RNA1,MET1,CLIN1,SPLIT,MOFA,DIABLO,CMP,SURV,PATH,REPORT todo
```

How to read it:

- **Colors show progress.** Green is done, yellow is in progress, grey is not started. The colors are updated when a step is finished.
- **Solid arrows carry the data** that goes into the models.
- **Dotted arrows carry clinical information.** It is used for group labels and survival only, never as model input.
- **The 30% test set is held back at Step 7.** MOFA+ and DIABLO learn from the training set only, and the test set is used to check them.

## Locked decisions

These choices are fixed for the whole project.

| Item | Decision |
| --- | --- |
| Cancer | TCGA-LGG |
| Data layers | RNA-seq (STAR counts) and DNA methylation (450k array) |
| Clinical data | Age, grade, survival, IDH/codel group. Used for labels and survival only, never inside the models |
| Features | Top 2,000 most variable features from each layer |
| Validation | 70% training, 30% test, stratified by group |
| Random seed | 2026 |
| Survival endpoint | Overall survival (OS), with progression-free interval (PFI) as a check |
| Write-up | IMRaD (Introduction, Methods, Results, and Discussion) |

## Folder layout

```
TCGA-LGG multi-omics/
├── README.md                    this file
├── HANDOVER.md                  current status and how to continue the work
├── tcga-lgg-multiomics.Rproj    open this file to start RStudio in the project
├── renv.lock                    exact version of every R package
├── renv/                        private package library for this project
├── scripts/                     all R scripts, numbered in run order
├── data/
│   ├── raw/                     downloaded data, never edited by hand
│   └── processed/               cleaned data made by the scripts
├── results/
│   └── figures/                 plots for the report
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

## Scripts

Every script starts with a header that says what it does, what it needs, and what it produces.

| Script | Plan step | What it does | Status |
| --- | --- | --- | --- |
| `00_config.R` | | Shared settings: use all CPU cores, long download timeout. Loaded by every other script | Done |
| `00_setup.R` | 1 | Installs all packages, checks they load, locks versions with renv | Done |
| `01_download.R` | 2 | Downloads RNA counts, methylation beta values, clinical tables, and the TCGA-CDR survival table | Written, running |
| `02_match_samples.R` | 3 | Keeps primary tumors and the patients present in every table | Not written |
| `03_preprocess_rna.R` | 4 | Protein-coding genes, low-expression filter, VST, batch check | Not written |
| `04_preprocess_met.R` | 5 | Probe filters, KNN imputation, M-values | Not written |
| `05_clinical.R` | 6 | Builds one clean table with group, survival, age, grade | Not written |
| `06_split_features.R` | 7 | 70/30 split, top 2,000 features and scaling from training only | Not written |
| `07_mofa.R` | 8 | MOFA+ with 10 factors | Not written |
| `08_diablo.R` | 9 | DIABLO tuning, fit, and test accuracy | Not written |
| `09_survival.R` | 11 | Cox regression and Kaplan-Meier, training and test | Not written |
| `10_pathways.R` | 12 | GSEA on RNA, gometh on methylation | Not written |

Plan step 10 (comparing MOFA+ and DIABLO) and step 13 (the write-up) do not have their own script yet.

## Data sources

| Data | Source | How it is fetched |
| --- | --- | --- |
| RNA-seq counts | GDC, project TCGA-LGG, workflow "STAR - Counts" | `TCGAbiolinks` in `01_download.R` |
| Methylation beta values | GDC, project TCGA-LGG, platform "Illumina Human Methylation 450" | `TCGAbiolinks` in `01_download.R` |
| Clinical table | GDC | `GDCquery_clinic()` |
| IDH/codel groups | TCGA glioma subtype table | `TCGAquery_subtype("lgg")` |
| Survival (TCGA-CDR) | Liu et al. 2018, *Cell*, Supplementary Table S1 | Direct download from the GDC in `01_download.R` |

The data is public and has no access restrictions. Raw data is not edited by hand. Every change is made by a script, so the whole analysis can be run again from the start.

## Main package versions

The full list of 287 packages is in `renv.lock`. The main ones are below.

| Package | Version | Used for |
| --- | --- | --- |
| TCGAbiolinks | 2.40.0 | Download |
| SummarizedExperiment | 1.42.0 | Data container |
| DESeq2 | 1.52.0 | RNA normalization (VST) |
| minfi | 1.58.0 | CpG annotation |
| impute | 1.86.0 | KNN imputation |
| MOFA2 | 1.22.1 | MOFA+ |
| mixOmics | 6.36.0 | DIABLO |
| survival | 3.8.12 | Cox regression, Kaplan-Meier |
| survminer | 0.5.2 | Survival plots |
| fgsea | 1.38.0 | GSEA |
| missMethyl | 1.46.0 | Methylation pathway analysis |
| msigdbr | 26.1.1 | Gene sets |
| renv | 1.3.1 | Version locking |

## More information

`HANDOVER.md` has the current status, what was changed from the original plan, known issues, and the next steps.
