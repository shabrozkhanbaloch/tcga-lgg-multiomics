# Project Handover

Last updated: 21 November 2026

This file is for anyone who takes over or continues this project. It says where the work stands, what was decided, and what to do next. Read `README.md` first for the project goal and folder layout.

## Status in one line

The environment is fully set up and the data download (Step 2) has started. No analysis has been done yet.

## Progress by step

| Step | Task | Status | Notes |
| --- | --- | --- | --- |
| 0 | Write the question | Done | The question is in `README.md` |
| 1 | Set up the environment | Done | R 4.6.2, RStudio 2026.11.0, 19 packages, `renv.lock` written |
| 2 | Download the data | In progress | `01_download.R` is written. The download folder was created on 21 Nov 2026 |
| 3 | Match samples | Not started | |
| 4 | RNA preprocessing | Not started | |
| 5 | Methylation preprocessing | Not started | |
| 6 | Clean the clinical table | Not started | |
| 7 | Train/test split and top 2,000 features | Not started | |
| 8 | MOFA+ | Not started | |
| 9 | DIABLO | Not started | |
| 10 | Compare MOFA+ and DIABLO | Not started | |
| 11 | Survival analysis | Not started | |
| 12 | Pathway analysis | Not started | |
| 13 | IMRaD write-up | Not started | |

## What was done so far

**21 November 2026**

1. RStudio was updated from 2025.09.2 to 2026.11.0+203.
2. R was updated from 4.3.3 to 4.6.2. The plan needs R 4.4 or newer. The CRAN repository for Ubuntu "noble" was added to get the new version.
3. System libraries for building packages were installed (the list is in `README.md`).
4. A personal R package folder was created at `/home/home/R/x86_64-pc-linux-gnu-library/4.6`, because the system package folders are not writable without `sudo`.
5. The project folders and `tcga-lgg-multiomics.Rproj` were created.
6. All 19 packages were installed with `scripts/00_setup.R`, and every one loads.
7. `renv::init()` was run. `renv.lock` records 287 packages, and `renv::status()` reports no issues.
8. OpenBLAS was installed, so R now uses the fast multi-core math library.
9. `scripts/00_config.R` and `scripts/01_download.R` were written.
10. `README.md` and `HANDOVER.md` were written.
11. A git repository was started (branch `main`) and the work so far was committed.
12. A private GitHub repository was created and the work was pushed to it.

## How the project is worked on

These are the working rules agreed for this project.

- **The owner runs every script in RStudio**, one part at a time, and checks the result of each part before moving on.
- **Scripts are written in simple English and are well commented.** Each script has a header (what it does, what it needs, what it produces, how to run it), a comment before each step that says what and why, and check lines with the expected result.
- **Scripts use the full power of the computer.** Every script starts with `source("scripts/00_config.R")`, which turns on all 16 CPU cores.
- **Everything is documented.** When a step is finished, the status tables in this file and in `README.md` are updated, and so is the workflow diagram `docs/workflow.svg`. A comment at the top of that file explains how to change the progress marks.
- **Raw data is never edited by hand.** All changes are made by scripts.
- **Work is saved in git.** Scripts, documents, and `renv.lock` are committed. Data files (`data/`, `*.rds`, `*.hdf5`) are not, because they are large and the scripts can rebuild them. The rules are in `.gitignore`.
- **The repository is on GitHub.** It is private: `https://github.com/shabrozkhanbaloch/tcga-lgg-multiomics`. After each finished step, the work is committed and pushed to the `main` branch.

## Changes from the original plan

The original plan is the document "TCGA-LGG Multi-omics Mini Project: Locked Plan" (18 November 2026). The locked decisions were not changed. These small practical changes were made.

| Change | Reason |
| --- | --- |
| `minfi` was added to the package list | The Step 5 code calls `minfi::getAnnotation()`, but the plan's install list did not include it |
| The TCGA-CDR Excel file is downloaded by `01_download.R` | The plan said to download it by hand. The script does it from the public GDC link, so the step can be repeated |
| `00_config.R` was added | To use all CPU cores. It is not in the plan |
| The project folder is `TCGA-LGG multi-omics`, not `tcga-lgg-multiomics` | The folder already existed. The RStudio project file inside it uses the planned name |

## Computer

| Part | Detail |
| --- | --- |
| Operating system | Linux Mint 22.2 (based on Ubuntu 24.04 "noble") |
| CPU | Intel i9-11950H, 8 cores, 16 threads |
| RAM | 125 GB |
| GPU | NVIDIA RTX 3080 Laptop, 16 GB. Not used so far |
| Disk | NVMe SSD, about 1.2 TB free on `/data` |
| Project path | `/data/TCGA-LGG multi-omics` |

## Things to know

- **`sudo` needs the owner's password.** System installs must be run by the owner in a terminal.
- **The plan's code is sample code.** The plan says it was not run before. Function names can differ between package versions, so each new script should be run on a small part first.
- **The methylation download is slow.** It can take 1 to 3 hours. If it stops, run the same part again. Files that are already downloaded are skipped.
- **The download step cannot be sped up by the CPU.** Its speed depends on the internet connection and the GDC server.
- **The GPU is not needed yet.** Only MOFA+ can use it, and the model here is small enough to train on the CPU in a few minutes.
- **VS Code shows a false error on the R scripts.** Its R extension still looks in the old R 4.3 package folder. This does not affect the scripts or RStudio.
- **The folder name has a space in it.** This has caused no problem so far. Paths inside the scripts are relative to the project folder, so they are not affected.

## Limitations to write in the report

These come from the plan and must appear in the Discussion section.

- Only one dataset (TCGA) is used. There is no external validation.
- VST and KNN imputation are run on all patients before the split. This is a small data leak.
- LGG has few deaths, so the survival estimates will have wide confidence intervals.
- Tumor samples also contain normal cells (tumor purity), which changes both expression and methylation.
- The results are associations, not causes.

## Next steps

1. Finish running `scripts/01_download.R` in RStudio (Parts 1 to 5).
2. Check the results: `rna_se.rds`, `met_se.rds`, `clinical.rds`, `subtype.rds`, and the TCGA-CDR Excel file must all be in `data/raw/`.
3. Write and run `scripts/02_match_samples.R` (Step 3 of the plan).
4. Update the status tables in this file and in `README.md`.

## Where things are

| Item | Location |
| --- | --- |
| Project overview | `README.md` |
| Scripts | `scripts/` |
| Package versions | `renv.lock` |
| Raw data | `data/raw/` |
| Processed data | `data/processed/` |
| Figures | `results/figures/` |
| Report | `report/` |
