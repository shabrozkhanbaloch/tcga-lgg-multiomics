# Project Handover

Last updated: 9 December 2026

This file is for anyone who takes over or continues this project. It says where the work stands, what was decided, and what to do next. Read `README.md` first for the project goal and folder layout.

## Status in one line

The data is downloaded, cleaned, split into 356 training and 152 test patients, and cut down to 2,000 features per layer (Steps 0 to 7). MOFA+ is done as well (Step 8): two shared factors separate the three groups. DIABLO is done too (Step 9, test accuracy 98.7%), and so is the comparison (Step 10): both methods found the same two axes. The survival analysis is done (Step 11): Factor 1 and Factor 6 are linked to survival in training and test. All 13 steps of the plan are finished, and so are three add-ons: networks with Cytoscape (`11_network.R`), six publication-style figures (`12_figures.R`), and a guide to all results (`results/README.md`). The report is `report/report.md`. The references in the report were checked against the Crossref database (14 on 21 Nov 2026; the three new or changed ones on 8 Dec 2026).

**Sharing the project (5 Dec 2026).** The repository is public, and the processed data is published on Zenodo: https://doi.org/10.5281/zenodo.24845847. The GitHub release `v1.0.0` exists, but Zenodo has not archived it, so the code has no DOI yet. The reason is that the Zenodo webhook is missing on the repository (log item 54). See "Next steps", point 3.

## Progress by step

| Step | Task | Status | Notes |
| --- | --- | --- | --- |
| 0 | Write the question | Done | The question is in `README.md` |
| 1 | Set up the environment | Done | R 4.6.2, RStudio 2026.11.0, 19 packages, `renv.lock` written |
| 2 | Download the data | Done | Five files in `data/raw/`, all opened and checked on 21 Nov 2026 |
| 3 | Match samples | Done | 515 patients, same order in both layers. Flow: 534, 516, 516, 515 |
| 4 | RNA preprocessing | Done | 16,587 genes × 515 patients after VST. No sign of a plate effect in the PCA |
| 5 | Methylation preprocessing | Done | 399,449 CpGs × 515 patients, M-values, no missing values |
| 6 | Clean the clinical table | Done | 508 patients: IDHmut-codel 166, IDHmut-non-codel 248, IDHwt 94. 123 deaths |
| 7 | Train/test split and top 2,000 features | Done | 356 training (116 / 174 / 66) and 152 test (50 / 74 / 28) patients. 2,000 genes and 2,000 CpGs, scaled with training numbers |
| 8 | MOFA+ | Done | 10 factors. Factor 1 (IDH-wildtype or not) and Factor 3 (codel or not) are shared by both layers. Test scores saved in `mofa_factors.rds` |
| 9 | DIABLO | Done | 150 of 152 test patients in the right group (98.7%). 26.3% with shuffled labels, so no sign of leakage |
| 10 | Compare MOFA+ and DIABLO | Done | Factor 1 matches component 1, Factor 3 matches component 2 (0.88 to 0.98). Factors 2, 4 and 6 are not about the group |
| 11 | Survival analysis | Done | Factor 1: HR 2.24 (training), 2.31 (test), but nothing beyond the group. Factor 6: HR 0.51 and 0.48, and 0.63 and 0.67 after age, grade and group |
| 12 | Pathway analysis | Done | Factor 1: inflammation up, methylation down (G-CIMP). Factor 3: genes on 1p and 19q down. Factor 6: cell division down |
| 13 | IMRaD write-up | Done | `report/report.md`, with six figures from `results/figures/main/`. References checked against Crossref |
| Add-on | Networks with Cytoscape | Done | `11_network.R`. 383 links in the DIABLO network (two clusters), 694 STRING links for Factor 6. Cytoscape session saved |
| Add-on | Publication-style figures | Done | `12_figures.R` makes six figures (PDF and PNG) in `results/figures/main/` |
| Add-on | Guide to the results | Written | `results/README.md` explains every figure and table |

## What was done so far

**21 November 2026**

1. RStudio was updated from 2025.09.2 to 2026.11.0+203.
2. R was updated from 4.3.3 to 4.6.2. The plan needs R 4.4 or newer. The CRAN repository for Ubuntu "noble" was added to get the new version.
3. System libraries for building packages were installed (the list is in `README.md`).
4. A personal R package folder was created at `/home/home/R/x86_64-pc-linux-gnu-library/4.6`, because the system package folders are not writable without `sudo`.
5. The project folders and `tcga-lgg-multiomics.Rproj` were created.
6. All 19 packages were installed with `scripts/00_setup.R`, and every one loads.
7. `renv::init()` was run. `renv.lock` recorded 287 packages at that point, and `renv::status()` reports no issues.
8. OpenBLAS was installed, so R now uses the fast multi-core math library.
9. `scripts/00_config.R` and `scripts/01_download.R` were written.
10. `README.md` and `HANDOVER.md` were written.
11. A git repository was started (branch `main`) and the work so far was committed.
12. A private GitHub repository was created and the work was pushed to it.
13. A workflow diagram was added to `README.md` (`docs/workflow.svg`).
14. Step 2 was finished. `scripts/01_download.R` downloaded 534 RNA files and 534 methylation files (8.7 GB), and built `rna_se.rds`, `met_se.rds`, `clinical.rds`, `subtype.rds`, and the TCGA-CDR Excel file. All five were opened and checked. The numbers are in `README.md` under "What was downloaded".
15. `sesameData` and `sesame` were installed, because the methylation step stopped without them. `renv.lock` was updated and now records 297 packages.
16. `scripts/02_match_samples.R` (Step 3) was written and tested with its output sent to a temporary folder. It gave 515 matched patients and ran in under one minute.
17. Step 3 was finished. The owner ran `02_match_samples.R`. The outputs were checked: 515 patients, no duplicates, all primary tumors, and the same patient order in RNA and methylation.
18. `scripts/03_preprocess_rna.R` (Step 4) was written and tested with its output sent to a temporary folder. It gave 16,587 genes and ran in about 20 seconds. In the test, the PCA separated the three groups, and plate explained much less of PC1 and PC2 (R-squared 0.05 and 0.08) than group did (0.27 and 0.42).
19. Step 4 was finished. The owner ran `03_preprocess_rna.R`. The outputs were checked: 16,587 genes × 515 patients, no missing values, the same patient order as the matched list, and the same PCA numbers as in the test.
20. `scripts/04_preprocess_met.R` (Step 5) was written and tested with its output sent to a temporary folder. It gave 399,449 CpGs × 515 patients and ran in about 3 minutes. The test found a problem in the imputation, which the script now repairs (see "Things to know").
21. Step 5 was finished. The owner ran `04_preprocess_met.R`. The outputs were checked: 399,449 CpGs × 515 patients, no missing or infinite values, no values left at the false-zero floor, all probes on chromosomes 1 to 22, and the same patient order as the RNA matrix. One row of `results/met_probe_flow.csv` was written twice because a part was run twice; the repeated row was removed, and the scripts now drop repeated rows before saving.
22. Step 6 was finished. The owner ran `05_clinical.R`. The outputs were checked: 508 patients, no duplicates, all present in both data layers. One patient with the grade "[Discrepancy]" has the grade set to missing.
23. `scripts/06_split_features.R` (Step 7) was written and tested with its output sent to a temporary folder. The first test showed that 11 chrY genes and 89 chrX genes were among the top 2,000 RNA genes. The owner decided to leave chrX and chrY genes out of the RNA feature selection (see "Changes from the original plan"). After that change, no selected feature in either layer is linked to gender (largest R-squared 0.04).
24. Step 7 was finished. The owner ran `06_split_features.R`. The outputs were checked: 356 training and 152 test patients with no overlap, the same split when it is built again from seed 2026, 2,000 features per layer with none on chrX or chrY, training means of 0 and sds of 1, and no missing values.
25. `scripts/07_mofa.R` (Step 8) was written and tested with its output sent to a temporary folder. The Python part of MOFA2 was set up on this computer during the test (see "Things to know"). In the test, Factor 1 and Factor 3 were shared by both layers and separated the groups (R-squared 0.90 and 0.83 in training, 0.84 and 0.83 in test), and all ten factors came back with two other seeds.
26. Step 8 was finished. The owner ran `07_mofa.R`. The outputs were checked: 11 files, factor scores for 356 training and 152 test patients with no missing values, the saved model file gives the same scores as the saved table, and all numbers are the same as in the test run.
27. `scripts/08_diablo.R` (Step 9) was written and tested with its output sent to a temporary folder. In the test, tuning chose 50 and 25 genes and 50 and 50 CpGs, and the model put 150 of 152 test patients in the right group (accuracy 0.987). With shuffled training labels the accuracy fell to 0.26, so the high result is not caused by leakage. The first test showed that the tuning gave a different answer on every run; this was fixed (see "Things to know").
28. `scripts/08b_compare.R` (Step 10) was written and tested the same way. In the test, MOFA+ Factor 1 matched DIABLO component 1 and Factor 3 matched component 2 (correlations 0.92 to 0.98 in training, 0.88 to 0.97 in test), and almost all features kept by DIABLO were in the MOFA+ top 100.
29. Steps 9 and 10 were finished. The owner ran `08_diablo.R` and `08b_compare.R`. Part 5 of the DIABLO script first stopped with an error, because MOFA2 was still loaded and hides `predict()`; the script now calls `stats::predict()`. The outputs were checked: 16 files, the same patients and order as the split, and all numbers the same as in the test runs.
30. `scripts/09_survival.R` (Step 11) was written and tested with its output sent to a temporary folder. In the test, Factor 1 and Factor 6 were linked to overall survival in training (hazard ratio 2.24 and 0.51 per standard deviation) and in test (2.31 and 0.48). With age, grade and group in the model, Factor 6 kept its link (0.63 in training, 0.67 in test) and Factor 1 did not (0.86 in test). The proportional hazards check failed for Factor 1 (p = 0.004).
31. Step 11 was finished. The owner ran `09_survival.R`. The outputs were checked: 8 files, 120 rows in the Cox table, and all numbers the same as in the test run.
32. `scripts/10_pathways.R` (Step 12) was written and tested with its output sent to a temporary folder. In the test, Factor 1 went up with inflammation and mesenchymal gene sets and all of its top 500 CpGs had a negative weight; Factor 3 went down with the genes on chromosome arms 1p and 19q; Factor 6 went down with the cell division gene sets (E2F targets, G2M checkpoint). The GO test on the top CpGs found terms for Factor 3 only.
33. Step 12 was finished. The owner ran `10_pathways.R`. The outputs were checked: 6 files, and all numbers the same as in the test run. The GO test gives 3 terms for Factor 3 after a rounding fix in the script.
34. A first draft of the IMRaD report was written (`report/report.md`), with a hand-made patient flow diagram. That diagram was later replaced by Figure 1 of `12_figures.R` (see item 41).
35. The owner asked for a Cytoscape add-on. `scripts/11_network.R` was written. It builds two networks: the genes and CpGs chosen by DIABLO, linked by correlation, and the 80 top genes of Factor 6, linked through the STRING database. Parts 1 to 5 were tested with the output sent to a temporary folder: 383 links in the first network, in two separate clusters; 694 STRING links in the second, against 26 expected by chance. Cytoscape 3.10.5 was downloaded and unpacked to `~/cytoscape-unix-3.10.5`. Part 6, which sends the networks to Cytoscape, could not be tested, because Cytoscape was not running.
36. The owner asked whether the figures are ready for publication. They were not: each package drew in its own style. `scripts/12_figures.R` was written. It draws the main results again as five multi-panel figures with one color set, one font and journal sizes, as PDF and PNG. It was tested the same way and all five figures were looked at.
37. `results/README.md` was written. It explains every figure and every table for a reader who has not followed the analysis.
38. `patchwork`, `ggrepel`, `igraph` and `RCy3` were added to `00_setup.R`, and `patchwork` and `RCy3` were installed. `renv.lock` now records 310 packages.
39. The owner ran `11_network.R` and `12_figures.R`. The outputs were checked. Part 6 of the network script was tested against a running Cytoscape and fixed: each call now names its network, and the script waits before it saves an image. Cytoscape 3.10 needs Java 17, so Java 17 was unpacked inside the Cytoscape folder.
40. The working plots were moved from `results/figures/` to `results/figures/working/`, and all scripts and documents were updated to the new path.
41. Figure 1 (patient flow) is now drawn by `12_figures.R` from `results/patient_flow.csv` and the split, in the same style as the other figures. The hand-made SVG was removed, so no number in a figure is typed by hand.
42. The owner ran `12_figures.R` again. All twelve files (six figures as PDF and PNG) were checked. Step 13 was marked as done, and everything since Step 12 was committed and pushed in one commit, as the owner had asked.
43. The 14 references of the report were checked against the Crossref database, one by one, by DOI: authors, title, journal, year, volume and pages. All 14 matched. Two details were added: the page range of reference 5 ends in "416.e11", and reference 10 is version 3 of a preprint (posted 2021; the first version is from 2016). Issue numbers and DOIs were added to every reference.
44. The figures were embedded in `README.md` and in `results/README.md`, which before only named the files. The documents were rendered with the GitHub markdown service to check that the images appear.
45. An Acknowledgements section was added to `README.md` and to the report: thanks to the owner's teacher, Dr Aammar Tufail of Codanics, and his one-year course Bioinformatics Ka Chilla (40 topics); the standard TCGA data statement; the public data resources; and every tool used, in the order of the work. The tool list was checked against the `library()` and `::` calls in the scripts.
46. Muhammad Aammar Tufail (GitHub: `AammarTufail`) was added as co-author. An Authors table was added to `README.md`, the author line was added under the title of the report, and a `CITATION.cff` file was added so that GitHub shows a "Cite this repository" button. The commit of this change names him with a `Co-authored-by` line, which puts him in the contributors list of the repository. To give him access to the private repository, the owner must invite him under Settings, Collaborators.
47. The data record for Zenodo was prepared in the folder `zenodo/`: six input files and three result files (2.7 GB, copies from `data/processed/`), a README for the record, `MD5SUMS.txt`, and `gdc_manifest.tsv`. The manifest lists all 1,068 raw GDC files (data release 46.0) with ID, md5 and size; it was built from the downloaded files, and its checksums agree with the ones the GDC gave. A `LICENSE` file (MIT) and a README section "Run the analysis again from the processed data" were added. The `.rds` files in `zenodo/` are not in git (the `*.rds` rule); the text files are.
48. The short way was tested on 27 November 2026. A fresh clone of the repository got only the six input files, and the scripts `06` to `12` were run from the shell (without Part 6 of `11_network.R`, which needs Cytoscape). It took 7 minutes. All 32 result tables came out the same as the saved ones, byte for byte. The MOFA+ scores and the DIABLO scores agree to 13 decimal places, and all 152 test predictions are the same. Three pictures differ in small details (the place of jittered points and of labels), because that placement is random. Limits of this test: it ran on the same computer with the packages already installed, so `renv::restore()` on a new computer was not tested.
49. On 29 November 2026 the Zenodo folder was put in order. The 12 files to upload are now in `zenodo/upload/`, so that "upload everything in this folder" is the whole rule. The README of the record was rewritten: which files a reader needs, how to run the analysis again step by step (what to install, where to put the files, which scripts in which order, how long each takes), and three ways to check the results. Every command and R snippet in it was run. A new file `zenodo/UPLOAD_GUIDE.md` (not uploaded) tells the owner what to upload, what not, and what to enter in each field of the Zenodo form, with text to copy. The field names were checked against the Zenodo help pages; the help pages do not cover "Related works", "Version" and "Languages", so those names are from memory.
50. On 4 December 2026 the owner's name was written in full, "Shabroz Khan Baloch", as on the owner's LUAD record on Zenodo, in `README.md`, `CITATION.cff`, `LICENSE`, the report and the Zenodo README. The co-author gave permission to make the repository public. Before that, the whole git history was checked: no passwords, tokens or keys, no personal email address (every commit uses the GitHub noreply address), and no data files. All changes since 22 November were committed, pushed, and the repository was made public. The DOI the owner first gave (10.5281/zenodo.24509337) belongs to the LUAD project, not to this one.
51. The owner reserved the DOI of the data record on Zenodo: 10.5281/zenodo.24845847. It was written into `zenodo/upload/README.md` (to be uploaded again before publishing), into `README.md` (with a DOI badge), `CITATION.cff`, and a new section "Data and code availability" in the report.
52. The data record was published on Zenodo on 4 December 2026: https://doi.org/10.5281/zenodo.24845847, version 1.0.0, open access, CC BY 4.0. Creators: Shabroz Khan Baloch, and Muhammad Aammar Tufail with the role Supervisor (affiliation Codanics). Related works: "Is supplemented by" the GitHub repository, "Is derived from" the GDC project TCGA-LGG. The record was checked through the Zenodo API after publishing: the DOI opens the record, and the md5 of all 12 files matches the files in `zenodo/upload/`.
53. On 4 December 2026 the owner switched on this repository in the GitHub page of Zenodo. A file `.zenodo.json` was added; Zenodo reads it when it archives a GitHub release (type software, both authors, MIT licence, keywords, and the link "Is supplement to" the data record). `CITATION.cff` was brought up to date: version 1.0.0, MIT licence, and the data record moved from `identifiers` (which would have said that the code has the data DOI) to `references`. Then the release `v1.0.0` was made on GitHub.
54. Zenodo did not archive the release `v1.0.0`. A search of Zenodo for 10 minutes found no software record linked to this repository or to the data DOI. (One record with the same repository name was found, but it belongs to another GitHub user and has nothing to do with this project.) The list of webhooks of the repository on GitHub is empty: when a repository is switched on in Zenodo, Zenodo adds a webhook, and without it Zenodo never hears of a release. Likely cause: the Zenodo list of repositories was out of date, because the repository was private until the same day.
55. On 8 December 2026 reference 10 of the report (fgsea, Korotkevich et al.) was corrected after a reference check flagged the year. Crossref registers this preprint with the year 2016 (the year of its first version), while the report gave 2021, the year of version 3. The reference now gives 2016 and no longer names a version, so that it matches the registered record. Title, first author and DOI (10.1101/060012) were already correct.
56. A small PDF of the report was made: `report/report.pdf`, 14 pages, A4, 917 KB (the limit asked for was 1 MB). How it was made: the six figures were shrunk to 1,350 pixels wide; `pandoc` turned `report/report.md` into HTML with a simple print style; Google Chrome (headless) printed the HTML to PDF; Ghostscript stored the pictures as JPEG. The text stays sharp, because it is real text and not a picture. If the report changes, the PDF must be made again in the same way.
57. At the owner's request, Muhammad Aammar Tufail was taken out of the author line at the top of the report, which now names only Shabroz Khan Baloch. He is still thanked in the Acknowledgements of the report. The PDF was made again in the same way (14 pages, 917 KB). Elsewhere he is still named as co-author: `README.md` (Authors), `CITATION.cff`, `.zenodo.json`, `LICENSE`, and the Zenodo data record (as Supervisor).
58. The report was audited in two ways and corrected. (1) Against Wikipedia's guideline "Signs of AI writing": no AI vocabulary, em dashes, curly quotes, hidden characters or tool leftovers were found; the "not X, but Y" sentences and the bold thesis sentences in the Discussion were rewritten in plain form. (2) A scientific check of about 280 numbers against the CSV tables found no real mismatch. The wording was made more careful where the evidence is weaker: the link of Factor 6 with survival beyond age, grade and group is now called suggestive, not confirmed (test FDR 0.22; PFI not significant after adjustment); Factor 1 is described as not separable from the group, rather than adding nothing; the three lines of evidence for Factor 6 are called views of the same RNA data, not independent; Factor 6 also goes with less mesenchymal and immune signal; cell division genes also load on Factor 2; the shuffled-label check is described for what it can and cannot show. Small fixes: allograft rejection added to the strongest Factor 1 sets; the DIABLO network has two main clusters plus a group of three; the Factor 6 HR with age and grade is 0.62 (0.615); G-CIMP, NES, HR and CGGA are defined; methods added for the follow-up (reverse Kaplan-Meier), the PCA R², grade inside the groups and the MKI67 correlation; the 1% rule for shared factors; Kruskal-Wallis p values; missing figure panel references (2d, 3f, 4e). Two limitations were added (many tests; the 2021 WHO classification). References: STRING is now cited with its 2025 paper, which describes version 12.5 (was the 2023 paper, version 12.0); new [15] Verhaak 2010 for CHI3L1 as a mesenchymal marker, which also closes the old open item about the marker sentence; new [16] Louis 2021 (WHO classification). All three were checked on Crossref. The note "every number is in a table" now lists the few numbers that are not. The PDF was made again (15 pages, 927 KB).

## How the project is worked on

These are the working rules agreed for this project.

- **The owner runs every script in RStudio**, one part at a time, and checks the result of each part before moving on.
- **Scripts are written in simple English and are well commented.** Each script has a header (what it does, what it needs, what it produces, how to run it), a comment before each step that says what and why, and check lines with the expected result.
- **Scripts use the full power of the computer.** Every script starts with `source("scripts/00_config.R")`, which turns on all 16 CPU cores.
- **Everything is documented.** When a step is finished, the status tables in this file and in `README.md` are updated, and so is the workflow diagram `docs/workflow.svg`. A comment at the top of that file explains how to change the progress marks.
- **Raw data is never edited by hand.** All changes are made by scripts.
- **Work is saved in git.** Scripts, documents, and `renv.lock` are committed. Data files (`data/`, `*.rds`, `*.hdf5`) are not, because they are large and the scripts can rebuild them. The rules are in `.gitignore`.
- **The repository is on GitHub.** It was private until 4 December 2026 and is public now: `https://github.com/shabrozkhanbaloch/tcga-lgg-multiomics`. After each finished step, the work is committed and pushed to the `main` branch.

## Changes from the original plan

The original plan is the document "TCGA-LGG Multi-omics Mini Project: Locked Plan" (18 November 2026). The locked decisions were not changed. These small practical changes were made.

| Change | Reason |
| --- | --- |
| `minfi` was added to the package list | The Step 5 code calls `minfi::getAnnotation()`, but the plan's install list did not include it |
| The TCGA-CDR Excel file is downloaded by `01_download.R` | The plan said to download it by hand. The script does it from the public GDC link, so the step can be repeated |
| `00_config.R` was added | To use all CPU cores. It is not in the plan |
| `sesameData` and `sesame` were added to the package list | `GDCprepare()` needs them to build the methylation object. Without them it stops with "sesameData package is needed" |
| `01_download.R` turns off the ExperimentHub "create directory?" question | The question stops the script and waits for an answer in the Console |
| The TCGA-CDR Excel file is read with `na = "#N/A"` and `guess_max = 20000` | Without these, reading the file prints over 1,000 warnings |
| Step 3 saves its results to `data/processed/` and writes `results/sample_flow.csv` | The plan kept the objects in memory only. Saving them lets each script start on its own, and the flow table is needed for Figure 1 |
| Large processed files are saved with `compress = FALSE` | Much faster to write and read. Disk space is not a limit here |
| Genes on chrX and chrY are left out when the top 2,000 RNA genes are picked (Step 7) | Decided by the owner on 21 Nov 2026. The plan removed chrX and chrY from methylation so that the model does not learn the sex of the patient, but it did not do the same for RNA. Without this, 11 male-only chrY genes were among the most variable genes. 627 genes are left out (615 on chrX, 12 on chrY), and 15,960 remain to choose from. The full RNA matrix on disk keeps all genes, because the pathway analysis needs them |
| Step 6 does not cut the RNA and methylation files down to the final patients. Step 7 does it when it reads them | Earlier output files are never overwritten |
| Step 6 sets the grade "[Discrepancy]" to missing and saves a summary table per group | One patient has that value. It is not a real grade. The summary table can be Table 1 of the report |
| Step 5 takes the chromosome of each probe from the data object itself (hg38), not from the `minfi` hg19 annotation package | The GDC data is on hg38 and already carries the probe positions, so no second annotation is needed. `minfi` is still installed but is not used so far |
| Step 5 repairs false zeros after KNN imputation | `impute.knn()` filled 1,552 of 943,694 missing cells with exactly 0. They are replaced with the average of the probe. Details are in "Things to know" |
| Step 5 saves a probe table, a probe count table, and the beta histogram | The plan only drew the histogram on screen |
| Step 4 saves the PCA plots, a gene count table, and adds an R-squared number to the batch check | The plan only drew the plot on screen. With 19 plates, colors alone are hard to judge, so a number is added |
| Step 8 uses `convergence_mode = "medium"`, sets no data options by hand, and saves tables and figures | "medium" is stricter than the default and still fast. The plan only drew the plots on screen |
| Step 8 checks the test-score formula on the training patients and compares the group separation in training and test | The plan gave the formula without a check |
| Step 8 runs the model with two more seeds inside the script | The plan asked for this check but had no code for it |
| Step 9 gives the seed to `tune.block.splsda()` through its `seed` argument and runs the tuning on all cores | `set.seed()` does not reach the worker processes, so the tuning result changed from run to run |
| Step 9 adds a shuffled-label check, the accuracy of each layer alone, and saves all plots and tables | The plan asked to check for leakage if the accuracy is near 100% but had no code for it |
| Step 10 has its own script, `08b_compare.R` | The plan gave three code lines but no script name. The script also repeats the comparison on the test patients and looks at the factors that are not about the group |
| Step 11 scales every factor to sd 1 (with training numbers) and gives times in years | The hazard ratios of the ten factors can then be compared, and the plots are easier to read |
| Step 11 runs all three models for all ten factors, in training and test, for OS and PFI, and looks closely at Factor 1 and Factor 6 | The plan wrote the code for Factor 1 only. Factor 6 is the second factor with an FDR below 0.05, and it is not about the group |
| Step 11 adds a forest plot and saves all tables and plots | The plan only drew the plots on screen |
| Step 12 runs GSEA for Factors 1, 3, 6 and 2, on the training patients only | The plan wrote the code for Factor 1. These four are the factors that Steps 8 to 11 showed to matter |
| Step 12 adds a GSEA with chromosome band gene sets (MSigDB C1) for Factor 3 | The plan expected lower expression of 1p and 19q genes for the codel factor. This tests it directly |
| Step 12 counts the direction of the top 500 CpG weights per factor | To check the plan's G-CIMP expectation with a number |
| Step 12 calls `msigdbr(collection = "H")` | The `category` argument of the plan's code is the old name |
| A network add-on with Cytoscape was added (`11_network.R`) | Asked for by the owner on 21 Nov 2026. It is not in the plan |
| In the DIABLO network, a link is drawn if the correlation is 0.6 or more and it is among the three strongest links of the gene or of the CpG | The plan's circos plot uses a cut-off of 0.7 only, which gives about 2,500 links and cannot be read |
| The STRING links are fetched from the STRING web service inside the script | It needs no extra package and no manual steps in Cytoscape. Only the 80 gene names are sent |
| Publication-style figures were added (`12_figures.R`) and the report uses them | Asked for by the owner. The plan's six figures were single plots in package default styles |
| The report shows Factor 1 against Factor 3, not Factor 1 against Factor 2 as the plan listed | Factors 1 and 3 are the two shared factors and show all three groups. The plot of Factor 1 against Factor 2 is still in `results/figures/working/` |
| The report has a seventh result section and a sixth figure for the networks | For the Cytoscape add-on |
| Figures are kept in two folders: `results/figures/working/` and `results/figures/main/` | The plan had one folder. Working plots and finished figures are kept apart, so that a reader knows which ones to look at. `00_config.R` creates the folders |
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
- **Do not run a slow line together with the lines after it.** If R stops to ask a question, the next lines are taken as the answer. This happened once during Step 2.
- **`impute.knn()` can fill a cell with exactly 0.** When it splits the matrix into groups, a probe can end up with no usable neighbors, and the function then writes 0 instead of a real guess. In this data that happened in 1,552 cells across 106 probes. A false 0 becomes a very low M-value and would make the probe look highly variable in Step 7. `04_preprocess_met.R` finds these cells and replaces them with the average of the probe. This should be mentioned in the Methods section.
- **Three patients have no IDH/codel group.** They stay in the data after Step 3 and are removed in Step 6.
- **`df.rds`, `results.rds`, and `MANIFEST.txt` in the project folder** were written by TCGAbiolinks during the download. They are not used by the scripts and are not in git.
- **The download step cannot be sped up by the CPU.** Its speed depends on the internet connection and the GDC server.
- **MOFA2 needs Python, and sets it up by itself.** The first call of `run_mofa(use_basilisk = TRUE)` builds Python 3.12 and installs `mofapy2` in `~/.cache/R/basilisk/`. This took about 8 minutes and was done on 21 Nov 2026, so later runs start at once. On a new computer, expect that wait once.
- **MOFA+ warns that Factors 1 and 2 follow the average level of the features.** This is expected here. IDH-mutant tumors have more methylation across the genome (G-CIMP), and Factor 1 is that pattern.
- **In mixOmics, give the seed to the function, not to `set.seed()`.** The tuning runs on 16 worker processes, and `set.seed()` (or `RNGseed` in the BiocParallel settings) does not fix their random numbers. `tune.block.splsda(..., seed = 2026)` does.
- **MOFA2 hides `predict()`.** MOFA2 has its own function called `predict()`. If MOFA2 is loaded in the same R session, `predict(diablo, newdata = ...)` stops with "unused argument (newdata = X_test)". `08_diablo.R` uses `stats::predict()` to avoid this. The owner hit this error in Part 5 on 21 Nov 2026, because RStudio still had MOFA2 loaded from Step 8.
- **Cytoscape needs Java 17.** This computer has Java 21, so Java 17 was unpacked inside the Cytoscape folder, and `start_cytoscape.sh` starts Cytoscape with it. `cytoscapePing()` stops with "object 'res' not found" when Cytoscape is not open or still loading.
- **Cytoscape is in the home folder.** Start it from a terminal with `~/cytoscape-unix-3.10.5/start_cytoscape.sh` and wait until the window is loaded. Part 6 of `11_network.R` only works while Cytoscape is open. The download (`~/Cytoscape_dl/cytoscape.tar.gz`, 364 MB) can be deleted.
- **Do not use Cytoscape from two places at once.** Two runs of Part 6 at the same time write into the same Cytoscape and spoil each other's images. This happened once on 21 Nov 2026.
- **`12_figures.R` needs the tables of `11_network.R`.** Run Parts 1 to 5 of the network script first.
- **The figures use the font Arial.** It is installed on this computer. On a computer without it, R falls back to another font and prints warnings.
- **The GPU is not needed yet.** Only MOFA+ can use it, and the model here is small enough to train on the CPU in a few minutes.
- **VS Code shows a false error on the R scripts.** Its R extension still looks in the old R 4.3 package folder. This does not affect the scripts or RStudio.
- **The folder name has a space in it.** This has caused no problem so far. Paths inside the scripts are relative to the project folder, so they are not affected.

## Limitations to write in the report

These come from the plan and must appear in the Discussion section.

- Only one dataset (TCGA) is used. There is no external validation.
- VST and KNN imputation are run on all patients before the split. This is a small data leak.
- LGG has few deaths, so the survival estimates will have wide confidence intervals.
- The proportional hazards check fails for Factor 1 (p = 0.004): its effect is largest in the first years and gets smaller later. Its hazard ratio is an average over the follow-up time.
- Factor 1 and the IDH/codel group carry almost the same information, so a model with both gives unstable numbers for Factor 1 (2.18 in training, 0.86 in test).
- The GO test on methylation (gometh) found no terms for Factor 1 and Factor 6, and three development terms for Factor 3. The methylation layer gives a clear direction but no clear pathway.
- The plan expected the cell division gene sets on the IDH-wildtype side. In this data they belong to a separate factor (Factor 6), not to Factor 1.
- The link of Factor 6 with survival beyond age, grade and group is seen in training (FDR 0.002) and has the same size in test, but the test set has only 37 deaths and cannot confirm it on its own (p = 0.026, FDR 0.22).
- Tumor samples also contain normal cells (tumor purity), which changes both expression and methylation.
- The results are associations, not causes.

## Next steps

### Sharing the project (started on 27 November 2026, not finished)

The plan is the same as for the owner's LUAD project: the processed data goes to Zenodo, the code stays on GitHub, and a reader clones the code, downloads the data, and runs the scripts `06` to `12`. The scripts need no change for this; the test in log item 48 used the code as it is on GitHub.

What is done:

- The repository is public (4 December 2026), with `LICENSE` (MIT) and the README section "Run the analysis again from the processed data".
- The folder `zenodo/upload/` holds the 12 files to upload (2.7 GB): six input files, three result files, `README.md`, `MD5SUMS.txt`, `gdc_manifest.tsv`. Only the text files are in git.
- The short way was tested in a fresh clone and gave the same tables (log item 48).

What is left, in this order:

1. **Done: the data record is published** (10.5281/zenodo.24845847, log item 52). Its files are final; a real change needs a new version on Zenodo. The metadata (title, description, keywords) can still be edited. The keyword "DNA methylation" is missing there and could be added.
2. **Done: the DOI is in `README.md` (badge), `CITATION.cff`, the report and the Zenodo README.**
3. **Code DOI: not done yet (log items 53 and 54).** Do these steps in order:
   1. The owner opens the GitHub page of Zenodo, clicks **Sync now**, waits a minute, finds `shabrozkhanbaloch/tcga-lgg-multiomics` (not the LUAD repository) and switches it on. If it already shows on, switch it off and on again.
   2. Check that the webhook is there: `gh api repos/shabrozkhanbaloch/tcga-lgg-multiomics/hooks` must list a hook whose URL points to zenodo.org.
   3. Delete the release `v1.0.0` on GitHub (keep the tag) and create it again with the same tag, title and notes (`gh release delete v1.0.0 --yes`, then `gh release create v1.0.0 ...`; the notes are on the release page now, copy them first with `gh release view v1.0.0`). Zenodo reacts only to a release that is published after the switch is on.
   4. Find the new record: search Zenodo for software records whose related works contain `shabrozkhanbaloch`. Check title, both authors, MIT licence and the link to the data record (all come from `.zenodo.json`).
   5. Write the code DOI into `README.md` (a second badge), `CITATION.cff` (`identifiers`), the report (section "Data and code availability"), and this file. Then commit and push.
   6. The owner edits the data record on Zenodo and adds a related work: "Is supplemented by", the code DOI, resource type Software. Then publishes the change (only the metadata changes, not the files).
   For a later code version, make a new GitHub release; Zenodo then makes a new version of the code record by itself.
4. **The LUAD project.** Its data record is 10.5281/zenodo.24509337 (24 November 2026). Its code should get its own Zenodo record in the same way as in point 3.

Optional improvements:

- `renv::status()` reports one small difference: the lock file has KernSmooth 2.23-22, the library has 2.23-27. Run `renv::snapshot()` to bring the lock file up to date. No result depends on it.
- `11_network.R` stops with an error at Part 6 when it is run from a terminal and Cytoscape is not open. Everything needed is saved before that, and the README of the record says so. The script could skip Part 6 by itself when Cytoscape is not found.
- Test `renv::restore()` on a second computer. The test so far used the packages that were already installed.
- Fix the random placement in three pictures (`geom_jitter` in `12_figures.R`, label placement in `11_network.R` and `07_mofa.R`) with a seed, so that the pictures also come out the same on every run. The numbers are not affected.
- The files `df.rds` and `results.rds` in the project root (made on 21 November) are not read by any script and are not in git. Check what they are before deleting them. `MANIFEST.txt` there is the last download list written by TCGAbiolinks (33 files only); the full list is `zenodo/gdc_manifest.tsv`.

### The report

1. Done (log item 58): the marker gene sentence now has a reference, and the Discussion was audited.
2. Possible follow-up work is listed in section 4.5 of the report.

## Where things are

| Item | Location |
| --- | --- |
| Project overview | `README.md` |
| Scripts | `scripts/` |
| Package versions | `renv.lock` |
| Raw data | `data/raw/` |
| Processed data | `data/processed/` |
| Figures | `results/figures/main/` (finished figures for the report) and `results/figures/working/` (one plot per result, for checking) |
| Guide to all figures and tables | `results/README.md` |
| Network tables and Cytoscape session | `results/network/` |
| Report | `report/report.md` |
