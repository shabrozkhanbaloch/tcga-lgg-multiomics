# How to upload the data to Zenodo

This guide is for the owner of the project. **Do not upload this file.** It only says what to do on the Zenodo website.

Follow the parts in order. Each box of text marked "Copy this" can be pasted into the Zenodo form as it is.

---

## Part 1. What to upload, and what not

### Upload: every file in the folder `zenodo/upload/`

There are 12 files, 2.7 GB in total. Upload all 12 and nothing else.

| No. | File | Size | Why it is uploaded |
| --- | --- | --- | --- |
| 1 | `README.md` | 12 KB | Explains the record and how to run the analysis again |
| 2 | `MD5SUMS.txt` | 1 KB | Lets a reader check the download |
| 3 | `gdc_manifest.tsv` | 191 KB | The list of the raw GDC files |
| 4 | `rna_vst.rds` | 66 MB | Input file |
| 5 | `met_m.rds` | 1.6 GB | Input file |
| 6 | `meta.rds` | 7 KB | Input file |
| 7 | `rna_gene_info.rds` | 208 KB | Input file |
| 8 | `met_probe_info.rds` | 3.3 MB | Input file |
| 9 | `rna_matched.rds` | 1.1 GB | Input file |
| 10 | `split.rds` | 15 MB | Result file, for comparison |
| 11 | `mofa_factors.rds` | 233 KB | Result file, for comparison |
| 12 | `diablo.rds` | 11 MB | Result file, for comparison |

Zenodo allows 100 files and 50 GB in one record, so this fits easily.

### Do not upload

| What | Why not |
| --- | --- |
| `zenodo/UPLOAD_GUIDE.md` (this file) | It is only for you |
| `data/raw/` (11 GB) | The GDC keeps the raw data. `gdc_manifest.tsv` names every file. |
| `data/processed/met_matched.rds` (2.1 GB) and `patients_matched.rds` | No script from `06` on reads them |
| The scripts, the figures, the report | They are on GitHub. The code gets its own Zenodo record later. |
| `df.rds`, `results.rds`, `MANIFEST.txt` in the project folder | Not part of the analysis |

---

## Part 2. Before you start

Both of these were settled on 4 December 2026:

1. **The GitHub repository is public.** The README of the record sends the reader to GitHub for the code, so this had to come first.
2. **Both authors agree.** The record names Muhammad Aammar Tufail as an author, and the files get the CC BY 4.0 licence. He gave his permission.

Until you press **Publish**, nothing is public and everything can still be changed or deleted.

---

## Part 3. The upload, step by step

### Step 1. Start a new upload

1. Go to https://zenodo.org and log in.
2. Click the plus sign at the top of the page and choose **New upload**.

### Step 2. Add the files

1. Click **Upload files** (or drag the files onto the page).
2. Choose all 12 files in `zenodo/upload/`.
3. Wait until every file is fully uploaded. The two large files (1.6 GB and 1.1 GB) take the longest.
4. In the file list, tick the box in the **Preview** column for `README.md`. Without this, Zenodo shows another file first on the record page.

### Step 3. Get the DOI and write it into the README

Do this before you publish. After publishing, the files should be treated as final.

1. In the field **Digital Object Identifier**, the form asks "Do you already have a DOI for this upload?" Choose **No**.
2. Click **Get a DOI now!** Zenodo shows a DOI like `10.5281/zenodo.1234567`. Copy it.
3. Click **Save draft**.
4. Open `zenodo/upload/README.md` on your computer. Near the top there is this line:

   `- DOI of this record: 10.5281/zenodo.XXXXXXX`

   Replace `10.5281/zenodo.XXXXXXX` with your DOI and save the file.
5. Back on Zenodo, remove the old `README.md` from the file list and upload the changed one. Tick its **Preview** box again.

Do not delete the draft after this step. If the draft is deleted, the reserved DOI is lost.

### Step 4. Fill in the form

Fields with a red star must be filled in. The names below are the ones Zenodo uses; if a field is not on your form, skip it.

| Field | What to enter |
| --- | --- |
| Resource type | Dataset |
| Title | See "Copy this: title" below |
| Publication date | Leave the date Zenodo suggests (today) |
| Creators | Click **Add creator** twice. First: family name `Baloch`, given name `Shabroz Khan`. Second: family name `Tufail`, given name `Muhammad Aammar`. Add an affiliation and an ORCID for each if you have them. Keep this order. |
| Description | See "Copy this: description" below |
| Licenses | Creative Commons Attribution 4.0 International |
| Keywords and subjects | See "Copy this: keywords" below. Enter them one by one. |
| Languages | English |
| Version | 1.0.0 |
| Related works | Relation: "Is supplemented by". Identifier: `https://github.com/shabrozkhanbaloch/tcga-lgg-multiomics`. Scheme: URL. Resource type: Software. |
| Visibility | Public (for the files) |

**Copy this: title**

```
Processed data for "Shared RNA and methylation patterns in lower grade glioma: a multi-omics analysis of TCGA-LGG"
```

**Copy this: description**

```
Processed RNA-seq and DNA methylation (450k array) data of patients with lower grade glioma from The Cancer Genome Atlas (TCGA-LGG). 515 patients have both data types; 508 of them have an IDH/codel group and are used in the analysis (356 training, 152 test).

With these files and the code, the analysis can be run again from the feature selection to the final figures, without downloading or cleaning the raw data. The analysis joins the two data types with MOFA+ and DIABLO, tests the factors against survival, and explains them with pathway analysis.

The record holds six input files, three result files for comparison, a list of the 1,068 raw GDC files the data was made from (GDC data release 46.0), and checksums. The file README.md explains every file and gives step-by-step instructions to run the analysis again and to check the results.

Code: https://github.com/shabrozkhanbaloch/tcga-lgg-multiomics

The results shown here are in whole or part based upon data generated by the TCGA Research Network: https://www.cancer.gov/tcga.
```

**Copy this: keywords**

```
multi-omics
lower grade glioma
TCGA-LGG
RNA-seq
DNA methylation
MOFA+
DIABLO
reproducible research
```

### Step 5. Check and publish

1. Click **Save draft**. Zenodo marks any field that is wrong or missing.
2. Click **Preview**. Check on the preview page:
   - the README is shown and the DOI in it is the real one,
   - all 12 files are listed,
   - both authors are named, in the right order,
   - the licence is CC BY 4.0.
3. When everything is right, and Part 2 is settled, click **Publish** and confirm.

---

## Part 4. After publishing

### What can still be changed

| What | Can it be changed? |
| --- | --- |
| Title, description, authors, keywords | Yes, at any time, with the **Edit** button |
| The files | Treat them as final. Zenodo's own help pages do not agree on this: some say small file fixes are possible for a short time after publishing, others say files cannot be changed. |
| A real change to the data | Make a **New version** of the record. It gets its own DOI. |

### What to do in the project

The DOI must be written into four places in the project:

1. `README.md`, in the section "Run the analysis again from the processed data" (it now says "DOI: to be added after the upload")
2. `CITATION.cff`
3. `report/report.md`
4. `HANDOVER.md`

Then the changes can be committed and pushed, when you decide to.

### Later

- Give the code its own Zenodo record (a GitHub release `v1.0.0`, resource type "Software"), and link the two records to each other under **Related works**.
- Do the same for the code of the LUAD project.
