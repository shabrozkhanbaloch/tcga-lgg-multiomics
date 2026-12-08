# Shared RNA and methylation patterns in lower grade glioma: a multi-omics analysis of TCGA-LGG

**Shabroz Khan Baloch**

21 November 2026

## Summary

**Question.** In lower grade glioma, what patterns are shared between RNA and DNA methylation, do these patterns separate the IDH/codel groups, and are they linked to survival?

**Methods.** RNA-seq and 450k methylation data of 508 TCGA-LGG patients were split into a training set (356) and a test set (152). The 2,000 most variable genes and CpGs were chosen from the training set. MOFA+ (unsupervised) and DIABLO (supervised) were trained on the training set. Factors were tested against survival with Cox regression and explained with gene set enrichment analysis.

**Results.** MOFA+ found two factors shared by both layers. Without seeing any labels, they separated the three IDH/codel groups: Factor 1 split IDH-wildtype from IDH-mutant tumors, and Factor 3 split codel from non-codel tumors. DIABLO found the same two axes and put 150 of 152 test patients in the right group (98.7%). Factor 1 was linked to worse survival, but the data could not separate it from the group, because the two carry nearly the same information. A third factor, Factor 6, was not about the group. High scores went with less cell division, and with better survival in training (hazard ratio 0.51) and in test (0.48). After adjusting for age, grade and group, the hazard ratios were 0.63 and 0.67; in the test set alone this was not significant after correction for the ten factors (FDR 0.22).

**Conclusion.** The largest patterns shared by RNA and methylation in LGG are the IDH mutation and the 1p/19q codeletion. An unsupervised method finds them on its own, and it also finds a cell division pattern that the group labels do not describe. Whether this pattern predicts survival beyond the known factors needs confirmation in other data.

## 1. Introduction

Lower grade gliomas (LGG) are brain tumors of WHO grade 2 and 3. They grow more slowly than glioblastoma, but their course differs a lot from patient to patient: some patients live for more than ten years, others for less than two.

Two DNA changes explain much of this difference and are now part of the diagnosis [1, 2].

- **IDH mutation.** Tumors with a mutation in the gene *IDH1* or *IDH2* have a better outlook than tumors without one (IDH-wildtype). The mutant enzyme makes a molecule that blocks the removal of methyl marks from DNA. As a result, IDH-mutant tumors gain methylation at thousands of CpG sites. This pattern is called the glioma CpG island methylator phenotype (G-CIMP) [3].
- **1p/19q codeletion.** Some IDH-mutant tumors have also lost one copy of the short arm of chromosome 1 (1p) and of the long arm of chromosome 19 (19q). These "codel" tumors have the best outlook.

Together they give three groups: IDH-mutant codel, IDH-mutant non-codel, and IDH-wildtype.

A tumor can be measured in several ways, called layers. RNA-seq measures how active each gene is. A methylation array measures a chemical mark on the DNA that helps to switch genes on and off. One layer alone shows only part of the picture. The IDH mutation, for example, acts first on methylation, and the change in gene activity follows from it. Looking at both layers in the same patients shows which patterns are present in both, and which belong to one layer only.

This project asks one question in three parts:

> In lower grade glioma, what patterns are shared between RNA and methylation, do these patterns separate the IDH/codel groups, and are they linked to survival?

| Part | Question | Method |
| --- | --- | --- |
| 1 | Which patterns exist in both layers, when no labels are used? | MOFA+ (unsupervised) |
| 2 | Can both layers together predict the three groups, and which genes and CpGs drive that? | DIABLO (supervised) |
| 3 | Are the patterns linked to survival, and what biology is behind them? | Cox regression, Kaplan-Meier, GSEA |

## 2. Methods

All analyses were done in R 4.6.2 with Bioconductor 3.23. The scripts are in `scripts/` and are numbered in run order. Package versions are locked in `renv.lock`; the main ones are listed in section 2.9. The random seed was 2026 throughout.

### 2.1 Data

All data are public and come from The Cancer Genome Atlas (TCGA), project TCGA-LGG. They were downloaded from the Genomic Data Commons (GDC) on 21 November 2026 with TCGAbiolinks [4].

| Data | Source | Size at download |
| --- | --- | --- |
| RNA-seq | GDC, workflow "STAR - Counts", unstranded raw counts | 60,660 genes × 534 samples |
| DNA methylation | GDC, Illumina Human Methylation 450 array, beta values (SeSAMe pipeline) | 485,577 probes × 534 samples |
| IDH/codel group | TCGA glioma subtype table [2], through `TCGAquery_subtype("lgg")` | 516 patients |
| Survival | TCGA Clinical Data Resource (TCGA-CDR) [5] | 515 LGG patients |

Clinical data (age, grade, survival, group) were used for labels and for the survival analysis only. They were never given to MOFA+ or DIABLO as input.

### 2.2 Patients

Only primary tumors were kept (sample type 01), one sample per patient. Patients had to be present in all four tables, have an IDH/codel group, and have an overall survival time above 0 days. This left 508 patients (Figure 1).

### 2.3 RNA preprocessing

Three steps were applied to the raw counts.

1. Protein-coding genes were kept (19,962 of 60,660).
2. Genes with 10 or more reads in at least 10% of the patients were kept (16,587).
3. The counts were normalized and variance-stabilized with `vst()` from DESeq2 [6].

Batch effects were checked with a principal component analysis, colored by the laboratory plate (19 plates, taken from the sample barcode). For the first two components, the share explained by the group and by the plate was measured as the R² of a linear model.

### 2.4 Methylation preprocessing

Five steps were applied to the beta values.

1. CpG probes were kept (names starting with "cg": 482,421 of 485,577).
2. Probes with missing values in more than 20% of the patients were removed (408,743 left). The GDC pipeline sets unreliable values to missing, so this step removes probes on SNPs, cross-reactive probes, and probes with weak signal.
3. Probes on chromosomes X and Y were removed (399,449 left), using the hg38 positions stored with the data.
4. The remaining missing values (0.46%, or 943,694 cells) were filled in with k-nearest-neighbor imputation (`impute.knn()`, k = 10). Of these cells, 1,552 (in 106 probes) came back as exactly 0; they were replaced with the mean of their probe.
5. Beta values were limited to the range 0.001 to 0.999 and converted to M-values, M = log2(beta / (1 − beta)).

### 2.5 Training and test sets, feature selection, scaling

The 508 patients were split into 70% training and 30% test, separately within each group (stratified), giving 356 training and 152 test patients.

Features were chosen from the training patients only: the 2,000 genes and the 2,000 CpGs with the largest variance. Genes on chromosomes X and Y were left out before the genes were chosen (627 genes), for the same reason as in the methylation layer: these features differ between men and women and would make a model learn the sex of the patient. Each feature was then scaled to mean 0 and standard deviation 1 using the training mean and standard deviation, and the same numbers were applied to the test patients.

### 2.6 MOFA+

MOFA+ [7] was run with the MOFA2 package on the training patients, with two views (RNA and methylation), 10 factors, Gaussian likelihoods, convergence mode "medium", and no extra scaling of the views. A factor was called shared if it explained at least 1% of the variance in both layers, and RNA-only or methylation-only if it reached 1% in one layer only.

MOFA+ has no function to score new patients. Factor scores of the test patients were computed from the training weights by least squares: Z = X′W(W′W)⁻¹, where W holds the weights of all 4,000 features and X the scaled test data. The formula was checked on the training patients.

The model was trained twice more with other seeds (1 and 2). For each factor, the best matching factor of the new model was found by correlation.

### 2.7 DIABLO

DIABLO [8] was run with `block.splsda()` from mixOmics [9] on the training patients, with the IDH/codel group as the label, two components, and a design matrix with 0.1 between the two layers.

The number of features kept per layer and component was tuned with `tune.block.splsda()`: 10, 25 or 50 features per layer, 5-fold cross-validation repeated 5 times, centroid distance, balanced error rate. Only training patients were used for tuning.

The final model predicted the group of the test patients with the weighted vote of both layers. As a check for data leakage, the model was trained again on training labels that had been shuffled at random, and its test accuracy was measured.

The two methods were compared in three ways: the link of each MOFA+ factor with the group (Kruskal-Wallis test and R²), the correlation between factor scores and DIABLO component scores, and the number of DIABLO features among the 100 features with the largest MOFA+ weights.

### 2.8 Survival and pathway analysis

**Survival.** The main endpoint was overall survival (OS); the progression-free interval (PFI) was used as a check. Each of the ten factors was scaled to standard deviation 1 (with training numbers) and tested with Cox regression in three models: the factor alone; with age and grade; and with age, grade and IDH/codel group. P values were corrected over the ten factors with the Benjamini-Hochberg method (FDR). Hazard ratios (HR) are given per one standard deviation of the factor. The proportional hazards assumption was tested with `cox.zph()`. The median follow-up was estimated with the reverse Kaplan-Meier method. For Kaplan-Meier curves, patients were split at the median factor score of the training set. Every analysis was repeated in the test patients with the training weights, the training scaling and the training cut-off.

**Pathways.** All 16,585 uniquely named genes that passed the expression filter were ranked by their correlation with a factor across the training patients. Gene set enrichment analysis (GSEA) was run with fgsea [10] on the 50 Hallmark gene sets of MSigDB [11], and for Factor 3 also on the chromosome band gene sets (MSigDB collection C1). The result for each gene set is a normalized enrichment score (NES): positive when the genes of the set go up with the factor, negative when they go down. For Factor 6, the Pearson correlation of the score with the expression of the cell division marker *MKI67* was also measured, in all patients and inside each group, and the share of the score explained by grade inside the groups was measured as the gain in R² when grade was added to a linear model that already held the group. For methylation, the 500 CpGs with the largest weights of a factor were tested for Gene Ontology terms with `gometh()` from missMethyl [12], against all 399,449 CpGs as background.

**Networks.** Two networks were built. The first joins the genes and CpGs chosen by DIABLO: a gene and a CpG were linked if their correlation across the training patients was 0.6 or more in absolute value and the link was among the three strongest of that gene or of that CpG. The second takes the 80 genes with the largest Factor 6 weights and links them with protein associations from the STRING database (version 12.5, combined score 0.7 or more) [13]; STRING's own test was used to compare the number of links with the number expected for a random gene set of the same size. Both networks were laid out with a force-directed layout and can be opened in Cytoscape [14].

**Figures.** The main figures were drawn with ggplot2 and patchwork. The three groups have the same colors in every panel, and the colors were checked for the common forms of color blindness. Training patients are drawn as filled symbols and test patients as open symbols.

### 2.9 Software

| Package | Version | Used for |
| --- | --- | --- |
| TCGAbiolinks | 2.40.0 | Download |
| DESeq2 | 1.52.0 | Variance-stabilizing transformation |
| impute | 1.86.0 | KNN imputation |
| MOFA2 (mofapy2 0.7.5) | 1.22.1 | MOFA+ |
| mixOmics | 6.36.0 | DIABLO |
| survival, survminer | 3.8-12, 0.5.2 | Cox regression, Kaplan-Meier |
| fgsea, msigdbr | 1.38.0, 26.1.1 | GSEA and gene sets |
| missMethyl | 1.46.0 | GO test for methylation |
| igraph, RCy3 | 2.3.4, 2.32.0 | Network layout, link to Cytoscape 3.10.5 |
| ggplot2, patchwork | 4.0.4, 1.3.2 | Figures |

## 3. Results

### 3.1 Patients and data

The final set had 508 patients (Figure 1, Table 1). The median age was 41 years (range 14 to 87), and 281 patients (55%) were male. There were 123 deaths and 190 progression events. The median follow-up time was 2.3 years (reverse Kaplan-Meier).

![Figure 1](../results/figures/main/Figure1_patient_flow.png)

**Figure 1. Patient flow.** Grey boxes show the number of patients left after each filter, and yellow boxes show what was removed. The final 508 patients were split into a training set and a test set, separately within each IDH/codel group.

**Table 1. Patients by IDH/codel group.**

| Group | Patients | Deaths (OS) | Progression (PFI) | Median age | Grade 2 | Grade 3 | Training | Test |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| IDHmut-codel | 166 | 21 | 39 | 45 | 91 | 75 | 116 | 50 |
| IDHmut-non-codel | 248 | 52 | 86 | 36 | 132 | 115 | 174 | 74 |
| IDHwt | 94 | 50 | 65 | 57 | 21 | 73 | 66 | 28 |
| Total | 508 | 123 | 190 | 41 | 244 | 263 | 356 | 152 |

One patient had no usable grade, so the grade columns add up to 507.

After preprocessing, the RNA matrix had 16,587 genes and the methylation matrix had 399,449 CpGs. In the principal component analysis of the RNA data, the IDH/codel group explained 27% of the first and 42% of the second component, and the laboratory plate explained 5% and 8%.

### 3.2 MOFA+ found two factors shared by both layers

The ten factors together explained 63.8% of the variance in the RNA layer and 59.4% in the methylation layer (Figure 2a). The values of single factors can add up to more than these totals, because MOFA+ does not force the factors to be uncorrelated.

Two factors explained at least 1% of the variance in both layers. Factor 1 explained 13.3% of RNA and 49.0% of methylation. Factor 3 explained 6.4% and 5.9%. Seven factors were seen in RNA only; the largest, Factor 2, explained 21.5% of RNA and 0.3% of methylation. One factor (Factor 8) was seen in methylation only.

The IDH/codel group explained 90% of Factor 1 and 83% of Factor 3, and less than 10% of every other factor (Kruskal-Wallis p = 3.5 × 10⁻³⁸ and 8.1 × 10⁻⁶² for Factors 1 and 3; Figure 2c, Table 2). IDH-wildtype tumors had high Factor 1 scores, and both IDH-mutant groups had low scores (Figure 2b). Codel tumors had high Factor 3 scores, and non-codel tumors had low scores. The genes and CpGs with the largest weights of the two factors showed the same split by group (Figure 2d). No factor was linked to sex (R² at most 0.01).

In the test patients, scored with the training weights, the group explained 84% of Factor 1 and 83% of Factor 3. All ten factors were found again with both other seeds (every correlation 1.00 at two decimals).

![Figure 2](../results/figures/main/Figure2_mofa.png)

**Figure 2. MOFA+ finds two factors shared by RNA and methylation, and they separate the three groups.** **a,** Share of the variance of each layer explained by each of the ten factors, in the training patients. **b,** Scores on the two shared factors. Each dot is one patient, colored by IDH/codel group; filled dots are training patients (n = 356) and open dots are test patients (n = 152), scored with the training weights. The groups were not used to train the model. **c,** Share of each factor explained by the group (R²), in training and in test. **d,** Scaled values of the 25 genes and 25 CpGs with the largest weights of Factor 1 and of Factor 3 (rows) in the training patients (columns), sorted by group and by Factor 1 score. Values are limited to the range −2.5 to 2.5.

**Table 2. The MOFA+ factors and their link with the IDH/codel group.** R² is the share of the factor score that the group explains.

| Factor | RNA explained | Methylation explained | Kind | R² group, training | R² group, test |
| --- | --- | --- | --- | --- | --- |
| 1 | 13.3% | 49.0% | Shared | 0.90 | 0.84 |
| 2 | 21.5% | 0.3% | RNA only | 0.07 | 0.06 |
| 3 | 6.4% | 5.9% | Shared | 0.83 | 0.83 |
| 4 | 7.0% | 0.2% | RNA only | 0.01 | 0.04 |
| 5 | 6.7% | 0.2% | RNA only | 0.02 | 0.08 |
| 6 | 4.6% | 0.9% | RNA only | 0.07 | 0.12 |
| 7 | 3.8% | 0.1% | RNA only | 0.02 | 0.07 |
| 8 | 0.7% | 2.6% | Methylation only | 0.03 | 0.07 |
| 9 | 2.4% | 0.0% | RNA only | 0.00 | 0.01 |
| 10 | 1.8% | 0.0% | RNA only | 0.00 | 0.00 |

### 3.3 DIABLO predicted the group of 150 of 152 test patients

Tuning chose 50 genes and 50 CpGs for component 1, and 25 genes and 50 CpGs for component 2. With both components, the cross-validated balanced error rate in the training set was about 2% for every combination that was tried.

The three groups formed separate clouds on the two components (Figure 3a). The RNA and methylation scores agreed closely (correlation 0.96 for component 1 and 0.89 for component 2).

In the test set, 150 of 152 patients were put in the right group (accuracy 98.7%, balanced error rate 0.9%; Figure 3b, Table 3). Both errors were IDH-mutant non-codel tumors predicted as codel. Methylation alone reached 98.7% and RNA alone 95.4%. With shuffled training labels, the test accuracy was 26.3% (Figure 3c).

![Figure 3](../results/figures/main/Figure3_diablo.png)

**Figure 3. DIABLO predicts the group of the test patients and finds the same axes as MOFA+.** **a,** Scores on the two DIABLO components (mean of the RNA and methylation scores). Filled dots: training patients. Open dots: test patients. Rings mark the two test patients that were predicted wrongly. **b,** Actual and predicted group of the 152 test patients. **c,** Test accuracy with both layers, with each layer alone, and after the training labels were shuffled. Dashed line: accuracy when the largest group is always predicted (48.7%). **d, e,** MOFA+ factor scores against DIABLO component scores for all patients; r is the Pearson correlation. **f,** The ten genes and ten CpGs with the largest loadings on component 1, colored by the group in which they are highest.

**Table 3. Predicted and actual group of the 152 test patients.**

| Predicted | Actual IDHmut-codel | Actual IDHmut-non-codel | Actual IDHwt |
| --- | --- | --- | --- |
| IDHmut-codel | 50 | 2 | 0 |
| IDHmut-non-codel | 0 | 72 | 0 |
| IDHwt | 0 | 0 | 28 |

### 3.4 MOFA+ and DIABLO found the same two axes

Factor 1 followed DIABLO component 1, and Factor 3 followed component 2, in the training and in the test patients (Figure 3d, e; Table 4). All other factors had correlations below 0.4 with both components in training.

Almost every feature kept by DIABLO was among the 100 features with the largest weights of the matching MOFA+ factor. By chance, 1 to 3 would be expected. The genes chosen by both methods for the first axis included *AQP5*, *RBP1*, *EMP3*, *PDPN*, *CHI3L1* and *IGFBP2*. The features with the largest loadings on component 1 are shown in Figure 3f.

**Table 4. Agreement between MOFA+ factors and DIABLO components.**

| Pair | Correlation in training (RNA, methylation) | Correlation in test (RNA, methylation) | DIABLO genes in MOFA+ top 100 | DIABLO CpGs in MOFA+ top 100 |
| --- | --- | --- | --- | --- |
| Factor 1 and component 1 | 0.94, 0.98 | 0.94, 0.97 | 50 of 50 | 42 of 50 |
| Factor 3 and component 2 | 0.92, 0.94 | 0.88, 0.94 | 25 of 25 | 50 of 50 |

### 3.5 Two factors were linked to survival

Tested alone, two of the ten factors were linked to overall survival with an FDR below 0.05 in the training set: Factor 1 and Factor 6 (Table 5, Figure 4e). Both links were found again in the test set, with the same direction and a similar size (Figure 4).

**Table 5. Hazard ratios for overall survival, per one standard deviation of the factor, with 95% confidence intervals.** Training: 356 patients, 86 deaths. Test: 152 patients, 37 deaths.

| Factor | Model | Training | Training FDR | Test | Test FDR |
| --- | --- | --- | --- | --- | --- |
| 1 | Factor alone | 2.24 (1.85 to 2.70) | 9.0 × 10⁻¹⁶ | 2.31 (1.64 to 3.24) | 1.5 × 10⁻⁵ |
| 1 | With age and grade | 1.87 (1.54 to 2.27) | 3.5 × 10⁻⁹ | 1.90 (1.31 to 2.75) | 0.007 |
| 1 | With age, grade and group | 2.18 (1.14 to 4.20) | 0.065 | 0.86 (0.33 to 2.22) | 0.92 |
| 6 | Factor alone | 0.51 (0.41 to 0.62) | 1.7 × 10⁻¹⁰ | 0.48 (0.35 to 0.66) | 3.6 × 10⁻⁵ |
| 6 | With age and grade | 0.62 (0.49 to 0.77) | 0.0002 | 0.59 (0.41 to 0.85) | 0.022 |
| 6 | With age, grade and group | 0.63 (0.50 to 0.81) | 0.002 | 0.67 (0.47 to 0.95) | 0.22 |

With the IDH/codel group in the model, Factor 1 gave different results in the two sets (2.18 in training, 0.86 in test), with wide confidence intervals. Factor 6 kept a hazard ratio of 0.63 in training and 0.67 in test. In the test set, the unadjusted p value of that last result was 0.026 and its FDR over the ten factors was 0.22.

The proportional hazards test gave p = 0.004 for Factor 1 (with age and grade; global test p = 0.008), and p = 0.94 for Factor 6. In the Factor 6 model, the age term failed the test (p = 0.013).

For the progression-free interval, the hazard ratios of the factors alone were 2.02 (training) and 1.85 (test) for Factor 1, and 0.64 and 0.70 for Factor 6. With age, grade and group, Factor 6 had hazard ratios of 0.80 (0.65 to 0.99) in training and 0.76 (0.55 to 1.05) in test.

![Figure 4](../results/figures/main/Figure4_survival.png)

**Figure 4. Factor 1 and Factor 6 are linked to overall survival in the training and in the test patients.** **a–d,** Kaplan-Meier curves for Factor 1 (**a,** training; **b,** test) and Factor 6 (**c,** training; **d,** test). Patients were split into high (red) and low (blue) at the median score of the training set; the same cut-off was used for the test set. Dotted lines are 95% confidence intervals. The numbers under each plot are the patients still under observation. HR: hazard ratio per one standard deviation of the factor, from the Cox model with the factor alone, with its 95% confidence interval. **e,** Hazard ratios of all ten factors with 95% confidence intervals, for the factor alone and with age, grade and IDH/codel group in the model. Filled dots: training. Open dots: test. Factors 1 and 6 are drawn in black.

### 3.6 The biology behind the factors

**Factor 1** was linked to 31 of the 50 Hallmark gene sets (Figure 5a). Among the strongest (smallest adjusted p) were interferon gamma response (NES 2.96), epithelial mesenchymal transition (2.85), allograft rejection (2.59), inflammatory response (2.48) and interferon alpha response (2.74). The two cell division sets, E2F targets and G2M checkpoint, were not linked to Factor 1 (adjusted p 1.00 and 0.98). In the methylation layer, all 500 CpGs with the largest Factor 1 weights had a negative weight. Across all 508 patients, the median methylation (beta value) of these CpGs was 0.73 in IDH-mutant codel, 0.71 in IDH-mutant non-codel and 0.05 in IDH-wildtype tumors (Figure 5d). The Gene Ontology test found no term for these CpGs.

**Factor 3** went down with the genes on chromosome arms 1p and 19q (Figure 5b). In the GSEA with chromosome band gene sets, the strongest results were 19q13 (NES −3.45) and 1p36 (−3.57). All nine bands found on 1p, and the one band found on 19q, went down. Of the 29 other bands that were found, 26 went up. The top CpGs of Factor 3 were enriched for three Gene Ontology terms about development (animal organ morphogenesis, gastrulation, embryonic morphogenesis; FDR 0.007 to 0.050).

**Factor 6** went down most strongly with E2F targets (NES −3.69) and G2M checkpoint (−3.58), and also with MYC targets (−2.42). It also went down with epithelial mesenchymal transition (−2.54) and interferon gamma response (−2.21), so a high score also means less mesenchymal and immune signal. Within the IDH/codel groups, tumor grade explained 14% of Factor 6. The Factor 6 score was negatively correlated with the expression of the cell division marker *MKI67* (r = −0.46 in training and −0.47 in test; Figure 5c), and the correlation was negative inside each group (−0.52, −0.40 and −0.54 in training). No Gene Ontology term was found for its top CpGs.

**Factor 2** went down with immune gene sets (interferon gamma response, NES −3.39) and cell division sets (E2F targets, −3.12).

![Figure 5](../results/figures/main/Figure5_biology.png)

**Figure 5. The biology behind the factors.** **a,** Hallmark gene sets linked to four factors (GSEA on 16,585 genes, training patients). A dot is shown when the adjusted p value is below 0.05; its color is the normalized enrichment score (NES) and its size the adjusted p value. Gene sets among the six strongest of at least one factor are shown. **b,** Correlation of each gene with Factor 3, by position in the genome. The line is a running mean over 101 genes. Genes on 1p (green) and 19q (purple) are highlighted. **c,** Factor 6 score against the expression of *MKI67*. **d,** Mean methylation of the 500 CpGs with the largest Factor 1 weights, per patient. Boxes show the median and quartiles. In **c** and **d**, filled dots are training patients and open dots are test patients.

### 3.7 Networks

**DIABLO features.** The network of the 75 genes and 100 CpGs chosen by DIABLO had 383 links between 149 features; 311 links were negative correlations and 72 were positive (Figure 6a). The features formed two main clusters with no link between them, plus one small group of three features. The larger cluster held the features of component 1, with *AQP5* (50 links), *RAB34* (41) and *EMP3* (23) as the most connected genes. The smaller cluster held the features of component 2, around *TRIM67* (32 links). No CpG in the network was located in or next to a gene of the network.

**Factor 6 genes.** Of the 80 genes with the largest Factor 6 weights, 50 had a negative weight and 30 a positive weight. STRING reported 694 links among these genes, against 26 expected for a random set of this size (p = 10⁻⁶⁴). Of the 50 genes with a negative weight, 47 were part of one connected cluster that included *CDK1*, *CDC20*, *AURKB*, *BUB1* and *TOP2A* (Figure 6b). Nine of the 30 genes with a positive weight had links; seven of them formed a small cluster of synaptic genes (*GRIA2*, *GRID2*, *CACNG2*, *SHISA6*, *GABBR1*, *NRXN1*, *LRRTM4*).

![Figure 6](../results/figures/main/Figure6_networks.png)

**Figure 6. Networks.** **a,** Genes (circles) and CpGs (squares) chosen by DIABLO. A line joins a gene and a CpG with an absolute correlation of 0.6 or more that is among the three strongest links of either one (solid: negative correlation; dotted: positive). Color: the group in which the feature is highest. Node size: number of links. **b,** The 56 of the 80 genes with the largest Factor 6 weights that have at least one link in the STRING protein network (score 0.7 or more). Color: Factor 6 weight. Node size: number of links. In both panels the layout is force-directed, and only closeness carries meaning.

## 4. Discussion

### 4.1 What the results mean

The two largest shared patterns in LGG are the two changes used for diagnosis. MOFA+ was given RNA and methylation data and nothing else. The two factors it found in both layers were the IDH status (Factor 1) and the 1p/19q codeletion (Factor 3). This answers the first two parts of the question: there are shared patterns, and they separate the three groups almost fully.

Factor 1 is the G-CIMP pattern. It explains half of the variance in the methylation layer, and all of its top CpGs are less methylated in IDH-wildtype tumors, which is the same as more methylated in IDH-mutant tumors. This is what the known mechanism predicts: the IDH mutation acts on methylation first [3]. On the RNA side, IDH-wildtype tumors showed more inflammation and a more mesenchymal state. Among the genes that both methods picked, *CHI3L1* (YKL-40) is a marker of the mesenchymal subtype of glioblastoma [15]; *EMP3*, *PDPN* and *IGFBP2* were also much higher in IDH-wildtype tumors in this data.

Factor 3 is the codeletion, seen in the RNA. The genes on 1p and 19q are expressed less in tumors with a high Factor 3 score, as expected when one copy of these arms is missing. MOFA+ did not know the groups or the position of any gene, so the factor reflects the codeletion itself.

Factor 6 is mainly cell division, and the groups do not describe it. A high score marks tumors that divide less. Three views of the same RNA data agree on this: the cell division gene sets go down with it, its genes form one dense cell division cluster in the STRING protein network (27 times more links than expected by chance), and its score goes down with *MKI67*, the marker that pathologists use to judge how fast a tumor divides. A high score also goes with less mesenchymal and immune signal, so part of the factor may reflect the mix of cells in the sample (section 4.4). The genes that go up with Factor 6 include a small cluster of synaptic genes, which would fit a tumor that keeps more of a normal brain-like state, but this was not tested further. Factor 6 follows the tumor grade inside the groups, and it is linked to better survival in the training and in the test set. After adjusting for age, grade and group, the link remained clear in the training set (hazard ratio 0.63, FDR 0.002) and had a similar size in the test set (0.67), but there it was not significant after correction for the ten factors (p = 0.026, FDR 0.22). For the progression-free interval, the adjusted result was not significant in either set. Because Factor 6 was singled out in the training set, the uncorrected test p value is a fair check of this one factor; still, with 37 deaths the test set is too small to confirm it. Grade, with only two levels, is also a coarse measure that partly reflects cell division, so part of the link may be grade that the variable does not capture. The link of Factor 6 with survival beyond age, grade and group is therefore suggestive, not confirmed.

Factor 1 predicts survival, but the data cannot separate it from the group. The two carry nearly the same information (R² 0.90). With both in one model, the result was unstable (2.18 in training, 0.86 in test) and the confidence intervals were wide, which is what such overlap produces. This does not show that Factor 1 has no effect of its own; the data cannot tell the two apart.

### 4.2 MOFA+ and DIABLO

The two methods answer different questions, and here they agree where they can.

| | MOFA+ | DIABLO |
| --- | --- | --- |
| Uses the group labels | No | Yes |
| What it found | Two shared factors that match the groups, and eight more that do not | Two components that match the groups |
| Main output | Variance explained per layer | 175 marker features and a test accuracy of 98.7% |
| Network view | Factor 6 genes form one protein cluster | Features form two main clusters, one per component |
| What it cannot do | Predict a group directly | Find anything the labels do not describe |

The two axes of DIABLO were the two shared factors of MOFA+ (correlations 0.88 to 0.98), and nearly all DIABLO features were among the top MOFA+ features. A gene or CpG chosen by both methods, one with and one without labels, is a stronger candidate marker than one chosen by either alone. What MOFA+ added was a factor led by cell division (Factor 6), which DIABLO could not have found because cell division is not one of the labels. Cell division genes also load on Factor 2, together with immune genes.

The high accuracy of DIABLO is expected, because these three groups are defined by large DNA changes with strong effects on both layers. The shuffled-label check (26.3%) shows that the model needs the real labels and that the test labels did not leak into the predictions. It does not cover the steps that were run on all patients before the split (section 4.4). The labels themselves come from DNA tests, so predicting them from RNA and methylation has little direct clinical use; the value of the model is the short list of features it selects.

### 4.3 Agreement with earlier work

The results agree with the TCGA analyses of lower grade glioma, which found that IDH status and 1p/19q codeletion, and not the microscopic appearance, define the main molecular classes [1, 2], and with the description of G-CIMP in IDH-mutant gliomas [3]. One expectation set before the analysis was not met: cell division gene sets were expected to be higher on the IDH-wildtype side. In this data they were not linked to the IDH factor at all; they loaded mainly on Factor 6, and partly on Factor 2.

In the DIABLO network, no CpG lies in or next to a gene of the same network. The genes and CpGs move together because both follow the IDH and codel status of the tumor. The network shows co-variation only; it does not show which CpG controls which gene.

### 4.4 Limitations

- **One dataset.** All patients come from TCGA. The results were checked on a held-out test set, but not on data from another source.
- **A small data leak before the split.** The variance-stabilizing transformation and the imputation were run on all patients before the split. Feature selection, scaling and all models used the training set only.
- **Few deaths.** There were 86 deaths in the training set and 37 in the test set, and the median follow-up was 2.3 years. Confidence intervals are wide, most of all in the test set and in models with the group.
- **The Cox assumption does not hold for Factor 1.** The proportional hazards test failed (p = 0.004; global test p = 0.008), so its hazard ratio is an average over the follow-up time. The age term of the Factor 6 model also failed the test (p = 0.013).
- **Many tests.** P values were corrected over the ten factors within each model, endpoint and data set, but not across the three models and the two endpoints.
- **Tumor purity.** Tumor samples also hold normal and immune cells. The immune and inflammation signals of Factors 1, 2 and 6 may partly reflect how many such cells were in the sample, and not only the state of the tumor cells.
- **The methylation layer gave a direction but no pathway.** The Gene Ontology test found no term for Factors 1 and 6. For Factor 1 this fits a change that is spread over the whole genome, but it means the methylation side of the factors is described less well than the RNA side.
- **Top 2,000 features.** Seven of the ten factors were seen in RNA only. This may partly reflect the choice of the most variable CpGs, which are dominated by the IDH pattern.
- **An older classification.** The groups follow the TCGA labels. Under the 2021 WHO classification [16], many IDH-wildtype tumors that TCGA called lower grade glioma would now be classed as glioblastoma, which fits their short survival here.
- **Observational data.** The data show that patterns occur together. They do not show that methylation changed expression, or that a factor causes better or worse survival.

### 4.5 Next steps

1. Test Factor 6 in another glioma dataset with RNA and survival data, such as the Chinese Glioma Genome Atlas (CGGA), to see whether its link with survival beyond the group holds.
2. Estimate tumor purity for each sample and repeat the analysis with purity taken into account.
3. Test whether Factor 6 predicts survival better than *MKI67* alone. The two are correlated (r = −0.46), so the factor carries more than this one marker, but whether the extra part matters for survival was not tested.
4. Look for CpGs that lie in the promoter of the genes they are linked to, to find direct links between methylation and expression.

## Data and code availability

The processed data are on Zenodo: https://doi.org/10.5281/zenodo.24845847. The code is on GitHub: https://github.com/shabrozkhanbaloch/tcga-lgg-multiomics. With the two, the analysis can be run again from the feature selection to the final figures; the README of the Zenodo record gives the steps. The raw data are open access at the Genomic Data Commons (project TCGA-LGG, data release 46.0).

## Acknowledgements

Special thanks to my teacher, Dr Aammar Tufail, who runs Codanics (https://codanics.com). I learned bioinformatics in his one-year course Bioinformatics Ka Chilla, which covers 40 topics, and the skills used in this project come from that course.

The results shown here are in whole or part based upon data generated by the TCGA Research Network: https://www.cancer.gov/tcga. I thank the patients who gave their samples, and the Genomic Data Commons, MSigDB, Gene Ontology and STRING for making their resources public.

This work used free and open software: R, RStudio and Bioconductor; TCGAbiolinks [4], sesame, SummarizedExperiment, DESeq2 [6], impute, MOFA2 [7], mixOmics [8, 9], survival, survminer, fgsea [10], msigdbr [11], missMethyl [12], Cytoscape [14], RCy3, igraph, ggplot2, patchwork, ggrepel and renv. I thank the people who build and maintain these tools. The full list is in `README.md`.

## References

1. The Cancer Genome Atlas Research Network. Comprehensive, integrative genomic analysis of diffuse lower-grade gliomas. *New England Journal of Medicine*. 2015;372(26):2481-2498. doi:10.1056/NEJMoa1402121
2. Ceccarelli M, Barthel FP, Malta TM, et al. Molecular profiling reveals biologically discrete subsets and pathways of progression in diffuse glioma. *Cell*. 2016;164(3):550-563. doi:10.1016/j.cell.2015.12.028
3. Noushmehr H, Weisenberger DJ, Diefes K, et al. Identification of a CpG island methylator phenotype that defines a distinct subgroup of glioma. *Cancer Cell*. 2010;17(5):510-522. doi:10.1016/j.ccr.2010.03.017
4. Colaprico A, Silva TC, Olsen C, et al. TCGAbiolinks: an R/Bioconductor package for integrative analysis of TCGA data. *Nucleic Acids Research*. 2016;44(8):e71. doi:10.1093/nar/gkv1507
5. Liu J, Lichtenberg T, Hoadley KA, et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. *Cell*. 2018;173(2):400-416.e11. doi:10.1016/j.cell.2018.02.052
6. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15(12):550. doi:10.1186/s13059-014-0550-8
7. Argelaguet R, Arnol D, Bredikhin D, et al. MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biology*. 2020;21(1):111. doi:10.1186/s13059-020-02015-1
8. Singh A, Shannon CP, Gautier B, et al. DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays. *Bioinformatics*. 2019;35(17):3055-3062. doi:10.1093/bioinformatics/bty1054
9. Rohart F, Gautier B, Singh A, Lê Cao KA. mixOmics: an R package for 'omics feature selection and multiple data integration. *PLoS Computational Biology*. 2017;13(11):e1005752. doi:10.1371/journal.pcbi.1005752
10. Korotkevich G, Sukhov V, Budin N, et al. Fast gene set enrichment analysis. *bioRxiv*. 2016. doi:10.1101/060012
11. Liberzon A, Birger C, Thorvaldsdóttir H, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Systems*. 2015;1(6):417-425. doi:10.1016/j.cels.2015.12.004
12. Phipson B, Maksimovic J, Oshlack A. missMethyl: an R package for analyzing data from Illumina's HumanMethylation450 platform. *Bioinformatics*. 2016;32(2):286-288. doi:10.1093/bioinformatics/btv560
13. Szklarczyk D, Nastou K, Koutrouli M, et al. The STRING database in 2025: protein networks with directionality of regulation. *Nucleic Acids Research*. 2025;53(D1):D730-D737. doi:10.1093/nar/gkae1113
14. Shannon P, Markiel A, Ozier O, et al. Cytoscape: a software environment for integrated models of biomolecular interaction networks. *Genome Research*. 2003;13(11):2498-2504. doi:10.1101/gr.1239303
15. Verhaak RG, Hoadley KA, Purdom E, et al. Integrated genomic analysis identifies clinically relevant subtypes of glioblastoma characterized by abnormalities in PDGFRA, IDH1, EGFR, and NF1. *Cancer Cell*. 2010;17(1):98-110. doi:10.1016/j.ccr.2009.12.020
16. Louis DN, Perry A, Wesseling P, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. *Neuro-Oncology*. 2021;23(8):1231-1251. doi:10.1093/neuonc/noab106

## Where the numbers come from

Almost every number in this report is in a table made by the scripts. A few come from short checks on the saved data and are not stored in a table: the overall median age and the median follow-up, the PCA R² values (printed by `03_preprocess_rna.R`), the correlation of the RNA and methylation scores of DIABLO (printed by `08_diablo.R`), the STRING p value (printed by `11_network.R`), the *MKI67* correlations, and the median beta values of Figure 5d.

| Section | Tables in `results/` | Script |
| --- | --- | --- |
| 3.1 | `patient_flow.csv`, `clinical_summary.csv`, `split_summary.csv`, `rna_gene_flow.csv`, `met_probe_flow.csv` | `02` to `06` |
| 3.2 | `mofa_variance_explained.csv`, `mofa_factor_links.csv`, `mofa_seed_check.csv`, `compare_factor_group.csv` | `07_mofa.R`, `08b_compare.R` |
| 3.3 | `diablo_tuning.csv`, `diablo_confusion_test.csv`, `diablo_performance.csv`, `diablo_selected_features.csv` | `08_diablo.R` |
| 3.4 | `compare_correlation.csv`, `compare_feature_overlap.csv`, `compare_other_factors.csv` | `08b_compare.R` |
| 3.5 | `survival_cox.csv`, `survival_ph_check.csv`, `survival_km_groups.csv` | `09_survival.R` |
| 3.6 | `pathways_gsea_hallmark.csv`, `pathways_gsea_position.csv`, `pathways_met_direction.csv`, `pathways_gometh.csv` | `10_pathways.R` |
| 3.7 | `network/diablo_nodes.csv`, `network/diablo_edges.csv`, `network/factor6_nodes.csv`, `network/factor6_edges.csv`, `network/network_summary.csv` | `11_network.R` |

All six figures are made by `12_figures.R`. Every figure and table is explained for a general reader in `results/README.md`.
