# Guide to the results

This file explains every figure and every table in this folder: what it shows, how to read it, and what it says in this project. You do not need to have followed the analysis to use it.

## Start here

**The question.** In lower grade glioma (a brain tumor), what patterns are shared between RNA and DNA methylation, do these patterns separate the IDH/codel groups, and are they linked to survival?

**The data.** 508 patients from TCGA. Each patient has two measurements of the same tumor: RNA (how active each gene is) and methylation (a chemical mark on the DNA at sites called CpGs).

**The three groups.** Every patient belongs to one of three known groups, defined by two DNA changes.

| Group | Meaning | Usual outlook |
| --- | --- | --- |
| IDHmut-codel | IDH gene mutated, and chromosome arms 1p and 19q lost | Best |
| IDHmut-non-codel | IDH gene mutated, arms not lost | In between |
| IDHwt | IDH gene not mutated ("wildtype") | Worst |

**Training and test.** 356 patients (70%) were used to build the models. The other 152 (30%) were kept hidden and used only to check the results. A result that also holds in the test patients is one the model did not simply memorize.

**The answer in four lines.**

1. Two patterns are shared by RNA and methylation: the IDH status (called Factor 1) and the 1p/19q codeletion (Factor 3). A method that never saw the groups found both.
2. A second method, which was told the groups, predicted the group of 150 of 152 test patients.
3. A third pattern, Factor 6, is not about the group. It marks tumors that divide less, and it is linked to better survival.
4. Factor 1 is also linked to survival, but it tells nothing that the group does not already tell.

**Colors and symbols used in the main figures.**

| Item | Meaning |
| --- | --- |
| Blue, orange, red dots | IDHmut-codel, IDHmut-non-codel, IDHwt |
| Filled symbol, open symbol | Training patient, test patient |
| Blue to red scale | Low or down (blue), high or up (red) |

## Words used in this file

| Word | Meaning |
| --- | --- |
| Layer | One kind of data. Here: RNA or methylation |
| Feature | One measured thing: a gene (RNA) or a CpG (methylation) |
| MOFA+ | A method that looks for hidden patterns in both layers without using any labels |
| Factor | One hidden pattern found by MOFA+. Each patient gets a score on each factor |
| Weight | How much one feature takes part in a factor. Far from zero means important |
| DIABLO | A method that is told the group of each patient and picks a few features that tell the groups apart |
| Component | The DIABLO version of a factor: a new axis built from a few chosen features |
| Loading | The DIABLO version of a weight |
| Variance explained | The share of the differences between patients that a factor accounts for |
| R² | A share between 0 and 1: how much of one thing is explained by another |
| Correlation | How closely two things go up and down together, from −1 to +1 |
| Hazard ratio (HR) | How much the risk of death changes when a factor goes up by one standard deviation. Above 1 means higher risk, below 1 means lower risk |
| 95% CI | Confidence interval: the range in which the true value most likely lies. For a hazard ratio, a range that includes 1 means the link is not shown |
| p value | The chance of seeing a result at least this strong if there were no real link. Small means unlikely to be luck |
| FDR, padj | A p value corrected for the fact that many tests were run |
| OS, PFI | Overall survival (the event is death) and progression-free interval (the event is the tumor growing or coming back) |
| GSEA | A test that asks whether the genes of a known pathway all go up or all go down with a factor |
| NES | The result of GSEA. Positive means the pathway goes up with the factor, negative means down |
| G-CIMP | The known pattern of extra methylation across the genome in IDH-mutant gliomas |

## The main figures

The figures are in two folders.

| Folder | What is in it | Use it for |
| --- | --- | --- |
| [`figures/main/`](figures/main/) | Six finished figures in one common style, most with several panels | Reading the results, the report, slides |
| [`figures/working/`](figures/working/) | One plot per result, as each script made it | Checking a single step |

These six figures tell the whole story. They are in `figures/main/`, each as a PDF (sharp at any size, for print) and a PNG (for screens). All six are made by `scripts/12_figures.R`, from tables that the earlier scripts saved.

### Figure 1: Patient flow

![Flow diagram: 534 samples become 508 patients, split into 356 training and 152 test patients](figures/main/Figure1_patient_flow.png)

Files: [`Figure1_patient_flow.png`](figures/main/Figure1_patient_flow.png) and [`Figure1_patient_flow.pdf`](figures/main/Figure1_patient_flow.pdf)

**What it shows.** How 534 downloaded samples became the 508 patients of the analysis, and how these were split into training and test.

**How to read it.** Follow the grey boxes down. Each box is the number left after one filter. The yellow boxes on the right say what was removed at that step.

**What it says.** Very little was lost: 18 samples of tumors that had come back, and 8 patients with missing information. The three groups have the same share in training and in test.

### Figure 2: MOFA+ finds the groups without being told

![Four panels: variance explained by ten MOFA+ factors, patients on Factor 1 and Factor 3 in three clouds, link of each factor with the group, and a heatmap of the top genes and CpGs](figures/main/Figure2_mofa.png)

Files: [`Figure2_mofa.png`](figures/main/Figure2_mofa.png) and [`Figure2_mofa.pdf`](figures/main/Figure2_mofa.pdf)

**Panel a, variance explained.** Each row is one of the ten factors, each column a layer. The number is the percentage of the differences between patients in that layer that the factor explains. Darker means more. Factor 1 explains 49% of the methylation layer and 13% of the RNA layer. Factor 3 explains about 6% of each. These two are the only factors seen in both layers. Most others are seen in RNA only.

**Panel b, Factor 1 against Factor 3.** Each dot is a patient, placed by its scores on the two shared factors and colored by its group. Filled dots are training patients, open dots are test patients. The model never saw the colors. Still, the patients fall into three clouds, one per group. Factor 1 (left to right) splits IDHwt from the rest. Factor 3 (bottom to top) splits codel from non-codel. The open dots sit inside the same clouds, so the pattern holds in patients that were not used to build the model.

**Panel c, link with the group.** For each factor, how much of it the group explains (R², from 0 to 1), in training (filled) and in test (open). Factors 1 and 3 are far to the right (0.83 to 0.90). All others stay below about 0.1. So only the two shared factors are about the group.

**Panel d, the features behind the two factors.** A heatmap. Each column is one training patient; the patients are sorted by group. Each row is a gene or a CpG: the 25 with the largest weights for each factor and layer. Red means higher than average in that patient, blue lower. In the top two blocks (Factor 1), the IDHwt patients on the right look the opposite of everyone else: their Factor 1 genes are high and their Factor 1 CpGs are low. In the bottom two blocks (Factor 3), the codel patients on the left stand out.

### Figure 3: DIABLO predicts the group, and agrees with MOFA+

![Six panels: patients on the two DIABLO components, test confusion matrix, test accuracy, MOFA+ scores against DIABLO scores, and the top features of component 1](figures/main/Figure3_diablo.png)

Files: [`Figure3_diablo.png`](figures/main/Figure3_diablo.png) and [`Figure3_diablo.pdf`](figures/main/Figure3_diablo.pdf)

**Panel a, the patients on the two DIABLO components.** Same idea as Figure 2b, but this model was told the groups. Three separate clouds again. The two black rings mark the only two test patients that were predicted wrongly. Both are non-codel tumors that sit at the edge of the codel cloud.

**Panel b, confusion matrix.** The 152 test patients, by actual group (columns) and predicted group (rows). Correct predictions are on the diagonal: 50, 72 and 28. The single cell off the diagonal holds the two errors.

**Panel c, accuracy and leakage check.** The share of test patients predicted correctly: 98.7% with both layers, 98.7% with methylation alone, 95.4% with RNA alone. The grey bar is a safety check: the model was trained again after the group labels of the training patients were mixed up at random. It then scores 26.3%, below the dashed line (48.7%, what you get by always guessing the biggest group). This shows that the high accuracy comes from real patterns, not from test information leaking into training.

**Panels d and e, the two methods side by side.** Each dot is a patient. The x axis is its MOFA+ score (found without labels), the y axis its DIABLO score (found with labels). The dots fall on a line (correlation 0.94 to 0.97), in training and in test. Both methods found the same two axes.

**Panel f, the top features of component 1.** The ten genes and ten CpGs with the largest loadings. The color is the group in which the feature is highest. The genes are highest in IDHwt (red). The CpGs have negative loadings: they are less methylated in IDHwt.

### Figure 4: Two factors are linked to survival

![Four Kaplan-Meier plots for Factor 1 and Factor 6 in training and test, and a forest plot of hazard ratios for all ten factors](figures/main/Figure4_survival.png)

Files: [`Figure4_survival.png`](figures/main/Figure4_survival.png) and [`Figure4_survival.pdf`](figures/main/Figure4_survival.pdf)

**Panels a to d, Kaplan-Meier curves.** Each curve shows the share of patients still alive over time. Patients were split into two halves by their factor score: high (red) and low (blue). The dotted lines are 95% confidence intervals. The rows under each plot give the number of patients still being followed at each time; when these get small, the right end of the curve is rough. The text in each panel gives the hazard ratio and the p value of the log-rank test, which asks whether the two curves differ.

- Panels a and b (Factor 1): patients with a high score die sooner, in training and in test. The hazard ratio is about 2.2 to 2.3: each step up in Factor 1 roughly doubles the risk.
- Panels c and d (Factor 6): the opposite. Patients with a high score live longer. The hazard ratio is about 0.5: each step up halves the risk.

The split between high and low was set in the training patients and then used unchanged for the test patients.

**Panel e, forest plot of all ten factors.** One dot is one hazard ratio and the line through it is its 95% confidence interval. Filled dots are training, open dots are test. The dashed line marks a hazard ratio of 1, meaning no effect. A line that does not touch the dashed line is a clear result. Left: each factor on its own. Only Factors 1 and 6 (black) are clearly away from 1 in both sets. Right: the same after age, tumor grade and group are taken into account. Factor 6 stays to the left of the line in both sets. Factor 1 does not: its training and test results point in different directions with very wide lines. Factor 1 and the group carry the same information, so once the group is known, Factor 1 has nothing to add.

**Keep in mind.** There are only 37 deaths in the test set. The test results agree with the training results, but they could not prove them alone.

### Figure 5: The biology behind the factors

![Four panels: pathway dot plot, gene correlation with Factor 3 along the genome with dips at 1p and 19q, Factor 6 against MKI67, and methylation by group](figures/main/Figure5_biology.png)

Files: [`Figure5_biology.png`](figures/main/Figure5_biology.png) and [`Figure5_biology.pdf`](figures/main/Figure5_biology.pdf)

**Panel a, pathways.** Each row is a known group of genes that work together (a Hallmark gene set), each column a factor. A dot is drawn when the gene set is clearly linked to the factor. Red means the genes go up with the factor, blue means down. A bigger dot is a surer result. Factor 1 (high in IDHwt) goes up with inflammation and immune gene sets. Factor 6 goes down with E2F targets and G2M checkpoint, the two cell division sets. Note that these two sets have no dot under Factor 1: cell division is not part of the IDH pattern.

**Panel b, Factor 3 along the genome.** Every dot is a gene, placed at its position in the genome, chromosome 1 on the left. The height is how the gene goes with Factor 3. The dark line is a running average. The line stays near zero everywhere except in two places, where it drops sharply: the short arm of chromosome 1 (green) and the long arm of chromosome 19 (purple). These are the two arms that codel tumors have lost. The model was never told the groups or where any gene sits, so this panel is strong proof that Factor 3 is the codeletion.

**Panel c, Factor 6 and cell division.** Each dot is a patient. The y axis is the activity of MKI67, a gene that doctors use to judge how fast a tumor divides. Patients with a high Factor 6 score have less MKI67 (correlation about −0.46 in training and in test), and this holds inside every group.

**Panel d, Factor 1 and methylation.** For each patient, the average methylation of the 500 CpGs most tied to Factor 1. The two IDH-mutant groups sit near 0.7, the IDHwt group near 0.05. This is the known G-CIMP pattern.

### Figure 6: Networks

![Two networks: genes and CpGs chosen by DIABLO in two clusters, and the Factor 6 genes in the STRING protein network](figures/main/Figure6_networks.png)

Files: [`Figure6_networks.png`](figures/main/Figure6_networks.png) and [`Figure6_networks.pdf`](figures/main/Figure6_networks.pdf)

A network is a picture made of nodes (things) and lines between them (links). Nodes that sit close together are closely linked. The position on the page has no other meaning.

**Panel a, the genes and CpGs chosen by DIABLO.** Circles are genes, squares are CpGs. A line joins a gene and a CpG whose values go up and down together across patients (solid: one goes up when the other goes down; dotted: both go the same way). The color is the group in which the feature is highest, and bigger nodes have more links. The features fall into two separate clusters with no link between them. The large one is the IDH pattern: genes that are high in IDHwt (red circles), linked to CpGs that are more methylated in IDH-mutant tumors (blue squares). The small one is the codeletion pattern.

One caution: no CpG in this network sits in or next to a gene that is also in the network. So these lines do not mean "this CpG switches this gene off". The genes and CpGs move together because both follow the same thing, the IDH and codel status of the tumor.

**Panel b, the genes of Factor 6.** The nodes are the 80 genes most tied to Factor 6. This time the lines do not come from our data. They come from STRING, a public database, and join two proteins that are known to work together. Blue genes go down when Factor 6 goes up. Nearly all of them (47 of 50) form one dense ball: CDK1, CDC20, AURKB, BUB1, TOP2A and others, the machinery of cell division. STRING finds 694 links among these 80 genes, where 26 would be expected for a random set. An outside source thus confirms what the pathway test said. The small red group (GRIA2, GRID2, CACNG2, NRXN1) are genes of nerve cell signaling that go up with Factor 6.

## All other figures, by step

These are the working plots that each script saved straight from its package. They are in `figures/working/`. Click a small picture to see it in full size. The main figures above show the same results in one common style. The working plots are kept because each one is the direct output of a step, and some show details that the main figures leave out.

### Checks on the data

| File | What it shows | What to look for |
| --- | --- | --- |
| <a href="figures/working/rna_pca_group.png"><img src="figures/working/rna_pca_group.png" width="200" alt="rna_pca_group.png"></a><br>[`rna_pca_group.png`](figures/working/rna_pca_group.png) | The patients on the two main axes of the RNA data, colored by group | Three clouds, one per group. The biology is visible in the raw data |
| <a href="figures/working/rna_pca_plate.png"><img src="figures/working/rna_pca_plate.png" width="200" alt="rna_pca_plate.png"></a><br>[`rna_pca_plate.png`](figures/working/rna_pca_plate.png) | The same plot, colored by the lab plate each sample was run on | The colors are mixed all over. So the data does not carry a lab effect |
| <a href="figures/working/met_beta_hist.png"><img src="figures/working/met_beta_hist.png" width="200" alt="met_beta_hist.png"></a><br>[`met_beta_hist.png`](figures/working/met_beta_hist.png) | All methylation values of one patient | Two peaks, near 0 and near 1. This is what a good methylation sample looks like |

### MOFA+ (Step 8)

| File | What it shows | What to look for |
| --- | --- | --- |
| <a href="figures/working/mofa_variance.png"><img src="figures/working/mofa_variance.png" width="200" alt="mofa_variance.png"></a><br>[`mofa_variance.png`](figures/working/mofa_variance.png) | Variance explained per factor and layer | Same content as Figure 2a |
| <a href="figures/working/mofa_factors_group.png"><img src="figures/working/mofa_factors_group.png" width="200" alt="mofa_factors_group.png"></a><br>[`mofa_factors_group.png`](figures/working/mofa_factors_group.png) | Scores of factors 1, 2 and 3, one dot per patient, by group | Factor 1 lifts IDHwt, Factor 3 lifts codel, Factor 2 looks the same in all groups |
| <a href="figures/working/mofa_scatter_f1_f2.png"><img src="figures/working/mofa_scatter_f1_f2.png" width="200" alt="mofa_scatter_f1_f2.png"></a><br>[`mofa_scatter_f1_f2.png`](figures/working/mofa_scatter_f1_f2.png) | Factor 1 against Factor 2 | IDHwt is a separate cloud on the right. Factor 2 does not split the groups |
| <a href="figures/working/mofa_weights_rna_f1.png"><img src="figures/working/mofa_weights_rna_f1.png" width="200" alt="mofa_weights_rna_f1.png"></a><br>[`mofa_weights_rna_f1.png`](figures/working/mofa_weights_rna_f1.png) | The 20 genes with the largest Factor 1 weights | A plus sign means the gene is high when the score is high |
| <a href="figures/working/mofa_weights_met_f1.png"><img src="figures/working/mofa_weights_met_f1.png" width="200" alt="mofa_weights_met_f1.png"></a><br>[`mofa_weights_met_f1.png`](figures/working/mofa_weights_met_f1.png) | The 20 CpGs with the largest Factor 1 weights | All have a minus sign: less methylation when the score is high |

### DIABLO (Step 9)

| File | What it shows | What to look for |
| --- | --- | --- |
| <a href="figures/working/diablo_samples.png"><img src="figures/working/diablo_samples.png" width="200" alt="diablo_samples.png"></a><br>[`diablo_samples.png`](figures/working/diablo_samples.png) | Training patients on the two components, once per layer | Three clouds in both layers |
| <a href="figures/working/diablo_agreement.png"><img src="figures/working/diablo_agreement.png" width="200" alt="diablo_agreement.png"></a><br>[`diablo_agreement.png`](figures/working/diablo_agreement.png) | RNA score against methylation score on component 1 | The number in the corner (0.96) says the two layers tell the same story |
| <a href="figures/working/diablo_loadings_c1.png"><img src="figures/working/diablo_loadings_c1.png" width="200" alt="diablo_loadings_c1.png"></a> <a href="figures/working/diablo_loadings_c2.png"><img src="figures/working/diablo_loadings_c2.png" width="200" alt="diablo_loadings_c2.png"></a><br>[`diablo_loadings_c1.png`](figures/working/diablo_loadings_c1.png), [`diablo_loadings_c2.png`](figures/working/diablo_loadings_c2.png) | All chosen features of each component, with their loadings | The bar color is the group in which the feature is highest |
| <a href="figures/working/diablo_circos.png"><img src="figures/working/diablo_circos.png" width="200" alt="diablo_circos.png"></a><br>[`diablo_circos.png`](figures/working/diablo_circos.png) | A circle with all chosen features; lines join genes and CpGs with a correlation above 0.7 | Too many lines to read one by one. Figure 6a shows the same links in a readable way |

### Comparison (Step 10)

| File | What it shows | What to look for |
| --- | --- | --- |
| <a href="figures/working/compare_correlation.png"><img src="figures/working/compare_correlation.png" width="200" alt="compare_correlation.png"></a><br>[`compare_correlation.png`](figures/working/compare_correlation.png) | Correlation of each MOFA+ factor with each DIABLO component | Two dark cells per column: Factor 1 with component 1, Factor 3 with component 2 |
| <a href="figures/working/compare_scatter.png"><img src="figures/working/compare_scatter.png" width="200" alt="compare_scatter.png"></a><br>[`compare_scatter.png`](figures/working/compare_scatter.png) | The two matching pairs as scatter plots | Same content as Figure 3d and 3e |

### Survival (Step 11)

| File | What it shows | What to look for |
| --- | --- | --- |
| <a href="figures/working/survival_km_factor1_train.png"><img src="figures/working/survival_km_factor1_train.png" width="200" alt="survival_km_factor1_train.png"></a> <a href="figures/working/survival_km_factor1_test.png"><img src="figures/working/survival_km_factor1_test.png" width="200" alt="survival_km_factor1_test.png"></a><br>[`survival_km_factor1_train.png`](figures/working/survival_km_factor1_train.png), [`survival_km_factor1_test.png`](figures/working/survival_km_factor1_test.png) | Kaplan-Meier curves for Factor 1 | Same content as Figure 4a and 4b, with shaded confidence bands |
| <a href="figures/working/survival_km_factor6_train.png"><img src="figures/working/survival_km_factor6_train.png" width="200" alt="survival_km_factor6_train.png"></a> <a href="figures/working/survival_km_factor6_test.png"><img src="figures/working/survival_km_factor6_test.png" width="200" alt="survival_km_factor6_test.png"></a><br>[`survival_km_factor6_train.png`](figures/working/survival_km_factor6_train.png), [`survival_km_factor6_test.png`](figures/working/survival_km_factor6_test.png) | Kaplan-Meier curves for Factor 6 | Same content as Figure 4c and 4d |
| <a href="figures/working/survival_forest.png"><img src="figures/working/survival_forest.png" width="200" alt="survival_forest.png"></a><br>[`survival_forest.png`](figures/working/survival_forest.png) | Hazard ratios of all ten factors in three models | Like Figure 4e, with the middle model (age and grade only) as well |

### Pathways (Step 12)

| File | What it shows | What to look for |
| --- | --- | --- |
| <a href="figures/working/pathways_gsea_hallmark.png"><img src="figures/working/pathways_gsea_hallmark.png" width="200" alt="pathways_gsea_hallmark.png"></a><br>[`pathways_gsea_hallmark.png`](figures/working/pathways_gsea_hallmark.png) | The eight strongest gene sets of four factors, as bars | Same content as Figure 5a |
| <a href="figures/working/pathways_position_f3.png"><img src="figures/working/pathways_position_f3.png" width="200" alt="pathways_position_f3.png"></a><br>[`pathways_position_f3.png`](figures/working/pathways_position_f3.png) | The 20 chromosome bands most linked to Factor 3 | Nearly all are on 1p (green) or 19q (purple), and all of those point down |

### Networks (add-on)

| File | What it shows | What to look for |
| --- | --- | --- |
| <a href="figures/working/network_diablo.png"><img src="figures/working/network_diablo.png" width="200" alt="network_diablo.png"></a> <a href="figures/working/network_factor6.png"><img src="figures/working/network_factor6.png" width="200" alt="network_factor6.png"></a><br>[`network_diablo.png`](figures/working/network_diablo.png), [`network_factor6.png`](figures/working/network_factor6.png) | The two networks, drawn in R | Same content as Figure 6, larger and with more names |
| <a href="figures/working/cytoscape_diablo.png"><img src="figures/working/cytoscape_diablo.png" width="200" alt="cytoscape_diablo.png"></a> <a href="figures/working/cytoscape_factor6.png"><img src="figures/working/cytoscape_factor6.png" width="200" alt="cytoscape_factor6.png"></a><br>[`cytoscape_diablo.png`](figures/working/cytoscape_diablo.png), [`cytoscape_factor6.png`](figures/working/cytoscape_factor6.png) | The same two networks, drawn by the Cytoscape program | Made only when Cytoscape is open while `11_network.R` runs |
| [`lgg_networks.cys`](network/lgg_networks.cys) | A Cytoscape session with both networks | Open it in Cytoscape to move nodes, zoom and search for a gene |

## All tables, by step

Every table is a CSV file. It opens in Excel, LibreOffice or R.

### Data and patients (Steps 3 to 7)

| File | One row is | Columns | What it tells |
| --- | --- | --- | --- |
| [`sample_flow.csv`](sample_flow.csv) | One filter | `step`, `rna`, `met`: samples left in each layer | 534 samples become 515 matched patients |
| [`patient_flow.csv`](patient_flow.csv) | One filter | `step`, `patients` | The full path from 534 to 508. The numbers of Figure 1 |
| [`rna_gene_flow.csv`](rna_gene_flow.csv) | One filter | `step`, `genes` | 60,660 genes become 16,587 |
| [`met_probe_flow.csv`](met_probe_flow.csv) | One filter | `step`, `probes` | 485,577 probes become 399,449 CpGs |
| [`clinical_summary.csv`](clinical_summary.csv) | One group | Patients, deaths, progression events, median age, grade and sex counts | Who the patients are. IDHwt patients are older and have far more deaths |
| [`split_summary.csv`](split_summary.csv) | One group | `train`, `test` | 356 training and 152 test patients, in the same proportions |
| [`selected_genes.csv`](selected_genes.csv) | One gene | `gene_id`, `gene_name`, `chr` | The 2,000 genes given to the models, most variable first |
| [`selected_cpgs.csv`](selected_cpgs.csv) | One CpG | `probe`, `chr`, `pos`, `gene` (the gene it sits in or next to) | The 2,000 CpGs given to the models |

### MOFA+ (Step 8)

| File | One row is | Columns | What it tells |
| --- | --- | --- | --- |
| [`mofa_variance_explained.csv`](mofa_variance_explained.csv) | One factor | `RNA`, `Methylation`: % explained. `kind`: shared, one layer only, or too small | Factors 1 and 3 are shared. The numbers of Figure 2a |
| [`mofa_factor_links.csv`](mofa_factor_links.csv) | One factor | R² of the factor with group, age, grade and sex in training; `r2_group_test` for the test set | Only Factors 1 and 3 follow the group. No factor follows sex |
| [`mofa_top_weights.csv`](mofa_top_weights.csv) | One feature of one factor | `view` (layer), `factor`, `rank`, `feature`, `gene`, `weight` | The 20 most important genes and CpGs of every factor |
| [`mofa_seed_check.csv`](mofa_seed_check.csv) | One factor | `seed_1`, `seed_2`: how well the factor was found again when the model started from other random numbers (1 = fully) | All ten factors come back. The result does not depend on the random start |

`mofa_train.hdf5` is the trained model itself, in MOFA's own format. It is not a table to read. Load it in R with `MOFA2::load_model()`.

### DIABLO (Step 9)

| File | One row is | Columns | What it tells |
| --- | --- | --- | --- |
| [`diablo_tuning.csv`](diablo_tuning.csv) | One setting that was tried | `keepX` (genes_CpGs kept), `comp1`, `comp2`: error rate after one and after two components | With two components the error is about 2% for every setting. The exact number of features matters little |
| [`diablo_selected_features.csv`](diablo_selected_features.csv) | One chosen feature | `block` (layer), `component`, `feature`, `gene`, `loading` | The 75 genes and 100 CpGs that DIABLO uses. The candidate markers |
| [`diablo_confusion_test.csv`](diablo_confusion_test.csv) | One predicted group | One column per actual group | The numbers of Figure 3b |
| [`diablo_performance.csv`](diablo_performance.csv) | One measure | `measure`, `value` | The numbers of Figure 3c |

### Comparison (Step 10)

| File | One row is | Columns | What it tells |
| --- | --- | --- | --- |
| [`compare_factor_group.csv`](compare_factor_group.csv) | One factor | `kruskal_p`: p value of a test for a difference between groups. `r2_group`: size of that difference | A small p with a small R² (Factors 2, 6, 8) means a real but tiny difference. Only Factors 1 and 3 have a large one |
| [`compare_correlation.csv`](compare_correlation.csv) | One factor in one patient set | Correlation with each DIABLO component, per layer | Factor 1 matches component 1 and Factor 3 matches component 2, in training and test |
| [`compare_feature_overlap.csv`](compare_feature_overlap.csv) | One pair of factor and component | `diablo_features`, `in_mofa_top_100`, `expected_by_chance` | Nearly every DIABLO feature is also a top MOFA+ feature (for example 50 of 50, where 2.5 are expected) |
| [`compare_other_factors.csv`](compare_other_factors.csv) | One factor | Variance explained, `r2_group`, `cor_age`, `grade_p`, `r2_grade_in_group` (what grade explains after the group is taken out) | What the factors that are not about the group follow instead. Factor 6 follows grade inside the groups (0.14) |

### Survival (Step 11)

| File | One row is | Columns | What it tells |
| --- | --- | --- | --- |
| [`survival_cox.csv`](survival_cox.csv) | One factor in one model | `endpoint` (OS or PFI), `set` (train or test), `model`, `factor`, `HR`, `lower`, `upper` (95% CI), `p`, `FDR` | Every hazard ratio of the project: 10 factors × 3 models × 2 sets × 2 endpoints = 120 rows. The numbers of Figure 4 |
| [`survival_ph_check.csv`](survival_ph_check.csv) | One term of one model | `chisq`, `df`, `p` | A check of an assumption of the Cox model: that an effect stays the same over time. It fails for Factor 1 (p = 0.0035): its effect is largest in the first years |
| [`survival_km_groups.csv`](survival_km_groups.csv) | One half of the patients | `set`, `factor`, `half`, `patients`, `deaths` | How many patients and deaths are behind each Kaplan-Meier curve |

The three models in `survival_cox.csv` answer three questions. "factor alone": is there a link at all? "+ age + grade": does the factor add something to age and grade? "+ age + grade + group": does it add something to the group as well?

### Pathways (Step 12)

| File | One row is | Columns | What it tells |
| --- | --- | --- | --- |
| [`pathways_gsea_hallmark.csv`](pathways_gsea_hallmark.csv) | One gene set for one factor | `factor`, `pathway`, `NES`, `padj`, `size` (genes in the set) | All 50 Hallmark gene sets for Factors 1, 2, 3 and 6. The numbers of Figure 5a |
| [`pathways_gsea_position.csv`](pathways_gsea_position.csv) | One chromosome band | Same columns, and `arm` (1p, 19q or other) | Factor 3 goes down with the bands on 1p and 19q |
| [`pathways_met_direction.csv`](pathways_met_direction.csv) | One factor | `negative_weight`, `positive_weight` among its top 500 CpGs | For Factor 1, all 500 are negative: less methylation in IDHwt |
| [`pathways_gometh.csv`](pathways_gometh.csv) | One gene function (GO term) for one factor | `term`, `genes_in_term`, `genes_hit`, `p`, `FDR` | Which kinds of genes the top CpGs belong to. Only Factor 3 has terms with FDR below 0.05 (three, all about development). For methylation, the direction is clear but the pathway is not |

### Networks (add-on)

These are in `network/` and are made by `scripts/11_network.R`.

| File | One row is | Columns | What it tells |
| --- | --- | --- | --- |
| [`diablo_nodes.csv`](network/diablo_nodes.csv) | One DIABLO feature | `id`, `label`, `block`, `component`, `loading`, `group_high`, `chr`, `near_gene`, `mofa_weight`, `degree` (number of links) | The nodes of Figure 6a. The features with the highest `degree` are the hubs (AQP5, RAB34, TRIM67) |
| [`diablo_edges.csv`](network/diablo_edges.csv) | One link between a gene and a CpG | `source`, `target`, `cor`, `abs_cor`, `sign` | 383 links; 311 are negative |
| [`factor6_nodes.csv`](network/factor6_nodes.csv) | One Factor 6 gene | `id`, `weight`, `direction`, `degree` | The nodes of Figure 6b |
| [`factor6_edges.csv`](network/factor6_edges.csv) | One link between two proteins | `source`, `target`, `score` (how sure STRING is, 0.7 to 1) | 694 links from the STRING database |
| [`network_summary.csv`](network/network_summary.csv) | One network | Nodes, linked nodes, links, and the rule used to draw a link | The size of both networks in one place |

## What to keep in mind when reading the results

- **One dataset.** Everything comes from TCGA. The test set is a fair check inside this dataset, but the results were not tested on data from another source.
- **Few deaths.** 86 deaths in training and 37 in test. The survival results have wide confidence intervals, most of all in the test set.
- **Links, not causes.** The results show which things occur together. They do not show that methylation changes gene activity, or that a factor causes longer or shorter survival.
- **Tumor samples are mixtures.** A sample also holds normal and immune cells. Part of the inflammation signal may come from those cells and not from the tumor cells.
