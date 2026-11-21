# =============================================================================
# Add-on: Publication-style figures
# =============================================================================
# What this script does:
#   The earlier scripts saved one plot per result, straight from each
#   package. Those plots are fine for checking, but they do not look like
#   one piece of work: every package uses its own colors, fonts and sizes.
#
#   This script draws the main results again as six figures,
#   in the style that journals such as Nature ask for:
#     - one set of colors for the three groups, in every panel
#     - colors that people with color blindness can tell apart
#     - one font (Arial), small sizes (5 to 7 points)
#     - a fixed width of 183 mm (a full journal page)
#     - panels marked a, b, c ...
#     - saved as PDF (vector: sharp at any zoom) and as PNG (for the report)
#
#   No new analysis is done here. Every number comes from a table or an
#   object that an earlier script saved.
#
#   Figure 1  Patient flow: from download to the training and test sets
#   Figure 2  MOFA+: the shared factors and the groups
#   Figure 3  DIABLO: prediction, and agreement with MOFA+
#   Figure 4  Survival: Factor 1 and Factor 6, training and test
#   Figure 5  Biology: pathways, chromosome arms, cell division, G-CIMP
#   Figure 6  Networks: DIABLO features and Factor 6 genes
#
# What you need before running:
#   - all scripts up to scripts/11_network.R finished (Parts 1 to 5 of the
#     network script are enough; Cytoscape is not needed here)
#
# What you get after running:
#   results/figures/main/Figure1_patient_flow.pdf  and .png
#   results/figures/main/Figure2_mofa.pdf      and .png
#   results/figures/main/Figure3_diablo.pdf    and .png
#   results/figures/main/Figure4_survival.pdf  and .png
#   results/figures/main/Figure5_biology.pdf   and .png
#   results/figures/main/Figure6_networks.pdf  and .png
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes about one minute. Each part ends by showing the
#   finished figure in the Plots pane; use "Zoom" there to see it large.
# =============================================================================

# Load the shared settings first.
source("scripts/00_config.R")

library(ggplot2)     # plots
library(patchwork)   # puts several plots together into one figure
library(ggrepel)     # labels that do not overlap
library(survival)    # survival curves
library(igraph)      # network layouts

dir.create("results/figures/main", showWarnings = FALSE)


# ---- Part 1: One look for all figures ----------------------------------------

# The colors of the three groups. They were tested with a color-blindness
# check: all three can be told apart with the common forms of color
# blindness. Orange is light on white paper, so the groups are also named
# next to the data wherever that is possible.
group_cols <- c("IDHmut-codel"     = "#3B6FB6",
                "IDHmut-non-codel" = "#E0A030",
                "IDHwt"            = "#B8323C")

# Two more color rules, used in every figure:
#   "down / low" is blue, "up / high" is red, and the middle is light grey.
#   Training patients are filled symbols, test patients are open symbols.
col_low  <- "#2166AC"
col_mid  <- "#F4F4F4"
col_high <- "#B2182B"
col_ink  <- "#1C2833"   # text and axes
col_grey <- "#8A97A8"   # things in the background

# The shared theme: small Arial text, thin lines, no grey background.
# Sizes are in points. Journals ask for 5 to 7 points in figures.
theme_pub <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text              = element_text(color = col_ink),
      axis.text         = element_text(color = col_ink, size = base_size - 1),
      axis.line         = element_line(linewidth = 0.3, color = col_ink),
      axis.ticks        = element_line(linewidth = 0.3, color = col_ink),
      plot.title        = element_text(size = base_size, face = "bold"),
      plot.subtitle     = element_text(size = base_size - 1, color = "#566573"),
      legend.title      = element_text(size = base_size - 1),
      legend.text       = element_text(size = base_size - 1),
      legend.key.size   = unit(3, "mm"),
      legend.background = element_blank(),
      strip.background  = element_blank(),
      strip.text        = element_text(size = base_size, face = "bold"),
      plot.tag          = element_text(size = 9, face = "bold")
    )
}
theme_set(theme_pub())

# Only needed when this script is run from a terminal and not in RStudio:
# there, a figure that is "shown" goes to a plain PDF device that does not
# know the font Arial and stops with an error. A Cairo device knows it.
# In RStudio this line does nothing.
if (!interactive()) cairo_pdf(tempfile(fileext = ".pdf"), width = 7.2, height = 5.5)

# This helper saves a figure twice: as PDF and as PNG.
#   width and height are in millimeters. 183 mm is a full journal page.
save_fig <- function(plot, name, width = 183, height = 120) {
  base <- file.path("results/figures/main", name)
  ggsave(paste0(base, ".pdf"), plot, width = width, height = height,
         units = "mm", device = cairo_pdf)
  ggsave(paste0(base, ".png"), plot, width = width, height = height,
         units = "mm", dpi = 400, bg = "white")
}

# Read everything the figures need.
meta       <- readRDS("data/processed/meta.rds")
split      <- readRDS("data/processed/split.rds")
mofa       <- readRDS("data/processed/mofa_factors.rds")
diablo     <- readRDS("data/processed/diablo.rds")
gene_info  <- readRDS("data/processed/rna_gene_info.rds")
probe_info <- readRDS("data/processed/met_probe_info.rds")

Z_train <- mofa$Z_train
Z_test  <- mofa$Z_test

# One table with the factor scores of ALL patients, their group, and
# whether they are training or test patients.
scores <- rbind(
  data.frame(patient = rownames(Z_train), set = "Training", Z_train),
  data.frame(patient = rownames(Z_test),  set = "Test",     Z_test))
scores$group <- meta[scores$patient, "group"]
scores$set   <- factor(scores$set, levels = c("Training", "Test"))

# Filled symbol for training, open symbol for test.
set_shapes <- c(Training = 16, Test = 1)

# This helper finds a place for the name of each group in a scatter plot:
# just above its cloud of dots, or just below it.
#   side   for each group, "top" or "bottom"
#   pad    how far from the cloud, as a share of the height of the plot
label_spots <- function(df, xcol, ycol, side, pad = 0.05) {
  height <- diff(range(df[[ycol]]))
  do.call(rbind, lapply(names(side), function(g) {
    d <- df[df$group == g, ]
    data.frame(group = g,
               x = median(d[[xcol]]),
               y = if (side[[g]] == "top") max(d[[ycol]]) + pad * height
                   else                    min(d[[ycol]]) - pad * height)
  }))
}


# ---- Part 1b: Figure 1, patient flow -----------------------------------------

# A flow diagram: how many patients are left after each filter, and how
# the final patients are split into training and test.
#
# Every number is read from a table that an earlier script saved. Nothing
# is typed in by hand, so the figure cannot disagree with the analysis.
flow <- read.csv("results/patient_flow.csv")
n    <- setNames(flow$patients, flow$step)

# The number left after each step, by name.
n_down    <- n[["Downloaded (all samples)"]]
n_primary <- n[["One sample per patient"]]
n_matched <- n[["Present in all four tables"]]
n_group   <- n[["Has an IDH/codel group"]]
n_final   <- n[["Has a survival time above 0 days"]]

# Patients and events per group, in training and in test.
count_set <- function(ids) {
  d <- meta[ids, ]
  list(n = nrow(d), groups = paste(table(d$group), collapse = " / "),
       deaths = sum(d$OS), progressions = sum(d$PFI))
}
tr <- count_set(split$train_id)
te <- count_set(split$test_id)
all_groups <- paste(table(meta$group), collapse = " / ")

# The boxes of the main column, from top to bottom.
#   y is the height of the middle of the box on the page.
main_boxes <- data.frame(
  y     = c(10, 8, 6, 4, 2),
  big   = c(paste(n_down, "samples"), paste(n_primary, "patients"),
            paste(n_matched, "patients"), paste(n_group, "patients"),
            paste(n_final, "patients (final set)")),
  small = c("Downloaded from the GDC (RNA-seq and methylation)",
            "Primary tumor only, one sample per patient",
            "In RNA, methylation, subtype and survival tables",
            "Has an IDH/codel group",
            paste0("Has a survival time above 0 days\ncodel / non-codel / IDHwt: ", all_groups)),
  final = c(FALSE, FALSE, FALSE, FALSE, TRUE))

# The notes on the right: what was removed between two boxes.
removed <- data.frame(
  y     = c(9, 7, 5, 3),
  label = c(paste(n_down - n_primary, "samples of tumors that had come back"),
            paste(n_primary - n_matched, "patient not in the survival table"),
            paste(n_matched - n_group, "patients without an IDH/codel group"),
            paste(n_group - n_final, "patients without follow-up time")))

# The two boxes at the bottom.
split_boxes <- data.frame(
  x     = c(2.2, 7.4),
  big   = c(paste0("Training set: ", tr$n, " patients"), paste0("Test set: ", te$n, " patients")),
  small = c(paste0("codel / non-codel / IDHwt: ", tr$groups, "\n", tr$deaths, " deaths, ",
                   tr$progressions, " progression events\n",
                   "Used to choose features, scale the data\nand train MOFA+ and DIABLO"),
            paste0("codel / non-codel / IDHwt: ", te$groups, "\n", te$deaths, " deaths, ",
                   te$progressions, " progression events\n",
                   "Kept hidden. Used only to check\nthe prediction and the survival results")),
  fill  = c("#E6EEF8", "#F3E8F5"),
  line  = c("#2166AC", "#762A83"))

arrow_small <- arrow(length = unit(1.6, "mm"), type = "closed")

fig1 <- ggplot() +
  # arrows between the main boxes
  annotate("segment", x = 2.6, xend = 2.6, y = main_boxes$y[-5] - 0.62, yend = main_boxes$y[-1] + 0.66,
           linewidth = 0.35, color = col_ink, arrow = arrow_small) +
  # dashed lines to the notes on the right
  annotate("segment", x = 2.6, xend = 5.7, y = removed$y, yend = removed$y,
           linewidth = 0.3, color = "#B8860B", linetype = "22") +
  # main boxes
  geom_rect(data = main_boxes, aes(xmin = 0.2, xmax = 5, ymin = y - 0.62, ymax = y + 0.62,
                                   fill = final, color = final), linewidth = 0.4) +
  geom_text(data = main_boxes, aes(2.6, y + 0.26, label = big),
            size = 2.9, fontface = "bold", family = "Arial", color = col_ink) +
  geom_text(data = main_boxes, aes(2.6, y - 0.22, label = small),
            size = 2.1, family = "Arial", color = col_ink, lineheight = 0.95) +
  scale_fill_manual(values = c("FALSE" = "#F4F6F8", "TRUE" = "#E3F1E6"), guide = "none") +
  scale_color_manual(values = c("FALSE" = "#34495E", "TRUE" = "#1B7837"), guide = "none") +
  # notes on the right
  annotate("rect", xmin = 5.7, xmax = 9.8, ymin = removed$y - 0.36, ymax = removed$y + 0.36,
           fill = "#FDF3E4", color = "#B8860B", linewidth = 0.3) +
  annotate("text", x = 5.85, y = removed$y, label = paste("Removed:", removed$label),
           hjust = 0, size = 2.1, family = "Arial", color = "#4D3B00") +
  # the split into training and test
  annotate("segment", x = 2.6, xend = 2.6, y = 1.38, yend = 0.75, linewidth = 0.35, color = col_ink) +
  annotate("segment", x = 2.2, xend = 7.4, y = 0.75, yend = 0.75, linewidth = 0.35, color = col_ink) +
  annotate("segment", x = split_boxes$x, xend = split_boxes$x, y = 0.75, yend = 0.2,
           linewidth = 0.35, color = col_ink, arrow = arrow_small) +
  annotate("text", x = 4.8, y = 0.98, label = "70 / 30 split inside each group, seed 2026",
           size = 2.1, family = "Arial", color = col_ink) +
  annotate("rect", xmin = split_boxes$x - 2.1, xmax = split_boxes$x + 2.1, ymin = -1.95, ymax = 0.15,
           fill = split_boxes$fill, color = split_boxes$line, linewidth = 0.5) +
  annotate("text", x = split_boxes$x, y = -0.2, label = split_boxes$big,
           size = 2.9, fontface = "bold", family = "Arial", color = col_ink) +
  annotate("text", x = split_boxes$x, y = -1.15, label = split_boxes$small,
           size = 2.1, family = "Arial", color = col_ink, lineheight = 1) +
  coord_cartesian(xlim = c(0, 10), ylim = c(-2.1, 10.8), expand = FALSE) +
  theme_void()
fig1

save_fig(fig1, "Figure1_patient_flow", height = 150)


# ---- Part 2: Figure 2, MOFA+ -------------------------------------------------

# Panel a: variance explained per factor and layer.
var_tab  <- read.csv("results/mofa_variance_explained.csv")
var_long <- rbind(
  data.frame(factor = var_tab$factor, layer = "RNA",         r2 = var_tab$RNA),
  data.frame(factor = var_tab$factor, layer = "Methylation", r2 = var_tab$Methylation))
var_long$factor <- factor(sub("Factor", "", var_long$factor), levels = 10:1)
var_long$layer  <- factor(var_long$layer, levels = c("RNA", "Methylation"))

p2a <- ggplot(var_long, aes(layer, factor, fill = r2)) +
  geom_tile(color = "white", linewidth = 0.6) +
  # The number is written in the cell; white text on the dark cells.
  geom_text(aes(label = sprintf("%.1f", r2 + 1e-9), color = r2 > 25), size = 2) +
  scale_fill_gradient(low = "#F1F5FA", high = "#1F4E8C", name = "Variance\nexplained (%)") +
  scale_color_manual(values = c("TRUE" = "white", "FALSE" = col_ink), guide = "none") +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = "MOFA+ factor", title = "Variance explained") +
  theme(axis.line = element_blank(), axis.ticks = element_blank())

# Panel b: Factor 1 against Factor 3, all patients.
# These are the two factors that are shared by both layers. The model did
# not see the groups, and still the three groups fall into three clouds.
# The group names are written next to the clouds.
spots <- label_spots(scores, "Factor1", "Factor3",
                     side = c("IDHmut-codel" = "top", "IDHmut-non-codel" = "bottom", "IDHwt" = "top"))

p2b <- ggplot(scores, aes(Factor1, Factor3, color = group, shape = set)) +
  geom_point(size = 0.9, stroke = 0.4, alpha = 0.85) +
  geom_text(data = spots, aes(x, y, label = group, color = group),
            inherit.aes = FALSE, size = 2.1, fontface = "bold", family = "Arial") +
  scale_color_manual(values = group_cols, guide = "none") +
  scale_shape_manual(values = set_shapes, name = NULL) +
  labs(x = "Factor 1 (shared)", y = "Factor 3 (shared)",
       title = "Two shared factors, three groups",
       subtitle = "No labels were used to find the factors") +
  theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))

# Panel c: how much of each factor does the group explain, in training and
# in test? A dot far to the right means: this factor is about the group.
links <- read.csv("results/mofa_factor_links.csv")
r2_long <- rbind(
  data.frame(factor = links$factor, set = "Training", r2 = links$r2_group),
  data.frame(factor = links$factor, set = "Test",     r2 = links$r2_group_test))
r2_long$factor <- factor(sub("Factor", "", r2_long$factor), levels = 10:1)
r2_long$set    <- factor(r2_long$set, levels = c("Training", "Test"))

p2c <- ggplot(r2_long, aes(r2, factor)) +
  geom_line(aes(group = factor), color = col_grey, linewidth = 0.3) +
  geom_point(aes(shape = set), size = 1.4, stroke = 0.5, color = col_ink) +
  scale_shape_manual(values = set_shapes, name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Share explained by group (R²)", y = "MOFA+ factor",
       title = "Link with the group") +
  theme(legend.position = c(0.98, 0.5), legend.justification = c(1, 0.5))

# Panel d: a heatmap of the features that build the two shared factors.
# Columns are the 356 training patients, sorted by group and, inside each
# group, by their Factor 1 score. Rows are the 25 genes and the 25 CpGs
# with the largest weights of Factor 1 and of Factor 3.
# Red = higher than average, blue = lower than average.
top_features <- function(layer, k, n = 25) {
  w   <- mofa$W[[layer]][, k]
  ids <- names(sort(abs(w), decreasing = TRUE))[1:n]
  ids[order(w[ids])]   # sort by weight, so that similar rows sit together
}
blocks <- list(
  "Factor 1\ngenes" = list(layer = "RNA",         ids = top_features("RNA", "Factor1")),
  "Factor 1\nCpGs"  = list(layer = "Methylation", ids = top_features("Methylation", "Factor1")),
  "Factor 3\ngenes" = list(layer = "RNA",         ids = top_features("RNA", "Factor3")),
  "Factor 3\nCpGs"  = list(layer = "Methylation", ids = top_features("Methylation", "Factor3")))

train_group   <- meta[rownames(Z_train), "group"]
patient_order <- rownames(Z_train)[order(train_group, Z_train[, "Factor1"])]

heat <- do.call(rbind, lapply(names(blocks), function(b) {
  m <- split$train[[blocks[[b]]$layer]][blocks[[b]]$ids, patient_order]
  data.frame(block   = b,
             feature = rep(rownames(m), times = ncol(m)),
             patient = rep(colnames(m), each = nrow(m)),
             value   = as.vector(m))
}))
heat$block   <- factor(heat$block, levels = names(blocks))
heat$patient <- factor(heat$patient, levels = patient_order)
heat$feature <- factor(heat$feature, levels = unique(heat$feature))
heat$group   <- meta[as.character(heat$patient), "group"]
# Values beyond -2.5 and 2.5 get the darkest color, so that a few extreme
# values do not wash out the rest.
heat$value   <- pmax(pmin(heat$value, 2.5), -2.5)

p2d <- ggplot(heat, aes(patient, feature, fill = value)) +
  geom_raster() +
  facet_grid(block ~ group, scales = "free", space = "free_x", switch = "y") +
  scale_fill_gradient2(low = col_low, mid = col_mid, high = col_high,
                       limits = c(-2.5, 2.5), name = "Scaled\nvalue") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "356 training patients, sorted by group and Factor 1 score", y = NULL,
       title = "The features behind the two shared factors",
       subtitle = "25 genes and 25 CpGs with the largest weights of each factor") +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(), panel.spacing = unit(0.8, "mm"),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, face = "plain", size = 6),
        legend.position = "right")

# Put the four panels together: a, b, c in the top row, d below them.
# plot_annotation(tag_levels = "a") writes the letters a, b, c, d.
# free() lets panel a keep its axis title close to its own axis. Without
# it, the title would be pushed left to line up with the wide row labels
# of panel d.
fig2 <- (free(p2a, type = "label", side = "l") + p2b + p2c +
           plot_layout(widths = c(0.9, 1.6, 1))) / p2d +
  plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "a")
fig2

save_fig(fig2, "Figure2_mofa", height = 150)


# ---- Part 3: Figure 3, DIABLO and its agreement with MOFA+ -------------------

# The DIABLO score of a patient on a component: the average of its RNA
# score and its methylation score.
avg_variates <- function(v) (v$RNA[, 1:2] + v$Methylation[, 1:2]) / 2
D_train <- avg_variates(diablo$variates_train)
D_test  <- avg_variates(diablo$variates_test)

d_scores <- rbind(
  data.frame(patient = rownames(D_train), set = "Training", comp1 = D_train[, 1], comp2 = D_train[, 2]),
  data.frame(patient = rownames(D_test),  set = "Test",     comp1 = D_test[, 1],  comp2 = D_test[, 2]))
d_scores$group <- meta[d_scores$patient, "group"]
d_scores$set   <- factor(d_scores$set, levels = c("Training", "Test"))
# Mark the two test patients that were put in the wrong group.
wrong <- names(diablo$pred_class)[as.character(diablo$pred_class) != as.character(diablo$Y_test)]
d_scores$wrong <- d_scores$patient %in% wrong

# Panel a: the patients on the two DIABLO components.
d_spots <- label_spots(d_scores, "comp1", "comp2",
                       side = c("IDHmut-codel" = "top", "IDHmut-non-codel" = "bottom", "IDHwt" = "top"))

p3a <- ggplot(d_scores, aes(comp1, comp2, color = group, shape = set)) +
  geom_point(size = 0.9, stroke = 0.4, alpha = 0.85) +
  # A ring around the two wrongly predicted test patients.
  geom_point(data = d_scores[d_scores$wrong, ], shape = 21, size = 3,
             stroke = 0.5, color = col_ink, fill = NA) +
  geom_text(data = d_spots, aes(x, y, label = group, color = group),
            inherit.aes = FALSE, size = 2.1, fontface = "bold", family = "Arial") +
  scale_color_manual(values = group_cols, guide = "none") +
  scale_shape_manual(values = set_shapes, name = NULL) +
  labs(x = "DIABLO component 1", y = "DIABLO component 2",
       title = "DIABLO separates the groups",
       subtitle = "Rings: the two test patients that were predicted wrongly") +
  theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))

# Panel b: the confusion matrix of the test set.
conf <- read.csv("results/diablo_confusion_test.csv", check.names = FALSE)
names(conf)[1] <- "predicted"
conf_long <- do.call(rbind, lapply(names(conf)[-1], function(a)
  data.frame(predicted = conf$predicted, actual = a, n = conf[[a]])))
conf_long$actual    <- factor(conf_long$actual, levels = names(group_cols))
conf_long$predicted <- factor(conf_long$predicted, levels = rev(names(group_cols)))
short <- c("IDHmut-codel" = "codel", "IDHmut-non-codel" = "non-codel", "IDHwt" = "IDHwt")

p3b <- ggplot(conf_long, aes(actual, predicted, fill = n)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = n, color = n > 40), size = 2.6, fontface = "bold") +
  scale_fill_gradient(low = "#F1F5FA", high = "#1F4E8C", guide = "none") +
  scale_color_manual(values = c("TRUE" = "white", "FALSE" = col_ink), guide = "none") +
  scale_x_discrete(labels = short, position = "top", expand = c(0, 0)) +
  scale_y_discrete(labels = short, expand = c(0, 0)) +
  labs(x = "Actual group", y = "Predicted group",
       title = "Test set: 150 of 152 correct") +
  theme(axis.line = element_blank(), axis.ticks = element_blank()) +
  coord_fixed()

# Panel c: test accuracy of each layer alone, of both, and of the leakage
# check with shuffled labels. The dashed line is what you get by always
# guessing the biggest group (74 of 152).
perf <- read.csv("results/diablo_performance.csv")
acc <- data.frame(
  what = c("Both layers", "Methylation only", "RNA only", "Shuffled labels"),
  value = perf$value[match(c("Test accuracy, both layers",
                             "Test accuracy, Methylation only",
                             "Test accuracy, RNA only",
                             "Test accuracy with shuffled training labels"), perf$measure)])
acc$what <- factor(acc$what, levels = rev(acc$what))
acc$kind <- ifelse(acc$what == "Shuffled labels", "check", "model")

p3c <- ggplot(acc, aes(100 * value, what, fill = kind)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 100 * 74 / 152, linetype = "dashed", linewidth = 0.3, color = col_ink) +
  geom_text(aes(label = sprintf("%.1f%%", 100 * value)), hjust = -0.15, size = 2.1) +
  annotate("text", x = 100 * 74 / 152, y = 0.45, label = "always guess the\nbiggest group",
           size = 1.8, hjust = -0.05, vjust = 0, lineheight = 0.9, color = "#566573") +
  scale_fill_manual(values = c(model = "#1F4E8C", check = col_grey), guide = "none") +
  scale_x_continuous(limits = c(0, 118), breaks = c(0, 50, 100), expand = c(0, 0)) +
  labs(x = "Test accuracy (%)", y = NULL, title = "Accuracy and leakage check")

# Panels d and e: MOFA+ factor against DIABLO component, all patients.
# One method used no labels, the other used them. If the dots fall on a
# line, both methods found the same axis.
agree <- merge(scores[, c("patient", "set", "group", "Factor1", "Factor3")],
               d_scores[, c("patient", "comp1", "comp2")], by = "patient")
cor_label <- function(x, y) sprintf("r = %.2f (training)\nr = %.2f (test)",
  cor(x[agree$set == "Training"], y[agree$set == "Training"]),
  cor(x[agree$set == "Test"],     y[agree$set == "Test"]))

agree_plot <- function(xcol, ycol, xlab, ylab, title) {
  ggplot(agree, aes(.data[[xcol]], .data[[ycol]], color = group, shape = set)) +
    geom_point(size = 0.8, stroke = 0.4, alpha = 0.85) +
    annotate("text", x = -Inf, y = Inf, label = cor_label(agree[[xcol]], agree[[ycol]]),
             hjust = -0.08, vjust = 1.3, size = 2, lineheight = 0.95, family = "Arial") +
    scale_color_manual(values = group_cols, guide = "none") +
    scale_shape_manual(values = set_shapes, guide = "none") +
    labs(x = xlab, y = ylab, title = title)
}
p3d <- agree_plot("Factor1", "comp1", "MOFA+ Factor 1 (no labels)",
                  "DIABLO component 1 (labels)", "Same axis: IDH status")
p3e <- agree_plot("Factor3", "comp2", "MOFA+ Factor 3 (no labels)",
                  "DIABLO component 2 (labels)", "Same axis: codeletion")

# Panel f: the ten features with the largest DIABLO loadings on component 1,
# per layer. The dot color is the group in which the feature is highest.
nodes_a <- read.csv("results/network/diablo_nodes.csv")
top_load <- do.call(rbind, lapply(c("RNA", "Methylation"), function(b) {
  x <- nodes_a[nodes_a$block == b & nodes_a$component == 1, ]
  head(x[order(-abs(x$loading)), ], 10)
}))
top_load$layer <- factor(ifelse(top_load$block == "RNA", "Genes", "CpGs"),
                         levels = c("Genes", "CpGs"))
top_load$label <- reorder(top_load$label, abs(top_load$loading))

p3f <- ggplot(top_load, aes(loading, label, color = group_high)) +
  geom_vline(xintercept = 0, linewidth = 0.3, color = col_ink) +
  geom_segment(aes(x = 0, xend = loading, yend = label), linewidth = 0.4) +
  geom_point(size = 1.4) +
  facet_wrap(~ layer, scales = "free") +
  scale_color_manual(values = group_cols, name = "Highest in") +
  labs(x = "Loading on component 1", y = NULL,
       title = "Top features of component 1") +
  theme(axis.text.y = element_text(size = 5), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0))

fig3 <- (p3a + p3b + p3c + plot_layout(widths = c(1.5, 1, 1.1))) /
        (p3d + p3e + p3f + plot_layout(widths = c(1, 1, 1.5))) +
  plot_annotation(tag_levels = "a")
fig3

save_fig(fig3, "Figure3_diablo", height = 130)


# ---- Part 4: Figure 4, survival ----------------------------------------------

# Scale the factors exactly as in Step 11: mean 0 and sd 1 in training.
mu <- colMeans(Z_train)
s  <- apply(Z_train, 2, sd)
surv_table <- function(Z) {
  df <- cbind(meta[rownames(Z), ], scale(Z, center = mu, scale = s))
  df$years <- df$OS.time / 365.25
  df
}
df_train <- surv_table(Z_train)
df_test  <- surv_table(Z_test)

cox <- read.csv("results/survival_cox.csv")

# This helper draws one Kaplan-Meier panel with the number of patients at
# risk under it.
#   The patients are split into High and Low at the TRAINING median, for
#   training and for test (the same rule as in Step 11).
#   The hazard ratio printed in the panel is the one of the factor alone,
#   per one standard deviation, from the Cox table of Step 11.
km_panel <- function(df, f, set_name, title) {
  cut      <- median(df_train[[f]])
  df$half  <- factor(ifelse(df[[f]] > cut, "High", "Low"), levels = c("Low", "High"))
  fit      <- survfit(Surv(years, OS) ~ half, data = df)
  # One row per step of the curve, plus a starting row at time 0.
  curve <- data.frame(time = fit$time, surv = fit$surv,
                      lower = fit$lower, upper = fit$upper,
                      half = rep(c("Low", "High"), fit$strata))
  start <- data.frame(time = 0, surv = 1, lower = 1, upper = 1, half = c("Low", "High"))
  curve <- rbind(start, curve)
  curve$half <- factor(curve$half, levels = c("Low", "High"))

  # The p value of the log-rank test, and the hazard ratio from Step 11.
  p_lr <- 1 - pchisq(survdiff(Surv(years, OS) ~ half, data = df)$chisq, df = 1)
  hr   <- cox[cox$endpoint == "OS" & cox$set == tolower(set_name) &
              cox$model == "factor alone" & cox$factor == f, ]
  # Write a small p value as "2.3e-04" and a larger one as "0.014".
  p_text <- if (p_lr < 0.001) format(signif(p_lr, 2), scientific = TRUE) else sprintf("%.3f", p_lr)
  note <- sprintf("HR per SD %.2f (%.2f to %.2f)\nlog-rank p = %s",
                  hr$HR, hr$lower, hr$upper, p_text)

  cols <- c(Low = col_low, High = col_high)
  p_curve <- ggplot(curve, aes(time, surv, color = half, fill = half)) +
    # na.rm = TRUE: when a curve reaches 0 (the last patient of that half
    # died), the confidence interval of that last step cannot be computed
    # and is empty. Without na.rm, R prints "Removed 1 row" warnings.
    geom_step(aes(y = lower), linewidth = 0.15, alpha = 0.5, linetype = "dotted", na.rm = TRUE) +
    geom_step(aes(y = upper), linewidth = 0.15, alpha = 0.5, linetype = "dotted", na.rm = TRUE) +
    geom_step(linewidth = 0.6) +
    annotate("text", x = 0.2, y = 0.03, label = note, hjust = 0, vjust = 0,
             size = 1.9, lineheight = 0.95, family = "Arial") +
    scale_color_manual(values = cols, name = "Factor score") +
    scale_fill_manual(values = cols, name = "Factor score") +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "50", "100")) +
    coord_cartesian(xlim = c(0, 10)) +
    scale_x_continuous(breaks = seq(0, 10, 2)) +
    labs(x = NULL, y = "Alive (%)", title = title,
         subtitle = "Red: high factor score. Blue: low") +
    theme(legend.position = "none")

  # The number of patients still under observation every two years.
  times <- seq(0, 10, 2)
  risk  <- summary(fit, times = times, extend = TRUE)
  risk_df <- data.frame(time = risk$time, n = risk$n.risk,
                        half = factor(sub("half=", "", risk$strata), levels = c("High", "Low")))
  p_risk <- ggplot(risk_df, aes(time, half, label = n, color = half)) +
    geom_text(size = 1.9, family = "Arial") +
    scale_color_manual(values = cols, guide = "none") +
    coord_cartesian(xlim = c(0, 10)) +
    scale_x_continuous(breaks = seq(0, 10, 2)) +
    labs(x = "Years since diagnosis", y = NULL) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 5.5))

  # Curve on top, numbers under it. wrap_elements() makes the pair count
  # as ONE panel, so that it gets one letter.
  wrap_elements(full = p_curve / p_risk + plot_layout(heights = c(1, 0.24)))
}

p4a <- km_panel(df_train, "Factor1", "Train", "Factor 1 · training (86 deaths)")
p4b <- km_panel(df_test,  "Factor1", "Test",  "Factor 1 · test (37 deaths)")
p4c <- km_panel(df_train, "Factor6", "Train", "Factor 6 · training (86 deaths)")
p4d <- km_panel(df_test,  "Factor6", "Test",  "Factor 6 · test (37 deaths)")

# Panel e: a forest plot of all ten factors. One dot is one hazard ratio,
# the line is its 95% confidence interval. Left: the factor alone. Right:
# with age, grade and group in the model. A line that crosses the dashed
# line (hazard ratio 1) is not a clear result.
forest <- cox[cox$endpoint == "OS" & cox$model %in% c("factor alone", "+ age + grade + group"), ]
forest$factor <- factor(sub("Factor", "", forest$factor), levels = 10:1)
forest$model  <- factor(forest$model, levels = c("factor alone", "+ age + grade + group"),
                        labels = c("Factor alone", "With age, grade and group"))
forest$set    <- factor(forest$set, levels = c("train", "test"), labels = c("Training", "Test"))
# Highlight the two factors of this figure.
forest$main   <- forest$factor %in% c("1", "6")

p4e <- ggplot(forest, aes(HR, factor, shape = set, color = main)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, color = col_ink) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 0.35,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 1.3, stroke = 0.5, fill = "white",
             position = position_dodge(width = 0.6)) +
  facet_wrap(~ model) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4)) +
  scale_shape_manual(values = c(Training = 16, Test = 21), name = NULL) +
  scale_color_manual(values = c("TRUE" = col_ink, "FALSE" = col_grey), guide = "none") +
  labs(x = "Hazard ratio for death, per 1 SD of the factor (log scale)", y = "MOFA+ factor",
       title = "All ten factors and overall survival") +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

fig4 <- ((p4a + p4b) / (p4c + p4d) | p4e) +
  plot_layout(widths = c(1.9, 1.25)) +
  plot_annotation(tag_levels = "a")
fig4

save_fig(fig4, "Figure4_survival", height = 135)


# ---- Part 5: Figure 5, the biology behind the factors ------------------------

rna_vst <- readRDS("data/processed/rna_vst.rds")
met_m   <- readRDS("data/processed/met_m.rds")
train_id <- rownames(Z_train)

# Panel a: Hallmark gene sets against the four factors.
# One dot is one gene set in one factor. Color = direction and strength
# (NES), size = how sure the result is. Only results with padj below 0.05
# are drawn. We show the gene sets that are among the six strongest of at
# least one factor.
gsea <- read.csv("results/pathways_gsea_hallmark.csv")
gsea <- gsea[gsea$padj < 0.05, ]
show_sets <- unique(unlist(lapply(split(gsea, gsea$factor), function(x)
  head(x$pathway[order(-abs(x$NES))], 6))))
dots <- gsea[gsea$pathway %in% show_sets, ]
dots$factor  <- factor(sub("Factor", "Factor ", dots$factor),
                       levels = paste("Factor", c(1, 3, 6, 2)))
# Readable names: lower case, spaces. Sorted by their Factor 6 result.
pretty <- function(x) {
  x <- tolower(gsub("_", " ", x))
  x <- sub("^e2f", "E2F", x); x <- sub("^g2m", "G2M", x); x <- sub("^myc", "MYC", x)
  x <- sub("tnfa", "TNFα", x); x <- sub("nfkb", "NF-κB", x)
  x <- sub("il6 jak stat3", "IL6 JAK STAT3", x); x <- sub("il2 stat5", "IL2 STAT5", x)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}
dots$set <- pretty(dots$pathway)
ord <- tapply(dots$NES, dots$set, mean)
dots$set <- factor(dots$set, levels = names(sort(ord)))
# A very small padj would give a huge dot; cap the size at 1e-20.
dots$strength <- pmin(-log10(dots$padj), 20)

p5a <- ggplot(dots, aes(factor, set, fill = NES, size = strength)) +
  geom_point(shape = 21, color = "white", stroke = 0.3) +
  scale_fill_gradient2(low = col_low, mid = col_mid, high = col_high,
                       limits = c(-3.8, 3.8), name = "NES") +
  scale_size_continuous(range = c(1.2, 4.2), breaks = c(2, 10, 20),
                        labels = c("0.01", "1e-10", "1e-20 or less"), name = "Adjusted p",
                        guide = guide_legend(override.aes = list(fill = "grey45"))) +
  labs(x = NULL, y = NULL, title = "Hallmark gene sets (GSEA)",
       subtitle = "Blue: goes down with the factor. Red: goes up") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid.major = element_line(linewidth = 0.15, color = "#E5E8EB"))

# Panel b: Factor 3 along the genome.
# Every dot is a gene, placed at its position in the genome (chromosome 1
# on the left, 22 on the right). The y axis is the correlation of the gene
# with Factor 3. The dark line is a running average. If Factor 3 is the
# codeletion, the genes on 1p and 19q must dip below zero, and they do.
rna_se <- readRDS("data/processed/rna_matched.rds")
rr     <- SummarizedExperiment::rowRanges(rna_se)[rownames(rna_vst)]
genome <- data.frame(
  gene = rownames(rna_vst),
  chr  = as.character(GenomicRanges::seqnames(rr)),
  pos  = GenomicRanges::start(rr),
  cor  = as.vector(cor(t(rna_vst[, train_id]), Z_train[, "Factor3"])))
rm(rna_se, rr)
genome <- genome[genome$chr %in% paste0("chr", 1:22), ]
genome$chr_n <- as.integer(sub("chr", "", genome$chr))

# The centromere splits a chromosome into its short arm (p) and long arm
# (q). Positions in the genome version hg38, in bases.
centromere <- c(chr1 = 123.4e6, chr19 = 26.2e6)
genome$arm <- "Other"
genome$arm[genome$chr == "chr1"  & genome$pos < centromere["chr1"]]  <- "1p"
genome$arm[genome$chr == "chr19" & genome$pos > centromere["chr19"]] <- "19q"
genome$arm <- factor(genome$arm, levels = c("1p", "19q", "Other"))

# Put the chromosomes one after the other on one long x axis.
chr_len <- tapply(genome$pos, genome$chr_n, max)
offset  <- c(0, cumsum(as.numeric(chr_len))[-22])
genome$x <- genome$pos + offset[genome$chr_n]
genome   <- genome[order(genome$x), ]
# Running average over 101 genes, inside each chromosome.
genome$smooth <- ave(genome$cor, genome$chr_n, FUN = function(v)
  as.numeric(stats::filter(v, rep(1 / 101, 101), sides = 2)))
chr_mid <- offset + as.numeric(chr_len) / 2
arm_cols <- c("1p" = "#1B7837", "19q" = "#762A83", "Other" = "#C9D0D8")

p5b <- ggplot(genome, aes(x, cor)) +
  geom_vline(xintercept = offset[-1], linewidth = 0.15, color = "#E5E8EB") +
  geom_point(aes(color = arm), size = 0.15, alpha = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = col_ink) +
  geom_line(aes(y = smooth, group = chr_n), linewidth = 0.5, color = col_ink, na.rm = TRUE) +
  scale_color_manual(values = arm_cols, name = "Chromosome arm",
                     guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  scale_x_continuous(breaks = chr_mid[c(1:12, 14, 16, 19, 22)],
                     labels = c(1:12, 14, 16, 19, 22), expand = c(0.005, 0)) +
  labs(x = "Position in the genome (chromosome)", y = "Correlation with Factor 3",
       title = "Factor 3 is the 1p/19q codeletion, seen in the RNA",
       subtitle = "16,000 genes by genome position. Line: running average over 101 genes") +
  theme(legend.position = c(0.99, 0.02), legend.justification = c(1, 0),
        legend.direction = "horizontal")

# Panel c: Factor 6 against one well known cell division gene, MKI67.
# Pathologists stain tumors for this protein (the "Ki-67 index") to see
# how fast a tumor divides. If Factor 6 is cell division, the two must go
# together, in training and in test.
mki67_id <- gene_info$gene_id[gene_info$gene_name == "MKI67"]
scores$MKI67 <- rna_vst[mki67_id, scores$patient]
r_tr <- cor(scores$Factor6[scores$set == "Training"], scores$MKI67[scores$set == "Training"])
r_te <- cor(scores$Factor6[scores$set == "Test"],     scores$MKI67[scores$set == "Test"])

p5c <- ggplot(scores, aes(Factor6, MKI67, color = group, shape = set)) +
  geom_point(size = 0.8, stroke = 0.4, alpha = 0.85) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = 2, lineheight = 0.95,
           label = sprintf("r = %.2f (training)\nr = %.2f (test)", r_tr, r_te), family = "Arial") +
  scale_color_manual(values = group_cols, name = NULL) +
  scale_shape_manual(values = set_shapes, name = NULL) +
  labs(x = "MOFA+ Factor 6", y = "MKI67 expression (VST)",
       title = "Factor 6 follows cell division",
       subtitle = "A high score means less of the division marker MKI67") +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box = "vertical", legend.spacing.y = unit(0, "mm"))

# Panel d: the methylation side of Factor 1 (G-CIMP).
# For each patient we take the average beta value of the 500 CpGs with the
# largest Factor 1 weights. Beta is the share of methylated copies, from
# 0 to 1. IDH-mutant tumors should be high and IDH-wildtype tumors low.
w1    <- mofa$W$Methylation[, "Factor1"]
top1  <- names(sort(abs(w1), decreasing = TRUE))[1:500]
m_top <- met_m[top1, scores$patient]
scores$gcimp <- colMeans(2^m_top / (1 + 2^m_top))   # M-value back to beta

p5d <- ggplot(scores, aes(group, gcimp, color = group)) +
  geom_jitter(aes(shape = set), width = 0.22, size = 0.7, stroke = 0.4, alpha = 0.8) +
  geom_boxplot(outlier.shape = NA, fill = NA, width = 0.5, linewidth = 0.35, color = col_ink) +
  scale_color_manual(values = group_cols, guide = "none") +
  scale_shape_manual(values = set_shapes, guide = "none") +
  scale_x_discrete(labels = short) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = NULL, y = "Mean methylation (beta)\nof the top 500 Factor 1 CpGs",
       title = "Factor 1 is G-CIMP",
       subtitle = "IDH-mutant tumors carry more methylation")

# free() keeps the axis title of panel c close to its own axis (see Part 2).
fig5 <- (p5a + p5b + plot_layout(widths = c(1, 1.75))) /
        (free(p5c, type = "label", side = "l") + p5d + plot_layout(widths = c(1.3, 1))) +
  plot_layout(heights = c(1.25, 1)) +
  plot_annotation(tag_levels = "a")
fig5

save_fig(fig5, "Figure5_biology", height = 150)


# ---- Part 6: Figure 6, the networks ------------------------------------------

# The node and edge tables were made by scripts/11_network.R.
edges_a <- read.csv("results/network/diablo_edges.csv")
nodes_b <- read.csv("results/network/factor6_nodes.csv")
edges_b <- read.csv("results/network/factor6_edges.csv")

# This helper works out where to draw each node.
#   A "force-directed" layout treats every link as a spring: linked nodes
#   are pulled together, the others are pushed apart. Only closeness has a
#   meaning; the x and y positions themselves mean nothing.
#   set.seed() makes the picture the same on every run.
#
#   A network can fall into separate pieces (clusters with no link between
#   them). We lay out each piece on its own and put the pieces next to
#   each other, the biggest on the left. A piece gets room in line with
#   its number of nodes. This avoids large empty areas.
layout_net <- function(nodes, edges) {
  nodes <- nodes[nodes$degree > 0, ]
  g <- graph_from_data_frame(edges[, c("source", "target")], directed = FALSE, vertices = nodes)
  set.seed(2026)
  pieces <- components(g)
  order_by_size <- order(-pieces$csize)
  nodes$x <- NA
  nodes$y <- NA
  next_x <- 0
  for (k in order_by_size) {
    ids <- names(pieces$membership)[pieces$membership == k]
    sub <- induced_subgraph(g, ids)
    xy  <- layout_with_fr(sub, niter = 2000)
    # Center the piece and scale it: radius = square root of its size.
    xy  <- scale(xy, center = TRUE, scale = FALSE)
    radius <- sqrt(length(ids))
    xy  <- xy / max(abs(xy), 1e-9) * radius
    rows <- match(V(sub)$name, nodes$id)
    nodes$x[rows] <- xy[, 1] + next_x + radius
    nodes$y[rows] <- xy[, 2]
    next_x <- next_x + 2 * radius + 1.5
  }
  edges$x    <- nodes$x[match(edges$source, nodes$id)]
  edges$y    <- nodes$y[match(edges$source, nodes$id)]
  edges$xend <- nodes$x[match(edges$target, nodes$id)]
  edges$yend <- nodes$y[match(edges$target, nodes$id)]
  list(nodes = nodes, edges = edges)
}

# Panel a: Network A. Circles are genes, squares are CpGs. Color is the
# group in which the feature is highest. Only the biggest hubs are named.
net_a <- layout_net(nodes_a, edges_a)
net_a$nodes$show <- rank(-net_a$nodes$degree, ties.method = "first") <= 14 &
                    net_a$nodes$block == "RNA"

p6a <- ggplot() +
  geom_segment(data = net_a$edges, aes(x, y, xend = xend, yend = yend, linetype = sign),
               linewidth = 0.15, color = col_grey, alpha = 0.7) +
  geom_point(data = net_a$nodes, aes(x, y, fill = group_high, shape = block, size = degree),
             color = "white", stroke = 0.25) +
  geom_text_repel(data = net_a$nodes[net_a$nodes$show, ], aes(x, y, label = label),
                  size = 1.9, fontface = "italic", family = "Arial", max.overlaps = Inf,
                  min.segment.length = 0, segment.size = 0.2, bg.color = "white", bg.r = 0.12) +
  scale_fill_manual(values = group_cols, name = "Highest in",
                    guide = guide_legend(override.aes = list(shape = 21, size = 2.5))) +
  scale_shape_manual(values = c(RNA = 21, Methylation = 22),
                     labels = c(RNA = "Gene", Methylation = "CpG"), name = "Layer",
                     guide = guide_legend(override.aes = list(fill = "grey40", size = 2.5))) +
  scale_linetype_manual(values = c(negative = "solid", positive = "22"), name = "Correlation") +
  scale_size_continuous(range = c(0.7, 4), guide = "none") +
  coord_equal() +
  labs(title = "Genes and CpGs chosen by DIABLO",
       subtitle = "A line joins a gene and a CpG that change together. Two modules appear:\nthe IDH pattern (left) and the codeletion pattern (right)") +
  theme_void(base_size = 7, base_family = "Arial") +
  theme(plot.title = element_text(size = 7, face = "bold"),
        plot.subtitle = element_text(size = 6, color = "#566573"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 6),
        legend.key.size = unit(3, "mm"), legend.position = "bottom",
        legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
        plot.tag = element_text(size = 9, face = "bold"))

# Panel b: Network B. All nodes are genes. Color is the Factor 6 weight.
net_b <- layout_net(nodes_b, edges_b)
net_b$nodes$show <- rank(-net_b$nodes$degree, ties.method = "first") <= 10 |
                    net_b$nodes$weight > 0

p6b <- ggplot() +
  geom_segment(data = net_b$edges, aes(x, y, xend = xend, yend = yend),
               linewidth = 0.1, color = col_grey, alpha = 0.3) +
  geom_point(data = net_b$nodes, aes(x, y, fill = weight, size = degree),
             shape = 21, color = "white", stroke = 0.25) +
  geom_text_repel(data = net_b$nodes[net_b$nodes$show, ], aes(x, y, label = label),
                  size = 1.9, fontface = "italic", family = "Arial", max.overlaps = Inf,
                  min.segment.length = 0, segment.size = 0.2, bg.color = "white", bg.r = 0.12) +
  scale_fill_gradient2(low = col_low, mid = col_mid, high = col_high, name = "Factor 6 weight",
                       breaks = c(-0.4, 0, 0.4),
                       guide = guide_colorbar(barwidth = unit(22, "mm"), barheight = unit(2.5, "mm"))) +
  scale_size_continuous(range = c(0.7, 4), guide = "none") +
  coord_equal() +
  labs(title = "The genes of Factor 6 in the STRING protein network",
       subtitle = "A line joins two proteins that work together. The genes that go down with\nFactor 6 (blue) form one cell division machine: 694 links, 26 expected by chance") +
  theme_void(base_size = 7, base_family = "Arial") +
  theme(plot.title = element_text(size = 7, face = "bold"),
        plot.subtitle = element_text(size = 6, color = "#566573"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 6),
        legend.key.size = unit(3, "mm"), legend.position = "bottom",
        plot.tag = element_text(size = 9, face = "bold"))

fig6 <- p6a + p6b + plot_annotation(tag_levels = "a")
fig6

save_fig(fig6, "Figure6_networks", height = 70)


# ---- Part 7: Final check -----------------------------------------------------

# Twelve files: six figures, each as PDF and PNG. Every line should say TRUE.
files <- file.path("results/figures/main",
                   paste0(rep(c("Figure1_patient_flow", "Figure2_mofa", "Figure3_diablo", "Figure4_survival",
                                "Figure5_biology", "Figure6_networks"), each = 2),
                          c(".pdf", ".png")))
data.frame(file = files, exists = file.exists(files))
