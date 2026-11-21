# =============================================================================
# Add-on: Network view with Cytoscape
# =============================================================================
# What this script does:
#   Turns two results into networks. A network is a picture made of
#     nodes  the things (here: genes and CpGs), drawn as dots
#     edges  the links between two things, drawn as lines
#
#   Network A: the DIABLO features (Step 9).
#     Nodes are the 75 genes and 100 CpGs that DIABLO chose.
#     An edge joins a gene and a CpG that go up and down together across
#     the patients. This network crosses the two layers, which is the
#     point of a multi-omics project.
#
#   Network B: the genes of MOFA+ Factor 6 (Steps 8, 11 and 12).
#     Nodes are the 80 genes with the largest Factor 6 weights.
#     An edge joins two genes whose proteins are known to work together.
#     The edges come from STRING, a public database of protein links.
#     Network A is built from OUR data. Network B asks an OUTSIDE source:
#     do these genes belong together?
#
# The script works in two stages:
#   Parts 1 to 5 need only R. They build the node and edge tables, save
#   them as files, and draw a simple picture of each network.
#   Part 6 sends both networks to Cytoscape, styles them there, and saves
#   images and a Cytoscape session file. It needs Cytoscape to be open.
#
# What you need before running:
#   - scripts/06_split_features.R, 07_mofa.R and 08_diablo.R finished
#   - internet (Part 4 asks the STRING database)
#   - for Part 6: Cytoscape open on this computer.
#     Start it from a terminal with:   ~/cytoscape-unix-3.10.5/start_cytoscape.sh
#     and wait until its window is fully loaded (about 30 seconds).
#
# What you get after running:
#   results/network/diablo_nodes.csv      Network A, one row per feature
#   results/network/diablo_edges.csv      Network A, one row per link
#   results/network/factor6_nodes.csv     Network B, one row per gene
#   results/network/factor6_edges.csv     Network B, one row per link
#   results/network/network_summary.csv   size of both networks
#   results/figures/working/network_diablo.png    simple picture of Network A (from R)
#   results/figures/working/network_factor6.png   simple picture of Network B (from R)
#   Only if Cytoscape is open (Part 6):
#   results/figures/working/cytoscape_diablo.png    Network A, drawn by Cytoscape
#   results/figures/working/cytoscape_factor6.png   Network B, drawn by Cytoscape
#   results/network/lgg_networks.cys        Cytoscape session with both
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   Parts 1 to 5 take a few seconds. Part 6 takes about one minute.
# =============================================================================

# Load the shared settings first.
source("scripts/00_config.R")

library(igraph)    # network math and layouts
library(ggplot2)   # plots
library(ggrepel)   # labels that do not overlap

# A folder for the network files.
dir.create("results/network", showWarnings = FALSE)

# The colors of the three groups. The same colors are used in every figure
# of this project (see scripts/12_figures.R).
group_cols <- c("IDHmut-codel"     = "#3B6FB6",
                "IDHmut-non-codel" = "#E0A030",
                "IDHwt"            = "#B8323C")


# ---- Part 1: Read the data ---------------------------------------------------

split      <- readRDS("data/processed/split.rds")
meta       <- readRDS("data/processed/meta.rds")
mofa       <- readRDS("data/processed/mofa_factors.rds")
gene_info  <- readRDS("data/processed/rna_gene_info.rds")
probe_info <- readRDS("data/processed/met_probe_info.rds")
selected   <- read.csv("results/diablo_selected_features.csv")

# The scaled training data: features in rows, patients in columns.
rna_train <- split$train$RNA
met_train <- split$train$Methylation
grp_train <- meta[colnames(rna_train), "group"]

# Check: expect 100 CpG rows and 75 gene rows in the DIABLO table.
table(selected$block)


# ---- Part 2: Network A, the nodes --------------------------------------------

# One row per feature. If a feature was chosen on both components, we keep
# the row of the component where its loading is larger.
selected <- selected[order(-abs(selected$loading)), ]
nodes_a  <- selected[!duplicated(selected$feature), ]

# Check: expect 75 genes and 100 CpGs.
table(nodes_a$block)

# In which group is each feature highest? We take the mean of the feature
# in each group (training patients) and keep the group with the largest
# mean. This gives the node its color.
group_high <- function(mat, ids) {
  means <- sapply(levels(grp_train), function(g) rowMeans(mat[ids, grp_train == g, drop = FALSE]))
  colnames(means)[max.col(means)]
}
is_rna <- nodes_a$block == "RNA"
nodes_a$group_high <- NA
nodes_a$group_high[is_rna]  <- group_high(rna_train, nodes_a$feature[is_rna])
nodes_a$group_high[!is_rna] <- group_high(met_train, nodes_a$feature[!is_rna])

# The label shown on the node: the gene name for a gene, the CpG ID for a
# CpG. "near_gene" is the gene a CpG sits in or next to (can be empty).
nodes_a$label     <- ifelse(is_rna, nodes_a$gene, nodes_a$feature)
nodes_a$near_gene <- ifelse(is_rna, NA, nodes_a$gene)

# The chromosome of each feature.
rna_se   <- readRDS("data/processed/rna_matched.rds")
gene_chr <- as.character(SummarizedExperiment::seqnames(SummarizedExperiment::rowRanges(rna_se)))
names(gene_chr) <- rownames(rna_se)
rm(rna_se)
nodes_a$chr <- ifelse(is_rna, gene_chr[nodes_a$feature],
                      probe_info$chr[match(nodes_a$feature, probe_info$probe)])

# The MOFA+ weight of the same feature on the matching factor
# (Factor 1 for component 1, Factor 3 for component 2; see Step 10).
nodes_a$mofa_weight <- NA
for (i in seq_len(nrow(nodes_a))) {
  w <- mofa$W[[nodes_a$block[i]]]
  k <- ifelse(nodes_a$component[i] == 1, "Factor1", "Factor3")
  nodes_a$mofa_weight[i] <- round(w[nodes_a$feature[i], k], 3)
}

nodes_a <- data.frame(id = nodes_a$feature,
                      nodes_a[, c("label", "block", "component", "loading",
                                  "group_high", "chr", "near_gene", "mofa_weight")])
head(nodes_a)


# ---- Part 3: Network A, the edges --------------------------------------------

# The correlation of every chosen gene with every chosen CpG, across the
# 356 training patients. Rows are genes, columns are CpGs.
genes_a <- nodes_a$id[nodes_a$block == "RNA"]
cpgs_a  <- nodes_a$id[nodes_a$block == "Methylation"]
R <- cor(t(rna_train[genes_a, ]), t(met_train[cpgs_a, ]))

# Check: 75 x 100, and how strong the links are.
dim(R)
summary(as.vector(abs(R)))

# Which links do we draw?
#   There are 7,500 gene-CpG pairs and most of them are strongly correlated,
#   because these features were all chosen to follow the groups. Drawing
#   them all gives a black ball (the circos plot of Step 9 shows this).
#
#   So we use two rules. A link is drawn if
#     1) its correlation is 0.6 or more (plus or minus), AND
#     2) it is one of the 3 strongest links of its gene, or one of the
#        3 strongest links of its CpG.
#   Rule 2 keeps the picture readable and makes sure that every feature
#   can show its best partners, not only the features of the strongest
#   pattern.
min_cor <- 0.6
top_k   <- 3

# rank 1 = the strongest link of that gene (row) or of that CpG (column).
rank_in_gene <- t(apply(-abs(R), 1, rank, ties.method = "first"))
rank_in_cpg  <- apply(-abs(R), 2, rank, ties.method = "first")
keep <- abs(R) >= min_cor & (rank_in_gene <= top_k | rank_in_cpg <= top_k)

idx <- which(keep, arr.ind = TRUE)
edges_a <- data.frame(
  source      = rownames(R)[idx[, "row"]],
  target      = colnames(R)[idx[, "col"]],
  interaction = "correlation",
  cor         = round(R[idx], 3),
  abs_cor     = round(abs(R[idx]), 3),
  sign        = ifelse(R[idx] > 0, "positive", "negative")
)
edges_a$source_label <- nodes_a$label[match(edges_a$source, nodes_a$id)]

# Check: the number of links and their sign.
# Expect 383 links: 311 negative and 72 positive. Negative means: where the
# CpG is more methylated, the gene is less active.
nrow(edges_a)
table(edges_a$sign)

# Does any CpG sit in or next to a gene that DIABLO also chose?
# Such a pair would be a direct "this CpG may switch off this gene" link.
# Expect 0. So the links in this network are NOT local switches. The genes
# and CpGs move together because both follow the same thing, the IDH and
# codel status of the tumor. This must be said in the report.
near <- strsplit(ifelse(is.na(nodes_a$near_gene), "", nodes_a$near_gene), ";")
sum(sapply(near, function(x) any(x %in% nodes_a$label[nodes_a$block == "RNA"])))

# The number of links of each node ("degree"). A node with many links is
# called a hub.
deg <- table(c(edges_a$source, edges_a$target))
nodes_a$degree <- as.vector(deg[nodes_a$id])
nodes_a$degree[is.na(nodes_a$degree)] <- 0

# The ten biggest hubs. Expect AQP5 (50 links), RAB34 and TRIM67 on top.
head(nodes_a[order(-nodes_a$degree), c("label", "block", "component", "group_high", "degree")], 10)

# Features with no link at all are left out of the picture, but stay in
# the table. Expect 26.
sum(nodes_a$degree == 0)


# ---- Part 4: Network B, Factor 6 genes and the STRING database ---------------

# The 80 genes with the largest Factor 6 weights (plus or minus).
w6    <- mofa$W$RNA[, "Factor6"]
top6  <- names(sort(abs(w6), decreasing = TRUE))[1:80]
nodes_b <- data.frame(
  id        = gene_info$gene_name[match(top6, gene_info$gene_id)],
  ensembl   = top6,
  weight    = round(w6[top6], 3),
  # A negative weight means: the gene is LOW when the factor score is high.
  direction = ifelse(w6[top6] < 0, "down with Factor 6", "up with Factor 6")
)
rownames(nodes_b) <- NULL
nodes_b$label <- nodes_b$id

# Check: expect 50 genes that go down and 30 that go up.
table(nodes_b$direction)

# Ask STRING which of these 80 proteins are linked.
#   We send only the 80 gene names. STRING sends back a table of pairs
#   with a score from 0 to 1 that says how sure the link is.
#   required_score=700 keeps links with a score of 0.7 or more, which
#   STRING calls "high confidence".
#   species=9606 is the code for human.
string_url <- paste0(
  "https://string-db.org/api/tsv/network?identifiers=",
  paste(nodes_b$id, collapse = "%0d"),
  "&species=9606&required_score=700&caller_identity=r_script")
string <- read.delim(string_url)

# STRING sometimes uses another name for a gene. We keep the links where
# both names are in our list.
string <- string[string$preferredName_A %in% nodes_b$id &
                 string$preferredName_B %in% nodes_b$id, ]

edges_b <- unique(data.frame(
  source      = string$preferredName_A,
  target      = string$preferredName_B,
  interaction = "string",
  score       = string$score
))

# Check: expect about 690 links between about 55 genes.
nrow(edges_b)
length(unique(c(edges_b$source, edges_b$target)))

deg_b <- table(c(edges_b$source, edges_b$target))
nodes_b$degree <- as.vector(deg_b[nodes_b$id])
nodes_b$degree[is.na(nodes_b$degree)] <- 0

# How many of the "down" genes and of the "up" genes are in the network?
# Expect 47 of the 50 "down" genes to be linked, but only 9 of the 30 "up"
# genes. In words: the genes that go down with Factor 6 form one tight
# machine.
# Look at the names: CDK1, CDC20, AURKB, BUB1, TOP2A ... These are the
# genes that run cell division. This agrees with the GSEA of Step 12, and
# it comes from a different source.
table(direction = nodes_b$direction, in_network = nodes_b$degree > 0)
head(nodes_b[order(-nodes_b$degree), c("id", "weight", "degree")], 12)

# How surprising is this? In a random set of 80 genes, STRING finds only
# a handful of links. We ask STRING for its own test (the "PPI enrichment"
# p value: more links than expected for a set of this size?).
ppi <- read.delim(paste0(
  "https://string-db.org/api/tsv/ppi_enrichment?identifiers=",
  paste(nodes_b$id, collapse = "%0d"),
  "&species=9606&required_score=700&caller_identity=r_script"))

# number_of_edges = links found, expected_number_of_edges = links expected
# by chance, p_value = how unlikely that difference is.
# Expect 694 links found against 26 expected.
ppi[, c("number_of_nodes", "number_of_edges", "expected_number_of_edges", "p_value")]


# ---- Part 5: Save the tables and draw a simple picture -----------------------

write.csv(nodes_a, "results/network/diablo_nodes.csv",  row.names = FALSE)
write.csv(edges_a, "results/network/diablo_edges.csv",  row.names = FALSE)
write.csv(nodes_b, "results/network/factor6_nodes.csv", row.names = FALSE)
write.csv(edges_b, "results/network/factor6_edges.csv", row.names = FALSE)

network_summary <- data.frame(
  network = c("A: DIABLO genes and CpGs", "B: Factor 6 genes (STRING)"),
  nodes_total     = c(nrow(nodes_a), nrow(nodes_b)),
  nodes_with_link = c(sum(nodes_a$degree > 0), sum(nodes_b$degree > 0)),
  links           = c(nrow(edges_a), nrow(edges_b)),
  rule = c(paste0("|correlation| >= ", min_cor, " and among the ", top_k,
                  " strongest links of the gene or of the CpG"),
           paste0("STRING score >= 0.7; ", ppi$number_of_edges, " links found, ",
                  ppi$expected_number_of_edges, " expected by chance"))
)
write.csv(network_summary, "results/network/network_summary.csv", row.names = FALSE)
network_summary

# A simple picture of each network, drawn in R. It is here so that the
# result can be seen without Cytoscape. The polished versions are made in
# Part 6 (Cytoscape) and in scripts/12_figures.R.
#
# How a network is laid out: a "force-directed" layout treats every link
# as a spring. Linked nodes are pulled together, the others are pushed
# apart. So nodes that sit close together are closely linked. The x and y
# positions themselves mean nothing.
set.seed(2026)
g_a   <- graph_from_data_frame(edges_a[, c("source", "target")], directed = FALSE,
                               vertices = nodes_a[nodes_a$degree > 0, ])
lay_a <- layout_with_fr(g_a)
pos_a <- data.frame(id = V(g_a)$name, x = lay_a[, 1], y = lay_a[, 2])
pos_a <- merge(pos_a, nodes_a, by = "id")
seg_a <- data.frame(edges_a,
                    x    = pos_a$x[match(edges_a$source, pos_a$id)],
                    y    = pos_a$y[match(edges_a$source, pos_a$id)],
                    xend = pos_a$x[match(edges_a$target, pos_a$id)],
                    yend = pos_a$y[match(edges_a$target, pos_a$id)])

# Circles are genes, squares are CpGs. The fill color is the group in which
# the feature is highest. Only the 25 biggest hubs get a name.
# Expect two separate clusters: a large one around AQP5 and RAB34 (the
# IDH pattern, component 1) and a smaller one around TRIM67 (the codel
# pattern, component 2).
pos_a$show_label <- rank(-pos_a$degree, ties.method = "first") <= 25

p_a <- ggplot() +
  geom_segment(data = seg_a, aes(x, y, xend = xend, yend = yend, color = sign),
               linewidth = 0.3, alpha = 0.6) +
  geom_point(data = pos_a, aes(x, y, fill = group_high, shape = block, size = degree),
             color = "white", stroke = 0.4) +
  geom_text_repel(data = pos_a[pos_a$show_label, ], aes(x, y, label = label),
                  size = 2.6, max.overlaps = Inf, min.segment.length = 0) +
  scale_color_manual(values = c(positive = "#C0504D", negative = "#8A97A8"),
                     name = "Link") +
  scale_fill_manual(values = group_cols, name = "Highest in") +
  scale_shape_manual(values = c(RNA = 21, Methylation = 22),
                     labels = c(RNA = "Gene", Methylation = "CpG"), name = "Layer") +
  scale_size_continuous(range = c(1.5, 6), name = "Number of links") +
  guides(fill  = guide_legend(override.aes = list(shape = 21, size = 4)),
         shape = guide_legend(override.aes = list(fill = "grey40", size = 4)),
         size  = guide_legend(override.aes = list(fill = "grey40", shape = 21))) +
  labs(title = "Network A: genes and CpGs chosen by DIABLO",
       subtitle = "A line joins a gene and a CpG that change together across the training patients") +
  theme_void() +
  theme(plot.title = element_text(face = "bold"))
p_a

ggsave("results/figures/working/network_diablo.png", p_a, width = 9, height = 7, dpi = 300, bg = "white")

# Network B, drawn the same way.
# Expect one dense ball of blue genes (cell division; they go down with
# Factor 6) and a small separate group of red genes (GRIA2, GRID2, CACNG2,
# NRXN1: genes of nerve cell signaling; they go up with Factor 6).
set.seed(2026)
g_b   <- graph_from_data_frame(edges_b[, c("source", "target")], directed = FALSE,
                               vertices = nodes_b[nodes_b$degree > 0, ])
lay_b <- layout_with_fr(g_b)
pos_b <- data.frame(id = V(g_b)$name, x = lay_b[, 1], y = lay_b[, 2])
pos_b <- merge(pos_b, nodes_b, by = "id")
seg_b <- data.frame(edges_b,
                    x    = pos_b$x[match(edges_b$source, pos_b$id)],
                    y    = pos_b$y[match(edges_b$source, pos_b$id)],
                    xend = pos_b$x[match(edges_b$target, pos_b$id)],
                    yend = pos_b$y[match(edges_b$target, pos_b$id)])

p_b <- ggplot() +
  geom_segment(data = seg_b, aes(x, y, xend = xend, yend = yend),
               linewidth = 0.2, alpha = 0.25, color = "#8A97A8") +
  geom_point(data = pos_b, aes(x, y, fill = weight, size = degree),
             shape = 21, color = "white", stroke = 0.4) +
  geom_text_repel(data = pos_b, aes(x, y, label = label),
                  size = 2.4, max.overlaps = Inf, min.segment.length = 0) +
  scale_fill_gradient2(low = "#2166ac", mid = "grey92", high = "#b2182b",
                       name = "Factor 6 weight") +
  scale_size_continuous(range = c(1.5, 6), name = "Number of links") +
  guides(size = guide_legend(override.aes = list(fill = "grey40"))) +
  labs(title = "Network B: the genes of MOFA+ Factor 6",
       subtitle = "A line joins two genes whose proteins work together (STRING, score 0.7 or more)") +
  theme_void() +
  theme(plot.title = element_text(face = "bold"))
p_b

ggsave("results/figures/working/network_factor6.png", p_b, width = 9, height = 7, dpi = 300, bg = "white")


# ---- Part 6: Send both networks to Cytoscape ---------------------------------

# Cytoscape is a program for looking at networks. In it you can drag
# nodes, zoom, search for a gene, and try other layouts. The RCy3 package
# lets R talk to Cytoscape, so that every step is written down here and
# can be repeated.
#
# Before running this part: start Cytoscape and wait until its window is
# fully loaded. In a terminal:   ~/cytoscape-unix-3.10.5/start_cytoscape.sh
library(RCy3)

# Check: is Cytoscape open? This must say "You are connected to Cytoscape!".
#
# If it says: Error ... object 'res' not found
#   then R could not reach Cytoscape. Cytoscape is not open, or it is still
#   loading. Start it (see above), wait until its main window with the
#   menu bar is on the screen, wait 20 seconds more, and run this line
#   again. Do not go on before it works.
cytoscapePing()

# --- Network A ---
# RCy3 wants a node table with a column "id" and an edge table with the
# columns "source", "target" and "interaction". We made them that way.
# We send only the nodes that have at least one link.
# The function gives back the ID number of the new network. We keep it,
# so that later lines can say exactly which network they mean.
net_a <- createNetworkFromDataFrames(
  nodes      = nodes_a[nodes_a$degree > 0, ],
  edges      = edges_a,
  title      = "A: DIABLO genes and CpGs",
  collection = "TCGA-LGG multi-omics")

# A "visual style" tells Cytoscape how to turn table columns into looks.
#   'd' = discrete: one look per category
#   'c' = continuous: a number is turned into a size or a width
#   'p' = passthrough: the value itself is shown (used for labels)
style_a <- "LGG DIABLO"
createVisualStyle(
  style_a,
  defaults = list(NODE_BORDER_PAINT = "#FFFFFF", NODE_BORDER_WIDTH = 1.5,
                  NODE_LABEL_FONT_SIZE = 9, NODE_LABEL_COLOR = "#1C2833",
                  EDGE_TRANSPARENCY = 140,
                  NETWORK_BACKGROUND_PAINT = "#FFFFFF"),
  mappings = list(
    mapVisualProperty("node label", "label", "p"),
    # color = the group in which the feature is highest
    mapVisualProperty("node fill color", "group_high", "d",
                      names(group_cols), unname(group_cols)),
    # shape = the layer: circle for a gene, square for a CpG
    mapVisualProperty("node shape", "block", "d",
                      c("RNA", "Methylation"), c("ELLIPSE", "ROUND_RECTANGLE")),
    # size = the number of links
    mapVisualProperty("node size", "degree", "c",
                      c(1, max(nodes_a$degree)), c(18, 45)),
    # line color = the sign of the correlation
    mapVisualProperty("edge stroke unselected paint", "sign", "d",
                      c("positive", "negative"), c("#C0504D", "#8A97A8")),
    # line width = the strength of the correlation
    mapVisualProperty("edge width", "abs_cor", "c", c(min_cor, 1), c(0.5, 4))))
setVisualStyle(style_a, network = net_a)

# Lay the network out, fit it to the window, and save a picture.
#   defaultSpringLength makes the springs longer, so that the nodes get
#   more room and do not sit on top of each other.
#   Sys.sleep(3) waits 3 seconds. Cytoscape draws in the background; if we
#   ask for the picture too early, we get a half-finished one.
#   exportImage() needs the full path of the file.
layoutNetwork("force-directed defaultSpringLength=140 defaultNodeMass=5", network = net_a)
fitContent(network = net_a)
Sys.sleep(3)
exportImage(file.path(getwd(), "results/figures/working/cytoscape_diablo.png"),
            type = "PNG", zoom = 200, network = net_a, overwriteFile = TRUE)
Sys.sleep(3)

# --- Network B ---
net_b <- createNetworkFromDataFrames(
  nodes      = nodes_b[nodes_b$degree > 0, ],
  edges      = edges_b,
  title      = "B: Factor 6 genes (STRING)",
  collection = "TCGA-LGG multi-omics")

style_b <- "LGG Factor 6"
max_w   <- max(abs(nodes_b$weight))
createVisualStyle(
  style_b,
  defaults = list(NODE_SHAPE = "ELLIPSE", NODE_BORDER_PAINT = "#FFFFFF",
                  NODE_BORDER_WIDTH = 1.5, NODE_LABEL_FONT_SIZE = 9,
                  NODE_LABEL_COLOR = "#1C2833",
                  EDGE_STROKE_UNSELECTED_PAINT = "#8A97A8", EDGE_TRANSPARENCY = 90,
                  NETWORK_BACKGROUND_PAINT = "#FFFFFF"),
  mappings = list(
    mapVisualProperty("node label", "label", "p"),
    # color = the Factor 6 weight: blue goes down with the factor, red up
    mapVisualProperty("node fill color", "weight", "c",
                      c(-max_w, 0, max_w), c("#2166AC", "#EDEDED", "#B2182B")),
    mapVisualProperty("node size", "degree", "c",
                      c(1, max(nodes_b$degree)), c(18, 45)),
    # line width = how sure STRING is about the link
    mapVisualProperty("edge width", "score", "c", c(0.7, 1), c(0.5, 3))))
setVisualStyle(style_b, network = net_b)

layoutNetwork("force-directed defaultSpringLength=140 defaultNodeMass=5", network = net_b)
fitContent(network = net_b)
Sys.sleep(3)
exportImage(file.path(getwd(), "results/figures/working/cytoscape_factor6.png"),
            type = "PNG", zoom = 200, network = net_b, overwriteFile = TRUE)
Sys.sleep(3)

# Save everything as one Cytoscape session. Open this file in Cytoscape
# later (File > Open Session) to get both networks back with their styles.
saveSession(file.path(getwd(), "results/network/lgg_networks.cys"))


# ---- Part 7: Final check -----------------------------------------------------

# The first seven files come from Parts 1 to 5. The last three need
# Part 6 (Cytoscape). Every line should say TRUE.
files <- c("results/network/diablo_nodes.csv",
           "results/network/diablo_edges.csv",
           "results/network/factor6_nodes.csv",
           "results/network/factor6_edges.csv",
           "results/network/network_summary.csv",
           "results/figures/working/network_diablo.png",
           "results/figures/working/network_factor6.png",
           "results/figures/working/cytoscape_diablo.png",
           "results/figures/working/cytoscape_factor6.png",
           "results/network/lgg_networks.cys")
data.frame(file = files, exists = file.exists(files))
