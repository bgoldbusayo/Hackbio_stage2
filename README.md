# Hackbio_stage2
############################################################
# R SCRIPT
# Gene Expression Analysis + Breast Cancer Data Exploration
############################################################

## ===========================
## Load Required Libraries
## ===========================

library(ggplot2)
library(pheatmap)
library(dplyr)
library(tidyr)
library(readr)

############################################################
# PART 1 — GENE EXPRESSION ANALYSIS
############################################################

## ASSUMPTIONS:
# normalized_counts = dataframe or matrix
#   rows = genes
#   columns = samples
#
# sample_metadata = dataframe with:
#   sample_id, group (HBR or UHR)
#
# deg_results = dataframe with:
#   gene, log2FoldChange, padj, chromosome

## Example loading (edit paths as needed):

# normalized_counts <- read.csv("normalized_counts.csv", row.names=1)
# sample_metadata <- read.csv("sample_metadata.csv")
# deg_results <- read.csv("deg_results.csv")


############################################################
# a. HEATMAP — Top Differentially Expressed Genes
############################################################

# Select top DE genes by adjusted p-value
top_genes <- deg_results %>%
  arrange(padj) %>%
  filter(!is.na(padj)) %>%
  slice(1:50) %>%        # choose top 50 genes
  pull(gene)

# Subset normalized counts
heatmap_data <- normalized_counts[top_genes, ]

# Create annotation for columns (samples)
annotation_col <- data.frame(
  Group = sample_metadata$group
)
rownames(annotation_col) <- sample_metadata$sample_id

# Plot clustered heatmap
pheatmap(
  heatmap_data,
  annotation_col = annotation_col,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("white","blue"))(100),
  scale = "row",
  show_rownames = TRUE,
  show_colnames = TRUE
)


############################################################
# b. VOLCANO PLOT
############################################################

# Add significance categories
deg_results <- deg_results %>%
  mutate(
    significance = case_when(
      padj < 0.05 & log2FoldChange > 1  ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    negLog10Padj = -log10(padj)
  )

# Volcano plot
ggplot(deg_results, aes(x = log2FoldChange, y = negLog10Padj, color = significance)) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = c(
    "Upregulated" = "green",
    "Downregulated" = "orange",
    "Not significant" = "grey"
  )) +
  geom_vline(xintercept = c(-1,1), linetype = "dashed") +
  theme_minimal() +
  labs(
    title = "Volcano Plot",
    x = "log2 Fold Change",
    y = "-log10 Adjusted P-value"
  )


############################################################
# PART 2 — BREAST CANCER DATA EXPLORATION
############################################################

## ASSUMPTION:
# breast_data = Breast Cancer Wisconsin dataset
# Contains:
# diagnosis (M/B)
# radius_mean, texture_mean, perimeter_mean,
# area_mean, smoothness_mean, compactness


############################################################
# HACKBIO STAGE 2 — FIGURE 2 REPRODUCTION (PANELS a–g)
############################################################

############################################################
# Task 0 — Orientation & Data Hygiene
############################################################

# Install packages (run once)
install.packages(c("readxl","ggplot2","pheatmap","igraph","patchwork"))

library(readxl)
library(ggplot2)
library(pheatmap)
library(igraph)
library(dplyr)
library(patchwork)

# Data source
file_url <- "https://github.com/HackBio-Internship/2025_project_collection/raw/refs/heads/main/hb_stage_2.xlsx"

# Download temporarily
temp_file <- tempfile(fileext = ".xlsx")
download.file(file_url, temp_file, mode = "wb")

# List sheets to confirm mapping to panels
excel_sheets(temp_file)

############################################################
# Helpers
############################################################

transparent_color <- function(color, percent = 50, name = NULL) {
  rgb.val <- col2rgb(color)
  rgb(rgb.val[1], rgb.val[2], rgb.val[3],
      max = 255,
      alpha = (100 - percent) * 255 / 100,
      names = name)
}

hb_pal <- c("#4e79a7","#8cd17d","#e15759","#fabfd2","#a0cbe8",
            "#59a14f","#b07aa1","#ff9d9a","#f28e2b","#f1ce63")

############################################################
# Task 1 — Panel 2a (Cell-type ratio distributions)
############################################################

df_a <- read_excel(temp_file, sheet = "a")

p2a <- ggplot(df_a, aes(x = cell_type, y = new_ratio, fill = cell_type)) +
  geom_boxplot(outlier.shape = 16) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = hb_pal) +
  labs(title = "2a: Cell-type ratio distributions")

# CONCEPTUAL CHECK:
# Boxplots allow comparison of distribution shape, spread, and outliers
# across immune cell types — important for identifying variability.

############################################################
# Task 2 — Panel 2b (Half-life vs alpha-life scatter)
############################################################

df_b <- read_excel(temp_file, sheet = "b")

df_b <- df_b %>%
  mutate(log_half = log2(half_life),
         log_alpha = log2(alpha),
         regime = case_when(
           log_half > 0 & log_alpha > 0 ~ "High-High",
           log_half < 0 & log_alpha > 0 ~ "LowHalf-HighAlpha",
           log_half < 0 & log_alpha < 0 ~ "Low-Low",
           TRUE ~ "HighHalf-LowAlpha"
         ))

p2b <- ggplot(df_b, aes(log_half, log_alpha, color = regime)) +
  geom_point() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_text(data = subset(df_b, gene %in% c("Camp","Ccr2")),
            aes(label = gene), vjust = -1) +
  theme_bw() +
  labs(title="2b: Kinetic regimes")

# CONCEPTUAL CHECK:
# WHY log2?
# Gene kinetic parameters span orders of magnitude.
# Log2 stabilizes variance and makes symmetric fold-change interpretation.
#
# FOUR QUADRANTS:
# High-High = stable & strongly regulated transcripts
# Low-Low = transient/weak response
# HighHalf-LowAlpha = stable but slow induction
# LowHalf-HighAlpha = rapid but unstable response

############################################################
# Task 3 — Panel 2c (Temporal heatmap)
############################################################

df_c <- read_excel(temp_file, sheet = "c")

mat_c <- as.matrix(df_c[,-1])
rownames(mat_c) <- df_c[[1]]

# Create annotation (assuming column naming contains metadata)
annotation_col <- data.frame(
  CellType = sub("_.*","",colnames(mat_c)),
  Time = sub(".*_","",colnames(mat_c))
)
rownames(annotation_col) <- colnames(mat_c)

pheatmap_c <- pheatmap(mat_c,
                       cluster_rows = TRUE,
                       cluster_cols = FALSE,
                       annotation_col = annotation_col,
                       main="2c Heatmap")

# CONCEPTUAL CHECK:
# Cluster genes to detect co-expression modules.
# Do NOT cluster time because time has biological ordering.

############################################################
# Task 4 — Panel 2d (Pathway enrichment heatmap)
############################################################

df_d <- read_excel(temp_file, sheet = "d_1")

mat_d <- as.matrix(df_d[,-1])
rownames(mat_d) <- df_d[[1]]

pheatmap_d <- pheatmap(mat_d,
                       cluster_rows = FALSE,
                       cluster_cols = FALSE,
                       color = colorRampPalette(c("blue","white","red"))(100),
                       main="2d Pathway Heatmap")

# CONCEPTUAL CHECK:
# No clustering — pathways already biologically organized.
# Diverging palette shows directionality (activation vs suppression).

############################################################
# Task 5 — Panel 2e (Bubble plot)
############################################################

df_e <- read_excel(temp_file, sheet = "e")

p2e <- ggplot(df_e,
              aes(x=half_life,y=alpha,color=stage,size=count)) +
  geom_point(alpha=0.7) +
  scale_color_manual(values=hb_pal) +
  theme_bw() +
  labs(title="2e Kinetic bubble plot")

############################################################
# Task 6 — Panel 2f (Stacked proportions)
############################################################

df_f <- read_excel(temp_file, sheet = "f")

df_f2 <- df_f %>% filter(time %in% c("s00h","s72h"))

p2f <- ggplot(df_f2,
              aes(x=time,y=proportion,fill=cell_type)) +
  geom_bar(stat="identity") +
  ylim(0,0.3) +
  theme_bw() +
  labs(title="2f Cell proportion changes")

# CONCEPTUAL CHECK:
# Stacked bars emphasize composition changes within total population.
# Side-by-side would obscure proportional structure.

############################################################
# Task 7 — Panel 2g (Directed interaction network)
############################################################

df_g <- read_excel(temp_file, sheet = "g")

adj <- as.matrix(df_g[,-1])
rownames(adj) <- df_g[[1]]

g <- graph_from_adjacency_matrix(adj,
                                 mode="directed",
                                 weighted=TRUE)

g <- delete_edges(g, E(g)[weight==0])

plot(g,
     edge.arrow.size = E(g)$weight,
     layout = layout_with_fr(g))

# CONCEPTUAL CHECK:
# Directed edges capture sender → receiver signaling.
# Edge weight represents interaction strength or signaling intensity.

############################################################
# Task 8 — Final Assembly
############################################################

final_fig <- (p2a | p2b) /
             (p2e | p2f)

ggsave("Figure2_reproduction.png",
       final_fig,
       width=14,
       height=10,
       dpi=300)

############################################################
# END
############################################################
