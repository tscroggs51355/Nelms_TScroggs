load("GO_analysis_upregulated_only_BP_OCT26_Pval005.RData")

library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(viridis)
library(grid)

sig_cutoff <- 0.05   # matches your p < 0.01 significant_GO table
top_n      <- 50
max_cap    <- 4      # -log10(P) values above this share the top colour

GO_BP_all <- all_GO %>%
  mutate(
    TF_sample       = as.character(TF_sample),
    GO.ID           = as.character(GO.ID),
    Term            = as.character(Term),
    Fishers_numeric = as.numeric(Fishers_numeric)
  ) %>%
  filter(
    !is.na(GO.ID), !is.na(Term), !is.na(TF_sample),
    !is.na(Fishers_numeric),
    Fishers_numeric >= 0, Fishers_numeric <= 1
  ) %>%
  mutate(negLogP = -log10(pmax(Fishers_numeric, 1e-300)))

if (nrow(GO_BP_all) == 0) {
  stop("No valid GO results are available for the heatmap.")
}

p_cutoff      <- 0.01  # use 0.01 to match your significant_GO table
min_sig_genes <- 2      # require >= 2 genes in the term; set to 1 to disable
top_n         <- 50
max_cap       <- 4

## Filter to significant BP terms
GO_sig <- GO_BP_all %>%
  filter(
    Ontology == "BP",
    Fishers_numeric <= p_cutoff,
    Significant >= min_sig_genes
  )

stopifnot(nrow(GO_sig) > 0)
cat("Significant rows:", nrow(GO_sig),
    "| samples:", n_distinct(GO_sig$TF_sample),
    "| terms:", n_distinct(GO_sig$GO.ID), "\n")


top_terms <- GO_BP_all %>%
  count(Term, sort = TRUE) %>%
  slice_head(n = top_n)


print(top_terms)


## ============================================================
## Create sample x GO term matrix
## ============================================================

heatmap_df <- GO_BP_all %>%
  filter(Term %in% top_terms$Term) %>%
  dplyr::select()(TF_sample, Term, negLogP) %>%
  group_by(TF_sample, Term) %>%
  summarise(
    negLogP = max(negLogP),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = Term,
    values_from = negLogP,
    values_fill = 0
  )


## Convert to matrix

GO_heatmap <- heatmap_df %>%
  column_to_rownames("Sample") %>%
  as.matrix()


## ============================================================
## Order GO terms by frequency
## ============================================================

GO_heatmap <- GO_heatmap[, 
                         order(
                           colSums(GO_heatmap > 0),
                           decreasing = TRUE
                         )
]


## ============================================================
## Add sample count to GO term labels
## ============================================================

term_counts <- top_terms$n

names(term_counts) <- top_terms$Term


colnames(GO_heatmap) <- paste0(
  colnames(GO_heatmap),
  "\n(n=",
  term_counts[colnames(GO_heatmap)],
  ")"
)

## ============================================================
## Transpose matrix
## Rows = GO terms
## Columns = samples
## ============================================================

GO_heatmap <- heatmap_df %>%
  column_to_rownames("TF_sample") %>%
  as.matrix() %>%
  t()


## ============================================================
## Order GO terms by frequency
## ============================================================

GO_heatmap <- GO_heatmap[
  order(rowSums(GO_heatmap > 0), decreasing = TRUE),
  ]


## ============================================================
## Keep sample names as column labels
## ============================================================

colnames(GO_heatmap) <- colnames(heatmap_df)[-1]

max_cap <- 4

viridis_col <- colorRamp2(
  c(0, 2, 4),
  viridis(3)
)

svg(
  "BP_GO_Top50_heatmap_Ward.D2_Clustering.svg",
  width = 50,
  height = 20
)

Heatmap(
  GO_heatmap,
  name = "-log10(Fisher P)",
  col = viridis_col,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_rot = 90
)

dev.off()