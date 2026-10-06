############################################################
## FLOWERING-TIME TF EXPRESSION HEATMAP
## NTS2 + NTS3 + NTS4
############################################################

library(dplyr)
library(stringr)
library(ComplexHeatmap)
library(circlize)
library(grid)


############################################################
## PARAMETERS
############################################################

include_controls <- TRUE

# Expression data are in log10 scale.
# Convert displayed values to log2-equivalent units.
scale_by <- log10(2)

# Heatmap color limits
hmcols2 <- colorRamp2(
  c(-3, 0, 3),
  c("blue", "#EEEEEE", "red")
)


############################################################
## LOAD METADATA
############################################################

metadata <- read.csv(
  "metadata_updated_June2026.csv",
  check.names = FALSE
)

# Remove unnamed columns created by CSV export
metadata <- metadata[
  !is.na(names(metadata)) & names(metadata) != "",
  drop = FALSE
]


############################################################
## LOAD FLOWERING-TIME V5 GENE IDs
############################################################

FT_V5 <- unique(FT$V5)

message(
  "Flowering-time V5 genes provided: ",
  length(FT_V5)
)


############################################################
## GENE ID LOOKUP: V3 / V4 / V5 -> protein.name
############################################################

GeneID <- read.csv(
  "V5GeneID.csv",
  check.names = FALSE
)

GeneID_versions <- GeneID %>%
  mutate(
    V3_GRMZM     = str_extract(
      all.gene.IDs,
      "GRMZM\\d+G\\d+"
    ),
    V4_Zm00001d  = str_extract(
      all.gene.IDs,
      "Zm00001d\\d+"
    ),
    V5_Zm00001eb = str_extract(
      all.gene.IDs,
      "Zm00001eb\\d+"
    )
  )

lookup <- bind_rows(
  lapply(
    c("V3_GRMZM", "V4_Zm00001d", "V5_Zm00001eb"),
    function(v) {

      GeneID_versions %>%
        transmute(
          Gene.model = .data[[v]],
          protein.name,
          family,
          V3_GRMZM,
          V4_Zm00001d,
          V5_Zm00001eb
        )
    }
  )
) %>%
  filter(
    !is.na(Gene.model),
    Gene.model != ""
  ) %>%
  distinct(
    Gene.model,
    .keep_all = TRUE
  )


############################################################
## LOAD EXPRESSION DATA
############################################################

#Z_files <- c(
  #"NTS2-NTS2" = "Z_NTS2_NTS2_1_Normalized_Unfiltered.csv",
  #"NTS3-NTS3" = "Z_NTS3_NTS3_1_Normalized_Unfiltered.csv",
  #"NTS4-NTS4" = "Z_NTS4_NTS4_1_Normalized_Unfiltered.csv"
#)

z_dfs <- lapply(
  Z_files,
  read.csv,
  row.names = 1,
  check.names = FALSE
)


############################################################
## RENAME ARRAY WELLS -> SAMPLE IDs
############################################################

rename_to_sampleID <- function(df, plate_name, metadata) {

  meta_sub <- metadata[
    metadata$Assay.Plate == plate_name,
    ,
    drop = FALSE
  ]

  sample_lookup <- setNames(
    meta_sub$SampleID,
    meta_sub$Array.Well
  )

  old_names <- colnames(df)

  new_names <- ifelse(
    old_names %in% names(sample_lookup) &
      !is.na(sample_lookup[old_names]),
    sample_lookup[old_names],
    old_names
  )

  colnames(df) <- make.unique(new_names)

  df
}

z_dfs <- Map(
  rename_to_sampleID,
  z_dfs,
  names(z_dfs),
  MoreArgs = list(
    metadata = metadata
  )
)


############################################################
## FIND GENES COMMON TO ALL THREE DATASETS
############################################################

common_genes <- Reduce(
  intersect,
  lapply(z_dfs, rownames)
)

message(
  length(common_genes),
  " genes present on all three plates"
)


############################################################
## IDENTIFY mCherry CONTROLS
############################################################

is_ctrl <- function(df) {
  grepl(
    "^mCherry",
    colnames(df)
  )
}


############################################################
## COMBINE ALL NON-mCherry SAMPLES
############################################################

tf_all <- do.call(
  cbind,
  lapply(
    z_dfs,
    function(df) {

      as.matrix(
        df[
          common_genes,
          !is_ctrl(df),
          drop = FALSE
        ]
      )

    }
  )
)


############################################################
## COMBINE mCherry CONTROLS
############################################################

ctrl_list <- lapply(
  names(z_dfs),
  function(p) {

    m <- as.matrix(
      z_dfs[[p]][
        common_genes,
        is_ctrl(z_dfs[[p]]),
        drop = FALSE
      ]
    )

    if (ncol(m) > 0) {

      colnames(m) <- paste0(
        "mCherry_",
        sub("-.*", "", p),
        "_",
        seq_len(ncol(m))
      )

    }

    m
  }
)

# Only combine if controls actually exist
ctrl_list <- ctrl_list[
  vapply(
    ctrl_list,
    ncol,
    integer(1)
  ) > 0
]

if (length(ctrl_list) > 0) {

  ctrl_all <- do.call(
    cbind,
    ctrl_list
  )

} else {

  ctrl_all <- matrix(
    nrow = length(common_genes),
    ncol = 0,
    dimnames = list(common_genes, NULL)
  )

}


############################################################
## MATCH FLOWERING-TIME V5 IDs TO METADATA
##
## FT V5 ID
##     ↓
## metadata$Gene.model
##     ↓
## metadata$SampleID
##     ↓
## colnames(tf_all)
############################################################

FT_metadata <- metadata %>%
  filter(
    Gene.model %in% FT_V5
  ) %>%
  select(
    SampleID,
    Gene.model,
    TFomeStockID
  )


############################################################
## KEEP FT GENES IN ORIGINAL FT ORDER
############################################################

FT_metadata <- FT_metadata[
  match(
    FT_V5,
    FT_metadata$Gene.model
  ),
  ,
  drop = FALSE
]

# Remove V5 IDs that were not found
FT_metadata <- FT_metadata[
  !is.na(FT_metadata$Gene.model),
  ,
  drop = FALSE
]


############################################################
## REPORT METADATA MATCHING
############################################################

message(
  "\n",
  nrow(FT_metadata),
  " / ",
  length(FT_V5),
  " FT genes found in metadata"
)


############################################################
## REPORT FT GENES NOT FOUND IN METADATA
############################################################

FT_missing_metadata <- setdiff(
  FT_V5,
  metadata$Gene.model
)

if (length(FT_missing_metadata) > 0) {

  message(
    "\nFT genes not found in metadata:"
  )

  print(FT_missing_metadata)

}


############################################################
## MATCH METADATA SampleIDs TO EXPRESSION COLUMNS
############################################################

FT_SampleIDs <- FT_metadata$SampleID

FT_SampleIDs_found <- intersect(
  FT_SampleIDs,
  colnames(tf_all)
)

message(
  "\n",
  length(FT_SampleIDs_found),
  " / ",
  length(FT_SampleIDs),
  " FT SampleIDs found in expression matrix"
)


############################################################
## REPORT SampleIDs NOT FOUND IN EXPRESSION DATA
############################################################

FT_SampleIDs_missing <- setdiff(
  FT_SampleIDs,
  colnames(tf_all)
)

if (length(FT_SampleIDs_missing) > 0) {

  message(
    "\nFT SampleIDs not found in expression matrix:"
  )

  print(FT_SampleIDs_missing)

}


############################################################
## SUBSET EXPRESSION MATRIX TO FT SAMPLE COLUMNS
############################################################

mat <- tf_all[
  ,
  FT_SampleIDs_found,
  drop = FALSE
]


############################################################
## MATCH METADATA TO ACTUAL EXPRESSION COLUMN ORDER
############################################################

FT_metadata_found <- FT_metadata[
  match(
    FT_SampleIDs_found,
    FT_metadata$SampleID
  ),
  ,
  drop = FALSE
]

FT_V5_found <- FT_metadata_found$Gene.model


############################################################
## CONVERT V5 IDs -> protein.name
############################################################

gene_labels <- lookup$protein.name[
  match(
    FT_V5_found,
    lookup$Gene.model
  )
]


############################################################
## REPORT protein.name MATCHING
############################################################

message(
  "\n",
  sum(!is.na(gene_labels) & gene_labels != ""),
  " / ",
  length(gene_labels),
  " FT genes matched to protein.name"
)


############################################################
## FALL BACK TO V5 ID IF protein.name IS MISSING
############################################################

missing_labels <- (
  is.na(gene_labels) |
    gene_labels == ""
)

gene_labels[missing_labels] <- FT_V5_found[
  missing_labels
]


############################################################
## MAKE COLUMN NAMES UNIQUE
############################################################

gene_labels <- make.unique(gene_labels)


############################################################
## RENAME FT COLUMNS TO protein.name
############################################################

colnames(mat) <- gene_labels


############################################################
## ADD mCherry CONTROLS
############################################################

if (
  include_controls &&
  ncol(ctrl_all) > 0
) {

  mat <- cbind(
    mat,
    ctrl_all
  )

}


############################################################
## CONVERT LOG10 -> LOG2 FOR DISPLAY
############################################################

mat_plot <- mat / scale_by


############################################################
## COLUMN GROUPS
############################################################

n_ft <- length(gene_labels)

n_ctrl <- ncol(mat_plot) - n_ft

column_group <- factor(
  c(
    rep(
      "Flowering-time TFs",
      n_ft
    ),
    rep(
      "Control",
      n_ctrl
    )
  ),
  levels = c(
    "Flowering-time TFs",
    "Control"
  )
)


############################################################
## CREATE HEATMAP
############################################################

ht <- Heatmap(
  mat_plot,

  name = "Expression",

  col = hmcols2,

  # Rows = maize genes
  show_row_names = FALSE,
  cluster_rows = TRUE,

  # Columns = flowering-time TFs
  show_column_names = TRUE,
  column_names_gp = gpar(
    fontsize = 18
  ),

  # Separate FT TFs from controls
  column_split = column_group,
  cluster_columns = TRUE,
  cluster_column_slices = TRUE,

  column_gap = unit(
    5,
    "mm"
  ),

  column_title = paste0(
    n_ft,
    " flowering-time TFs"
  ),

  heatmap_legend_param = list(
    at = c(-3, 0, 3),
    labels = c("-3", "0", "3"),
    title_gp = gpar(
      fontsize = 18
    ),
    labels_gp = gpar(
      fontsize = 18
    )
  ),

  use_raster = TRUE
)


############################################################
## SAVE HEATMAP
############################################################

svg(
  "Flowering_Time_TFs_NTS2-4.svg",
  width = 28,
  height = 20
)

draw(ht)

dev.off()


#### Nothing really here, now making barplots of expression in tissues 

#######################
library(tidyverse)
TF_Full_List = read.csv("fullplasmidlist0.5.csv")
TFome = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/Maize_TFome_Bulk_data _ corrected_BDN.csv")

library(dplyr)

TF_Full_List <- TF_Full_List %>%
  left_join(
    GeneID,
    by = c("Source" = "clone")
  )

write.csv(TF_Full_List, "TF_Full_List.csv")
TF_Full_List = read.csv("TF_Full_List.csv")
library(tidyverse)

write.csv(FT_V5, "FT_V5.csv")


FT_V5 <- read_csv("FT_V5.csv", show_col_types = FALSE) %>%
  select(x) %>%
  rename(gene = x) %>%
  distinct()


library(tidyverse)

# ============================================================
# FLOWERING-TIME TF EXPRESSION
# ============================================================

# ---- Read expression data -----------------------------------------------

expr <- read_tsv(
  "FloweringGenes_Expression.tsv",
  col_names = c(
    "gene", "genotype", "sample_id", "sample_desc", "tissue",
    "stage", "organ", "PO_id", "PO_name", "expr", "stat"
  ),
  show_col_types = FALSE
)


# ---- Keep only V5 flowering-time genes -------------------------------

expr <- expr %>%
  filter(gene %in% FT_V5$gene)


# ---- Create V5 gene ID -> protein name lookup ------------------------

GeneID_lookup <- GeneID %>%
  select(`gene ID`, `protein name`) %>%
  rename(
    gene = `gene ID`,
    protein.name = `protein name`
  ) %>%
  filter(gene != "") %>%
  distinct(gene, .keep_all = TRUE)


# ---- Add protein names -----------------------------------------------

expr <- expr %>%
  left_join(GeneID_lookup, by = "gene") %>%
  filter(!is.na(protein.name), protein.name != "")


# ---- Check matched genes ---------------------------------------------

expr %>%
  distinct(gene, protein.name) %>%
  arrange(protein.name)


# ============================================================
# SETTINGS
# ============================================================

repro_groups <- c("Reproductive")   # add "Seed" if desired
pseudo       <- 1


# ============================================================
# PLOT 1 DATA: LEAF EXPRESSION
# ============================================================

leaf_summ <- expr %>%
  filter(organ == "Leaf") %>%
  group_by(gene, protein.name) %>%
  summarise(
    mean_val       = mean(log2(expr + 1)),
    se             = sd(log2(expr + 1)) / sqrt(n()),
    leaf_mean_fpkm = mean(expr),
    .groups = "drop"
  )


# ============================================================
# PLOT 2 DATA: REPRODUCTIVE VS LEAF
# ============================================================

repro_summ <- expr %>%
  filter(organ %in% repro_groups) %>%
  left_join(
    leaf_summ %>%
      select(gene, leaf_mean_fpkm),
    by = "gene"
  ) %>%
  mutate(
    log2fc = log2((expr + pseudo) / (leaf_mean_fpkm + pseudo))
  ) %>%
  group_by(gene, protein.name) %>%
  summarise(
    mean_fc = mean(log2fc),
    se      = sd(log2fc) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(
    direction = if_else(
      mean_fc >= 0,
      "Higher than leaf",
      "Lower than leaf"
    )
  )


# ============================================================
# TF ORDER
# Highest reproductive fold change at the top
# ============================================================

tf_order <- repro_summ %>%
  arrange(mean_fc) %>%
  pull(protein.name)


# ============================================================
# AXIS LIMIT
# ============================================================

lim <- max(
  abs(c(
    repro_summ$mean_fc - repro_summ$se,
    repro_summ$mean_fc + repro_summ$se
  ))
)


# ============================================================
# PLOT 1: LEAF EXPRESSION
# ============================================================

p_leaf <- leaf_summ %>%
  mutate(
    protein.name = factor(
      protein.name,
      levels = tf_order
    )
  ) %>%
  ggplot(aes(protein.name, mean_val)) +
  
  geom_col(
    fill = "forestgreen",
    width = 0.7
  ) +
  
  geom_errorbar(
    aes(
      ymin = pmax(0, mean_val - se),
      ymax = mean_val + se
    ),
    width = 0.3
  ) +
  
  coord_flip() +
  
  labs(
    title = "Leaf expression (baseline)",
    x = NULL,
    y = "Mean log2(FPKM + 1)"
  ) +
  
  theme_classic()


# ============================================================
# PLOT 2: REPRODUCTIVE RELATIVE TO LEAF
# ============================================================

p_repro <- repro_summ %>%
  mutate(
    protein.name = factor(
      protein.name,
      levels = tf_order
    )
  ) %>%
  ggplot(aes(protein.name, mean_fc, fill = direction)) +
  
  geom_hline(
    yintercept = 0,
    linewidth = 0.4
  ) +
  
  geom_col(
    width = 0.7
  ) +
  
  geom_errorbar(
    aes(
      ymin = mean_fc - se,
      ymax = mean_fc + se
    ),
    width = 0.3
  ) +
  
  scale_fill_manual(
    values = c(
      "Higher than leaf" = "firebrick",
      "Lower than leaf"  = "steelblue"
    ),
    name = NULL
  ) +
  
  coord_flip(
    ylim = c(-lim, lim)
  ) +
  
  labs(
    title = "Reproductive tissue relative to leaf",
    x = NULL,
    y = "Mean log2 fold change vs. leaf"
  ) +
  
  theme_classic()


# ============================================================
# DISPLAY
# ============================================================

p_leaf
p_repro


# ============================================================
# SAVE
# ============================================================

ggsave(
  "leaf_expression_FloweringTimeSpecificGenes.pdf",
  p_leaf,
  width = 5,
  height = 5
)

ggsave(
  "repro_vs_leaf_FloweringTimeSpecificGenes.pdf",
  p_repro,
  width = 5.5,
  height = 5
)


### 

TF_Full_List %>%
  filter(
    grepl("ZmBZIP89|ZmSAUR21", 
          paste(protein.name, gene.ID, synonym),
          ignore.case = TRUE)
  )

  # Get the SampleIDs from tf_all
tf_sample_ids <- colnames(tf_all)

# Match them to TF_Full_List
tf_metadata <- TF_Full_List %>%
  filter(Plasmid %in% tf_sample_ids) %>%
  select(Plasmid, protein.name, family, gene.ID, synonym)

head(tf_metadata)