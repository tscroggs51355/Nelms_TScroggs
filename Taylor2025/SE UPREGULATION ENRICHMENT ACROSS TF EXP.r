# ============================================================
# SE-UPREGULATED GENE ENRICHMENT IN TF-UPREGULATED GENE SETS
# ============================================================
#

#
# ANALYSIS DEFINITIONS
#
# SE-upregulated genes:
#   - 72h expression is >= 2-fold higher than 0h
#   - 72h expression is >= 5 FPKM
#   - 72h expression is greater than 0h
#
# TF-upregulated genes:
#   - Expression >= log10(4)
#   - This corresponds to >= 4-fold upregulation
#
# Gene universe:
#   - All unique Primary_ID values in
#     B73v5_v4_v3_master_csv
#
# Enrichment test:
#   - One-sided hypergeometric test
#   - Tests whether SE-upregulated genes are overrepresented
#     among genes upregulated by each TF
#
# Multiple testing:
#   - Bonferroni correction across 492 TF tests
#
# Plot:
#   - Up to 20 most enriched TFs shown separately for each
#     dataset/plate (NTS2, NTS3, NTS4)
#
# ============================================================


# ------------------------------------------------------------
# 1. Load packages
# ------------------------------------------------------------

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)


# ------------------------------------------------------------
# 2. Load input data
# ------------------------------------------------------------

# Averaged TF expression datasets
#
# dataset_avg should contain:
#   NTS2
#   NTS3
#   NTS4
#
# Rows = maize genes
# Columns = TF overexpression samples

dataset_avg <- readRDS(
  "dataset_avg.rds"
)



# Expected columns include:
#   Gene
#   0h
#   24h
#   36h
#   48h
#   72h

SE_expr <- read.csv(
  "SE_Expression.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)


dataset_avg <- lapply(
  dataset_avg,
  function(df) {
    
    colnames(df) <- sub(
      "-B$",
      "",
      colnames(df)
    )
    
    df
  }
)


# ------------------------------------------------------------
# 4. Build the master gene universe
# ------------------------------------------------------------

# The gene universe is ALL unique Primary_ID values
# in the master gene mapping file.
#
# This represents the complete set of genes that could
# potentially be expressed/tested in this analysis.

master <- B73v5_v4_v3_master_csv %>%
  
  mutate(
    
    across(
      c(
        Primary_ID,
        V5_Zm00001eb,
        V4_Zm00001d,
        V3_GRMZM,
        GeneName,
        Stock.number
      ),
      ~ na_if(
        trimws(as.character(.x)),
        ""
      )
    )
    
  ) %>%
  
  filter(
    !is.na(Primary_ID)
  ) %>%
  
  distinct()


# ------------------------------------------------------------
# 5. Build gene ID conversion tables
# ------------------------------------------------------------

# V5 -> Primary_ID

v5_to_primary <- master %>%
  
  filter(
    !is.na(V5_Zm00001eb)
  ) %>%
  
  distinct(
    V5_Zm00001eb,
    Primary_ID
  )


# V3 -> Primary_ID
#
# Some V3 fields contain multiple GRMZM IDs separated by
# commas or semicolons, so split both types of separators.

v3_to_primary <- master %>%
  
  filter(
    !is.na(V3_GRMZM)
  ) %>%
  
  separate_rows(
    V3_GRMZM,
    sep = "\\s*[;,]\\s*"
  ) %>%
  
  mutate(
    V3_GRMZM = trimws(V3_GRMZM)
  ) %>%
  
  filter(
    V3_GRMZM != ""
  ) %>%
  
  distinct(
    V3_GRMZM,
    Primary_ID
  )


# Stock number -> Primary_ID

stock_to_primary <- master %>%
  
  filter(
    !is.na(Stock.number)
  ) %>%
  
  distinct(
    Stock.number,
    Primary_ID
  )


# Complete gene universe

gene_universe <- master %>%
  pull(Primary_ID) %>%
  unique()


N_universe <- length(
  gene_universe
)


cat(
  "Gene universe:",
  N_universe,
  "unique Primary_IDs\n"
)


# ------------------------------------------------------------
# 6. Define SE-upregulated genes
# ------------------------------------------------------------

# SE upregulation definition:
#
#   1. 72h >= 2-fold 0h
#   2. 72h >= 5 FPKM
#   3. 72h > 0h
#
# "." in the expression table represents missing values
# and is converted to NA before numerical conversion.

SE_fold_cutoff <- 2


SE_upregulated <- SE_expr %>%
  
  mutate(
    
    # Original SE gene identifier is V3 GRMZM
    V3_GRMZM = trimws(
      as.character(Gene)
    ),
    
    
    # Convert "." to NA
    FPKM_0h = na_if(
      trimws(as.character(`0h`)),
      "."
    ),
    
    FPKM_72h = na_if(
      trimws(as.character(`72h`)),
      "."
    ),
    
    
    # Convert expression values to numeric
    FPKM_0h = as.numeric(
      FPKM_0h
    ),
    
    FPKM_72h = as.numeric(
      FPKM_72h
    )
    
  ) %>%
  
  filter(
    
    # Both time points must have expression values
    !is.na(FPKM_0h),
    !is.na(FPKM_72h),
    
    
    # At least 2-fold increase from 0h to 72h
    FPKM_72h >=
      SE_fold_cutoff * FPKM_0h,
    
    
    # Require meaningful expression at 72h
    FPKM_72h >= 5,
    
    
    # Must actually increase
    FPKM_72h > FPKM_0h
    
  ) %>%
  
  # Convert V3 IDs to Primary_ID
  left_join(
    v3_to_primary,
    by = "V3_GRMZM"
  ) %>%
  
  filter(
    
    !is.na(Primary_ID),
    
    Primary_ID %in% gene_universe
    
  ) %>%
  
  # Keep one row per Primary_ID
  distinct(
    Primary_ID,
    .keep_all = TRUE
  ) %>%
  
  mutate(
    
    # Calculate log2 fold change where 0h > 0
    log2FC_72h = if_else(
      
      FPKM_0h > 0,
      
      log2(
        FPKM_72h /
          FPKM_0h
      ),
      
      NA_real_
    )
    
  )


# Unique SE-upregulated gene set

SE_genes <- unique(
  SE_upregulated$Primary_ID
)


cat(
  "SE-upregulated genes:",
  length(SE_genes),
  "\n"
)


# ------------------------------------------------------------
# 7. Build TF metadata mapping
# ------------------------------------------------------------

# Mapping:
#
#   Plasmid
#       |
#       v
#   Stock.ID
#       |
#       v
#   Primary_ID
#       |
#       v
#   TF_ID
#       |
#       v
#   protein.name
#
#
# GeneID from metadata is preferred when available.
# If GeneID is missing, Primary_ID from the stock mapping
# is used instead.


TF_map <- metadata %>%
  
  mutate(
    
    Plasmid = trimws(
      as.character(Plasmid)
    ),
    
    Stock.ID = na_if(
      trimws(as.character(Stock.ID)),
      ""
    ),
    
    GeneID = na_if(
      trimws(as.character(GeneID)),
      ""
    )
    
  ) %>%
  
  # Map Stock.ID to Primary_ID
  left_join(
    stock_to_primary,
    by = c(
      "Stock.ID" = "Stock.number"
    )
  ) %>%
  
  # Prefer metadata GeneID.
  # If missing, use Primary_ID.
  mutate(
    
    TF_ID = coalesce(
      GeneID,
      Primary_ID
    )
    
  ) %>%
  
  filter(
    
    !is.na(Plasmid),
    
    Plasmid != ""
    
  ) %>%
  
  # One metadata row per plasmid
  distinct(
    Plasmid,
    .keep_all = TRUE
  )


# ------------------------------------------------------------
# 8. Map TF_ID -> protein.name
# ------------------------------------------------------------

# First try a direct match against GeneID$gene.ID.

GeneID_direct <- GeneID %>%
  
  mutate(
    
    gene.ID = na_if(
      trimws(as.character(gene.ID)),
      ""
    ),
    
    protein.name = na_if(
      trimws(as.character(protein.name)),
      ""
    )
    
  ) %>%
  
  filter(
    
    !is.na(gene.ID),
    
    !is.na(protein.name)
    
  ) %>%
  
  distinct(
    gene.ID,
    .keep_all = TRUE
  ) %>%
  
  select(
    gene.ID,
    protein.name
  )


# Add direct protein.name mapping

TF_map <- TF_map %>%
  
  left_join(
    GeneID_direct,
    by = c(
      "TF_ID" = "gene.ID"
    )
  )


# ------------------------------------------------------------
# 9. Fallback mapping using all.gene.IDs
# ------------------------------------------------------------

# If TF_ID did not match gene.ID directly, search all
# historical/alternative gene IDs stored in all.gene.IDs.
#
# all.gene.IDs contains IDs separated by spaces.

GeneID_all <- GeneID %>%
  
  mutate(
    
    all.gene.IDs = na_if(
      trimws(as.character(all.gene.IDs)),
      ""
    ),
    
    protein.name = na_if(
      trimws(as.character(protein.name)),
      ""
    )
    
  ) %>%
  
  filter(
    
    !is.na(all.gene.IDs),
    
    !is.na(protein.name)
    
  ) %>%
  
  separate_rows(
    all.gene.IDs,
    sep = "\\s+"
  ) %>%
  
  mutate(
    all.gene.IDs = trimws(
      all.gene.IDs
    )
  ) %>%
  
  filter(
    all.gene.IDs != ""
  ) %>%
  
  distinct(
    all.gene.IDs,
    .keep_all = TRUE
  ) %>%
  
  select(
    all.gene.IDs,
    protein.name
  )


# Add fallback protein.name mapping

TF_map <- TF_map %>%
  
  left_join(
    
    GeneID_all,
    
    by = c(
      "TF_ID" = "all.gene.IDs"
    ),
    
    suffix = c(
      "",
      ".fallback"
    )
    
  ) %>%
  
  mutate(
    
    protein.name = coalesce(
      protein.name,
      protein.name.fallback
    )
    
  ) %>%
  
  select(
    -protein.name.fallback
  )


# ------------------------------------------------------------
# 10. Check TF mapping
# ------------------------------------------------------------

cat(
  "TFs with protein.name:",
  sum(
    !is.na(TF_map$protein.name)
  ),
  "of",
  nrow(TF_map),
  "\n"
)


# Inspect first 20 mappings

print(
  
  TF_map %>%
    
    select(
      Plasmid,
      Stock.ID,
      GeneID,
      TF_ID,
      protein.name
    ) %>%
    
    head(20)
  
)


# ------------------------------------------------------------
# 11. Set analysis thresholds
# ------------------------------------------------------------

# TF upregulation threshold
#
# Expression values are log10 fold-change.
#
# log10(4) = 0.60206
#
# Therefore:
#   expression >= 0.60206
#   corresponds to >= 4-fold upregulation.

TF_cutoff <- log10(4)


# Minimum number of genes in a TF-upregulated set
# required for the TF to be considered in the significance
# filtering and plotting.

min_genes <- 10


# Number of TF tests for Bonferroni correction.
#
# dataset_avg contains 492 TF columns in total.

bonferroni_n <- 492


bonferroni_p <- 0.05 /
  bonferroni_n


cat(
  "SE cutoff:",
  SE_fold_cutoff,
  "fold\n"
)


cat(
  "TF cutoff:",
  TF_cutoff,
  "\n"
)


cat(
  "TF cutoff in fold-change:",
  10^TF_cutoff,
  "\n"
)


cat(
  "Bonferroni threshold:",
  bonferroni_p,
  "\n"
)


# ------------------------------------------------------------
# 12. Calculate enrichment for every TF
# ------------------------------------------------------------

# Each TF is tested separately within each dataset.
#
# For each TF:
#
#   1. Identify genes >= 4-fold upregulated by that TF
#   2. Convert V5 IDs -> Primary_ID
#   3. Restrict to the defined gene universe
#   4. Count overlap with SE-upregulated genes
#   5. Calculate a one-sided hypergeometric p-value
#
#
# The hypergeometric test asks:
#
#   Is the number of SE-upregulated genes observed in
#   this TF's upregulated gene set greater than expected
#   by chance given the size of the gene universe?


enrichment_results <- imap_dfr(
  
  dataset_avg,
  
  function(
    df,
    dataset_name
  ) {
    
    
    # --------------------------------------------------------
    # Map expression-matrix V5 IDs -> Primary_ID
    # --------------------------------------------------------
    
    expression_gene_map <- tibble(
      
      V5_Zm00001eb =
        rownames(df)
      
    ) %>%
      
      left_join(
        
        v5_to_primary,
        
        by = "V5_Zm00001eb"
        
      ) %>%
      
      filter(
        !is.na(Primary_ID)
      ) %>%
      
      distinct(
        V5_Zm00001eb,
        Primary_ID
      )
    
    
    # --------------------------------------------------------
    # Identify TF columns in this dataset
    # --------------------------------------------------------
    
    sample_ids <- intersect(
      
      colnames(df),
      
      TF_map$Plasmid
      
    )
    
    
    if (
      length(sample_ids) == 0
    ) {
      
      warning(
        "No matching TF samples found for dataset: ",
        dataset_name
      )
      
      return(
        tibble()
      )
      
    }
    
    
    # --------------------------------------------------------
    # Run enrichment for each TF
    # --------------------------------------------------------
    
    map_dfr(
      
      sample_ids,
      
      function(
        sample_id
      ) {
        
        
        # ----------------------------------------------------
        # Genes upregulated by this TF
        # ----------------------------------------------------
        
        upregulated_v5 <- rownames(df)[
          
          !is.na(
            df[[sample_id]]
          ) &
            
            df[[sample_id]] >=
            TF_cutoff
          
        ]
        
        
        # ----------------------------------------------------
        # Convert V5 IDs -> Primary_ID
        # ----------------------------------------------------
        
        upregulated_primary <-
          
          expression_gene_map %>%
          
          filter(
            
            V5_Zm00001eb %in%
              upregulated_v5
            
          ) %>%
          
          pull(
            Primary_ID
          ) %>%
          
          unique()
        
        
        # ----------------------------------------------------
        # Restrict to defined gene universe
        # ----------------------------------------------------
        
        tested_genes <- intersect(
          
          upregulated_primary,
          
          gene_universe
          
        )
        
        
        n_up_tested <- length(
          tested_genes
        )
        
        
        # ----------------------------------------------------
        # Number of SE-upregulated genes in universe
        # ----------------------------------------------------
        
        n_SE_upregulated <- sum(
          
          gene_universe %in%
            SE_genes
          
        )
        
        
        # ----------------------------------------------------
        # Overlap between TF and SE gene sets
        # ----------------------------------------------------
        
        overlap_genes <- intersect(
          
          tested_genes,
          
          SE_genes
          
        )
        
        
        overlap <- length(
          overlap_genes
        )
        
        
        # ----------------------------------------------------
        # One-sided hypergeometric test
        # ----------------------------------------------------
        
        # Parameters:
        #
        # m = number of SE-upregulated genes
        # n = number of genes not SE-upregulated
        # k = number of genes upregulated by this TF
        # q = observed overlap - 1
        #
        # lower.tail = FALSE tests for enrichment
        # rather than depletion.
        
        p_value <- if (
          
          n_up_tested > 0 &&
          
          overlap > 0
          
        ) {
          
          phyper(
            
            q =
              overlap - 1,
            
            m =
              n_SE_upregulated,
            
            n =
              N_universe -
              n_SE_upregulated,
            
            k =
              n_up_tested,
            
            lower.tail =
              FALSE
            
          )
          
        } else {
          
          1
          
        }
        
        
        # ----------------------------------------------------
        # TF annotation
        # ----------------------------------------------------
        
        tf_info <- TF_map %>%
          
          filter(
            Plasmid == sample_id
          ) %>%
          
          slice(1)
        
        
        # ----------------------------------------------------
        # Store results
        # ----------------------------------------------------
        
        tibble(
          
          dataset =
            dataset_name,
          
          SampleID =
            sample_id,
          
          TF_ID =
            tf_info$TF_ID,
          
          protein.name =
            
            if (
              "protein.name" %in%
              names(tf_info)
            ) {
              
              as.character(
                tf_info$protein.name
              )
              
            } else {
              
              NA_character_
              
            },
          
          N_universe =
            N_universe,
          
          n_SE_upregulated =
            n_SE_upregulated,
          
          n_up_tested =
            n_up_tested,
          
          overlap =
            overlap,
          
          overlap_genes =
            list(
              overlap_genes
            ),
          
          p_value =
            p_value
          
        )
        
      }
      
    )
    
  }
)


# ------------------------------------------------------------
# 13. Determine significance
# ------------------------------------------------------------

# A TF is considered significant when:
#
#   p < Bonferroni-adjusted threshold
#
# AND
#
#   the TF has at least 10 upregulated genes.
#
# The minimum gene requirement prevents very small gene sets
# from driving the analysis.


enrichment_results <- enrichment_results %>%
  
  mutate(
    
    significant =
      
      p_value <
      bonferroni_p &
      
      n_up_tested >=
      min_genes,
    
    
    # Convert p-value to -log10(p)
    # for plotting.
    
    negLog10P =
      
      -log10(
        
        pmax(
          
          p_value,
          
          .Machine$double.xmin
          
        )
        
      )
    
  ) %>%
  
  arrange(
    p_value
  )


# Extract significant TFs

significant_TFs <- enrichment_results %>%
  
  filter(
    significant
  )


# ------------------------------------------------------------
# 14. Print summary
# ------------------------------------------------------------

cat(
  "Total TF tests:",
  nrow(enrichment_results),
  "\n"
)


cat(
  "Significant TF tests:",
  nrow(significant_TFs),
  "\n"
)


# ------------------------------------------------------------
# 15. Inspect top enrichment results
# ------------------------------------------------------------

print(
  
  enrichment_results %>%
    
    select(
      
      dataset,
      SampleID,
      TF_ID,
      protein.name,
      n_up_tested,
      overlap,
      p_value,
      significant
      
    ) %>%
    
    slice_head(
      n = 20
    )
  
)


# ------------------------------------------------------------
# 16. Prepare plot data
# ------------------------------------------------------------

# IMPORTANT:
#
# Select the top 20 TFs WITHIN EACH DATASET.
#
# This means each plate can contain up to 20 bars:
#
#   NTS2 = up to 20
#   NTS3 = up to 20
#   NTS4 = up to 20
#
# The ranking is based on p-value.
#
# Only TFs with at least 10 upregulated genes are eligible.


plot_data <- enrichment_results %>%
  
  filter(
    n_up_tested >=
      min_genes
  ) %>%
  
  group_by(
    dataset
  ) %>%
  
  arrange(
    p_value,
    .by_group = TRUE
  ) %>%
  
  slice_head(
    n = 20
  ) %>%
  
  ungroup() %>%
  
  mutate(
    
    # Use protein.name for plot labels.
    # If protein.name is unavailable, use SampleID.
    
    TF_label =
      
      if_else(
        
        !is.na(protein.name) &
          protein.name != "",
        
        protein.name,
        
        SampleID
        
      )
    
  )


# ------------------------------------------------------------
# 17. Create enrichment plot
# ------------------------------------------------------------

enrichment_plot <- ggplot(
  
  plot_data,
  
  aes(
    x = negLog10P,
    y = TF_label
  )
  
) +
  
  
  # Bar length represents -log10(p-value)
  geom_col(
    
    aes(
      fill = significant
    ),
    
    width = 0.8
    
  ) +
  
  
  # Bonferroni significance threshold
  geom_vline(
    
    xintercept =
      -log10(
        bonferroni_p
      ),
    
    linetype =
      "dotted",
    
    linewidth =
      0.8
    
  ) +
  
  
  # Separate panels for each dataset/plate
  #
  # free_y is appropriate because each plate contains
  # different TF names.
  
  facet_wrap(
    
    ~ dataset,
    
    scales = "free_y"
    
  ) +
  
  
  # Significant vs. non-significant TFs
  scale_fill_manual(
    
    values = c(
      "TRUE" =
        "firebrick",
      "FALSE" =
        "grey70"
    ),
    
    labels = c(
      
      "TRUE" =
        "Bonferroni significant",
      
      "FALSE" =
        "Not significant"
      
    ),
    
    name = NULL
    
  ) +
  
  
  # Labels
  labs(
    
    title =
      "Enrichment of SE-Upregulated Genes in TF-Upregulated Gene Sets",
    
    
    subtitle =
      
      paste0(
        
        "SE: ≥",
        SE_fold_cutoff,
        "-fold 72h/0h; ",
        
        "TF: ≥4-fold; ",
        
        "Gene universe: ",
        
        format(
          N_universe,
          big.mark = ","
        ),
        
        " Primary_IDs"
        
      ),
    
    
    x =
      expression(
        -log[10](p)
      ),
    
    
    y =
      "Transcription factor"
    
  ) +
  
  
  theme_bw() +
  
  
  theme(
    
    plot.title =
      element_text(
        face = "bold"
      ),
    
    axis.text.y =
      element_text(
        size = 8
      ),
    
    strip.text =
      element_text(
        face = "bold"
      ),
    
    legend.position =
      "bottom"
    
  )


# Display plot

print(
  enrichment_plot
)


# ------------------------------------------------------------
# 18. Save SE-upregulated gene list
# ------------------------------------------------------------

write.csv(
  
  SE_upregulated,
  
  "SE_upregulated_genes_2fold.csv",
  
  row.names = FALSE
  
)


# ------------------------------------------------------------
# 19. Save all enrichment results
# ------------------------------------------------------------

# overlap_genes is a list-column, so remove it from the
# CSV version.

enrichment_results_csv <- enrichment_results %>%
  
  select(
    -overlap_genes
  )


write.csv(
  
  enrichment_results_csv,
  
  "SE_TF_enrichment_all_results_2fold.csv",
  
  row.names = FALSE
  
)


# ------------------------------------------------------------
# 20. Save significant TF results
# ------------------------------------------------------------

significant_TFs_csv <- significant_TFs %>%
  
  select(
    -overlap_genes
  )


write.csv(
  
  significant_TFs_csv,
  
  "SE_TF_enrichment_significant_2fold.csv",
  
  row.names = FALSE
  
)


# ------------------------------------------------------------
# 21. Save complete R object
# ------------------------------------------------------------

saveRDS(
  
  enrichment_results,
  
  "SE_TF_enrichment_results_2fold.rds"
  
)


# ------------------------------------------------------------
# 22. Save enrichment plot
# ------------------------------------------------------------

ggsave(
  
  "SE_TF_enrichment_top20_per_plate_2fold.png",
  
  enrichment_plot,
  
  width =
    11,
  
  height =
    10,
  
  dpi =
    300
  
)


# ============================================================
# END OF SCRIPT
# ============================================================
#
# FINAL ANALYSIS SUMMARY
#
# SE genes:
#   >= 2-fold increase from 0h -> 72h
#   AND 72h >= 5 FPKM
#   AND 72h > 0h
#
# TF genes:
#   >= 4-fold upregulation
#
# Gene universe:
#   All unique Primary_IDs in B73v5_v4_v3_master_csv
#
# Statistical test:
#   One-sided hypergeometric enrichment
#
# Multiple testing:
#   Bonferroni across 492 TF tests
#
# Plot:
#   Up to 20 most enriched TFs per dataset
#
# ============================================================
```
significant_TFs %>%
  filter(TF_ID == "Zm00001eb055920")