setwd("C:/Users/taylo/Desktop/TF Project Master Doucments") 

metadata <- read.csv(
  "metadata_updated_October2026.csv", 
  stringsAsFactors = FALSE,
  check.names = FALSE
)

MasterCV <- read.csv(
  "B73v5_v4_v3_master.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)


metadata[, 6] <- vapply(
  strsplit(
    iconv(as.character(metadata[, 6]), from = "", to = "UTF-8", sub = ""),
    ",\\s*"
  ),
  function(ids) {
    ids <- trimws(ids)

    # Match against each gene ID version
    idx <- match(ids, MasterCV$V5_Zm00001eb)
    idx2 <- is.na(idx)
    idx[idx2] <- match(ids[idx2], MasterCV$V4_Zm00001d)

    idx2 <- is.na(idx)
    idx[idx2] <- match(ids[idx2], MasterCV$V3_GRMZM)

    # Replace matched IDs with Primary_ID
    matched <- !is.na(idx) & !is.na(MasterCV$Primary_ID[idx])
    ids[matched] <- MasterCV$Primary_ID[idx[matched]]

    paste(ids, collapse = ", ")
  },
  character(1)
)

TF_Unfiltered <- readRDS(
  "TF_Averages_All_Three_Plates_Unfiltered_OCT26.rds"
)

# Save filtered dataframe
TFFiltered_LOGFC2 <- readRDS(
  "TF_Averages_All_Three_Plates_TWOFOLDCHANGE_Filtered_OCT26.rds"
)

TFFiltered_LOGFC4 <- readRDS(
  "TF_Averages_All_Three_Plates_FOURFOLDCHANGE_Filtered_OCT26.rds"
)


############################################################
### BP GO ENRICHMENT — UPREGULATED GENES ONLY
### Background: Unfiltered averaged expression dataset
### Test genes: Twofold-change-filtered dataset
### Method: topGO elim algorithm + Fisher's exact test
### Significance: Raw Fisher p-value < 0.01
### Heatmap: Top 50 BP GO terms
############################################################


############################################################
### 1. Load Packages
############################################################

library(dplyr)
library(tidyr)
library(tibble)
library(topGO)
library(readr)
library(ggplot2)
library(circlize)
library(ComplexHeatmap)
library(viridisLite)


############################################################
### 2. Load Expression Data
############################################################

# Full, unfiltered averaged expression dataset.
# This defines the candidate gene universe.

TF_Unfiltered <- readRDS(
  "TF_Averages_All_Three_Plates_Unfiltered_OCT26.rds"
)

# Twofold-change-filtered dataset.
# This is used to identify upregulated genes.

TFFiltered_LOGFC2 <- readRDS(
  "TF_Averages_All_Three_Plates_TWOFOLDCHANGE_Filtered_OCT26.rds"
)

# The selection cutoff is log10(2).
cutoff <- log10(2)

cat("Upregulation cutoff:", cutoff, "\n")


############################################################
### 3. Clean and Filter GO Annotations
############################################################

# Remove protein suffixes such as _P002 from gene IDs.

clean_gene <- function(x) {
  sub("_P[0-9]+$", "", as.character(x))
}

go <- read.csv(
  "B73_GO.out.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Retain annotations with ARGOT_PPV > 0.5.

go_filt <- go %>%
  filter(
    !is.na(ARGOT_PPV),
    ARGOT_PPV > 0.5,
    !is.na(qpid),
    qpid != "",
    !is.na(goid),
    goid != ""
  ) %>%
  mutate(
    qpid = clean_gene(qpid),
    goid = as.character(goid),
    goid = if_else(
      grepl("^GO:", goid),
      goid,
      paste0("GO:", goid)
    )
  ) %>%
  filter(
    !is.na(qpid),
    qpid != "",
    !is.na(goid),
    goid != ""
  ) %>%
  distinct(qpid, goid)

# Keep one vector of GO terms for each annotated gene.

gene2GO <- split(
  go_filt$goid,
  go_filt$qpid
)

gene2GO <- lapply(gene2GO, unique)

cat("Genes with filtered GO annotations:",
    length(gene2GO), "\n")


############################################################
### 4. Define the Background Gene Universe
############################################################

# IMPORTANT:
# Use TF_Unfiltered rather than TFFiltered_LOGFC2.
# This prevents the twofold-change filter from defining
# which genes are eligible for the enrichment background.

background_genes <- clean_gene(
  rownames(TF_Unfiltered)
)

background_genes <- unique(
  background_genes[
    !is.na(background_genes) &
      background_genes != ""
  ]
)

# Stop if the unfiltered expression object has no gene IDs.

if (length(background_genes) == 0) {
  stop(
    "No gene IDs found in rownames(TF_Unfiltered). ",
    "Check the structure of the unfiltered dataset."
  )
}

# Intersect unfiltered expression genes with annotated genes.

all_genes <- intersect(
  background_genes,
  names(gene2GO)
)

if (length(all_genes) == 0) {
  stop(
    "No overlap between unfiltered expression genes and ",
    "GO annotations. Check gene ID formats."
  )
}

# Restrict the gene-to-GO mapping to the background universe.

gene2GO <- gene2GO[all_genes]

cat("Genes in unfiltered expression dataset:",
    length(background_genes), "\n")

cat("Annotated background genes:",
    length(all_genes), "\n")


############################################################
### 5. Prepare the Filtered Expression Dataset
############################################################

# The filtered dataset identifies genes with logFC >= log10(2).
# The code assumes rows are genes and columns are TF samples.

expression_df <- as.data.frame(
  TFFiltered_LOGFC2,
  check.names = FALSE
)

filtered_gene_ids <- clean_gene(
  rownames(expression_df)
)

if (is.null(rownames(expression_df))) {
  stop(
    "TFFiltered_LOGFC2 has no row names. ",
    "Gene IDs are required to identify upregulated genes."
  )
}

if (anyNA(filtered_gene_ids) ||
    any(filtered_gene_ids == "")) {
  stop(
    "Missing or empty gene IDs in TFFiltered_LOGFC2."
  )
}

rownames(expression_df) <- filtered_gene_ids

# Do not silently combine rows that become duplicates
# after removing protein suffixes.

if (anyDuplicated(rownames(expression_df))) {
  stop(
    "Duplicate gene IDs after cleaning TFFiltered_LOGFC2. ",
    "Resolve duplicate IDs before running topGO."
  )
}

# Confirm the expression values can be treated as numeric.

if (!all(vapply(expression_df, is.numeric, logical(1)))) {
  stop(
    "Expression columns must be numeric. ",
    "Check TFFiltered_LOGFC2 before proceeding."
  )
}

all_samples <- colnames(expression_df)

if (is.null(all_samples) || length(all_samples) == 0) {
  stop("No TF sample columns found.")
}


############################################################
### 6. Identify Upregulated Genes for Each TF Sample
############################################################

upregulated_long <- expression_df %>%
  rownames_to_column(var = "GeneID") %>%
  pivot_longer(
    cols = -GeneID,
    names_to = "TF_sample",
    values_to = "logFC"
  ) %>%
  mutate(
    GeneID = as.character(GeneID),
    TF_sample = as.character(TF_sample),
    logFC = as.numeric(logFC)
  ) %>%
  filter(
    !is.na(logFC),
    logFC >= cutoff,
    GeneID %in% all_genes
  ) %>%
  distinct(TF_sample, GeneID)

# Create a vector of upregulated genes for each sample.

upregulated <- setNames(
  lapply(
    all_samples,
    function(sample_name) {
      upregulated_long %>%
        filter(TF_sample == sample_name) %>%
        pull(GeneID) %>%
        unique()
    }
  ),
  all_samples
)

# Summarize the number of upregulated, annotated genes.

upregulated_counts <- data.frame(
  TF_sample = names(upregulated),
  Number_upregulated = lengths(upregulated),
  stringsAsFactors = FALSE
)

print(upregulated_counts)


############################################################
### 7. Define the topGO BP Enrichment Function
############################################################

run_topGO_BP <- function(genes, sample_name) {

  # Restrict selected genes to the defined background.

  genes <- intersect(
    unique(genes),
    all_genes
  )

  cat(
    "Processing:", sample_name,
    "| Upregulated genes:", length(genes),
    "\n"
  )

  # Skip samples with fewer than five selected genes.

  if (length(genes) < 5) {
    message(
      "Skipping ", sample_name,
      ": fewer than five annotated upregulated genes."
    )

    return(NULL)
  }

  # Binary selection vector:
  # 1 = upregulated gene
  # 0 = background gene not selected.

  geneList <- factor(
    as.integer(all_genes %in% genes),
    levels = c(0, 1)
  )

  names(geneList) <- all_genes

  # Build the BP-specific topGO object.

  GOdata <- new(
    "topGOdata",
    ontology = "BP",
    allGenes = geneList,
    geneSel = function(x) x == 1,
    annot = annFUN.gene2GO,
    gene2GO = gene2GO
  )

  # Run the elim algorithm with Fisher's exact test.

  GO_result <- runTest(
    GOdata,
    algorithm = "elim",
    statistic = "fisher"
  )

  # Extract the underlying Fisher p-values.
  # These retain more precision than the formatted GenTable
  # Fisher column.

  fisher_scores <- score(GO_result)

  # Retrieve all scored GO terms, not only the top 30.
  # This allows the p < 0.01 filter to be applied to the
  # complete set of terms returned by topGO.

  GO_table <- GenTable(
    GOdata,
    Fisher = GO_result,
    orderBy = "Fisher",
    topNodes = length(fisher_scores)
  )

  # Match the full-precision p-values to the GO IDs.

  GO_table$Fishers_numeric <- unname(
    fisher_scores[
      match(GO_table$GO.ID, names(fisher_scores))
    ]
  )

  # Attach sample and ontology information.

  GO_table <- GO_table %>%
    mutate(
      TF_sample = sample_name,
      Ontology = "BP"
    )

  GO_table
}


############################################################
### 8. Run topGO for Every TF Sample
############################################################

topGO_results <- setNames(
  lapply(
    names(upregulated),
    function(sample_name) {

      tryCatch(
        run_topGO_BP(
          genes = upregulated[[sample_name]],
          sample_name = sample_name
        ),
        error = function(e) {
          message(
            "ERROR for ", sample_name, ": ",
            conditionMessage(e)
          )

          return(NULL)
        }
      )
    }
  ),
  names(upregulated)
)


############################################################
### 9. Combine Results Across Samples
############################################################

all_GO <- bind_rows(topGO_results)

if (nrow(all_GO) == 0) {
  stop(
    "No topGO results were returned. ",
    "Review the sample processing messages and gene IDs."
  )
}

# Keep all scored results in all_GO.
# Use raw Fisher p-values < 0.01 for the significant table.

significant_GO <- all_GO %>%
  filter(
    !is.na(Fishers_numeric),
    Fishers_numeric < 0.05
  ) %>%
  arrange(Fishers_numeric)

cat("Total GO results:", nrow(all_GO), "\n")
cat("Results with raw Fisher p < 0.05:",
    nrow(significant_GO), "\n")


############################################################
### 10. Save Enrichment Results
############################################################

save(
  TF_Unfiltered,
  TFFiltered_LOGFC2,
  go,
  go_filt,
  gene2GO,
  background_genes,
  all_genes,
  upregulated_long,
  upregulated,
  upregulated_counts,
  topGO_results,
  all_GO,
  significant_GO,
  file = "GO_analysis_upregulated_only_BP_OCT26_Pval005.RData"
)

