##Committee Meeting ## October27
targets <- c("Zm00001eb04107", "Zm00001eb398670", "Zm00001eb360250", "Zm00001eb405450")

# Search every character column for an exact match (case-insensitive)
hits <- lapply(targets, function(t) {
  idx <- apply(MasterCV, 1, function(row) any(tolower(trimws(row)) == tolower(t)))
  if (any(idx)) cbind(Query = t, MasterCV[idx, c("Primary_ID", "V5_Zm00001eb", "V4_Zm00001d", "V3_GRMZM", "TF_ID", "GeneName")])
})
result <- do.call(rbind, hits)
result

library(ComplexHeatmap)
library(circlize)
library(grid)

setwd("C:/Users/taylo/Desktop/TF Project Master Doucments")

# ==================================================
# 1. Load reference files
# ==================================================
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

# Convert any gene ID version (V5 / V4 / V3) to Primary_ID
to_primary <- function(ids) {
  ids <- trimws(ids)
  idx <- match(ids, MasterCV$V5_Zm00001eb)
  i2  <- is.na(idx); idx[i2] <- match(ids[i2], MasterCV$V4_Zm00001d)
  i2  <- is.na(idx); idx[i2] <- match(ids[i2], MasterCV$V3_GRMZM)
  ok  <- !is.na(idx) & !is.na(MasterCV$Primary_ID[idx])
  ids[ok] <- MasterCV$Primary_ID[idx[ok]]
  ids
}

# Convert the gene model column (column 6) of the metadata to Primary_IDs
metadata[, 6] <- vapply(
  strsplit(
    iconv(as.character(metadata[, 6]), from = "", to = "UTF-8", sub = ""),
    ",\\s*"
  ),
  function(ids) paste(to_primary(ids), collapse = ", "),
  character(1)
)

# One label per well, built once and used for BOTH renaming and subsetting
metadata$Array.Well <- trimws(metadata$Array.Well)
metadata$Label <- ifelse(
  !is.na(metadata$SampleID) & as.character(metadata$SampleID) == "mCherry",
  "mCherry",
  paste(as.character(metadata$SampleID), as.character(metadata$Gene.model), sep = " | ")
)

# ==================================================
# 2. Read plate data (genes as row names) and rename wells
# ==================================================
Z_NTS2_NTS2_1 <- read.csv("Z_NTS2_NTS2_1_Normalized_Unfiltered_OCT26.csv",
                          row.names = 1, check.names = FALSE)
Z_NTS3_NTS3_1 <- read.csv("Z_NTS3_NTS3_1_Normalized_Unfiltered_OCT26.csv",
                          row.names = 1, check.names = FALSE)
Z_NTS4_NTS4_1 <- read.csv("Z_NTS4_NTS4_1_Normalized_Unfiltered_OCT26.csv",
                          row.names = 1, check.names = FALSE)

rename_wells <- function(df, plate_name) {
  new_names <- vapply(colnames(df), function(well) {
    idx <- which(metadata$Assay.Plate == plate_name &
                   metadata$Array.Well == trimws(well))
    if (length(idx) == 1) {
      metadata$Label[idx]
    } else {
      warning("No unique match for ", plate_name, " / ", well)
      well
    }
  }, character(1), USE.NAMES = FALSE)
  colnames(df) <- new_names
  df
}

Z_NTS2_NTS2_1 <- rename_wells(Z_NTS2_NTS2_1, "NTS2-NTS2")
Z_NTS3_NTS3_1 <- rename_wells(Z_NTS3_NTS3_1, "NTS3-NTS3")
Z_NTS4_NTS4_1 <- rename_wells(Z_NTS4_NTS4_1, "NTS4-NTS4")


# ==================================================
# 3. Split mCherry controls from each plate
# ==================================================
separate_mCherry <- function(df) {
  mc <- colnames(df) == "mCherry" | grepl("_MC_", colnames(df))
  list(samples = df[, !mc, drop = FALSE],
       mCherry = df[, mc,  drop = FALSE])
}

NTS2_split <- separate_mCherry(Z_NTS2_NTS2_1)
NTS3_split <- separate_mCherry(Z_NTS3_NTS3_1)
NTS4_split <- separate_mCherry(Z_NTS4_NTS4_1)

NTS2_MC <- NTS2_split$mCherry
NTS3_MC <- NTS3_split$mCherry
NTS4_MC <- NTS4_split$mCherry

mCherry_controls <- cbind(NTS2_MC, NTS3_MC, NTS4_MC)

cat("\n--- mCherry control dimensions ---\n")
print(lapply(list(NTS2 = NTS2_MC, NTS3 = NTS3_MC, NTS4 = NTS4_MC), dim))

TF_plates <- list("NTS2-NTS2" = NTS2_split$samples,
                  "NTS3-NTS3" = NTS3_split$samples,
                  "NTS4-NTS4" = NTS4_split$samples)

ctrl_plates <- list("NTS2-NTS2" = NTS2_MC,
                    "NTS3-NTS3" = NTS3_MC,
                    "NTS4-NTS4" = NTS4_MC)
for (p in names(ctrl_plates)) {
  colnames(ctrl_plates[[p]]) <- paste0("mCherry_", sub("-.*", "", p), "_",
                                       seq_len(ncol(ctrl_plates[[p]])))
}

# ==================================================
# 4. SETTINGS: sample IDs (S0...) and/or gene IDs (Zm... / GRMZM...)
# ==================================================

IDs = photoperiodism_S0_IDs

cutoff <- log10(4)

# ==================================================
# 5. ID -> column label(s)
# ==================================================
find_labels <- function(id, meta_sub, gm_list) {
  id  <- trimws(id)
  hit <- which(trimws(as.character(meta_sub$SampleID)) == id)   # sample ID
  if (length(hit) == 0) {                                       # else gene ID
    g   <- to_primary(id)
    hit <- which(vapply(gm_list, function(x) g %in% trimws(x), logical(1)))
  }
  unique(meta_sub$Label[hit])
}


# ==================================================
# 6. Subset each plate: retain BOTH replicates
# ==================================================

TF_subset_list <- list()
found_any <- setNames(rep(FALSE, length(IDs)), IDs)

for (p in names(TF_plates)) {

  TF <- TF_plates[[p]]

  # Extract the sample ID from each column name.
  # This handles both the original name and the .1 replicate suffix.
  column_sample_ids <- trimws(
    sub("\\s*\\|.*$", "", colnames(TF))
  )

  # Keep every column belonging to the requested sample IDs
  keep <- column_sample_ids %in% IDs

  sub <- TF[, keep, drop = FALSE]

  if (ncol(sub) == 0) next

  # Preserve the order specified in IDs and keep replicates adjacent
  column_order <- order(
    match(column_sample_ids[keep], IDs),
    seq_len(sum(keep))
  )

  sub <- sub[, column_order, drop = FALSE]

  # Record which requested IDs were found on this plate
  found_on_plate <- unique(column_sample_ids[keep])
  found_any[found_on_plate] <- TRUE

  TF_subset_list[[p]] <- sub

  message(
    p, ": retained ", ncol(sub),
    " columns across ", length(found_on_plate),
    " selected samples"
  )
}

if (any(!found_any)) {
  message(
    "Not found on any plate: ",
    paste(IDs[!found_any], collapse = ", ")
  )
}

stopifnot(
  "No selected sample columns were found" =
    length(TF_subset_list) > 0
)

# Verify the selected columns before combining plates
cat("\n--- Selected columns by plate ---\n")
print(lapply(TF_subset_list, colnames))






# 7. Combine TF subset and controls first
# ==================================================
TF_subset <- Reduce(combine_by_common_genes, TF_subset_list)
Controls  <- Reduce(combine_by_common_genes, ctrl_plates)

# ==================================================
# 8. Cutoff on the PLOTTED sample columns only (no mCherry)
# ==================================================
genes_pass <- rownames(TF_subset)[rowSums(TF_subset >= cutoff, na.rm = TRUE) > 0]

cat("Genes passing cutoff:", length(genes_pass), "\n")

Z_combined <- combine_by_common_genes(TF_subset, Controls)
Z_combined_filtered <- Z_combined[intersect(genes_pass, rownames(Z_combined)), , drop = FALSE]

# ==================================================
# 9. Scale and plot
# ==================================================
Z_plot_scaled <- Z_combined_filtered / log10(2)

min <- min(Z_plot_scaled, na.rm = TRUE)
max <- max(Z_plot_scaled, na.rm = TRUE)

column_group <- c(rep("TF", ncol(TF_subset)),
                  rep("Control", ncol(Controls)))

hmcols2 <- colorRamp2(c(-4, 0, 4), colors = c("blue", "#EEEEEE", "red"))
#hmcols2 <- colorRamp2(c(min, 0, max), colors = c("blue", "#EEEEEE", "red"))

svg("TFExpression_Flowering_TFs_Oct26_Log104.svg", width = 28, height = 20)

ht <- Heatmap(
  as.matrix(Z_plot_scaled),
  name = "Expression",
  col = hmcols2,
  column_split = column_group,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  cluster_column_slices = TRUE,
  show_row_names = TRUE,
  column_gap = unit(5, "mm"),
  column_names_gp = gpar(fontsize = 18),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 18),
    labels_gp = gpar(fontsize = 18)
  )
)
draw(ht)

dev.off()

> # Draw the heatmap
> ht_drawn <- ComplexHeatmap::draw(ht)
> 
> # Get gene names in heatmap display order
> heatmap_genes <- rownames(Z_plot_scaled)[ComplexHeatmap::row_order(ht_drawn)]
> 
> heatmap_genes
 [1] "Zm00001eb021040" "Zm00001eb124800" "Zm00001eb225200" "Zm00001eb198030"
 [5] "Zm00001eb022670" "Zm00001eb013520" "Zm00001eb122380" "Zm00001eb287680"
 [9] "Zm00001eb009340" "Zm00001eb296990" "Zm00001eb283860" "Zm00001eb103250"
[13] "Zm00001eb057870" "Zm00001eb232940" "Zm00001eb042260" "Zm00001eb214820"
[17] "Zm00001eb237880" "Zm00001eb304950" "Zm00001eb278170" "Zm00001eb229460"
[21] "Zm00001eb232890" "Zm00001eb289460" "Zm00001eb155340" "Zm00001eb023460"
[25] "Zm00001eb038660" "Zm00001eb014210" "Zm00001eb327190" "Zm00001eb075520"
[29] "Zm00001eb212800" "Zm00001eb057440" "Zm00001eb249860" "Zm00001eb189370"
[33] "Zm00001eb180830" "Zm00001eb313510" "Zm00001eb037570" "Zm00001eb126890"
[37] "Zm00001eb092580" "Zm00001eb289580" "Zm00001eb189300" "Zm00001eb017960"
[41] "Zm00001eb165300"
> 

###### Barplot is better 

library(ggplot2)
library(dplyr)


A2_NTS2_NTS2_1 = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS2_NTS2_1.csv", row.names = 1, check.names = FALSE)
A2_NTS3_NTS3_1 = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS3_NTS3_1.csv", row.names = 1, check.names = FALSE)
A2_NTS4_NTS4_1 = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS4_NTS4_1_PreNormalization.csv", row.names = 1, check.names = FALSE)
A2_NTS2_NTS2_1 <- rename_wells(A2_NTS2_NTS2_1, "NTS2-NTS2")
A2_NTS3_NTS3_1 <- rename_wells(A2_NTS3_NTS3_1, "NTS3-NTS3")
A2_NTS4_NTS4_1 <- rename_wells(A2_NTS4_NTS4_1, "NTS4-NTS4")

controls_by_plate <- split(
  metadata$Array.Well[metadata$SampleID == "mCherry"],
  metadata$Assay.Plate[metadata$SampleID == "mCherry"]
)

library(ggplot2)
library(dplyr)


############################################################
## PLOT A2 EXPRESSION FOR 19 TF SAMPLES
## Normalize each plate separately and show mCherry average
############################################################

library(ggplot2)
library(dplyr)

# ----------------------------------------------------------
# 1. Define the gene and sample IDs to plot
# ----------------------------------------------------------

gene_to_plot <- "Zm00001eb360250"


# ----------------------------------------------------------
# 2. Collect the three A2 plate datasets
# ----------------------------------------------------------
# Assumes these datasets have already been loaded and renamed
# using your existing rename_wells() function.
#
# Each plate should contain a column named "mCherry".

A2_plates <- list(
  "NTS2-NTS2" = A2_NTS2_NTS2_1,
  "NTS3-NTS3" = A2_NTS3_NTS3_1,
  "NTS4-NTS4" = A2_NTS4_NTS4_1
)

# ----------------------------------------------------------
# 3. Identify genes to exclude using metadata column 6
# ----------------------------------------------------------

excluded_genes <- unlist(
  strsplit(
    iconv(
      as.character(metadata[, 6]),
      from = "",
      to = "UTF-8",
      sub = ""
    ),
    ",\\s*"
  ),
  use.names = FALSE
)

excluded_genes <- trimws(excluded_genes)
excluded_genes <- unique(
  excluded_genes[!is.na(excluded_genes) & excluded_genes != ""]
)

# ----------------------------------------------------------
# 4. Filter and normalize each plate separately
# ----------------------------------------------------------
# Apply your specified calculation:
# normalized expression = counts / column sum * 1,000,000

A2_TPM_plates <- lapply(A2_plates, function(mat) {

  # Convert to a numeric matrix while preserving names
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"

  # Remove genes listed in metadata column 6
  mat <- mat[
    !(rownames(mat) %in% excluded_genes),
    ,
    drop = FALSE
  ]

  # Calculate each column's library size separately
  library_sizes <- colSums(mat, na.rm = TRUE)

  # Normalize this plate independently
  normalized_mat <- sweep(
    mat,
    MARGIN = 2,
    STATS = library_sizes,
    FUN = "/"
  ) * 1e6

  # Avoid division by zero for empty columns
  normalized_mat[, library_sizes == 0] <- NA_real_

  normalized_mat
})

# ----------------------------------------------------------
# 5. Extract expression for the selected samples
# ----------------------------------------------------------

sample_data_list <- list()

for (plate_name in names(A2_TPM_plates)) {

  mat <- A2_TPM_plates[[plate_name]]

  # Confirm that the target gene is present
  if (!gene_to_plot %in% rownames(mat)) {
    stop(
      paste(
        "Target gene", gene_to_plot,
        "was not found in plate", plate_name,
        "after filtering."
      )
    )
  }

  # Match using the sample ID before the pipe,
  # but retain the full original column name for plotting.
  sample_ids <- trimws(
    sub("\\s*\\|.*$", "", colnames(mat))
  )

  matched_cols <- sample_ids %in% IDs

  if (any(matched_cols)) {

    sample_data_list[[plate_name]] <- data.frame(
      Plate = plate_name,
      Sample = colnames(mat)[matched_cols],
      Expression = as.numeric(
        mat[gene_to_plot, matched_cols, drop = TRUE]
      ),
      stringsAsFactors = FALSE
    )
  }
}

# Combine samples from all three plates
sample_values <- bind_rows(sample_data_list)

# Check that all requested samples were found
found_IDs <- trimws(
  sub("\\s*\\|.*$", "", sample_values$Sample)
)

missing_IDs <- setdiff(IDs, unique(found_IDs))

if (length(missing_IDs) > 0) {
  warning(
    "These sample IDs were not found: ",
    paste(missing_IDs, collapse = ", ")
  )
}

# ----------------------------------------------------------
# 6. Calculate the average mCherry expression
# ----------------------------------------------------------
# Extract the normalized mCherry value from each plate.
# Then average the available plate-level values.

mCherry_values <- sapply(
  A2_TPM_plates,
  function(mat) {

    if (
      gene_to_plot %in% rownames(mat) &&
      "mCherry" %in% colnames(mat)
    ) {
      as.numeric(mat[gene_to_plot, "mCherry"])
    } else {
      NA_real_
    }
  }
)

mCherry_mean <- mean(mCherry_values, na.rm = TRUE)

if (!is.finite(mCherry_mean)) {
  stop("Could not calculate the average mCherry expression.")
}

cat("Target gene:", gene_to_plot, "\n")
cat("Number of selected samples found:", nrow(sample_values), "\n")
cat("Mean normalized mCherry expression:", mCherry_mean, "\n")

# ----------------------------------------------------------
# 7. Plot expression with full column names on the x-axis
# ----------------------------------------------------------
svg(
  "ZmIAA29_Acrosssamples_NEW.svg",
  width = 24,
  height = 12
)

expression_plot <- ggplot(
  sample_values,
  aes(x = Sample, y = Expression)
) +
  geom_col(
    fill = "#6495ed",
    width = 0.8,
    na.rm = TRUE
  ) +
  geom_hline(
    yintercept = mCherry_mean,
    color = "red",
    linetype = "dotted",
    linewidth = 1.2
  ) +
  labs(
    title = paste("Expression of", gene_to_plot),
    subtitle = paste(
      "Red dotted line = mean mCherry expression:",
      round(mCherry_mean, 2)
    ),
    x = "Flowering Time Associated TFs",
    y = "TPM"
  ) +
  theme_bw() +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 8
    ),
    axis.text.y = element_text(size = 14),
    axis.title = element_text(size = 14),
    plot.title = element_text(
      size = 14,
      face = "bold"
    ),
    plot.subtitle = element_text(size = 14)
  )

# Display the plot
print(expression_plot)
dev.off()








############################################################
## A2 EXPRESSION PLOT: FLOWERING-TIME-ASSOCIATED TF SAMPLES
## Both replicates displayed separately
## Each plate normalized separately
## Red dotted line = mean mCherry expression
############################################################

library(ggplot2)
library(dplyr)

# ==========================================================
# 1. SETTINGS
# ==========================================================

gene_to_plot <- "Zm00001eb360250"

IDs <- c(
  "S036682-65",
  "S036682-50",
  "S034674-11",
  "S034674-56",
  "S036682-25",
  "S031591-148",
  "S036682-758",
  "S034674-22",
  "S034674-21",
  "S034674-04",
  "S031591-134",
  "S034674-20",
  "S036682-147",
  "S036682-81",
  "S036682-94",
  "S036682-144",
  "S034674-269",
  "S034674-163",
  "S036682-220"
)

# ==========================================================
# 2. READ A2 DATASETS
# ==========================================================

A2_NTS2_NTS2_1 <- read.csv(
  "C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS2_NTS2_1.csv",
  row.names = 1,
  check.names = FALSE
)

A2_NTS3_NTS3_1 <- read.csv(
  "C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS3_NTS3_1.csv",
  row.names = 1,
  check.names = FALSE
)

A2_NTS4_NTS4_1 <- read.csv(
  "C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS4_NTS4_1_PreNormalization.csv",
  row.names = 1,
  check.names = FALSE
)

# ==========================================================
# 3. RENAME WELLS USING METADATA
# ==========================================================
# This assumes metadata and rename_wells() have already
# been created/loaded in your R session.

A2_NTS2_NTS2_1 <- rename_wells(
  A2_NTS2_NTS2_1,
  "NTS2-NTS2"
)

A2_NTS3_NTS3_1 <- rename_wells(
  A2_NTS3_NTS3_1,
  "NTS3-NTS3"
)

A2_NTS4_NTS4_1 <- rename_wells(
  A2_NTS4_NTS4_1,
  "NTS4-NTS4"
)

# ==========================================================
# 4. COLLECT PLATES
# ==========================================================

A2_plates <- list(
  "NTS2-NTS2" = A2_NTS2_NTS2_1,
  "NTS3-NTS3" = A2_NTS3_NTS3_1,
  "NTS4-NTS4" = A2_NTS4_NTS4_1
)

# ==========================================================
# 5. IDENTIFY GENES TO EXCLUDE
# ==========================================================
# Uses metadata column 6, following your original workflow.

excluded_genes <- unlist(
  strsplit(
    iconv(
      as.character(metadata[, 6]),
      from = "",
      to = "UTF-8",
      sub = ""
    ),
    ",\\s*"
  ),
  use.names = FALSE
)

excluded_genes <- unique(
  trimws(excluded_genes)
)

excluded_genes <- excluded_genes[
  !is.na(excluded_genes) & excluded_genes != ""
]

# ==========================================================
# 6. FILTER AND NORMALIZE EACH PLATE SEPARATELY
# ==========================================================
# Formula:
# counts / column sum * 1,000,000
#
# Note: this calculates CPM, not conventional TPM, because
# transcript-length scaling is not included.

A2_normalized_plates <- lapply(
  A2_plates,
  function(mat) {

    mat <- as.matrix(mat)
    storage.mode(mat) <- "numeric"

    # Exclude the specified genes
    mat <- mat[
      !(rownames(mat) %in% excluded_genes),
      ,
      drop = FALSE
    ]

    # Calculate library size for each column
    library_sizes <- colSums(
      mat,
      na.rm = TRUE
    )

    # Normalize each column independently
    normalized_mat <- sweep(
      mat,
      MARGIN = 2,
      STATS = library_sizes,
      FUN = "/"
    ) * 1e6

    # Handle zero-count columns
    normalized_mat[, library_sizes == 0] <- NA_real_

    normalized_mat
  }
)

# ==========================================================
# 7. EXTRACT BOTH REPLICATES FOR EACH SELECTED SAMPLE
# ==========================================================

sample_data_list <- list()

for (plate_name in names(A2_normalized_plates)) {

  mat <- A2_normalized_plates[[plate_name]]

  # Check target gene
  if (!gene_to_plot %in% rownames(mat)) {
    stop(
      paste(
        "Gene", gene_to_plot,
        "was not found in", plate_name,
        "after filtering."
      )
    )
  }

  # Extract the sample ID before the pipe.
  # Duplicate columns with identical labels are retained.
  sample_ids <- trimws(
    sub("\\s*\\|.*$", "", colnames(mat))
  )

  matched_cols <- sample_ids %in% IDs

  if (any(matched_cols)) {

    sample_data_list[[plate_name]] <- data.frame(
      Plate = plate_name,
      Sample_ID = sample_ids[matched_cols],
      Original_Label = colnames(mat)[matched_cols],
      Expression = as.numeric(
        mat[gene_to_plot, matched_cols, drop = TRUE]
      ),
      stringsAsFactors = FALSE
    )
  }
}

# Combine the selected samples from all plates
sample_values <- bind_rows(sample_data_list)

if (nrow(sample_values) == 0) {
  stop("No selected sample columns were found.")
}

# ==========================================================
# 8. ASSIGN UNIQUE REPLICATE LABELS
# ==========================================================
# Assign replicate numbers within each plate and sample ID.
# This ensures identically named columns display as separate
# bars, without changing or averaging their expression.

sample_values <- sample_values %>%
  group_by(Plate, Sample_ID) %>%
  mutate(
    Replicate = row_number(),
    Sample_Label = paste0(
      Original_Label,
      " | Replicate ",
      Replicate
    )
  ) %>%
  ungroup()

# Check which IDs were found
found_IDs <- unique(sample_values$Sample_ID)

missing_IDs <- setdiff(
  IDs,
  found_IDs
)

if (length(missing_IDs) > 0) {
  warning(
    "These sample IDs were not found: ",
    paste(missing_IDs, collapse = ", ")
  )
}

# Report number of samples and replicates
cat("\nNumber of selected columns:", nrow(sample_values), "\n")
cat("\nColumns per sample ID:\n")

print(
  sample_values %>%
    count(Sample_ID, name = "Number_of_replicates"),
  n = Inf
)

# ==========================================================
# 9. CALCULATE MEAN mCherry EXPRESSION
# ==========================================================
# Each plate has a column named "mCherry".
# Calculate its normalized expression on each plate, then
# average the three plate-level values.

mCherry_values <- sapply(
  A2_normalized_plates,
  function(mat) {

    if (
      gene_to_plot %in% rownames(mat) &&
      "mCherry" %in% colnames(mat)
    ) {
      as.numeric(mat[gene_to_plot, "mCherry"])
    } else {
      NA_real_
    }
  }
)

mCherry_mean <- mean(
  mCherry_values,
  na.rm = TRUE
)

if (!is.finite(mCherry_mean)) {
  stop(
    "Could not calculate the mean mCherry expression. ",
    "Check the target gene and mCherry columns."
  )
}

cat("\nTarget gene:", gene_to_plot, "\n")

cat("\nNormalized mCherry expression by plate:\n")
print(mCherry_values)

cat(
  "\nMean mCherry expression:",
  round(mCherry_mean, 4),
  "\n"
)

# ==========================================================
# 10. PLOT EXPRESSION
# ==========================================================

expression_plot <- ggplot(
  sample_values,
  aes(
    x = Sample_Label,
    y = Expression
  )
) +
  geom_col(
    fill = "#6495ED",
    width = 0.8,
    na.rm = TRUE
  ) +
  geom_hline(
    yintercept = mCherry_mean,
    color = "red",
    linetype = "dotted",
    linewidth = 1.2
  ) +
  labs(
    title = paste("Expression of", gene_to_plot),
    subtitle = paste0(
      "Red dotted line = mean mCherry expression (",
      round(mCherry_mean, 2),
      ")"
    ),
    x = "Flowering-time-associated TF samples",
    y = "Normalized expression (CPM)"
  ) +
  theme_bw() +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 8
    ),
    axis.text.y = element_text(size = 14),
    axis.title = element_text(size = 14),
    plot.title = element_text(
      size = 14,
      face = "bold"
    ),
    plot.subtitle = element_text(size = 14)
  )

# ==========================================================
# 11. SAVE AND DISPLAY THE PLOT
# ==========================================================

ggsave(
  filename = "ZmIAA29_Acrosssamples.svg",
  plot = expression_plot,
  device = "svg",
  width = 24,
  height = 12
)

print(expression_plot)



































































































































































































































#### average_replicates <- function(df, plate_name) {
#
  # Remove gene-ID column if it is still stored as a column
  if ("X" %in% colnames(df)) {
    rownames(df) <- as.character(df$X)
    df$X <- NULL
  }

  # Exclude mCherry controls, including automatically suffixed names
  control_cols <- grepl(
    "^mCherry(\\.[0-9]+)?$",
    colnames(df)
  )

  df_TF <- df[, !control_cols, drop = FALSE]

  if (ncol(df_TF) == 0) {
    stop("No TF columns found for plate: ", plate_name)
  }

  # Identify replicate groups
  full_names <- colnames(df_TF)

  sample_names <- sub(
    "\\.[0-9]+$",
    "",
    full_names
  )

  # Check replicate counts
  replicate_counts <- table(sample_names)

  bad_replicates <- replicate_counts[
    replicate_counts != 2
  ]

  if (length(bad_replicates) > 0) {
    cat(
      "\nReplicate-count problem in plate:",
      plate_name, "\n"
    )
    print(bad_replicates)

    stop(
      "Expected exactly 2 replicates per TF sample in ",
      plate_name
    )
  }

  cat(
    "\nReplicate check passed for ",
    plate_name,
    ": ",
    length(replicate_counts),
    " TF samples, 2 replicates each.\n",
    sep = ""
  )

  # Average replicate columns
  unique_names <- unique(sample_names)

  averaged <- do.call(
    cbind,
    lapply(unique_names, function(nm) {
      cols <- which(sample_names == nm)

      rowMeans(
        df_TF[, cols, drop = FALSE],
        na.rm = TRUE
      )
    })
  )

  rownames(averaged) <- rownames(df_TF)
  colnames(averaged) <- unique_names

  as.data.frame(
    averaged,
    check.names = FALSE
  )
}

# Run averaging once per plate
TF_avg_by_plate <- Map(
  function(df, plate_name) {
    average_replicates(df, plate_name)
  },
  datasets,
  names(datasets)
)


names(TF_avg_by_plate) <- names(datasets)
