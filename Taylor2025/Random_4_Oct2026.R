############################################################
# TOPGO BIOLOGICAL PROCESS ENRICHMENT HEATMAP
#
# Objective:
#   Select the top 50 BP GO terms significant in at least
#   TWO distinct TF sample columns.
#
# Criteria:
#   1. Ontology = BP
#   2. Fisher's exact test p-value <= 0.05
#   3. Significant in >= 2 distinct TF samples
#   4. Rank by number of distinct TF samples
#   5. Display the top 50 GO terms
#
# Heatmap:
#   Rows    = GO terms
#   Columns = TF samples (Plate | Sample)
#   Values  = -log10(Fisher's p-value), capped at 4
#   Clustering = Ward.D2
############################################################


############################
# 1. LOAD PACKAGES
############################

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(viridis)


############################
# 2. LOAD TOPGO RESULTS
############################

load("GO_analysis.RData")

# Expected object:
# topGO_results
#
# Expected nested structure:
# topGO_results[[Plate]][[Sample]]
#
# Each sample table should contain:
# GO.ID, Term, Fishers, Ontology


############################
# 3. COMBINE RESULTS ACROSS PLATES AND SAMPLES
############################

GO_BP_all <- bind_rows(
  lapply(names(topGO_results), function(plate_name) {

    plate_results <- topGO_results[[plate_name]]

    bind_rows(
      lapply(names(plate_results), function(sample_name) {

        sample_results <- as.data.frame(
          plate_results[[sample_name]]
        )

        sample_results %>%
          mutate(
            Plate = plate_name,
            Sample = sample_name,
            TF_sample = paste(
              plate_name,
              sample_name,
              sep = " | "
            ),
            Fishers = suppressWarnings(
              as.numeric(as.character(Fishers))
            )
          )
      })
    )
  })
)


############################
# 4. FILTER TO BIOLOGICAL PROCESS
############################

GO_BP_all <- GO_BP_all %>%
  filter(
    Ontology == "BP",
    !is.na(GO.ID),
    !is.na(Term),
    !is.na(Fishers),
    Fishers >= 0,
    Fishers <= 1
  )

cat(
  "Total BP result rows:",
  nrow(GO_BP_all),
  "\n"
)

cat(
  "Distinct TF sample columns:",
  n_distinct(GO_BP_all$TF_sample),
  "\n"
)


############################
# 5. FILTER SIGNIFICANT GO RESULTS
############################

# A GO term must have Fisher's p <= 0.05 within
# an individual TF sample to be counted as significant.

GO_BP_sig <- GO_BP_all %>%
  filter(Fishers <= 0.05) %>%
  group_by(
    Plate,
    Sample,
    TF_sample,
    GO.ID
  ) %>%
  summarise(
    Term = first(Term),
    Fishers = min(Fishers),
    .groups = "drop"
  ) %>%
  mutate(
    negLogP = pmin(
      -log10(pmax(Fishers, .Machine$double.xmin)),
      4
    )
  )

cat(
  "Significant BP result rows:",
  nrow(GO_BP_sig),
  "\n"
)

cat(
  "TF samples with at least one significant BP term:",
  n_distinct(GO_BP_sig$TF_sample),
  "\n"
)


############################
# 6. COUNT DISTINCT TF SAMPLES PER GO TERM
############################

# Count a GO term once per distinct TF sample column.
# Plate | Sample prevents samples from different plates
# from being accidentally counted as the same sample.

GO_term_frequency <- GO_BP_sig %>%
  distinct(
    TF_sample,
    GO.ID,
    Term
  ) %>%
  count(
    GO.ID,
    Term,
    name = "n_TF_samples"
  ) %>%
  arrange(
    desc(n_TF_samples),
    Term,
    GO.ID
  )

cat(
  "Unique significant BP GO terms:",
  nrow(GO_term_frequency),
  "\n"
)

## 672 Unique BP GO Terms 

############################
# 7. KEEP TERMS SIGNIFICANT IN AT LEAST TWO SAMPLES
############################

GO_terms_at_least_2TF <- GO_term_frequency %>%
  filter(n_TF_samples >= 2) %>%
  arrange(
    desc(n_TF_samples),
    Term,
    GO.ID
  )

cat(
  "GO terms significant in >= 2 distinct TF samples:",
  nrow(GO_terms_at_least_2TF),
  "\n"
)

## 509 GO Terms in 2 distinct TF samples 


############################
# 8. SELECT THE TOP 50 TERMS
############################

terms_at_least_2 <- GO_terms_at_least_2TF %>%
  slice_head(n = 50)

cat(
  "GO terms selected for the heatmap:",
  nrow(terms_at_least_2),
  "\n"
)

if (nrow(terms_at_least_2) > 0) {
  cat(
    "Minimum recurrence among selected terms:",
    min(terms_at_least_2$n_TF_samples),
    "TF samples\n"
  )

  cat(
    "Maximum recurrence among selected terms:",
    max(terms_at_least_2$n_TF_samples),
    "TF samples\n"
  )
}

# Print the selected GO terms and their recurrence counts.
print(
  terms_at_least_2 %>%
    select(
      GO.ID,
      Term,
      n_TF_samples
    ),
  n = 50
)


############################
# 9. BUILD THE HEATMAP MATRIX
############################

if (nrow(terms_at_least_2) == 0) {

  stop(
    "No BP GO terms are significant in at least two TF samples."
  )

}

# Preserve the frequency ranking in the matrix row order.
selected_GO_IDs <- terms_at_least_2$GO.ID

# Include TF samples with at least one significant BP term
# among the selected GO terms.
selected_sample_data <- GO_BP_sig %>%
  filter(GO.ID %in% selected_GO_IDs)

active_samples <- sort(
  unique(selected_sample_data$TF_sample)
)

# Rows = GO terms; columns = distinct TF samples.
# A zero indicates that the term did not meet p <= 0.05
# for that sample.

GO_matrix <- matrix(
  0,
  nrow = length(selected_GO_IDs),
  ncol = length(active_samples),
  dimnames = list(
    paste0(
      terms_at_least_2$Term,
      " [",
      terms_at_least_2$GO.ID,
      "]"
    ),
    active_samples
  )
)

# Prepare significant values for matrix filling.
matrix_data <- selected_sample_data %>%
  group_by(
    GO.ID,
    TF_sample
  ) %>%
  summarise(
    negLogP = max(negLogP),
    .groups = "drop"
  )

row_indices <- match(
  matrix_data$GO.ID,
  selected_GO_IDs
)

col_indices <- match(
  matrix_data$TF_sample,
  active_samples
)

valid_indices <- !is.na(row_indices) &
  !is.na(col_indices)

GO_matrix[
  cbind(
    row_indices[valid_indices],
    col_indices[valid_indices]
  )
] <- matrix_data$negLogP[valid_indices]

# Remove any all-zero rows or columns.
# This should not remove selected terms because each selected
# term must be significant in at least two TF samples.

GO_matrix <- GO_matrix[
  rowSums(GO_matrix > 0) > 0,
  colSums(GO_matrix > 0) > 0,
  drop = FALSE
]

cat(
  "Final heatmap GO term rows:",
  nrow(GO_matrix),
  "\n"
)

cat(
  "Final heatmap TF sample columns:",
  ncol(GO_matrix),
  "\n"
)


############################
# 10. GENERATE THE HEATMAP
############################

heatmap_colors <- circlize::colorRamp2(
  c(0, 1, 2, 4),
  viridis::viridis(4)
)

ht <- ComplexHeatmap::Heatmap(
  GO_matrix,

  name = "-log10(p)",

  col = heatmap_colors,

  column_title = paste0(
    "Top 50 BP GO Terms Significant in >= 2 TF Samples",
    "\nFisher's p <= 0.05"
  ),

  row_title = "Biological Process GO Terms",

  cluster_rows = TRUE,
  clustering_method_rows = "ward.D2",

  cluster_columns = TRUE,
  clustering_method_columns = "ward.D2",

  show_row_names = TRUE,
  show_column_names = TRUE,

  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 7),

  column_names_rot = 90,

  heatmap_legend_param = list(
    title = "-log10(Fisher p)",
    at = c(0, 1, 2, 3, 4),
    labels = c("0", "1", "2", "3", "4+")
  )
)

# Display heatmap in the active R graphics device.
ComplexHeatmap::draw(ht)


############################
# 11. SAVE THE HEATMAP AS SVG
############################

grDevices::svg(
  filename = "BP_GO_Top50_AtLeast2TF_WardD2.svg",
  width = 16,
  height = 12
)

ComplexHeatmap::draw(ht)

grDevices::dev.off()


############################
# 12. SAVE RESULTS
############################

write.csv(
  GO_term_frequency,
  "BP_GO_Term_Frequency_All.csv",
  row.names = FALSE
)

write.csv(
  GO_terms_at_least_2TF,
  "BP_GO_Terms_Significant_AtLeast2TF.csv",
  row.names = FALSE
)

write.csv(
  terms_at_least_2,
  "BP_GO_Top50_AtLeast2TF.csv",
  row.names = FALSE
)

write.csv(
  GO_matrix,
  "BP_GO_Top50_AtLeast2TF_HeatmapMatrix.csv",
  row.names = TRUE
)

cat("\nAnalysis complete.\n")
cat("Heatmap saved: BP_GO_Top50_AtLeast2TF_WardD2.svg\n")


############################################################
# 13. SUMMARY STATISTICS FOR BP GO ENRICHMENT
############################################################

############################
# 1. TOTAL NUMBER OF TF SAMPLES ANALYZED
############################

# Count unique Plate | Sample combinations represented
# in the original GO analysis results.

all_TF_samples <- GO_BP_all %>%
  distinct(TF_sample)

n_TFs_analyzed <- nrow(all_TF_samples)

cat(
  "\n1. Number of TF samples analyzed:",
  n_TFs_analyzed,
  "\n"
)


############################
# 2. TF SAMPLES WITH AT LEAST ONE QUALIFYING GO TERM
############################

# A qualifying GO term:
#   - Has Fisher's p <= 0.05 in that TF sample
#   - Occurs in at least two distinct TF samples overall

qualifying_GO_observations <- GO_BP_sig %>%
  inner_join(
    GO_terms_at_least_2TF %>%
      select(GO.ID),
    by = "GO.ID"
  ) %>%
  distinct(TF_sample, GO.ID, Term)

TFs_with_qualifying_GO <- qualifying_GO_observations %>%
  distinct(TF_sample)

n_TFs_with_qualifying_GO <- nrow(TFs_with_qualifying_GO)

cat(
  "2. TF samples with at least one qualifying BP GO term:",
  n_TFs_with_qualifying_GO,
  "\n"
)

# Percentage of analyzed TF samples
percent_TFs_with_qualifying_GO <-
  100 * n_TFs_with_qualifying_GO / n_TFs_analyzed

cat(
  "   Percentage of analyzed TF samples:",
  round(percent_TFs_with_qualifying_GO, 2),
  "%\n"
)


############################
# 3. TOTAL NUMBER OF UNIQUE BP GO TERMS
############################

# All unique BP GO terms returned by topGO,
# before applying the p-value cutoff.

n_total_BP_GO_terms <- GO_BP_all %>%
  distinct(GO.ID) %>%
  nrow()

# Unique BP GO terms significant at p <= 0.05
n_significant_BP_GO_terms <- GO_BP_sig %>%
  distinct(GO.ID) %>%
  nrow()

# Unique significant BP GO terms found in >= 2 TF samples
n_BP_GO_terms_at_least_2TF <- GO_terms_at_least_2TF %>%
  distinct(GO.ID) %>%
  nrow()

cat(
  "\n3. Total unique BP GO terms tested/reported:",
  n_total_BP_GO_terms,
  "\n"
)

cat(
  "   Unique BP GO terms significant at p <= 0.05:",
  n_significant_BP_GO_terms,
  "\n"
)

cat(
  "   Unique significant BP GO terms present in >= 2 TF samples:",
  n_BP_GO_terms_at_least_2TF,
  "\n"
)


############################
# 4. MAXIMUM NUMBER OF QUALIFYING GO TERMS PER TF SAMPLE
############################

# Count the number of distinct qualifying GO terms
# in each TF sample.

GO_terms_per_TF <- qualifying_GO_observations %>%
  count(
    TF_sample,
    name = "n_qualifying_BP_GO_terms"
  )

# Include TF samples with zero qualifying terms.
GO_terms_per_TF <- all_TF_samples %>%
  left_join(
    GO_terms_per_TF,
    by = "TF_sample"
  ) %>%
  mutate(
    n_qualifying_BP_GO_terms = coalesce(
      n_qualifying_BP_GO_terms,
      0L
    )
  )

max_GO_terms_per_TF <- max(
  GO_terms_per_TF$n_qualifying_BP_GO_terms
)

cat(
  "\n4. Maximum number of qualifying BP GO terms in one TF sample:",
  max_GO_terms_per_TF,
  "\n"
)

# Identify the TF sample(s) with the maximum
TFs_with_max_GO_terms <- GO_terms_per_TF %>%
  filter(
    n_qualifying_BP_GO_terms == max_GO_terms_per_TF
  )

cat("\nTF sample(s) with the maximum number of qualifying GO terms:\n")


############################
# 5. OPTIONAL: FULL DISTRIBUTION OF GO TERMS PER TF
############################

GO_terms_per_TF_summary <- GO_terms_per_TF %>%
  summarise(
    Total_TF_samples = n(),
    TF_samples_with_qualifying_terms = sum(
      n_qualifying_BP_GO_terms > 0
    ),
    TF_samples_with_zero_qualifying_terms = sum(
      n_qualifying_BP_GO_terms == 0
    ),
    Mean_terms_per_TF = mean(
      n_qualifying_BP_GO_terms
    ),
    Median_terms_per_TF = median(
      n_qualifying_BP_GO_terms
    ),
    Maximum_terms_per_TF = max(
      n_qualifying_BP_GO_terms
    )
  )

cat("\nSummary of qualifying BP GO terms per TF sample:\n")
print(GO_terms_per_TF_summary)


############################
# 6. SAVE SUMMARY OUTPUTS
############################

GO_analysis_summary <- data.frame(
  Metric = c(
    "TF samples analyzed",
    "TF samples with at least one qualifying BP GO term",
    "Percentage of TF samples with qualifying GO terms",
    "Total unique BP GO terms",
    "Unique BP GO terms significant at p <= 0.05",
    "Unique significant BP GO terms present in >= 2 TF samples",
    "Maximum qualifying BP GO terms per TF sample"
  ),
  Value = c(
    n_TFs_analyzed,
    n_TFs_with_qualifying_GO,
    round(percent_TFs_with_qualifying_GO, 2),
    n_total_BP_GO_terms,
    n_significant_BP_GO_terms,
    n_BP_GO_terms_at_least_2TF,
    max_GO_terms_per_TF
  )
)

print(GO_analysis_summary, row.names = FALSE)

write.csv(
  GO_analysis_summary,
  "BP_GO_Analysis_Summary.csv",
  row.names = FALSE
)

write.csv(
  GO_terms_per_TF,
  "BP_GO_Terms_Per_TF_Sample.csv",
  row.names = FALSE
)

cat("\nSummary saved to BP_GO_Analysis_Summary.csv\n")

############################
# FIND TF SAMPLES WITH SIGNIFICANT PHOTOPERIODISM GO TERMS
############################

photoperiodism_samples <- GO_BP_sig %>%
  filter(
    grepl("photoperiodism", Term, ignore.case = TRUE)
  ) %>%
  distinct(
    Plate,
    Sample,
    TF_sample,
    GO.ID,
    Term,
    Fishers
  ) %>%
  arrange(Fishers)

# Print all matching TF sample columns
print(photoperiodism_samples, n = Inf)

# Extract just the heatmap column names
photoperiodism_columns <- unique(
  photoperiodism_samples$TF_sample
)

print(photoperiodism_columns)

# Count the number of distinct TF samples
length(photoperiodism_columns)

# Extract only the sample IDs
photoperiodism_S0_IDs <- sub(
  ".*\\|\\s*",
  "",
  photoperiodism_columns
)

# Print the list
print(photoperiodism_S0_IDs)

# Optional: remove duplicates
photoperiodism_S0_IDs <- unique(photoperiodism_S0_IDs)

# View as a character vector
photoperiodism_S0_IDs