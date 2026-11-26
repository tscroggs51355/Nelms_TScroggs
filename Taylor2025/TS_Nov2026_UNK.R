
# Set working directory, Reads calculated
Full Flow Cell 11/13/2026

setwd("C:/Users/taylo/Desktop/TFAtlas")

# Find all tab.summary files in directory
summary_files <- list.files(
  path = getwd(),
  pattern = "\\.tab\\.summary$",
  full.names = TRUE
)

# Read and combine all tab.summary files
reads_list <- lapply(summary_files, function(file) {

  reads <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    row.names = 1,
    check.names = FALSE
  )

  # Clean sample names
  colnames(reads) <- substr(
    colnames(reads),
    12,
    nchar(colnames(reads)) - 4
  )

  colnames(reads) <- gsub(
    "_S[0-9]+_L[0-9]+",
    "",
    colnames(reads)
  )

  colnames(reads) <- gsub("\\.", "-", colnames(reads))

  reads
})

# Identify UMI count files that are 0 KB
zero_kb_files <- files[
  file.info(file.path(dir, files))$size == 0
]

# Extract and clean sample names from the zero-KB UMI files
zero_kb_samples <- sub(
  "\\.bam\\.featureCounts\\.tsv$",
  "",
  basename(zero_kb_files)
)

zero_kb_samples <- gsub(
  "_S[0-9]+_L[0-9]+",
  "",
  zero_kb_samples
)

# Separate reads_list into two lists
reads_list_0kb <- lapply(reads_list, function(x) {
  x[, colnames(x) %in% zero_kb_samples, drop = FALSE]
})

reads_list <- lapply(reads_list, function(x) {
  x[, !colnames(x) %in% zero_kb_samples, drop = FALSE]
})


# Combine all files by columns (samples)
reads_XX <- do.call(cbind, reads_list)

# Check combined data
dim(reads_XX)
head(reads_XX)

# Match samples between A2 and reads_XX
valid_cols <- intersect(colnames(A2), colnames(reads_XX))

A2 <- A2[, valid_cols, drop = FALSE]
reads_XX <- reads_XX[, valid_cols, drop = FALSE]

# Ensure identical column order
reads_XX <- reads_XX[, match(colnames(A2), colnames(reads_XX)), 
                     drop = FALSE]

# Calculate Reads per UMI
RperU_vec <- as.numeric(reads_XX["Assigned", ]) / colSums(A2)

# Assign sample names
names(RperU_vec) <- colnames(A2)

# Convert to data frame
RperU <- data.frame(
  Sample = names(RperU_vec),
  Reads_per_UMI = RperU_vec
)

# Plot Reads per UMI
svg("ReadsPerUMIBarplot_2813Samples.svg", width = 36, height = 12)

barplot(
  RperU_vec,
  las = 2,
  col = "hotpink",
  border = NA,
  main = "Reads per UMI",
  ylab = "Reads per UMI",
  cex.names = 0.7
)

dev.off()

# Save Reads per UMI
write.csv(
  RperU,
  "ReadsPerUMI_2813Samples.csv"
)

# Generate QC summary
qc_df <- data.frame(
  well = colnames(A2),
  UMIcounts = colSums(A2),
  gene_counts = colSums(A2 > 0),
  ReadsperUMI = as.numeric(RperU[colnames(A2), 1]),
  UMI_per_gene = colSums(A2) / colSums(A2 > 0),
  row.names = NULL
)

write.csv(
  qc_df,
  "QC_summary_FullFlowCell.csv",
  row.names = FALSE
)

# Summaries by quadrant
summary(colSums(A2[, grep("A", colnames(A2)), drop = FALSE]))
summary(colSums(A2[, grep("B", colnames(A2)), drop = FALSE]))
summary(colSums(A2[, grep("C", colnames(A2)), drop = FALSE]))
summary(colSums(A2[, grep("D", colnames(A2)), drop = FALSE]))

# Overall summary
summary(colSums(A2))

> # Summaries by quadrant
> summary(colSums(A2[, grep("A", colnames(A2)), drop = FALSE]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   7023  103211  191252  248701  325380 2648592 
> summary(colSums(A2[, grep("B", colnames(A2)), drop = FALSE]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   7018  110220  227221  295228  406889 2114269 
> summary(colSums(A2[, grep("C", colnames(A2)), drop = FALSE]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   7362   94024  229651  303415  423465 1943790 
> summary(colSums(A2[, grep("D", colnames(A2)), drop = FALSE]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   2060  134913  247065  347152  456494 2216647 
> 
> # Overall summary
> summary(colSums(A2))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   2060  109943  218476  297001  395356 2648592 

### Issue with the full flow cell QC Rerunning on Novoember 13th scritp 
