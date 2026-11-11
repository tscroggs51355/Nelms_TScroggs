## Rerunning Analysis with updated Gene.models 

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



A2_NTS2_NTS2_1 = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS2_NTS2_1.csv", row.names = 1, check.names = FALSE)
A2_NTS3_NTS3_1 = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS3_NTS3_1.csv", row.names = 1, check.names = FALSE)
A2_NTS4_NTS4_1 = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/PreNormalization/A2_NTS4_NTS4_1_PreNormalization.csv", row.names = 1, check.names = FALSE)

controls_by_plate <- split(
  metadata$Array.Well[metadata$SampleID == "mCherry"],
  metadata$Assay.Plate[metadata$SampleID == "mCherry"]
)

A2 <- A2_NTS2_NTS2_1[
  !(rownames(A2_NTS2_NTS2_1) %in%
      unlist(strsplit(
        iconv(metadata[, 6], from = "", to = "UTF-8", sub = ""),
        ",\\s*"
      ))),
]

TPM = sweep(A2, 2, colSums(A2), '/')*10^6
logTPM = log10(TPM+100)
logTPMf = logTPM[rowSums(A2 >= 10) >= 2,]

controls <- controls_by_plate[["NTS2-NTS2"]]


Tubes = list(A = unlist(sapply(LETTERS[seq(1,16,2)], function(xz) { paste(xz, c(paste('0', 2:9, sep = ''), 10:12), sep = '') }, simplify=F)),
	B = unlist(sapply(LETTERS[seq(2,16,2)], function(xz) { paste(xz, c(paste('0', 2:9, sep = ''), 10:12), sep = '') }, simplify=F)),
	C = unlist(sapply(LETTERS[seq(1,16,2)], function(xz) { paste(xz, 13:23, sep = '') }, simplify=F)),
	D = unlist(sapply(LETTERS[seq(2,16,2)], function(xz) { paste(xz, 13:23, sep = '') }, simplify=F)))

normalize = function(crossval = NULL, Z = logTPM, filt = rowSums(A2 >= 10) >= 2, tubespecific = T) {
      if (is.null(crossval)) {
            cnt = controls
      } else {
            cnt = controls[-crossval]
      }

      for (i in 1:length(Tubes)) {  # subtract the mean logTPM value for the controls; this was run separately for each of the four tubes to reduce tube-specific biases
            Z[, colnames(Z) %in% Tubes[[i]]] = sweep(Z[, colnames(Z) %in% Tubes[[i]]], 1, rowMeans(Z[, (colnames(Z) %in% Tubes[[i]]) & (colnames(Z) %in% cnt)]), '-')
      }

      if (is.null(crossval)) {
            return(Z[filt,])
      } else {
            return(Z[filt,controls[!(controls %in% cnt)]])
      }
}

set.seed(1)
CVs2 = sapply(1:choose(24,2), function(i) { normalize(combn(1:24,2)[,i]) }, simplify=F)  # run the cross validation excluding each of the 12 control pairs, one-by-one (leave 1 out cross validation)
corNull2 = unlist(lapply(CVs2, function(xx) { cor(xx[,1], xx[,2]) }))  # correlation between the replicate control samples, using the controls that were not used for normalization during cross validation
sameTubeCV = apply(sub('_.+','',combn(paste(sapply(controls, function(xx) { LETTERS[which(unlist(lapply(Tubes, function(yy) { xx %in% yy })))] }),1:24, sep = '_'),2)), 2, function(xx2) { xx2[1] == xx2[2] })

corNull2[!sameTubeCV]  # << this is what is plotted as the negative controls in that histogram. !sameTubeCV removes control pairs that were both from the same tube, as the normalization is noisy when dropping the number of control samples by 2 (a more sophisticated approach should be less prone to this)


Z_NTS2_NTS2_1 = normalize() 

## 
A2 <- A2_NTS3_NTS3_1[
  !(rownames(A2_NTS3_NTS3_1) %in%
      unlist(strsplit(
        iconv(metadata[, 6], from = "", to = "UTF-8", sub = ""),
        ",\\s*"
      ))),
]

TPM = sweep(A2, 2, colSums(A2), '/')*10^6
logTPM = log10(TPM+100)
logTPMf = logTPM[rowSums(A2 >= 10) >= 2,]

controls <- controls_by_plate[["NTS3-NTS3"]]


Tubes = list(A = unlist(sapply(LETTERS[seq(1,16,2)], function(xz) { paste(xz, c(paste('0', 2:9, sep = ''), 10:12), sep = '') }, simplify=F)),
	B = unlist(sapply(LETTERS[seq(2,16,2)], function(xz) { paste(xz, c(paste('0', 2:9, sep = ''), 10:12), sep = '') }, simplify=F)),
	C = unlist(sapply(LETTERS[seq(1,16,2)], function(xz) { paste(xz, 13:23, sep = '') }, simplify=F)),
	D = unlist(sapply(LETTERS[seq(2,16,2)], function(xz) { paste(xz, 13:23, sep = '') }, simplify=F)))

normalize = function(crossval = NULL, Z = logTPM, filt = rowSums(A2 >= 10) >= 2, tubespecific = T) {
      if (is.null(crossval)) {
            cnt = controls
      } else {
            cnt = controls[-crossval]
      }

      for (i in 1:length(Tubes)) {  # subtract the mean logTPM value for the controls; this was run separately for each of the four tubes to reduce tube-specific biases
            Z[, colnames(Z) %in% Tubes[[i]]] = sweep(Z[, colnames(Z) %in% Tubes[[i]]], 1, rowMeans(Z[, (colnames(Z) %in% Tubes[[i]]) & (colnames(Z) %in% cnt)]), '-')
      }

      if (is.null(crossval)) {
            return(Z[filt,])
      } else {
            return(Z[filt,controls[!(controls %in% cnt)]])
      }
}

set.seed(1)
CVs2 = sapply(1:choose(24,2), function(i) { normalize(combn(1:24,2)[,i]) }, simplify=F)  # run the cross validation excluding each of the 12 control pairs, one-by-one (leave 1 out cross validation)
corNull2 = unlist(lapply(CVs2, function(xx) { cor(xx[,1], xx[,2]) }))  # correlation between the replicate control samples, using the controls that were not used for normalization during cross validation
sameTubeCV = apply(sub('_.+','',combn(paste(sapply(controls, function(xx) { LETTERS[which(unlist(lapply(Tubes, function(yy) { xx %in% yy })))] }),1:24, sep = '_'),2)), 2, function(xx2) { xx2[1] == xx2[2] })

corNull2[!sameTubeCV]  # << this is what is plotted as the negative controls in that histogram. !sameTubeCV removes control pairs that were both from the same tube, as the normalization is noisy when dropping the number of control samples by 2 (a more sophisticated approach should be less prone to this)


Z_NTS3_NTS3_1= normalize() 

## 

A2 <- A2_NTS4_NTS4_1[
  !(rownames(A2_NTS4_NTS4_1) %in%
      unlist(strsplit(
        iconv(metadata[, 6], from = "", to = "UTF-8", sub = ""),
        ",\\s*"
      ))),
]

TPM = sweep(A2, 2, colSums(A2), '/')*10^6
logTPM = log10(TPM+100)
logTPMf = logTPM[rowSums(A2 >= 10) >= 2,]

controls <- controls_by_plate[["NTS4-NTS4"]]


Tubes = list(A = unlist(sapply(LETTERS[seq(1,16,2)], function(xz) { paste(xz, c(paste('0', 2:9, sep = ''), 10:12), sep = '') }, simplify=F)),
	B = unlist(sapply(LETTERS[seq(2,16,2)], function(xz) { paste(xz, c(paste('0', 2:9, sep = ''), 10:12), sep = '') }, simplify=F)),
	C = unlist(sapply(LETTERS[seq(1,16,2)], function(xz) { paste(xz, 13:23, sep = '') }, simplify=F)),
	D = unlist(sapply(LETTERS[seq(2,16,2)], function(xz) { paste(xz, 13:23, sep = '') }, simplify=F)))

normalize = function(crossval = NULL, Z = logTPM, filt = rowSums(A2 >= 10) >= 2, tubespecific = T) {
      if (is.null(crossval)) {
            cnt = controls
      } else {
            cnt = controls[-crossval]
      }

      for (i in 1:length(Tubes)) {  # subtract the mean logTPM value for the controls; this was run separately for each of the four tubes to reduce tube-specific biases
            Z[, colnames(Z) %in% Tubes[[i]]] = sweep(Z[, colnames(Z) %in% Tubes[[i]]], 1, rowMeans(Z[, (colnames(Z) %in% Tubes[[i]]) & (colnames(Z) %in% cnt)]), '-')
      }

      if (is.null(crossval)) {
            return(Z[filt,])
      } else {
            return(Z[filt,controls[!(controls %in% cnt)]])
      }
}

set.seed(1)
CVs2 = sapply(1:choose(24,2), function(i) { normalize(combn(1:24,2)[,i]) }, simplify=F)  # run the cross validation excluding each of the 12 control pairs, one-by-one (leave 1 out cross validation)
corNull2 = unlist(lapply(CVs2, function(xx) { cor(xx[,1], xx[,2]) }))  # correlation between the replicate control samples, using the controls that were not used for normalization during cross validation
sameTubeCV = apply(sub('_.+','',combn(paste(sapply(controls, function(xx) { LETTERS[which(unlist(lapply(Tubes, function(yy) { xx %in% yy })))] }),1:24, sep = '_'),2)), 2, function(xx2) { xx2[1] == xx2[2] })

corNull2[!sameTubeCV]  # << this is what is plotted as the negative controls in that histogram. !sameTubeCV removes control pairs that were both from the same tube, as the normalization is noisy when dropping the number of control samples by 2 (a more sophisticated approach should be less prone to this)

Z_NTS4_NTS4_1= normalize() 


#######
write.csv(Z_NTS2_NTS2_1, "Z_NTS2_NTS2_1_Normalized_Unfiltered_OCT26.csv")
write.csv(Z_NTS3_NTS3_1, "Z_NTS3_NTS3_1_Normalized_Unfiltered_OCT26.csv")
write.csv(Z_NTS4_NTS4_1, "Z_NTS4_NTS4_1_Normalized_Unfiltered_OCT26.csv")

setwd("C:/Users/taylo/Desktop/TF Project Master Doucments") 


Z_NTS2_NTS2_1 <- read.csv("Z_NTS2_NTS2_1_Normalized_Unfiltered_OCT26.csv")
Z_NTS3_NTS3_1 <- read.csv("Z_NTS3_NTS3_1_Normalized_Unfiltered_OCT26.csv")
Z_NTS4_NTS4_1 <- read.csv("Z_NTS4_NTS4_1_Normalized_Unfiltered_OCT26.csv")


rename_wells <- function(df, plate_name) {

  new_names <- vapply(colnames(df), function(well) {

    idx <- which(
      metadata$Assay.Plate == plate_name &
        metadata$Array.Well == well
    )

    if (length(idx) == 1) {

      sample_id <- as.character(metadata$SampleID[idx])
      gene_model <- as.character(metadata$Gene.model[idx])

      # Keep mCherry controls labeled as mCherry
      if (!is.na(sample_id) && sample_id == "mCherry") {
        "mCherry"
      } else {
        paste(sample_id, gene_model, sep = " | ")
      }

    } else {
      warning("No unique match for ", plate_name, " / ", well)
      well
    }

  }, character(1))

  colnames(df) <- new_names
  df
}


# Rename columns for each plate
Z_NTS2_NTS2_1 <- rename_wells(
  Z_NTS2_NTS2_1, "NTS2-NTS2"
)

Z_NTS3_NTS3_1 <- rename_wells(
  Z_NTS3_NTS3_1, "NTS3-NTS3"
)

Z_NTS4_NTS4_1 <- rename_wells(
  Z_NTS4_NTS4_1, "NTS4-NTS4"
)


# ==================================================
# 2. Define datasets
# ==================================================

datasets <- list(
  NTS2 = Z_NTS2_NTS2_1,
  NTS3 = Z_NTS3_NTS3_1,
  NTS4 = Z_NTS4_NTS4_1
)


# ==================================================
# 3. Extract mCherry controls for each plate
# ==================================================

controls_by_plate <- lapply(datasets, function(df) {

  df[, colnames(df) == "mCherry", drop = FALSE]

})

# Extract controls separately
controls_NTS2 <- controls_by_plate[["NTS2"]]
controls_NTS3 <- controls_by_plate[["NTS3"]]
controls_NTS4 <- controls_by_plate[["NTS4"]]

# Report control dimensions
cat("\n--- mCherry control dimensions ---\n")
print(lapply(controls_by_plate, dim))


 ==================================================
```r
average_replicates <- function(df, plate_name) {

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
```
```r
# ============================================================
# 1. Combine all genes from all three datasets
# ============================================================

# Keep every gene present in at least one dataset
all_genes <- Reduce(
  union,
  lapply(TF_avg_by_plate, rownames)
)

cat(
  "Total unique genes across all three datasets:",
  length(all_genes), "\n"
)

# Align each dataset to the full gene list.
# Missing genes in a dataset will receive NA values.
TF_avg_combined <- do.call(
  cbind,
  lapply(names(TF_avg_by_plate), function(plate_name) {

    df <- TF_avg_by_plate[[plate_name]]

    # Create a matrix with every gene in the union
    aligned <- matrix(
      NA_real_,
      nrow = length(all_genes),
      ncol = ncol(df),
      dimnames = list(all_genes, colnames(df))
    )

    # Fill in values for genes present in this dataset
    matched_genes <- intersect(all_genes, rownames(df))

    aligned[matched_genes, ] <- as.matrix(
      df[matched_genes, , drop = FALSE]
    )

    # Identify the source plate in the column names
    colnames(aligned) <- paste(
      plate_name,
      colnames(aligned),
      sep = " | "
    )

    aligned
  })
)

cat(
  "Combined dimensions:",
  nrow(TF_avg_combined), "genes x",
  ncol(TF_avg_combined), "TF samples\n"
)


# ============================================================
# 2. Retain genes expressed in at least one TF sample
# ============================================================

cutoff <- log10(2)

values <- as.matrix(TF_avg_combined)

# Keep a gene if ANY TF sample has a value >= +cutoff
# OR <= -cutoff
genes_pass <- rowSums(
  (values >= cutoff) | (values <= -cutoff),
  na.rm = TRUE
) > 0

# Retain passing genes and ALL 492 TF sample columns
TF_avg_filtered <- TF_avg_combined[
  genes_pass,
  ,
  drop = FALSE
]

cat("Genes before filtering:", nrow(TF_avg_combined), "\n")
cat("Genes retained:", nrow(TF_avg_filtered), "\n")
cat("Genes removed:", nrow(TF_avg_combined) - nrow(TF_avg_filtered), "\n")
cat("TF sample columns retained:", ncol(TF_avg_filtered), "\n")

# Save unfiltered combined dataframe
saveRDS(
  TF_avg_combined,
  "TF_Averages_All_Three_Plates_Unfiltered_OCT26.rds"
)

# Save filtered dataframe
saveRDS(
  TF_avg_filtered,
  "TF_Averages_All_Three_Plates_TWOFOLDCHANGE_Filtered_OCT26.rds"
)

saveRDS(
  TF_avg_filtered,
  "TF_Averages_All_Three_Plates_FOURFOLDCHANGE_Filtered_OCT26.rds"
)




