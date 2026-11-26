Production of A2, UMICounts 
QC Analysis 
###############################################################################

##OctoberFullFlowCell_2026
11/12/2026 Analysis in R Studio TS 
C:\Users\taylo\Desktop\TFAtlas

setwd("C:/Users/taylo/Desktop/TFAtlas")

metadata <- read.csv(
  "metadata_GeneID_GeneName_November2026.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

MasterCV <- read.csv(
  "B73v5_v4_v3_master.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

controls_by_plate <- split(
  metadata$Array.Well[metadata$SampleID == "mCherry"],
  metadata$Assay.Plate[metadata$SampleID == "mCherry"]
)

library(dplyr)

LayoutPlate <- paste(
  rep(LETTERS[1:16], 24),
  0,
  rep(1:24, each = 16),
  sep = ''
)

LayoutPlate <- unlist(lapply(
  strsplit(LayoutPlate, ''),
  function(xx) {
    paste(xx[1], xx[length(xx) - 1], xx[length(xx)], sep = '')
  }
))

names(LayoutPlate) <- LayoutPlate[384:1]


dir <- "C:/Users/taylo/Desktop/TFAtlas/UMICounts/"

A <- list()
failed <- character(0)

for (f in files) {
  res <- tryCatch(
    read.table(
      paste0(dir, f),
      sep = "\t",
      header = TRUE,
      row.names = 1,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    error = function(e) {
      message("Failed on: ", f, " -> ", conditionMessage(e))
      NULL
    }
  )

  if (is.null(res)) {
    failed <- c(failed, f)
  } else {
    A[[f]] <- res
  }
}

cat("Read:", length(A), " Failed:", length(failed), "\n")

failed


gns <- unique(unlist(lapply(A, rownames)))

sample_names <- names(A)

sample_names <- gsub(
  "_S[0-9]+_L[0-9]+",
  "",
  sample_names
)

sample_names <- sub(
  "\\.bam\\.featureCounts\\.tsv$",
  "",
  sample_names
)

A2 <- matrix(
  NA,
  nrow = length(gns),
  ncol = length(A)
)

rownames(A2) <- gns
colnames(A2) <- sample_names


for (i in seq_along(A)) {
  A2[rownames(A[[i]]), i] <- A[[i]][, 1]
  cat(i, "\n")
}


A2[is.na(A2)] <- 0

A2 <- A2[rowSums(A2) > 0, , drop = FALSE]

A2 <- A2[grepl("^Zm", rownames(A2)), , drop = FALSE]


for (g in unique(rownames(A2)[duplicated(rownames(A2))])) {
  i <- which(rownames(A2) == g)
  A2[i[1], ] <- colSums(A2[i, , drop = FALSE])
  A2 <- A2[-i[-1], , drop = FALSE]
}

###############################################################################
# TFAtlas QC: boxplots per plate + QC spreadsheet (Reads per UMI)
# November 13th 2026
###############################################################################

library(dplyr)
library(tidyr)
library(ggplot2)

setwd("C:/Users/taylo/Desktop/TFAtlas")

# Directory holding the per-sample featureCounts UMI files (*.bam.featureCounts.tsv)
# Change this if they live somewhere other than the working directory
umi_dir <- getwd()

### Load data #################################################################

UMICounts <- readRDS("UMICounts_2813Samples.rds")
A2 <- UMICounts
QC_June26 <- read.csv("QC_June2026_TFProject.csv")

metadata <- read.csv(
  "metadata_GeneID_GeneName_November2026.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata$Well <- paste0(
  gsub("-", "_", sub("-[A-D]_[0-9]+s$", "", metadata$SampleName)),
  "_",
  metadata$Array.Well
)

### Part 1: Boxplots per plate ################################################

# Match QC samples to metadata
QC_merged <- QC_June26 %>%
  left_join(
    metadata %>% select(Well, Quadrant),
    by = c("SampleName" = "Well")
  ) %>%
  mutate(
    Plate = sub("_[A-P][0-9]{2}$", "", SampleName)
  )

# Reshape QC metrics
plot_long <- QC_merged %>%
  pivot_longer(
    cols = c(ReadsperUMI, UMIcounts, gene_counts),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c("ReadsperUMI", "UMIcounts", "gene_counts"),
      labels = c("Reads per UMI", "Total UMIs", "Total Genes")
    ),
    Quadrant = factor(Quadrant, levels = c("A", "B", "C", "D"))
  )

plates <- unique(plot_long$Plate)

dir.create("Plates_BeforeOctSeq/", showWarnings = FALSE)

plate_plots <- list()

# Plot and save one SVG per plate
for (plate in plates) {

  plate_data <- plot_long %>%
    filter(Plate == plate)

  p <- ggplot(
    plate_data,
    aes(x = Quadrant, y = Value, fill = Quadrant)
  ) +
    geom_boxplot(
      outlier.size = 0.5,
      na.rm = TRUE
    ) +
    facet_wrap(
      ~Metric,
      scales = "free_y",
      ncol = 1
    ) +
    scale_fill_manual(
      values = c(
        "A" = "#E41A1C",
        "B" = "#377EB8",
        "C" = "#4DAF4A",
        "D" = "#984EA3"
      )
    ) +
    scale_y_continuous(
      labels = scales::label_comma()
    ) +
    labs(
      title = plate,
      x = "Quadrant",
      y = NULL
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      panel.grid = element_blank(),
      strip.text = element_text(size = 11, face = "bold"),
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0.5
      )
    )

  plate_plots[[plate]] <- p

  ggsave(
    filename = paste0(
      "Plates_BeforeOctSeq/",
      gsub("[^A-Za-z0-9_-]", "_", plate),
      ".svg"
    ),
    plot = p,
    width = 7,
    height = 10
  )
}

### Part 2: Making QC spreadsheet #############################################

# --- 2a. Read all tab.summary files ------------------------------------------

summary_files <- list.files(
  path = getwd(),
  pattern = "\\.tab\\.summary$",
  full.names = TRUE
)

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
  colnames(reads) <- gsub("_S[0-9]+_L[0-9]+", "", colnames(reads))
  colnames(reads) <- gsub("\\.", "-", colnames(reads))

  reads
})

# --- 2b. Identify UMI count files that are 0 KB ------------------------------

files <- list.files(
  path = umi_dir,
  pattern = "\\.bam\\.featureCounts\\.tsv$"
)

zero_kb_files <- files[
  file.info(file.path(umi_dir, files))$size == 0
]

# Extract and clean sample names (same cleaning as the reads_list columns)
zero_kb_samples <- sub("\\.bam\\.featureCounts\\.tsv$", "", zero_kb_files)
zero_kb_samples <- gsub("_S[0-9]+_L[0-9]+", "", zero_kb_samples)
zero_kb_samples <- gsub("\\.", "-", zero_kb_samples)

# Sanity checks: confirm names line up before splitting
cat("Total UMI files found:", length(files), "\n")
cat("Zero-KB files found:  ", length(zero_kb_files), "\n")
cat("Example zero-KB names:\n"); print(head(zero_kb_samples))
cat("Example reads_list names:\n"); print(head(colnames(reads_list[[1]])))
cat("Zero-KB samples matched in reads_list:",
    sum(zero_kb_samples %in% unlist(lapply(reads_list, colnames))), "\n")

# --- 2c. Split reads_list into 0 KB and non-0 KB samples ---------------------
# Build both from the ORIGINAL reads_list before overwriting it

reads_list_0kb <- lapply(reads_list, function(x) {
  x[, colnames(x) %in% zero_kb_samples, drop = FALSE]
})

reads_list <- lapply(reads_list, function(x) {
  x[, !colnames(x) %in% zero_kb_samples, drop = FALSE]
})

# --- 2d. Combine all files by columns (samples) ------------------------------

reads_XX <- do.call(cbind, reads_list)

dim(reads_XX)
head(reads_XX)

# --- 2e. Match samples between A2 and reads_XX -------------------------------

valid_cols <- intersect(colnames(A2), colnames(reads_XX))

A2 <- A2[, valid_cols, drop = FALSE]
reads_XX <- reads_XX[, valid_cols, drop = FALSE]

# Ensure identical column order
reads_XX <- reads_XX[, match(colnames(A2), colnames(reads_XX)), drop = FALSE]

stopifnot(identical(colnames(A2), colnames(reads_XX)))

# --- 2f. Calculate Reads per UMI ---------------------------------------------

RperU_vec <- as.numeric(reads_XX["Assigned", ]) / colSums(A2)
names(RperU_vec) <- colnames(A2)

RperU <- data.frame(
  Sample = names(RperU_vec),
  Reads_per_UMI = RperU_vec
)

head(RperU)

write.csv(RperU, "ReadsPerUMI_November2026.csv", row.names = FALSE)

qc_df <- data.frame(
  well = colnames(A2),
  UMIcounts = colSums(A2),
  gene_counts = colSums(A2 > 0),
  ReadsperUMI = RperU[colnames(A2), "Reads_per_UMI"],
  row.names = NULL
)

head(qc_df)
sum(is.na(qc_df$ReadsperUMI))   # should be 0
write.csv(qc_df, "QualityControl_October2026Sequencing.csv")
# Build join key: drop the _S# so it matches metadata$SampleName
qc_df$SampleName <- sub("_S[0-9]+_", "_", qc_df$well)


qc_annot <- qc_df %>%
  mutate(
    SampleName = sub("_S[0-9]+_", "_", well),
    Plate = sub("-[A-D]_[0-9]+s$", "", SampleName),
    Quadrant = factor(
      sub("^.*-([A-D])_[0-9]+s$", "\\1", SampleName),
      levels = c("A", "B", "C", "D")
    )
  )

# Checks
nrow(qc_annot) == nrow(qc_df)        # should be TRUE (no duplicated rows)
sum(is.na(qc_annot$Quadrant))        # should be 0
table(qc_annot$Plate, qc_annot$Quadrant)

plate_quad_summary <- qc_annot %>%
  group_by(Plate, Quadrant) %>%
  summarise(
    n_samples = n(),
    mean_ReadsperUMI = round(mean(ReadsperUMI, na.rm = TRUE), 2),
    mean_UMIs = round(mean(UMIcounts, na.rm = TRUE), 0),
    mean_Genes = round(mean(gene_counts, na.rm = TRUE), 0),
    .groups = "drop"
  ) %>%
  arrange(Plate, Quadrant)

write.csv(plate_quad_summary, "Plate_Quadrant_QC_Summary.csv", row.names = FALSE)

plate_quad_wide <- plate_quad_summary %>%
  pivot_wider(
    id_cols = Plate,
    names_from = Quadrant,
    values_from = c(n_samples, mean_ReadsperUMI, mean_UMIs, mean_Genes),
    names_glue = "{.value}_{Quadrant}"
  )

write.csv(plate_quad_wide, "Plate_Quadrant_QC_Summary_Wide.csv", row.names = FALSE)

##########
# Check that Well is a unique key in metadata
dup_wells <- metadata$Well[duplicated(metadata$Well)]
cat("Duplicated Well keys in metadata:", length(dup_wells), "\n")

# One row per Well, so the join can't duplicate QC rows
meta_lookup <- metadata %>%
  distinct(Well, Quadrant)

QC_June26 <- QC_June26 %>%
  left_join(meta_lookup, by = c("SampleName" = "Well"))

# Checks
nrow(QC_June26)                          # should equal the original row count
sum(is.na(QC_June26$Quadrant))           # QC samples with no Well match
table(QC_June26$Quadrant, useNA = "ifany")
head(QC_June26)

library(dplyr)
library(tidyr)

QC_June26 <- QC_June26 %>%
  mutate(
    # Plate: strip either "_A_10s" (quadrant + barcode) or "_A02" (well)
    Plate = sub("(_[A-D]_[0-9]+s|_[A-P][0-9]{2})$", "", SampleName),

    # Fill missing quadrants from the name for barcode-style samples
    Quadrant_from_name = ifelse(
      grepl("_[A-D]_[0-9]+s$", SampleName),
      sub("^.*_([A-D])_[0-9]+s$", "\\1", SampleName),
      NA_character_
    ),
    Quadrant = factor(
      coalesce(as.character(Quadrant), Quadrant_from_name),
      levels = c("A", "B", "C", "D")
    )
  ) %>%
  select(-Quadrant_from_name)

# Checks
length(unique(QC_June26$Plate))        # should be your number of plates, not thousands
sum(is.na(QC_June26$Quadrant))         # should be 0
table(QC_June26$Plate, QC_June26$Quadrant)

# Per plate, per quadrant
plate_quad_summary <- QC_June26 %>%
  group_by(Plate, Quadrant) %>%
  summarise(
    n_samples = n(),
    mean_ReadsperUMI = round(mean(ReadsperUMI, na.rm = TRUE), 2),
    mean_UMIs = round(mean(UMIcounts, na.rm = TRUE), 0),
    mean_Genes = round(mean(gene_counts, na.rm = TRUE), 0),
    .groups = "drop"
  ) %>%
  arrange(Plate, Quadrant)

# One row per plate, columns per quadrant
plate_quad_wide <- plate_quad_summary %>%
  pivot_wider(
    id_cols = Plate,
    names_from = Quadrant,
    values_from = c(n_samples, mean_ReadsperUMI, mean_UMIs, mean_Genes),
    names_glue = "{.value}_{Quadrant}"
  )

write.csv(plate_quad_summary, "Plate_Quadrant_QC_Summary_June2026.csv", row.names = FALSE)
write.csv(plate_quad_wide, "Plate_Quadrant_QC_Summary_Wide_June2026.csv", row.names = FALSE)

head(plate_quad_wide)

write.csv(metadata, "metadata_november13_2026.csv")

EXPRESSION ANALYSIS ###############################################################

setwd("C:/Users/taylo/Desktop/TFAtlas")

UMICounts <- readRDS("UMICounts_2813Samples.rds")
metadata <- read.csv(
  "metadata_GeneID_GeneName_November2026.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

MasterCV <- read.csv(
  "B73v5_v4_v3_master.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Clean column names and metadata keys the same way
colnames(UMICounts) <- trimws(gsub("_S[0-9]+_", "_", colnames(UMICounts)))
metadata$SampleName <- trimws(metadata$SampleName)

# For each COLUMN, find its metadata row (NA if none)
idx <- match(colnames(UMICounts), metadata$SampleName)
has_meta <- !is.na(idx)

# Replace NA Primary_ID with "" so you don't get literal "NA" in names
pid <- metadata$Primary_ID
pid[is.na(pid)] <- ""

new_names <- colnames(UMICounts)
new_names[has_meta] <- paste(
  metadata$Assay.Plate[idx[has_meta]],
  metadata$SampleID[idx[has_meta]],
  pid[idx[has_meta]],
  sep = " | "
)

# Tidy names with empty Primary_ID ("plate | sample | " -> "plate | sample")
new_names <- sub(" \\| $", "", new_names)

# Checks
cat("Columns:", ncol(UMICounts), "\n")
cat("Renamed:", sum(has_meta), "\n")
cat("Not in metadata:", sum(!has_meta), "\n")
cat("Metadata rows with no column:", sum(!metadata$SampleName %in% colnames(UMICounts)), "\n")
cat("Duplicate names:", sum(duplicated(new_names)), "\n")
stopifnot(length(new_names) == ncol(UMICounts))

colnames(UMICounts) <- new_names