TF_Expression_492TFs_Function

library(ComplexHeatmap)
library(circlize)
library(grid)

# ============================================================================
# PART A: LOAD AND PREPARE DATA (run once)
# ============================================================================
setwd("C:/Users/taylo/Desktop/TF Project Master Doucments")

plates      <- c("NTS2", "NTS3", "NTS4")
plate_names <- c("NTS2-NTS2", "NTS3-NTS3", "NTS4-NTS4")   # as in metadata$Assay.Plate
z_files     <- c("Z_NTS2_NTS2_1_Normalized_Unfiltered.csv",
                 "Z_NTS3_NTS3_1_Normalized_Unfiltered.csv",
                 "Z_NTS4_NTS4_1_Normalized_Unfiltered.csv")

metadata <- read.csv("metadata_updated_June2026.csv")

z_raw <- lapply(z_files, read.csv, row.names = 1, check.names = FALSE)
names(z_raw) <- plate_names

# Rename well columns to SampleID
rename_to_samplename <- function(df, plate_name, metadata) {
  meta_sub <- metadata[metadata$Assay.Plate == plate_name, ]
  lookup   <- setNames(meta_sub$SampleID, meta_sub$Array.Well)
  old      <- colnames(df)
  colnames(df) <- ifelse(old %in% names(lookup) & !is.na(lookup[old]),
                         lookup[old], old)
  df
}
z_dfs <- Map(rename_to_samplename, z_raw, plate_names,
             MoreArgs = list(metadata = metadata))
names(z_dfs) <- plates

# Split mCherry controls from TF samples (^mCherry also catches "mCherry.1")
is_mc   <- lapply(z_dfs, function(df) grepl("^mCherry", colnames(df)))
mc_list <- Map(function(df, i) df[, i,  drop = FALSE], z_dfs, is_mc)
tf_list <- Map(function(df, i) df[, !i, drop = FALSE], z_dfs, is_mc)

cat("mCherry controls per plate:", sapply(mc_list, ncol),
    " total:", sum(sapply(mc_list, ncol)), "(expect 72)\n")

# Replicate-averaged data (used only for the gene filter)
combine_replicates <- function(df) {
  clean  <- sub("\\.1$", "", colnames(df))
  groups <- split(seq_along(clean), clean)
  out <- sapply(groups, function(cols) rowMeans(df[, cols, drop = FALSE], na.rm = TRUE))
  as.data.frame(out, check.names = FALSE)
}
dataset_avg <- lapply(tf_list, combine_replicates)

# Genes shared by all three plates
common <- Reduce(intersect, lapply(z_dfs, rownames))
cat("Genes shared by all plates:", length(common), "\n")

# mCherry matrix (same for every plot)
mc_cols  <- lapply(mc_list, function(df) df[common, , drop = FALSE])
mc_plate <- rep(names(mc_cols), sapply(mc_cols, ncol))
mc_mat   <- do.call(cbind, unname(mc_cols))
colnames(mc_mat) <- paste0("mCherry_", seq_len(ncol(mc_mat)))

# All SampleIDs available, for checking names
available_ids <- sort(unique(unlist(lapply(dataset_avg, colnames))))

# ============================================================================
# PART B: THE FUNCTION
# ============================================================================
# sample_ids : vector of SampleIDs to plot (order is kept)
# out_file   : output file; extension picks the format (.svg, .pdf, .png)
# gene_cut   : a gene is kept if it reaches this in at least one sample
# direction  : "up" (>= gene_cut) or "both" (abs value >= gene_cut)
# plot_scale : values are divided by this (log10(2) -> 1 unit = 2-fold)
# color_lim  : heatmap color limits are +/- this (in scaled units)
plot_tf_heatmap <- function(sample_ids,
                            out_file    = "TFExpression.svg",
                            gene_cut    = log10(4),
                            direction   = c("up", "both"),
                            plot_scale  = log10(2),
                            color_lim   = 4,
                            width       = 28,
                            height      = 20,
                            col_fontsize = 10,
                            save_matrix = TRUE) {
  direction <- match.arg(direction)

  # --- TF sample columns from every plate (both replicates kept) ---
  tf_cols <- lapply(tf_list, function(df) {
    base <- sub("\\.1$", "", colnames(df))
    x    <- df[common, base %in% sample_ids, drop = FALSE]
    if (ncol(x) == 0) return(NULL)
    sid  <- sub("\\.1$", "", colnames(x))
    x    <- x[, order(match(sid, sample_ids)), drop = FALSE]   # follow input order
    colnames(x) <- sub("\\.1$", "", colnames(x))
    x
  })
  tf_cols <- Filter(Negate(is.null), tf_cols)
  if (length(tf_cols) == 0) stop("None of the sample_ids were found on any plate.")

  tf_plate <- rep(names(tf_cols), sapply(tf_cols, ncol))
  tf_mat   <- do.call(cbind, unname(tf_cols))

  found <- unique(colnames(tf_mat))
  cat("Found:    ", paste(found, collapse = ", "), "\n")
  missing_ids <- setdiff(sample_ids, found)
  if (length(missing_ids) > 0)
    cat("Not found:", paste(missing_ids, collapse = ", "), "\n")

  # --- Gene filter on replicate-averaged values ---
  avg_sel <- do.call(cbind, unname(lapply(dataset_avg, function(df)
    df[common, colnames(df) %in% sample_ids, drop = FALSE])))
  hit <- if (direction == "up") avg_sel >= gene_cut else abs(avg_sel) >= gene_cut
  genes_pass <- rownames(avg_sel)[rowSums(hit, na.rm = TRUE) > 0]
  cat("Genes passing the cutoff in at least one sample:", length(genes_pass), "\n")
  if (length(genes_pass) < 2) stop("Fewer than 2 genes pass the cutoff; nothing to cluster.")

  # --- Combine and scale ---
  Z_combined    <- cbind(tf_mat, mc_mat)[genes_pass, , drop = FALSE]
  Z_plot_scaled <- Z_combined / plot_scale

  column_group <- factor(c(rep("TF", ncol(tf_mat)), rep("mCherry control", ncol(mc_mat))),
                         levels = c("TF", "mCherry control"))
  plate_vec <- c(tf_plate, mc_plate)

  ha <- HeatmapAnnotation(
    Plate = plate_vec,
    col   = list(Plate = c(NTS2 = "#E69F00", NTS3 = "#56B4E9", NTS4 = "#009E73")),
    annotation_name_gp      = gpar(fontsize = 14),
    annotation_legend_param = list(title_gp = gpar(fontsize = 14),
                                   labels_gp = gpar(fontsize = 14))
  )
  hmcols <- colorRamp2(c(-color_lim, 0, color_lim), c("blue", "#EEEEEE", "red"))

  ht <- Heatmap(
    as.matrix(Z_plot_scaled),
    name = "Expression",
    col  = hmcols,
    top_annotation = ha,
    column_split = column_group,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    cluster_column_slices = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_gap = unit(5, "mm"),
    column_names_gp = gpar(fontsize = col_fontsize),
    heatmap_legend_param = list(title_gp = gpar(fontsize = 18),
                                labels_gp = gpar(fontsize = 18))
  )

  # --- Save (format from file extension) ---
  ext <- tolower(tools::file_ext(out_file))
  if (ext == "svg") svg(out_file, width = width, height = height)
  else if (ext == "pdf") pdf(out_file, width = width, height = height)
  else if (ext == "png") png(out_file, width = width, height = height, units = "in", res = 200)
  else stop("out_file must end in .svg, .pdf or .png")
  draw(ht)          # draw() is required when Heatmap() is called inside a function
  dev.off()
  cat("Saved:", out_file, "\n")

  if (save_matrix) {
    base_name <- tools::file_path_sans_ext(out_file)
    write.csv(Z_plot_scaled, paste0(base_name, "_matrix.csv"))
    write.csv(data.frame(Column = colnames(Z_plot_scaled), Plate = plate_vec,
                         Group = column_group),
              paste0(base_name, "_columns.csv"), row.names = FALSE)
  }

  invisible(list(matrix = Z_plot_scaled, heatmap = ht,
                 genes = genes_pass, found = found, missing = missing_ids))
}

# ============================================================================
# PART C: PLUG AND CHUG
# ============================================================================
# Original set
res1 <- plot_tf_heatmap(
  sample_ids = c("S034674-151", "S036682-147", "S034674-54", "S036682-758",
                 "S034674-105", "S031591-162-B", "S031591-162", "S034674-20"),
  out_file = "TFExpression_set1.svg"
)

# Another set: just swap the IDs and the file name
# res2 <- plot_tf_heatmap(
#   sample_ids = c("S036682-61", "S034674-30"),
#   out_file   = "TFExpression_set2.svg",
#   direction  = "both"        # include strongly downregulated genes
# )

# Check which IDs exist before plotting
# head(available_ids); "S034674-20" %in% available_ids
# Genes in the last plot: res1$genes