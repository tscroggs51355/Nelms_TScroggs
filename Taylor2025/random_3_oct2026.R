## Are there genes that are overrepresented in the expression 
library(dplyr)
library(tidyr)
library(ggplot2)

setwd("C:/Users/taylo/Desktop/TF Project Master Doucments")
metadata <- read.csv("metadata_updated_June2026.csv")
dataset_avg <- readRDS("dataset_avg.rds")
cutoff      <- log10(2)
MasterCV    <- read.csv("B73v5_v4_v3_master.csv")

dataset_avg               <- readRDS("dataset_avg.rds")
dataset_filtered_log10FC4 <- readRDS("dataset_filtered_log10FC4.rds")

# ---- 4. Up/down gene lists and counts --------------------------------------
upregulated_genes <- lapply(dataset_filtered_log10FC2, function(df) {
  setNames(lapply(colnames(df), function(tf) rownames(df)[df[, tf] >= cutoff]),
           colnames(df))
})

downregulated_genes <- lapply(dataset_filtered_log10FC2, function(df) {
  setNames(lapply(colnames(df), function(tf) rownames(df)[df[, tf] <= -cutoff]),
           colnames(df))
})

counts <- lapply(seq_along(dataset_filtered_log10FC2), function(i) {
  df <- dataset_filtered_log10FC2[[i]]
  data.frame(
    TF    = colnames(df),
    Plate = names(dataset_filtered_log10FC2)[i],
    Up    = colSums(df >=  cutoff, na.rm = TRUE),
    Down  = colSums(df <= -cutoff, na.rm = TRUE)
  )
}) |> bind_rows()



# ============================================================================
# Which genes are over-represented among the up/down-regulated genes?
#
# For every gene on a plate, count the number of samples (columns) in which it
# passes the cutoff, then test whether that count is higher than expected.
#
# Null model: sample s has n_s targets out of N genes on the plate, so a gene
# is a target in sample s with probability n_s / N. Summing over samples gives
# the expected number of hits per gene. The exact distribution of the hit count
# is Poisson-binomial (each sample has a different n_s), and the p-value is
# P(hits >= observed).
#
# Up and Down are tested separately, per plate (each plate has its own genes).
# ============================================================================
library(dplyr)
library(ggplot2)

setwd("C:/Users/taylo/Desktop/TF Project Master Doucments")

# ---- 0. Settings -----------------------------------------------------------
cutoff  <- log10(2)    # Up: log10FC >= cutoff; Down: log10FC <= -cutoff
fdr_cut <- 0.05
top_n   <- 15          # genes shown per plate and direction in the bar figure

# ---- 1. Load data ----------------------------------------------------------
dataset_avg <- readRDS("dataset_avg.rds")             # list: NTS2, NTS3, NTS4
MasterCV    <- read.csv("B73v5_v4_v3_master.csv")

gene_key <- MasterCV |>
  mutate(Gene = trimws(V5_Zm00001eb)) |>
  distinct(Gene, .keep_all = TRUE) |>
  select(Gene, GeneName, Family, TF, LongerFormat)

# ---- 2. Poisson-binomial distribution --------------------------------------
# Returns pmf[k + 1] = P(X = k) for X = sum of independent Bernoulli(p_i)
poisson_binomial_pmf <- function(p) {
  pmf <- 1
  for (pi in p) pmf <- c(pmf * (1 - pi), 0) + c(0, pmf * pi)
  pmf
}

# ---- 3. Test every gene on one plate, one direction ------------------------
gene_test <- function(df, plate, direction) {
  mat <- as.matrix(df)
  hit <- if (direction == "Up") mat >= cutoff else mat <= -cutoff
  hit[is.na(hit)] <- FALSE

  N       <- nrow(mat)                     # genes on the plate
  n_s     <- colSums(hit)                  # targets per sample
  pmf     <- poisson_binomial_pmf(n_s / N)
  tail_p  <- rev(cumsum(rev(pmf)))         # tail_p[k + 1] = P(X >= k)

  hits <- rowSums(hit)                     # samples in which each gene is a target
  data.frame(Gene      = rownames(mat),
             Plate     = plate,
             Direction = direction,
             Samples   = ncol(mat),
             Hits      = hits,
             Expected  = sum(n_s) / N,     # same for every gene (null is uniform)
             p         = pmax(tail_p[hits + 1], 1e-300),
             row.names = NULL)
}

# ---- 4. Run all plates and both directions ---------------------------------
res <- bind_rows(lapply(c("Up", "Down"), function(d) {
  bind_rows(Map(gene_test, dataset_avg, names(dataset_avg), MoreArgs = list(direction = d)))
})) |>
  group_by(Plate, Direction) |>
  mutate(FDR = p.adjust(p, method = "BH")) |>      # across all genes in the plate x direction
  ungroup() |>
  mutate(FoldEnrich = Hits / Expected) |>
  left_join(gene_key, by = "Gene") |>
  mutate(Label = ifelse(is.na(GeneName) | GeneName == "", Gene, GeneName)) |>
  arrange(FDR, desc(Hits))

write.csv(res, "Gene_overrepresentation.csv", row.names = FALSE)

# ---- 5. Summaries ----------------------------------------------------------
sig <- res |> filter(FDR < fdr_cut)

# Per plate and direction
res |>
  group_by(Plate, Direction) |>
  summarise(Genes              = n(),
            Expected_hits      = round(first(Expected), 2),
            Max_hits           = max(Hits),
            Significant_genes  = sum(FDR < fdr_cut),
            .groups = "drop") |>
  print()

# Significant genes
sig |>
  select(Gene, Label, Plate, Direction, Hits, Expected, FoldEnrich, FDR) |>
  head(40) |>
  print()

# Genes significant in the same direction on 2+ plates (most robust)
robust <- sig |>
  group_by(Gene, Label, Direction) |>
  summarise(Plates = n(), Total_hits = sum(Hits), .groups = "drop") |>
  filter(Plates >= 2) |>
  arrange(desc(Total_hits))
print(robust)
write.csv(robust, "Gene_overrepresentation_multiplate.csv", row.names = FALSE)

# ---- 6. Figures ------------------------------------------------------------
# (a) Observed vs expected number of samples per gene
p1 <- ggplot(res, aes(Expected, Hits, colour = FDR < fdr_cut)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_jitter(width = 0.02, height = 0.15, size = 0.7, alpha = 0.5) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D55E00"),
                      name = paste0("FDR < ", fdr_cut)) +
  facet_grid(Direction ~ Plate) +
  labs(title = "Number of samples in which each gene is a target, vs. chance",
       x = "Expected number of samples", y = "Observed number of samples") +
  theme_minimal(base_size = 12)

# (b) Most recurrent genes per plate and direction
top <- res |>
  group_by(Plate, Direction) |>
  slice_max(Hits, n = top_n, with_ties = FALSE) |>
  ungroup() |>
  mutate(Lab = reorder(paste(Label, Plate, Direction), Hits))

p2 <- ggplot(top, aes(Hits, Lab, fill = FDR < fdr_cut)) +
  geom_col() +
  scale_fill_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D55E00"),
                    name = paste0("FDR < ", fdr_cut)) +
  facet_wrap(Plate ~ Direction, scales = "free_y", ncol = 2) +
  labs(title = paste0("Top ", top_n, " most recurrent target genes"),
       x = "Number of samples", y = NULL) +
  theme_minimal(base_size = 10)

ggsave("Gene_overrep_obs_vs_expected.png", p1, width = 11, height = 7,  dpi = 300)
ggsave("Gene_overrep_top_genes.png",       p2, width = 11, height = 10, dpi = 300)
print(p1); print(p2)

# ---- 7. Which samples drive a gene? ----------------------------------------
samples_for_gene <- function(gene) {
  bind_rows(Map(function(df, plate) {
    if (!gene %in% rownames(df)) return(NULL)
    data.frame(Plate = plate, Sample = colnames(df), log10FC = as.numeric(df[gene, ]))
  }, dataset_avg, names(dataset_avg))) |>
    filter(abs(log10FC) >= cutoff) |>
    arrange(desc(abs(log10FC)))
}
# Example, using the top result:
# samples_for_gene(res$Gene[1])
