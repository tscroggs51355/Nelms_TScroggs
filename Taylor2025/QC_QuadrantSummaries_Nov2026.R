## Calculating quadrant summaries for the plates, can reuse this once you have the QC summary for each plate 
## November 2026 Analysis 
## Using Plate NTS5-NTS1-1 Full Lane (not the partial sequencing that happened in May 2026)

library(readr)
library(dplyr)
library(tidyr)

df <- read_csv("C:/Users/taylo/Desktop/TFAtlas/QC_summary_NTS5_NTS1_1_FullLane.csv")

# Split well name: NTS5_NTS1_1_A_9s -> NTS5 | NTS1 | 1 | A | 9s
df <- df %>%
  separate(well,
           into = c("plate_a", "plate_b", "attempt", "quadrant", "sample"),
           sep = "_",
           remove = FALSE) %>%
  unite("plate", plate_a, plate_b, sep = "_")   # plate = NTS5_NTS1

# Mean per plate and quadrant
plate_quad_summary <- df %>%
  group_by(plate, quadrant) %>%
  summarise(
    n_wells            = n(),
    mean_reads_per_UMI = mean(ReadsperUMI, na.rm = TRUE),
    mean_UMIs          = mean(UMIcounts,   na.rm = TRUE),
    mean_genes         = mean(gene_counts, na.rm = TRUE),
    .groups = "drop"
  )

print(plate_quad_summary)

write_csv(plate_quad_summary,
          "C:/Users/taylo/Desktop/TFAtlas/plate_quadrant_summary_NTS5_NTS1_1.csv")