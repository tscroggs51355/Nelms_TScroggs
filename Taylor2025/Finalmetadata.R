setwd("C:/Users/taylo/Desktop/TFAtlas") 

library(dplyr)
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


NTS1_Array <- read.csv("NTS1_Array.csv")
NTS2_Array <- read.csv("NTS2_Array.csv")
NTS3_Array <- read.csv("NTS3_Array.csv")
NTS4_Array <- read.csv("NTS4_Array.csv")
NTS5_Array <- read.csv("NTS5_Array.csv")
NTS6_Array <- read.csv("NTS6_Array.csv")
NTS7_Array <- read.csv("NTS7_Array.csv")
NTS8_Array <- read.csv("NTS8_Array.csv")
NTS9_Array <- read.csv("NTS9_Array_May26.csv")
NTS10_Array <- read.csv("NTS10_Array_May26.csv")
NTS11_Array <- read.csv("NTS11_Array_May26.csv")
NTS12_Array <- read.csv("NTS12_Array_May26.csv")
NTS13_Array <- read.csv("NTS13_Array_May26.csv")

colnames(NTS1_Array)[colnames(NTS1_Array) == "Library.plate"] <- "Library.Plate"
NTS1_Array <- NTS1_Array[order(NTS1_Array$Column, NTS1_Array$Row), ]

all_locations <- bind_rows(
  NTS1_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS2_Array %>% select(SampleID, Library.Plate, Column, Row), 
  NTS3_Array %>% select(SampleID, Library.Plate, Column, Row), 
  NTS4_Array %>% select(SampleID, Library.Plate, Column, Row), 
  NTS5_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS6_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS7_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS8_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS9_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS10_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS11_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS12_Array %>% select(SampleID, Library.Plate, Column, Row),
  NTS13_Array %>% select(SampleID, Library.Plate, Column, Row)
)

all_locations <- dplyr::rename(all_locations, Array.Plate = Library.Plate)
all_locations <- dplyr::rename(all_locations, Array.Column = Column)
all_locations <- dplyr::rename(all_locations, Array.Row = Row)

all_locations$Array.Well <- paste0(
  all_locations$Array.Row,
  sprintf("%02d", all_locations$Array.Column)
)

all_locations[] <- lapply(all_locations, function(x) {
    if (is.character(x)) trimws(x) else x
})

all_locations <- all_locations[, !colnames(all_locations) %in% c("Array.Column", "Array.Row")]


# ADDED: confirm every array plate (NTS1-NTS13) made it into all_locations
expected_arrays <- paste0("NTS", 1:13)
missing_arrays <- setdiff(expected_arrays, unique(all_locations$Array.Plate))
if (length(missing_arrays) > 0) {
  stop("Array plates missing from all_locations: ", paste(missing_arrays, collapse = ", "),
       "\nFound: ", paste(unique(all_locations$Array.Plate), collapse = ", "))
}


plate12 = data.frame(array1 = c(rep(paste('NTS',1:5,sep=''),each = 2), rep(paste('NTS',6:13,sep=''),each = 2)), array2 = c(rep(paste('NTS',1:5,sep=''),each = 2)[c(2:10,1)], rep(paste('NTS',6:13,sep=''),each = 2)[c(2:16,1)]))
plate12$assayplate = apply(plate12, 1, paste, collapse = '-')

plate12 = plate12[(plate12$array1 %in% all_locations$Array.Plate) & (plate12$array2 %in% all_locations$Array.Plate),]

expected_assay <- c(
  paste(rep(paste0("NTS", 1:5), each = 2), rep(paste0("NTS", 1:5), each = 2)[c(2:10, 1)], sep = "-"),
  paste(rep(paste0("NTS", 6:13), each = 2), rep(paste0("NTS", 6:13), each = 2)[c(2:16, 1)], sep = "-")
)
if (length(unique(plate12$assayplate)) != 26) {
  stop("Expected 26 distinct assay plates, found ", length(unique(plate12$assayplate)),
       ". Missing: ", paste(setdiff(expected_assay, plate12$assayplate), collapse = ", "))
}

assay1 = lapply(plate12$array1, function(pl) { all_locations[all_locations[,2] == pl,c(3,1)]})
table(unlist(lapply(assay1,nrow))) #make sure it is all 176
assay1 = cbind(rep(plate12$assayplate, each = 176), do.call(rbind,assay1))
colnames(assay1)[1] = 'Assay.Plate'

LayoutPlate = paste(rep(LETTERS[1:16], 24), 0, rep(1:24, each = 16), sep = '')
LayoutPlate = unlist(lapply(strsplit(LayoutPlate, ''), function(xx) { paste(xx[1], xx[length(xx) - 1], xx[length(xx)], sep = '') }))
names(LayoutPlate) = LayoutPlate[384:1]
library(stringr)

assay2 = lapply(plate12$array2, function(pl) {
    out = all_locations[all_locations[,2] == pl,c(3,1)]
    out[,1] = LayoutPlate[out[,1]]
    return(out)
    })
table(unlist(lapply(assay2,nrow))) #make sure it is all 176
assay2 = cbind(rep(plate12$assayplate, each = 176), do.call(rbind,assay2))
colnames(assay2)[1] = 'Assay.Plate'

assay = rbind(assay1,assay2)
assay = assay[order(assay[,1],assay[,2]),]

stopifnot(length(unique(assay$Assay.Plate)) == 26)

      write.csv(assay, "OCTOBER2026_26Plates_AssayPlate_MetadataFull.csv", row.names = F)

assay # ADDED: add assay rows missing from metadata, and check the existing rows match
assay$Assay.Plate <- trimws(as.character(assay$Assay.Plate))
assay$Array.Well  <- trimws(as.character(assay$Array.Well))
assay$SampleID    <- trimws(as.character(assay$SampleID))

metadata$Assay.Plate <- trimws(as.character(metadata$Assay.Plate))
metadata$Array.Well  <- trimws(as.character(metadata$Array.Well))
metadata$SampleID    <- trimws(as.character(metadata$SampleID))

# keys: full (plate|well|sample) and position only (plate|well)
assay$key_full <- paste(assay$Assay.Plate, assay$Array.Well, assay$SampleID, sep = "|")
assay$key_pos  <- paste(assay$Assay.Plate, assay$Array.Well, sep = "|")
metadata$key_full <- paste(metadata$Assay.Plate, metadata$Array.Well, metadata$SampleID, sep = "|")
metadata$key_pos  <- paste(metadata$Assay.Plate, metadata$Array.Well, sep = "|")

# CHECK 1: do existing metadata rows match the assay on SampleID?
matched <- metadata$key_full %in% assay$key_full
cat("Metadata rows matching assay (plate + well + SampleID):", sum(matched), "of", nrow(metadata), "\n")

# metadata rows whose plate+well exists in assay but with a DIFFERENT SampleID
pos_idx <- match(metadata$key_pos, assay$key_pos)
mismatch <- !matched & !is.na(pos_idx)
sample_mismatches <- data.frame(
  Assay.Plate     = metadata$Assay.Plate[mismatch],
  Array.Well      = metadata$Array.Well[mismatch],
  Metadata.Sample = metadata$SampleID[mismatch],
  Assay.Sample    = assay$SampleID[pos_idx[mismatch]]
)
cat("Metadata rows where SampleID disagrees with assay:", nrow(sample_mismatches), "\n")

sample_mismatches$Only_B_suffix <- sub("-B$", "", sample_mismatches$Metadata.Sample) ==
                                   sample_mismatches$Assay.Sample
cat("  of which only differ by a '-B' suffix:", sum(sample_mismatches$Only_B_suffix), "\n")
cat("  of which differ in some other way:", sum(!sample_mismatches$Only_B_suffix), "\n")
if (any(!sample_mismatches$Only_B_suffix)) {
  print(head(sample_mismatches[!sample_mismatches$Only_B_suffix, ], 20))
}

# metadata rows whose plate+well isn't in the assay at all
not_in_assay <- metadata[!matched & is.na(pos_idx), ]
cat("Metadata rows with plate+well not found in assay:", nrow(not_in_assay), "\n")

# duplicated positions would indicate a problem upstream
cat("Duplicated plate+well in assay:", sum(duplicated(assay$key_pos)), "\n")
cat("Duplicated plate+well in metadata:", sum(duplicated(metadata$key_pos)), "\n")

# CHANGED: add only assay rows whose plate+well is NOT already in metadata,
# so mismatched rows (e.g. the -B samples) default to the metadata version
new_rows <- assay[!assay$key_pos %in% metadata$key_pos,
                  c("Assay.Plate", "Array.Well", "SampleID")]
cat("Assay rows not in metadata (to be added):", nrow(new_rows), "\n")

# fill TFomeStockID and Gene.model for new rows from SampleIDs already in metadata
lookup <- metadata[!duplicated(metadata$SampleID), c("SampleID", "TFomeStockID", "Gene.model")]
new_rows <- left_join(new_rows, lookup, by = "SampleID")

# combine (columns not in new_rows, e.g. SampleName, BC, Quadrant, become NA)
metadata_combined <- bind_rows(
  metadata[, !colnames(metadata) %in% c("key_full", "key_pos")],
  new_rows
)

# CHANGED: CHECK 2 now confirms every assay plate+well position is in the combined metadata
combined_pos <- paste(metadata_combined$Assay.Plate, metadata_combined$Array.Well, sep = "|")
stopifnot(all(assay$key_pos %in% combined_pos))
cat("Rows before:", nrow(metadata), " after:", nrow(metadata_combined), "\n")

metadata_combined <- metadata_combined[order(metadata_combined$Assay.Plate,
                                             metadata_combined$Array.Well), ]

write.csv(metadata_combined, "OCT2026metadata_updated_with_AssayPlates.csv", row.names = FALSE)

#### Metadata, need to add to brads information 
metadata_combined <- read.csv("OCT2026metadata_updated_with_AssayPlates.csv")

TFPlasmid <- read.csv("Brad_FullPlasmidList.csv")

TFPlasmid$Plasmid <- trimws(as.character(TFPlasmid$Plasmid))
metadata_combined$SampleID <- trimws(as.character(metadata_combined$SampleID))

cat("Duplicated Plasmid in TFPlasmid:", sum(duplicated(TFPlasmid$Plasmid)), "\n")


# ADDED: match TFPlasmid$Plasmid to metadata_combined$SampleID and bring in all TFPlasmid info
TFPlasmid$Plasmid <- trimws(as.character(TFPlasmid$Plasmid))
metadata_combined$SampleID <- trimws(as.character(metadata_combined$SampleID))

cat("Duplicated Plasmid in TFPlasmid:", sum(duplicated(TFPlasmid$Plasmid)), "\n")

# CHANGED: instead of keeping the first row, combine duplicates into one row,
# joining the values of every other column (e.g. Source) with a comma
TFPlasmid_unique <- TFPlasmid %>%
  group_by(Plasmid) %>%
  summarise(across(everything(),
                   ~ paste(unique(.x[!is.na(.x)]), collapse = ", ")),
            .groups = "drop") %>%
  as.data.frame()

stopifnot(!any(duplicated(TFPlasmid_unique$Plasmid)))
print(TFPlasmid_unique[TFPlasmid_unique$Plasmid == "S036682-515", ])  # quick check

# drop old copies of the TFPlasmid columns so re-running doesn't create .x/.y columns
tf_cols <- setdiff(colnames(TFPlasmid), "Plasmid")
metadata_combined <- metadata_combined[, !colnames(metadata_combined) %in% c("Plasmid", tf_cols)]

# match on the exact SampleID; if that isn't in TFPlasmid, fall back to the ID without a "-B" suffix
metadata_combined$Plasmid <- ifelse(
  metadata_combined$SampleID %in% TFPlasmid_unique$Plasmid,
  metadata_combined$SampleID,
  sub("-B$", "", metadata_combined$SampleID)
)

n_before <- nrow(metadata_combined)
metadata_combined <- left_join(metadata_combined, TFPlasmid_unique, by = "Plasmid")
stopifnot(nrow(metadata_combined) == n_before)

# CHECK: how many rows found a match, and which SampleIDs didn't
has_match <- metadata_combined$Plasmid %in% TFPlasmid_unique$Plasmid
cat("Rows matched to TFPlasmid:", sum(has_match), "of", nrow(metadata_combined), "\n")
cat("Rows with no TFPlasmid match:", sum(!has_match), "\n")
if (any(!has_match)) {
  print(table(metadata_combined$SampleID[!has_match]))
}

metadata_combined %>%
  count(SampleID) %>%
  filter(n > 4)

write.csv(metadata_combined, "OCT2026metadata_updated_with_AssayPlates_COMBINED_SYNBIO.csv", row.names = FALSE)

metadata = metadata_combined

plate_rows <- LETTERS[1:16]          # A:P
plate_cols <- sprintf("%02d", 2:23)  # 02:23

wells <- as.vector(outer(plate_rows, plate_cols, paste0))

# Quadrant:
# A:B = A, C:D = B, E:F = C, G:H = D,
# I:J = A, K:L = B, M:N = C, O:P = D
quadrant_by_row <- rep(c("A", "B", "C", "D"), times = 2, each = 2)

# Barcode position:
# rows A:B = barcode group 1
# rows C:D = barcode group 2
# ...
# rows O:P = barcode group 8
barcode_group_by_row <- rep(1:8, each = 2)

# Columns 02:12 and 13:23 are two matching barcode blocks
barcode_number_by_col <- rep(0:10, times = 2)

# Build lookup for every well
meta <- expand.grid(
  row = plate_rows,
  col = plate_cols,
  stringsAsFactors = FALSE
)

meta$Array.Well <- paste0(meta$row, meta$col)

meta$Quadrant <- quadrant_by_row[match(meta$row, plate_rows)]

meta$BC <- paste0(
  9 + barcode_group_by_row[match(meta$row, plate_rows)] - 1 +
    barcode_number_by_col[match(meta$col, plate_cols)] * 8,
  "s"
)

# Keep only needed columns
meta <- meta[, c("Array.Well", "BC", "Quadrant")]

# Add well information to your metadata
metadata$BC <- meta$BC[match(metadata$Array.Well, meta$Array.Well)]
metadata$Quadrant <- meta$Quadrant[match(metadata$Array.Well, meta$Array.Well)]



metadata[metadata$Array.Well %in% c("A02", "B02", "A13", "B13"), ]

metadata$SampleName <- paste0(metadata$Assay.Plate, "-1-",
                                       metadata$Quadrant, "_",
                                       metadata$BC)

# ADDED: match metadata_combined$Source to MasterCV$Stock.number and add gene IDs
library(tidyr)
join_cols <- c("Primary_ID", "V5_Zm00001eb", "V4_Zm00001d", "GeneName")

# MasterCV lookup: exact match on Stock.number, one row per stock number
mc_lookup <- MasterCV %>%
  select(Stock.number, all_of(join_cols)) %>%
  mutate(Stock.number = trimws(as.character(Stock.number))) %>%
  filter(!is.na(Stock.number), Stock.number != "") %>%
  rename(Source = Stock.number) %>%
  group_by(Source) %>%
  summarise(across(all_of(join_cols), ~ paste(unique(.x[!is.na(.x) & .x != ""]), collapse = ", ")),
            .groups = "drop")

# split the one two-pUT Source on the comma, look each up, then recombine per row
src_join <- metadata %>%
  select(row_id, Source) %>%
  mutate(Source = trimws(as.character(Source))) %>%
  separate_rows(Source, sep = ",\\s*") %>%
  filter(!is.na(Source), Source != "") %>%
  left_join(mc_lookup, by = "Source") %>%
  group_by(row_id) %>%
  summarise(across(all_of(join_cols), ~ paste(unique(.x[!is.na(.x) & .x != ""]), collapse = ", ")),
            .groups = "drop")

n_before <- nrow(metadata)
metadata <- left_join(metadata, src_join, by = "row_id")
stopifnot(nrow(metadata) == n_before)
for (cc in join_cols) metadata[[cc]][metadata[[cc]] %in% ""] <- NA

# Sources that are NOT pUTs: copy the Source entry into Primary_ID
src <- trimws(as.character(metadata$Source))
non_pUT <- !is.na(src) & src != "" & !grepl("pUT", src)
metadata$Primary_ID[non_pUT] <- src[non_pUT]
cat("Rows where a non-pUT Source was copied to Primary_ID:", sum(non_pUT), "\n")
print(table(src[non_pUT]))

# CHECK: pUT Sources that found no match in MasterCV
pUT_rows <- !is.na(src) & grepl("pUT", src)
no_match <- pUT_rows & is.na(metadata$Primary_ID)
cat("Rows with a pUT Source:", sum(pUT_rows), " matched:", sum(pUT_rows & !no_match),
    " not matched:", sum(no_match), "\n")
if (any(no_match)) print(head(unique(src[no_match]), 20))

# CHECK: only one SampleID should have a comma in Source
cat("SampleIDs with a comma in Source:",
    paste(unique(metadata$SampleID[grepl(",", metadata$Source)]), collapse = ", "), "\n")

metadata$row_id <- NULL

write.csv(metadata, "metadata_OCT2026_FULL.csv")

IDs <- read.csv("IDS_Extra.csv"
)

# ADDED: where Source matches a GeneName in IDs, replace Primary_ID with the one from IDs
IDs$GeneName   <- trimws(as.character(IDs$GeneName))
IDs$Primary_ID <- trimws(as.character(IDs$Primary_ID))

# IDs should have one row per GeneName
cat("Duplicated GeneName in IDs:", sum(duplicated(IDs$GeneName)), "\n")
if (any(duplicated(IDs$GeneName))) print(IDs[IDs$GeneName %in% IDs$GeneName[duplicated(IDs$GeneName)], ])
IDs_unique <- IDs[!duplicated(IDs$GeneName), ]

src <- trimws(as.character(metadata$Source))
idx <- match(src, IDs_unique$GeneName)
hit <- !is.na(src) & !is.na(idx)

old_primary <- metadata$Primary_ID
metadata$Primary_ID[hit] <- IDs_unique$Primary_ID[idx[hit]]

write.csv(metadata, "metadata_GeneID_GeneName_November2026.csv")


