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








































































###### Scratch Pad Below THIS. not important analysis #####################
plate_rows <- c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N", "O", "P")
plate_cols <- sprintf("%02d", 2:23)

wells <- as.vector(outer(plate_rows, plate_cols, paste0))

length(wells) 

barcodes <- rep(paste0(9:96, "s"), times = 4)

meta <- data.frame(
  well = wells,
  BC   = barcodes
)

bc <- paste0(9:96, "s")

AB <- unlist(lapply(bc, function(bc) {
  c(paste0("NTS2_NTS3_1_A_", bc), paste0("NTS2_NTS3_1_B_", bc))
}))

CD <- unlist(lapply(bc, function(bc) {
  c(paste0("NTS2_NTS3_1_C_", bc), paste0("NTS2_NTS3_1_D_", bc))
}))


Wellorder <- c(AB, CD)
Wellorder <- Wellorder[Wellorder %in% colnames(A2)]
A2 <- A2[, Wellorder, drop = FALSE]



metaID <- data.frame(
  sample = colnames(A2),
  well   = meta$well)

  sample_lookup <- setNames(metadata$SampleID, metadata$Array.Well)
metaID$SampleID <- sample_lookup[metaID$well]


sample_to_well <- setNames(metaID$well, metaID$sample)
colnames(A2) <- sample_to_well[colnames(A2)]
write.csv(A2, "A2_NTS2_NTS3_1_PreNormalization.csv")

metadata = read.csv("Array/metadata_TFAtlas.csv")
metadata <- metadata[grepl("NTS2-NTS3", metadata$Assay.Plate), ]

A2 <- A2[!(rownames(A2) %in% unlist(strsplit(metadata[,5], ', '))),]
TPM = sweep(A2, 2, colSums(A2), '/')*10^6
logTPM = log10(TPM+100)
logTPMf = logTPM[rowSums(A2 >= 10) >= 2,]

controls <- controls_by_plate[["NTS2-NTS3"]]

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

Z = normalize() 
Z_filtered <- Z[rowSums(abs(Z) >= log10(4)) > 0, ]
write.csv(Z, "Z_NTS2_NTS3_1.csv")

## Normalized Data in Z, filtred data in Z_filted for NTS2-NTS3-1 
A2 <- read.csv("A2_NTS2_NTS3_1_PreNormalization.csv",
               row.names = 1,
               check.names = FALSE)
well_to_sample <- setNames(metaID$sample, metaID$well)
colnames(A2) <- well_to_sample[colnames(A2)]

reads = read.table('C:/Users/taylo/Desktop/TF Project Master Doucments/NTS1,NTS5Bulk/Plate_1/Plate_1_counts.tab.summary', header=T, sep = '\t', stringsAsFactors=F, row.names=1)
colnames(reads) <- substr(colnames(reads), 12, nchar(colnames(reads)) - 4)
colnames(reads) <- gsub("_S[0-9]+_L[0-9]+", "", colnames(reads))
colnames(reads)<- gsub("\\.", "-", colnames(reads))
reads_XX= reads


valid_cols <- intersect(colnames(A2), colnames(reads_XX))
A2 <- A2[, valid_cols, drop = FALSE]
reads_XX <- reads_XX[, valid_cols, drop = FALSE]
reads_XX <- reads_XX[, match(colnames(A2), colnames(reads_XX))]
RperU = (reads_XX[1,])/(colSums(A2))
RperU <- as.data.frame(RperU)
RperU_vec <- as.numeric(RperU["Assigned", ])
names(RperU_vec) <- colnames(RperU)

svg(" ReadsPerUMIBarplot.svg", width = 8, height = 8)
barplot(RperU_vec,
        las = 2,              
        col = "hotpink",
        border = NA,
        main = "Reads per UMI",
        ylab = "Reads per UMI",
        cex.names = 0.7)
dev.off()

write.csv(RperU, "ReadsPerUMI_NTS2_NTS3_1.csv")

qc_df <- data.frame(
  well            = colnames(A2),
  UMIcounts       = colSums(A2),
  gene_counts     = colSums(A2 > 0),
  ReadsperUMI     = as.numeric(RperU[colnames(A2)]),
  UMI_per_gene    = colSums(A2) / colSums(A2 > 0),
  row.names       = NULL
)

write.csv(qc_df, "QC_summary_NTS2_NTS3_1.csv", row.names = FALSE)

summary(colSums(A2[,grep("A", colnames(A2))]))
summary(colSums(A2[,grep("B", colnames(A2))]))
summary(colSums(A2[,grep("C", colnames(A2))]))
summary(colSums(A2[,grep("D", colnames(A2))]))
summary(colSums(A2))

> summary(colSums(A2[,grep("A", colnames(A2))]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    350   10209   14654   17164   21132   78403 
> summary(colSums(A2[,grep("B", colnames(A2))]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    117    8593   12260   14616   18402   48875 
> summary(colSums(A2[,grep("C", colnames(A2))]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   1928    7646   12472   14584   19121   60100 
> summary(colSums(A2[,grep("D", colnames(A2))]))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
     41    7386   12481   16048   20302   65264 
> summary(colSums(A2))
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
     41    8070   12906   15603   19955   78403 