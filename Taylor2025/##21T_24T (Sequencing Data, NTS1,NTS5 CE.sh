##21T_24T (Sequencing Data, NTS1,NTS5 CELSeq, NTS5-NTS1-1 CELSeq)


## Moving Data from Work Directory to Taylor's Scratch Directory 
nohup rsync -av --progress \
  /work/bnlab/June_Sequencing_2026_Run2/June-25-2026/24323-17-06242026_163030/{21T,22T,23T,24T}*_L004_R*.fastq.gz \
  /scratch/tms51355/Taylor2026/June2026Sequencing_Run2/ \
  > move_21T_24T.log 2>&1 &

#########################################################################################################################

#!/bin/bash
#SBATCH --job-name=split_plate6
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=50gb
#SBATCH --time=12:00:00
#SBATCH --output=split_plate6.%j.out
#SBATCH --error=split_plate6.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

RAW_DIR=$(pwd)
RENAMED_DIR="${RAW_DIR}/renamed_fastqs"
mkdir -p "$RENAMED_DIR"

###############################################
# Mapping table — ONLY 21T–24T (Plate 6)
###############################################
declare -A map
map[21T]=NTS5_NTS1_1_A
map[22T]=NTS5_NTS1_1_B
map[23T]=NTS5_NTS1_1_C
map[24T]=NTS5_NTS1_1_D

###############################################
# Copy + rename FASTQs into renamed_fastqs/
###############################################
echo "Copying and renaming FASTQs…"

for f in {21T,22T,23T,24T}_S*_L004_R*_001.fastq.gz; do
    prefix=$(echo "$f" | cut -d_ -f1)
    newprefix=${map[$prefix]}

    if [[ -z "$newprefix" ]]; then
        echo "Skipping $f — no mapping found"
        continue
    fi

    newname=$(echo "$f" | sed "s/^${prefix}/${newprefix}/")
    echo "$f → $newname"
    cp "$f" "${RENAMED_DIR}/${newname}"
done

###############################################
# Create Plate_6 directory and move files
###############################################
cd "$RENAMED_DIR"

mkdir -p Plate_6

# Correct pattern — matches NTS5_NTS1_1_A*, NTS5_NTS1_1_B*, etc.
mv NTS5_NTS1_1* Plate_6/

echo "Plate 6 files prepared."

###################################################################################################################################
#!/bin/bash
#SBATCH --job-name=Plate6_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120gb
#SBATCH --time=6:00:00
#SBATCH --output=Plate6.%j.out
#SBATCH --error=Plate6.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

###############################################
# 2. Locate Plate_6 directory from split step
###############################################
BASE_DIR=/scratch/tms51355/Taylor2026/June2026Sequencing_Run2/renamed_fastqs
PLATE_DIR=${BASE_DIR}/Plate_6

echo "Processing Plate_6 directory: $PLATE_DIR"

if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Plate_6 directory not found"
    exit 1
fi

cd "$PLATE_DIR"

###############################################
# 3. Create output directories
###############################################
mkdir -p Mapped_Data/Demultiplexed
mkdir -p Mapped_Data/SRA_upload
mkdir -p Mapped_Data/hisat2_out
mkdir -p Mapped_Data/FeatureCount

###############################################
# 4. Demultiplexing (fastp + fastq-multx)
###############################################
echo "Starting demultiplexing..."

for file in *_R1_001.fastq.gz; do
    filename=$(basename "$file")
    file2=$(echo "$filename" | sed 's/_R1.*//')

    echo "Processing $file2..."

    fastp -w 6 \
        -i "$file" \
        -I "${file2}_R2_001.fastq.gz" \
        -o "Mapped_Data/Demultiplexed/umi_${file2}_R1.fastq.gz" \
        -O "Mapped_Data/Demultiplexed/umi_${file2}_R2.fastq.gz" \
        -A -Q -L -G --umi --umi_loc read2 --umi_len 10 --umi_prefix UMI

    fastq-multx -b -B /scratch/tms51355/Taylor2025/NTS3_NTS3_1_Seq/CELSeq_barcodes -m 1 \
        "Mapped_Data/Demultiplexed/umi_${file2}_R2.fastq.gz" \
        "Mapped_Data/Demultiplexed/umi_${file2}_R1.fastq.gz" \
        "${file2}_R2_001.fastq.gz" \
        -o "Mapped_Data/Demultiplexed/${file2}_%_R2.fastq.gz" \
           "Mapped_Data/Demultiplexed/${file2}_%.fastq.gz" \
           "Mapped_Data/Demultiplexed/${file2}_%_umi.fastq.gz"
done

echo "Demultiplexing complete."

###############################################
# 5. PostDemux processing
###############################################
cd "$PLATE_DIR/Mapped_Data"

echo "Running SRA_upload fastp..."

for file in Demultiplexed/*s.fastq.gz; do
    file2="${file:14:-9}"

    fastp -w 8 -B 10 \
        -i "Demultiplexed/${file2}.fastq.gz" \
        -I "Demultiplexed/${file2}_umi.fastq.gz" \
        -o "SRA_upload/${file2}.fastq.gz" \
        -O "SRA_upload/${file2}_umi.fastq.gz" \
        -A -Q -L -G
done

echo "Running hisat2_out trimming..."

for file in Demultiplexed/*s.fastq.gz; do
    file2="${file:14:-9}"

    if [ ! -f "hisat2_out/${file2}.bam" ]; then
        fastp -w 8 \
            -i "$file" \
            -o "hisat2_out/${file2}.fastq.gz" \
            -y -x -3 -a AAAAAAAAAAAA
    fi
done

echo "Plate 6 full pipeline complete."

##
```bash
#!/bin/bash
#SBATCH --job-name=Plate6_AlignCount
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100gb
#SBATCH --time=12:00:00
#SBATCH --output=Plate6_AlignCount.%j.out
#SBATCH --error=Plate6_AlignCount.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################
# 1. Load modules and activate environment
###############################################

module load HISAT2/2.2.1-gompi-2022a
module load SAMtools/1.21-GCC-13.3.0
module load Miniforge3/24.11.3-0

source $(conda info --base)/etc/profile.d/conda.sh
conda activate subread-env


###############################################
# 2. Plate 6 directory
###############################################

BASE_DIR=/scratch/tms51355/Taylor2026/June2026Sequencing_Run2/renamed_fastqs
PLATE_DIR=${BASE_DIR}/Plate_6
MAPPED_DIR=${PLATE_DIR}/Mapped_Data

echo "=============================================="
echo "Processing Plate 6"
echo "=============================================="

if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Plate_6 directory not found:"
    echo "$PLATE_DIR"
    exit 1
fi

cd "$MAPPED_DIR"


###############################################
# 3. Check trimmed FASTQ files
###############################################

echo "Checking trimmed FASTQ files..."

if ! compgen -G "hisat2_out/*.fastq.gz" > /dev/null; then
    echo "ERROR: No trimmed FASTQ files found in:"
    echo "$MAPPED_DIR/hisat2_out"
    exit 1
fi

echo "Trimmed FASTQ files found:"
ls -lh hisat2_out/*.fastq.gz
echo


###############################################
# 4. HISAT2 alignment
###############################################

echo "=============================================="
echo "Starting HISAT2 alignment..."
echo "=============================================="

for file in hisat2_out/*.fastq.gz; do

    fname=$(basename "$file")
    sample=${fname:0:-9}

    echo "Aligning: $fname"
    echo "Sample:   $sample"

    hisat2 \
        -p 8 \
        --dta \
        -x /scratch/tms51355/Taylor2025/NTS3_NTS3_1_Seq/maize_tran \
        -U "$file" \
        | samtools view -bS - \
        > "hisat2_out/${sample}_unsorted.bam"

    samtools sort \
        -@ 8 \
        "hisat2_out/${sample}_unsorted.bam" \
        -o "hisat2_out/${sample}.bam"

    rm "hisat2_out/${sample}_unsorted.bam"

    echo "Finished: $sample"
    echo

done

echo "HISAT2 alignment complete."


###############################################
# 5. FeatureCounts
###############################################

echo "=============================================="
echo "Starting featureCounts..."
echo "=============================================="

BAMS=$(find hisat2_out \
    -maxdepth 1 \
    -name "*.bam" \
    -type f \
    | sort)

if [ -z "$BAMS" ]; then
    echo "ERROR: No BAM files found in hisat2_out/"
    exit 1
fi

echo "BAM files being counted:"
echo "$BAMS"
echo

mkdir -p FeatureCount

featureCounts \
    -T 8 \
    -s 1 \
    -a "/scratch/tms51355/Taylor2025/July2025Sequencing_NTS2/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3" \
    -t gene \
    -g ID \
    -o "FeatureCount/Plate_6_counts.tab" \
    --readExtension5 500 \
    -R BAM \
    $BAMS


###############################################
# 6. Completion
###############################################

echo "=============================================="
echo "Plate 6 alignment + featureCounts complete."
echo "=============================================="

echo "Trimmed FASTQs:"
echo "$MAPPED_DIR/hisat2_out"

echo "BAM files:"
echo "$MAPPED_DIR/hisat2_out"

echo "FeatureCounts:"
echo "$MAPPED_DIR/FeatureCount/Plate_6_counts.tab"
echo "=============================================="
```
###### 

## Plate_6, NTS5-NTS1-1 

setwd("C:/Users/taylo/Desktop/2026_Nelms/UMICounts/NTS5-NTS1")
metadata = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/Array/metadata_TFAtlas.csv")

controls_by_plate <- split(
  metadata$Array.Well[metadata$SampleID == "mCherry"],
  metadata$Assay.Plate[metadata$SampleID == "mCherry"]
)

library(dplyr)
LayoutPlate = paste(rep(LETTERS[1:16], 24), 0, rep(1:24, each = 16), sep = '')
LayoutPlate = unlist(lapply(strsplit(LayoutPlate, ''), function(xx) { paste(xx[1], xx[length(xx) - 1], xx[length(xx)], sep = '') }))
names(LayoutPlate) = LayoutPlate[384:1]

files = dir('UMIcounts')
files <- files[!grepl("_[0-8]s\\.tsv$", files)]

A <- list()
failed <- character()
for (f in files) {
  r <- tryCatch(
    read.table(file.path("UMIcounts", f), sep = "\t", header = TRUE, row.names = 1),
    error = function(e) { message("FAILED: ", f, " -> ", conditionMessage(e)); NULL }
  )
  if (is.null(r)) failed <- c(failed, f) else A[[f]] <- r
}
length(A); failed

gns = unique(unlist(lapply(A, rownames)))
A2 = matrix(NA, nrow = length(gns), ncol = length(A))
rownames(A2) = gns
colnames(A2) = files
colnames(A2) <- gsub("_S[0-9]+_L[0-9]+", "", colnames(A2))
colnames(A2) <- sub("\\.bam.featureCounts.tsv$", "", colnames(A2))

for (i in 1:length(A)) {
    A2[rownames(A[[i]]),i] = A[[i]][,1]
    cat(i,'\n')
}

A2[is.na(A2)] = 0
A2 = A2[rowSums(A2) > 0,]
A2 <- A2[grepl("^Zm", rownames(A2)), ]

for (g in unique(rownames(A)[duplicated(rownames(A2))])) {
    i = which(rownames(A2) == g)
    A2[i[1],] = colSums(A2[i,])
    A2 = A2[-i[-1],]
}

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
  c(paste0("NTS5_NTS1_1_A_", bc), paste0("NTS5_NTS1_1_B_", bc))
}))

CD <- unlist(lapply(bc, function(bc) {
  c(paste0("NTS5_NTS1_1_C_", bc), paste0("NTS5_NTS1_1_D_", bc))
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
write.csv(A2, "A2_NTS5_NTS1_1_PreNormalization.csv")

metadata = read.csv("C:/Users/taylo/Desktop/TF Project Master Doucments/metadata_TFAtlas.csv")
metadata <- metadata[grepl("NTS5-NTS1", metadata$Assay.Plate), ]

A2 <- A2[!(rownames(A2) %in% unlist(strsplit(metadata[,5], ', '))),]
TPM = sweep(A2, 2, colSums(A2), '/')*10^6
logTPM = log10(TPM+100)
logTPMf = logTPM[rowSums(A2 >= 10) >= 2,]

controls <- controls_by_plate[["NTS5-NTS1"]]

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
write.csv(Z, "Z_NTS5_NTS1_1.csv")

A2 <- read.csv("A2_NTS5_NTS1_1_PreNormalization.csv",
               row.names = 1,
               check.names = FALSE)
well_to_sample <- setNames(metaID$sample, metaID$well)
colnames(A2) <- well_to_sample[colnames(A2)]

reads = read.table('C:/Users/taylo/Desktop/2026_Nelms/UMICounts/NTS5-NTS1/Plate_6_counts.tab.summary', header=T, sep = '\t', stringsAsFactors=F, row.names=1)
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

write.csv(RperU, "ReadsPerUMI_NTS5_NTS1_1.csv")

qc_df <- data.frame(
  well            = colnames(A2),
  UMIcounts       = colSums(A2),
  gene_counts     = colSums(A2 > 0),
  ReadsperUMI     = as.numeric(RperU[colnames(A2)]),
  UMI_per_gene    = colSums(A2) / colSums(A2 > 0),
  row.names       = NULL
)

write.csv(qc_df, "QC_summary_NTS5_NTS1_1.csv", row.names = FALSE)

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


QC_NTS5_NTS1_1 = read.csv("QC_summary_NTS5_NTS1_1.csv")

library(dplyr)

QC_NTS5_NTS1_1 %>%
  mutate(quadrant = sub(".*_([A-D])_.*", "\\1", well)) %>%
  group_by(quadrant) %>%
  summarise(
    mean_ReadsperUMI = mean(ReadsperUMI),
    mean_UMIcounts   = mean(UMIcounts),
    mean_gene_counts = mean(gene_counts),
    mean_UMI_per_gene = mean(UMI_per_gene)
  )


  # A tibble: 4 × 5
  quadrant mean_ReadsperUMI mean_UMIcounts mean_gene_counts mean_UMI_per_gene
  <chr>               <dbl>          <dbl>            <dbl>             <dbl>
1 A                    1.80        645360.           18604.              33.6
2 B                    1.67        301823.           15108.              18.7
3 C                    1.78        422356.           16981.              24.1
4 D                    1.84        316213.           15562.              19.2

plot UMIs per sample 