## NTS2 Remap for SRA/Upload 
## For NTS2-NTS2-1, didn't have a system setup to auto create SRAUpload Folder so, re ran those fastqs with the new pipeline

## Files for quadrant B and C and the name of each of the files exactly 
/scratch/tms51355/Taylor2025/July2025Sequencing_NTS2/Raw_Data
NTS2_NTS2_1_B_S37_L008_R1_001.fastq.gz
NTS2_NTS2_1_B_S37_L008_R2_001.fastq.gz
NTS2_NTS2_1_C_S38_L008_R1_001.fastq.gz
NTS2_NTS2_1_C_S38_L008_R2_001.fastq.gz

## Files for quadrant A and D and the name of each of the files exactly 
/scratch/tms51355/Taylor2025/August_5_Sequencing_NTS2-NTS2-1/Raw_Data
NTS2_NTS2_1_A_R1.fastq.gz
NTS2_NTS2_1_A_R2.fastq.gz
NTS2_NTS2_1_D_R1.fastq.gz
NTS2_NTS2_1_D_R2.fastq.gz

## Full pipeline 
#!/bin/bash
#SBATCH --job-name=November2026_NTS2_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=300gb
#SBATCH --time=72:00:00
#SBATCH --output=November2026_NTS2.%j.out
#SBATCH --error=November2026_NTS2.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE


###############################################
# 1. Load modules and activate environment (demultiplexing)
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

###############################################
# 2. Copy files into new directory
###############################################
JULY_DIR=/scratch/tms51355/Taylor2025/July2025Sequencing_NTS2/Raw_Data
AUG_DIR=/scratch/tms51355/Taylor2025/August_5_Sequencing_NTS2-NTS2-1/Raw_Data
PLATE_DIR=/scratch/tms51355/Taylor2026/November2026_NTS2
MAPPED_DIR=${PLATE_DIR}/Mapped_Data

mkdir -p "$PLATE_DIR"

echo "Copying files to $PLATE_DIR"

# July files (already named *_R1_001 / *_R2_001)
for f in NTS2_NTS2_1_B_S37_L008_R1_001.fastq.gz \
         NTS2_NTS2_1_B_S37_L008_R2_001.fastq.gz \
         NTS2_NTS2_1_C_S38_L008_R1_001.fastq.gz \
         NTS2_NTS2_1_C_S38_L008_R2_001.fastq.gz; do
    cp "${JULY_DIR}/${f}" "${PLATE_DIR}/${f}" || { echo "ERROR copying $f"; exit 1; }
done

# August files (renamed on copy to match the July naming convention)
#   A -> NTS2_NTS2_1_A_S00_L000_R{1,2}_001.fastq.gz
#   D -> NTS2_NTS2_1_D_S01_L001_R{1,2}_001.fastq.gz
for r in R1 R2; do
    cp "${AUG_DIR}/NTS2_NTS2_1_A_${r}.fastq.gz" \
       "${PLATE_DIR}/NTS2_NTS2_1_A_S00_L000_${r}_001.fastq.gz" \
       || { echo "ERROR copying NTS2_NTS2_1_A_${r}.fastq.gz"; exit 1; }

    cp "${AUG_DIR}/NTS2_NTS2_1_D_${r}.fastq.gz" \
       "${PLATE_DIR}/NTS2_NTS2_1_D_S01_L001_${r}_001.fastq.gz" \
       || { echo "ERROR copying NTS2_NTS2_1_D_${r}.fastq.gz"; exit 1; }
done

echo "Processing directory: $PLATE_DIR"

if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: directory not found"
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

echo "Demultiplexing and trimming complete."


###############################################
# 6. Switch modules and environment (alignment + counting)
###############################################
conda deactivate
module unload fastp/0.23.4-GCC-13.2.0

module load HISAT2/2.2.1-gompi-2022a
module load SAMtools/1.21-GCC-13.3.0
module load Miniforge3/24.11.3-0

source $(conda info --base)/etc/profile.d/conda.sh
conda activate subread-env


###############################################
# 7. Check trimmed FASTQ files
###############################################
cd "$MAPPED_DIR"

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
# 8. HISAT2 alignment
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
# 9. FeatureCounts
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
    -o "FeatureCount/November2026_NTS2_counts.tab" \
    --readExtension5 500 \
    -R BAM \
    $BAMS


###############################################
# 10. Completion
###############################################

echo "=============================================="
echo "November2026_NTS2 full pipeline complete."
echo "=============================================="

echo "Trimmed FASTQs:"
echo "$MAPPED_DIR/hisat2_out"

echo "BAM files:"
echo "$MAPPED_DIR/hisat2_out"

echo "FeatureCounts:"
echo "$MAPPED_DIR/FeatureCount/November2026_NTS2_counts.tab"