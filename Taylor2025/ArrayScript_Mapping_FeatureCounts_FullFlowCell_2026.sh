#!/bin/bash
#SBATCH --job-name=AlignCountUMI
#SBATCH --partition=batch
#SBATCH --array=1-8
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=250gb
#SBATCH --time=72:00:00
#SBATCH --output=AlignCount_%A_%a.out
#SBATCH --error=AlignCount_%A_%a.err
#SBATCH --export=NONE

###############################################
# 1. Load modules
###############################################
module load HISAT2/2.2.1-gompi-2022a
module load SAMtools/1.21-GCC-13.3.0
module load Miniforge3/24.11.3-0
source $(conda info --base)/etc/profile.d/conda.sh
conda activate subread-env
module load ncurses/6.3-GCCcore-11.3.0
module load zlib/1.2.12-GCCcore-11.3.0
module load UMI-tools/1.1.4-foss-2023a

###############################################
# 2. Plate directory
###############################################
BASE=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE}/Nelms_TF_L${SLURM_ARRAY_TASK_ID}/Mapped_Data

cd "$PLATE_DIR"

###############################################
# 3. HISAT2 alignment
###############################################
for file in Demultiplexed/*s.fastq.gz; do
    fname=$(basename "$file")
    sample=${fname:0:-9}

    hisat2 -p 8 --dta \
        -x /scratch/tms51355/Taylor2025/NTS3_NTS3_1_Seq/maize_tran \
        -U "hisat2_out/${sample}.fastq.gz" \
        | samtools view -bS - > "hisat2_out/${sample}_unsorted.bam"

    samtools sort -@ 8 \
        "hisat2_out/${sample}_unsorted.bam" \
        -o "hisat2_out/${sample}.bam"

    rm "hisat2_out/${sample}_unsorted.bam"
done

###############################################
# 4. featureCounts
###############################################
BAMS=$(ls hisat2_out/*s.bam)

featureCounts -T 8 -s 1 \
  -a "/scratch/tms51355/Taylor2025/July2025Sequencing_NTS2/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3" \
  -t gene -g ID \
  -o "FeatureCount/Nelms_TF_L${SLURM_ARRAY_TASK_ID}_counts.tab" \
  --readExtension5 500 -R BAM $BAMS

echo "Nelms_TF_L${SLURM_ARRAY_TASK_ID} complete."

mkdir -p bams
mkdir -p UMIcounts

for file in FeatureCount/*.bam; do
    fname=$(basename "$file")      # e.g. sample_9s.bam
    sample="${fname:0:-4}"         # strip .bam

    echo "Processing $sample..."

    # Sort BAM
    samtools sort -@ 8 "$file" -o "bams/${sample}.bam"

    # Index BAM
    samtools index "bams/${sample}.bam"

    # UMI-tools count
    umi_tools count \
        --per-gene \
        --gene-tag=XT \
        --assigned-status-tag=XS \
        -I "bams/${sample}.bam" \
        -S "UMIcounts/${sample}.tsv"
done

echo "Nelms_TF_L${SLURM_ARRAY_TASK_ID} complete."