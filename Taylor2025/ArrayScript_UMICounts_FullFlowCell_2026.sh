#!/bin/bash
#SBATCH --job-name=AlignCountUMI
#SBATCH --partition=batch
#SBATCH --array=1-8
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=75gb
#SBATCH --time=72:00:00
#SBATCH --output=Count_%A_%a.out
#SBATCH --error=Count_%A_%a.err
#SBATCH --export=NONE

module load SAMtools/1.21-GCC-13.3.0
module load ncurses/6.3-GCCcore-11.3.0
module load zlib/1.2.12-GCCcore-11.3.0
module load UMI-tools/1.1.4-foss-2023a

###############################################
# 2. Plate directory
###############################################
BASE=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE}/Nelms_TF_L${SLURM_ARRAY_TASK_ID}/Mapped_Data

cd "$PLATE_DIR"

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

sacct -j 50032367_80 --format=JobID,JobName,State,ExitCode,ReqMem,MaxRSS,Elapsed