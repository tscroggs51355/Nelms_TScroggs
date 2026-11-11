#!/bin/bash
#SBATCH --job-name=Lane1_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=225gb
#SBATCH --time=48:00:00
#SBATCH --output=Lane1.%j.out
#SBATCH --error=Lane1.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L1

echo "Processing Lane 1 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 1 directory not found"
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

echo "Lane 1 full pipeline complete."

#!/bin/bash
#SBATCH --job-name=Lane2_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=225gb
#SBATCH --time=24:00:00
#SBATCH --output=Lane2.%j.out
#SBATCH --error=Lane2.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L2

echo "Processing Lane 2 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 2 directory not found"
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

echo "Lane 2 full pipeline complete."

#!/bin/bash
#SBATCH --job-name=Lane3_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=225gb
#SBATCH --time=24:00:00
#SBATCH --output=Lane3.%j.out
#SBATCH --error=Lane3.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L3

echo "Processing Lane 3 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 3 directory not found"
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

echo "Lane 3 full pipeline complete."

#!/bin/bash
#SBATCH --job-name=Lane4_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=225gb
#SBATCH --time=24:00:00
#SBATCH --output=Lane4.%j.out
#SBATCH --error=Lane4.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L4

echo "Processing Lane 4 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 4 directory not found"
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

echo "Lane 4 full pipeline complete."

#!/bin/bash
#SBATCH --job-name=Lane5_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200gb
#SBATCH --time=24:00:00
#SBATCH --output=Lane5.%j.out
#SBATCH --error=Lane5.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L5

echo "Processing Lane 5 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 4 directory not found"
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

echo "Lane 5 full pipeline complete."

#!/bin/bash
#SBATCH --job-name=Lane6_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=175gb
#SBATCH --time=12:00:00
#SBATCH --output=Lane6.%j.out
#SBATCH --error=Lane6.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L6
echo "Processing Lane 6 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 6 directory not found"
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

echo "Lane 6 full pipeline complete."


#!/bin/bash
#SBATCH --job-name=Lane7_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=175gb
#SBATCH --time=12:00:00
#SBATCH --output=Lane7.%j.out
#SBATCH --error=Lane7.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L7
echo "Processing Lane 7 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 7 directory not found"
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

echo "Lane 7 full pipeline complete."

#!/bin/bash
#SBATCH --job-name=Lane8_FullPipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=175gb
#SBATCH --time=12:00:00
#SBATCH --output=Lane8.%j.out
#SBATCH --error=Lane8.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=taylor.scroggs@uga.edu
#SBATCH --export=NONE

###############################################

###############################################
# 1. Load modules and activate environment
###############################################
module load Miniforge3/24.11.3-0
source activate /home/tms51355/Fastq-Multx/
module load fastp/0.23.4-GCC-13.2.0

BASE_DIR=/scratch/tms51355/Taylor2026/October2026Sequencing
PLATE_DIR=${BASE_DIR}/Nelms_TF_L8
echo "Processing Lane 8 directory: $PLATE_DIR"


if [ ! -d "$PLATE_DIR" ]; then
    echo "ERROR: Lane 8 directory not found"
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

echo "Lane 8 full pipeline complete."