#!/bin/bash
#SBATCH --job-name=PC9_ATAC2026
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --time=24:00:00
##SBATCH --partition=short
#SBATCH --array=0-3                     # total number of samples =4
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3                  # Threads per sample
#SBATCH --mem=100G
#SBATCH --mail-type=FAIL


module purge
module load Trim_Galore/0.6.7-GCCcore-10.2.0
module load FastQC/0.11.9-Java-11

OUT=/vast/palmer/pi/schalper/all_projects/kishu/sep2025/PC9_ATAC_2026

trim_galore -q 20 --phred33 --stringency 3 --length 20 -e 0.1 --paired \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K1/K1_S7_L002_R1_001.fastq.gz \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K1/K1_S7_L002_R2_001.fastq.gz \
--gzip -o $OUT

trim_galore -q 20 --phred33 --stringency 3 --length 20 -e 0.1 --paired \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K2/K2_S8_L002_R1_001.fastq.gz \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K2/K2_S8_L002_R2_001.fastq.gz \
--gzip -o $OUT

trim_galore -q 20 --phred33 --stringency 3 --length 20 -e 0.1 --paired \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K3/K3_S9_L002_R1_001.fastq.gz \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K3/K3_S9_L002_R2_001.fastq.gz \
--gzip -o $OUT

trim_galore -q 20 --phred33 --stringency 3 --length 20 -e 0.1 --paired \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K4/K4_S10_L002_R1_001.fastq.gz \
/ycga-gpfs/sequencers/illumina/sequencerX/runs/20251231_LH00309_0523_B237CHVLT4/Data/Intensities/BaseCalls/Unaligned-1/Project_Kr554/Sample_K4/K4_S10_L002_R2_001.fastq.gz \
--gzip -o $OUT


fastqc K1_S7_L002_R1_001_val_1.fq.gz
fastqc K1_S7_L002_R2_001_val_2.fq.gz
fastqc K2_S8_L002_R2_001_val_1.fq.gz
fastqc K2_S8_L002_R2_001_val_2.fq.gz
fastqc K3_S9_L002_R1_001_val_1.fq.gz
fastqc K3_S9_L002_R2_001_val_2.fq.gz
fastqc K4_S10_L002_R1_001_val_1.fq.gz
fastqc K4_S10_L002_R2_001_val_2.fq.gz
