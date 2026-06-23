#!/bin/bash
#SBATCH --job-name="ATACseq_processing"
#SBATCH --out="ATACseq_processing.out"
##SBATCH --partition week
#SBATCH --time=24:00:00
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=20
#SBATCH --mem-per-cpu=20G
#SBATCH --mail-type=ALL



module load Trimmomatic/0.39-Java-11
module load Trim_Galore/0.6.7-GCCcore-10.2.0
module load MultiQC/1.10.1-foss-2020b-Python-3.8.6
module load FastQC/0.11.9-Java-11  
module load Bowtie2/2.4.2-GCC-10.2.0 
module load SAMtools/1.11-GCCcore-10.2.0
module load Sambamba/0.8.0-GCCcore-10.2.0
module load MACS2/2.2.7.1-foss-2020b-Python-3.8.6
module load BEDTools/2.30.0-GCCcore-10.2.0
module load BEDOPS/2.4.41 
module load Kent_tools/411-GCC-10.2.0 
module load deepTools/3.5.1-foss-2020b

conda activate bedops


sh 2_ATACseq_pipe.sh	/gpfs/gibbs/pi/schalper/all_projects/kishu_ATACseq/tumor/tumor_QC	N1_S1_L003_R1_001_val_1.fq.gz	N1_S1_L003_R2_001_val_2.fq.gz	N1
sh 2_ATACseq_pipe.sh	/gpfs/gibbs/pi/schalper/all_projects/kishu_ATACseq/tumor/tumor_QC	N2_S2_L003_R1_001_val_1.fq.gz	N2_S2_L003_R2_001_val_2.fq.gz	N2
