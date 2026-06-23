#!/bin/bash
#SBATCH --job-name=ATAC
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --time=24:00:00
##SBATCH --partition week
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=100G
#SBATCH --mail-type=FAIL


module load MultiQC/1.10.1-foss-2020b-Python-3.8.6
module load FastQC/0.11.9-Java-11
module load Bowtie2/2.4.2-GCC-10.2.0
module load SAMtools/1.11-GCCcore-10.2.0
module load Sambamba/0.8.0-GCCcore-10.2.0
module load MACS2/2.2.7.1-foss-2020b-Python-3.8.6
module load BEDTools/2.30.0-GCCcore-10.2.0
module load BEDOPS/2.4.41 
module load Kent_tools/461-GCC-12.2.0 
module load deepTools/3.5.1-foss-2020b

conda activate bedops

#!/bin/bash
set -euo pipefail

#fastq_path=$1
#fastq1=$2
#fastq2=$3
#sample=$4

# Paths to references (edit if needed)
BOWTIE2_INDEX="/gpfs/ycga/datasets/genomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/genome"
CHROMSIZES="/gpfs/gibbs/pi/schalper/sh/hg38.chrom.sizes"
GENOME_SIZE="/gpfs/ycga/datasets/genomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/genome"

#mkdir -p $sample
sample="/vast/palmer/pi/schalper/all_projects/kishu/sep2025/PC9_ATAC_2026/Trimmomatic/K1/"
#echo "=== Running pipeline for $sample ==="

### 1. Alignment
#bowtie2 -p 4 -x $BOWTIE2_INDEX \
#    -1 $fastq_path/$fastq1 -2 $fastq_path/$fastq2 \
#    -S $sample/$sample.sam

### 2. Convert SAM → BAM
#samtools view -@ 4 -bS $sample/$sample.sam > $sample/$sample.unsorted.bam

### 3. Sort BAM
#sambamba sort -t 2 -o $sample/$sample.sorted.bam $sample/$sample.unsorted.bam

### 4. Filter mapped, high-quality reads
#samtools view -@ 2 -b -q 30 -F 4 $sample/$sample.sorted.bam > $sample/$sample.sorted1.bam

### 5. Remove PCR duplicates
java -jar $EBROOTPICARD/picard.jar MarkDuplicates \
    REMOVE_DUPLICATES=true \
    I=$sample/$sample.sorted1.bam \
    O=$sample/$sample.sorted1.dedup.bam \
    M=$sample/$sample.sorted1.duplicates.log

samtools index $sample/$sample.sorted1.dedup.bam

### 6. Remove mitochondrial reads
samtools idxstats $sample/$sample.sorted1.dedup.bam | cut -f 1 | grep -v "chrM" | \
    xargs samtools view -@ 2 -b $sample/$sample.sorted1.dedup.bam > $sample/$sample.final.bam

samtools index $sample/$sample.final.bam

### 7. Cleanup only if final BAM is valid
if [ -s "$sample/$sample.final.bam" ] && samtools quickcheck $sample/$sample.final.bam; then
    echo "Final BAM validated — cleaning intermediates"
    rm -f $sample/$sample.sam \
          $sample/$sample.unsorted.bam \
          $sample/$sample.sorted.bam \
          $sample/$sample.sorted1.bam
else
    echo " Warning: $sample.final.bam is corrupted or empty — keeping intermediates"
fi

### 8. BAM → BED
bedtools bamtobed -i $sample/$sample.final.bam > $sample/$sample.final.bed

### 9. Peak calling (narrow & broad)
mkdir -p $sample/$sample.MACS2
macs2 callpeak -f BAMPE -B --nomodel --extsize 200 --SPMR -g hs \
    -n $sample/$sample.narrow -t $sample/$sample.final.bam \
    --outdir $sample/$sample.MACS2 2> $sample/$sample.narrow.macs2.log

macs2 callpeak -f BAMPE -B --nomodel --extsize 200 --broad --SPMR -g hs \
    -n $sample/$sample.broad -t $sample/$sample.final.bam \
    --outdir $sample/$sample.MACS2 2> $sample/$sample.broad.macs2.log

### 10. Sort BED
bedtools sort -i $sample/$sample.final.bed > $sample/$sample.final_sortedbed.bed

### 11. Genome coverage (BedGraph + BigWig)
bedtools genomecov -bg -i $sample/$sample.final_sortedbed.bed -g $GENOME_SIZE > $sample/$sample.final.bdg

sort -k1,1 -k2,2n $sample/$sample.final.bdg > $sample/$sample.final_sorted.bdg
bedGraphToBigWig $sample/$sample.final_sorted.bdg $CHROMSIZES $sample/$sample.final_FE.bw

### 12. BigWig with deepTools
bamCoverage -b $sample/$sample.final.bam -o $sample/$sample.RPKM_final.bw \
    --binSize 20 --normalizeUsing RPKM --extendReads 150 --centerReads -p 6 \
    2> $sample/$sample.RPKM_final_coverage.log

echo "=== Pipeline completed for $sample ==="
