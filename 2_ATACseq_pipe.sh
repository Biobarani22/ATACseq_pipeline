#!/bin/bash
#SBATCH --job-name="ATACseq_processing"
#SBATCH --out="ATACseq_processing.out"
#SBATCH --partition week
#SBATCH --time=160:00:00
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
module load picard/2.25.6-Java-11

conda activate bedops

fastq_path=$1## folder path
fastq_1=$2
fastq_2=$3
sample=$4




###Alignment

#trim_galore -q 25 --phred33 --length 50 -e 0.1 --stringency 3 --paired $1.fq.gz $2.fq.gz --gzip -o /gpfs/gibbs/pi/schalper/all_projects/Noelia_Brain_mets/ATACseq

mkdir $sample
bowtie2 -p 4 -q -x /gpfs/ycga/datasets/genomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/genome -1 $fastq_path/$fastq_1 -2 $fastq_path/$fastq_2 -S $sample/$sample.sam

### Filter reads
samtools view -h -S -b -o $sample/$sample.unsorted.bam $sample/$sample.sam
 
rm $sample/$sample.sam 

### Sort BAM and Sort
sambamba sort -t 2 -o $sample/$sample.sorted.bam $sample/$sample.unsorted.bam

###Filter the only compared reads
samtools view -h -t 2 -f bam -F "[XS] == null and not unmapped" $sample/$sample.sorted.bam > $sample/$sample.sorted1.bam

### Removal of PCR duplicates
##java -jar $EBROOTPICARD/picard.jar MarkDuplicates REMOVE_DUPLICATES=true I=$sample/$sample.sorted1.bam O=$sample/$sample.sorted1.dedup.bam M=$sample/$sample.sorted1.duplicates.log
java -jar $EBROOTPICARD/picard.jar MarkDuplicates REMOVE_DUPLICATES=true I=$sample/$sample.sorted1.bam O=$sample/$sample.sorted1.dedup.bam M=$sample/$sample.sorted1.duplicates.log

### Filter mitochondrial reads
samtools index $sample/$sample.sorted1.dedup.bam
samtools idxstats $sample/$sample.sorted1.dedup.bam > $sample/$sample.sorted1.dedup.mitochondrial.stats
samtools view -h $sample/$sample.sorted1.dedup.bam | grep -v 'chrM' | samtools view -bS -o $sample/$sample.final.bam
samtools index $sample/$sample.final.bam


### Bam to bed
bedtools bamtobed -i $sample/$sample.final.bam > $sample/$sample.final.bed

# ##make directory
# mkdir $sample.MACS2

####1Peak calling
macs2 callpeak -f BAMPE -B --nomodel --extsize 200 --SPMR -g hs -n $sample/$sample.narrow -t $sample/$sample.final.bam --outdir $sample/$sample.MACS2 2> $sample/$sample.narrow.macs2.log
macs2 callpeak -f BAMPE -B --nomodel --extsize 200 --broad --SPMR -g hs -n $sample/$sample.broad -t $sample/$sample.final.bam --outdir $sample/$sample.MACS2 2> $sample/$sample.broad.macs2.log
bedtools sort -i $sample/$sample.final.bed > $sample/$sample.final_sortedbed.bed


##Genome coverage
bedtools genomecov -i $sample/$sample.final_sortedbed.bed -g /gpfs/ycga/datasets/genomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/genome

### Bed to Bedgraph
# awk '{printf "%s\t%d\t%d\t%2.3f\n" , K1_1,$2,$3,$5}' $sample.final_sortedbed.bed > $sample.final.bdg
# ##sort bedgraph
# sort -k1,1 -k2,2n $sample.final.bdg > $sample.final_sorted.bdg
# bedGraphToBigWig $sample.final_sorted.bdg /gpfs/gibbs/pi/schalper/sh/hg38.chrom.sizes $sample.final_sorted_FE.bw 
# 

### From Bam to Bigwig file
bamCoverage -b $sample/$sample.final.bam -o $sample/$sample.BPM_final.bw --binSize 20 --normalizeUsing BPM --extendReads 150 --centerReads -p 6 2> $sample/$sample.final_coverage.log
bamCoverage -b $sample/$sample.final.bam -o $sample/$sample.RPKM_final.bw --binSize 20 --normalizeUsing RPKM --extendReads 150 --centerReads -p 6 2> $sample/$sample.RPKM_final_coverage.log

## new addition to the code (updated on 22,Aug2025)

## Deeptools is needed ( this is will make each region gene coordinates comparison across the conditions from bed file (consensus.bed which is combined all conditions bed are combined and filtered using FE>5 and Padj <0.05 peaks)
## This will help us to compare same promoter or non-promoter regions to see the peaks enrichment across the conditons

multiBigwigSummary BED-file \
  --BED consensus.bed \
  -b B1_1W4.RPKM_final.bw B2_2W4.RPKM_final.bw B3_3W4.RPKM_final.bw B4_4W4.RPKM_final.bw B5_5W4.RPKM_final.bw B6_6W4.RPKM_final.bw B7_7W4.RPKM_final.bw B8_8W4.RPKM_final.bw \
  --outRawCounts Rep2_BW_signal.tsv \
  --smartLabels \
  -o Rep2_final_bw_summary