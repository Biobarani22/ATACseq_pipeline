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




module load Trim_Galore/0.6.7-GCCcore-10.2.0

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



#sh  ATAC_process.sh	/vast/palmer/pi/schalper/all_projects/kishu/sep2025/PC9_ATAC_2026 	K1_S7_L002_R1_001_val_1.fq.gz	K1_S7_L002_R2_001_val_2.fq.gz	K1
#sh  ATAC_process.sh	/vast/palmer/pi/schalper/all_projects/kishu/sep2025/PC9_ATAC_2026	K2_S8_L002_R1_001_val_1.fq.gz	K2_S8_L002_R2_001_val_2.fq.gz	K2
sh  ATAC_process.sh	/vast/palmer/pi/schalper/all_projects/kishu/sep2025/PC9_ATAC_2026/fixed_fqs K3_S9_L002_R1_001_val_1.fq.gz	K3_S9_L002_R2_001_val_2.fq.gz	K3
sh  ATAC_process.sh	/vast/palmer/pi/schalper/all_projects/kishu/sep2025/PC9_ATAC_2026/fixed_fqs K4_S10_L002_R1_001_val_1.fq.gz	K4_S10_L002_R2_001_val_2.fq.gz	K4



# # Path to search for SAM files
# sam_root="/vast/palmer/pi/schalper/all_projects/kishu/sep2025/PC9_ATAC_2026"
# 
# # Paths to references (edit if needed)
# BOWTIE2_INDEX="/gpfs/ycga/datasets/genomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/genome"
# CHROMSIZES="/gpfs/gibbs/pi/schalper/sh/hg38.chrom.sizes"
# GENOME_SIZE="/gpfs/ycga/datasets/genomes/Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/genome"
# 
# # Find all SAM files
# find "$sam_root" -name "*.sam" > sam_file_list.txt
# 
# echo "Found SAM files:"
# cat sam_file_list.txt
# 
# while read samfile; do
#     dir=$(dirname "$samfile")              # directory of sam file
#     base=$(basename "$samfile" .sam)       # filename without extension
# 
#     echo "=== Processing $samfile ==="
# 
#     ### 2. Convert SAM → BAM
#     samtools view -@ 4 -bS "$samfile" > "$dir/$base.unsorted.bam"
# 
#     ### 3. Sort BAM
#     sambamba sort -t 2 -o "$dir/$base.sorted.bam" "$dir/$base.unsorted.bam"
# 
#     ### 4. Filter mapped, high-quality reads
#     samtools view -@ 2 -b -q 30 -F 4 "$dir/$base.sorted.bam" > "$dir/$base.sorted1.bam"
# 
#     ### 5. Remove PCR duplicates
#     java -jar $EBROOTPICARD/picard.jar MarkDuplicates \
#         REMOVE_DUPLICATES=true \
#         I="$dir/$base.sorted1.bam" \
#         O="$dir/$base.sorted1.dedup.bam" \
#         M="$dir/$base.sorted1.duplicates.log"
# 
#     samtools index "$dir/$base.sorted1.dedup.bam"
# 
#     ### 6. Remove mitochondrial reads
#     samtools idxstats "$dir/$base.sorted1.dedup.bam" | cut -f 1 | grep -v "chrM" | \
#         xargs samtools view -@ 2 -b "$dir/$base.sorted1.dedup.bam" > "$dir/$base.final.bam"
# 
#     samtools index "$dir/$base.final.bam"
# 
#     ### 7. Cleanup intermediates
#     if [ -s "$dir/$base.final.bam" ] && samtools quickcheck "$dir/$base.final.bam"; then
#         echo "Final BAM validated — cleaning intermediates"
#         rm -f "$dir/$base.unsorted.bam" \
#               "$dir/$base.sorted.bam" \
#               "$dir/$base.sorted1.bam"
#     else
#         echo "Warning: $base.final.bam is corrupted or empty — keeping intermediates"
#     fi
# 
#     ### 8. BAM → BED
#     bedtools bamtobed -i "$dir/$base.final.bam" > "$dir/$base.final.bed"
# 
#     ### 9. Peak calling
#     mkdir -p "$dir/$base.MACS2"
#     macs2 callpeak -f BAMPE -B --nomodel --extsize 200 --SPMR -g hs \
#         -n "$dir/$base.narrow" -t "$dir/$base.final.bam" \
#         --outdir "$dir/$base.MACS2" 2> "$dir/$base.narrow.macs2.log"
# 
#     macs2 callpeak -f BAMPE -B --nomodel --extsize 200 --broad --SPMR -g hs \
#         -n "$dir/$base.broad" -t "$dir/$base.final.bam" \
#         --outdir "$dir/$base.MACS2" 2> "$dir/$base.broad.macs2.log"
# 
#     ### 10. Sort BED
#     bedtools sort -i "$dir/$base.final.bed" > "$dir/$base.final_sortedbed.bed"
# 
#     ### 11. Genome coverage
#     bedtools genomecov -bg -i "$dir/$base.final_sortedbed.bed" -g "$GENOME_SIZE" > "$dir/$base.final.bdg"
#     sort -k1,1 -k2,2n "$dir/$base.final.bdg" > "$dir/$base.final_sorted.bdg"
#     bedGraphToBigWig "$dir/$base.final_sorted.bdg" "$CHROMSIZES" "$dir/$base.final_FE.bw"
# 
#     ### 12. BigWig with deepTools
#     bamCoverage -b "$dir/$base.final.bam" -o "$dir/$base.RPKM_final.bw" \
#         --binSize 20 --normalizeUsing RPKM --extendReads 150 --centerReads -p 6 \
#         2> "$dir/$base.RPKM_final_coverage.log"
# 
#     echo "=== Finished $samfile ==="
# 
# done < sam_file_list.txt
# 
# echo "=== All SAM files processed ==="