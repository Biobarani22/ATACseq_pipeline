##README

### Homer is installed in conda env
## Run in batch job otherwise it will be killed
ml miniconda
conda activate homer_env

annotatePeaks.pl KOVNT_unique_peaks.bed hg38 -size given > KOVNT_unique_annotated.txt

##Output example 

chr	start	end	length	abs_summit	pileup	log10_pvalue	fold_enrichment.x	log10_qvalue	name	width	strand	fold_enrichment.y	annotation	geneChr	geneStart	geneEnd	geneLength	geneStrand	geneId	transcriptId	distanceToTSS	ENSEMBL	SYMBOL	GENENAME	Sample
chr1	633947	634109	163	634029	1263	1694.14	55.7225	1684.65	A3_KO_VNT.narrow_peak_5	163	*	55.7225	Promoter (<=1kb)	1	594191	633129	38939	2	105378947	ENST00000440196.3	-818	NA	LOC105378947	proline-rich extensin-like protein EPR1	A3_KO_VNT.narrow_peaks
chr1	778405	779002	598	778658	44	33.9591	10.3828	30.7809	A3_KO_VNT.narrow_peak_6	598	*	10.3828	Promoter (<=1kb)	1	725885	778626	52742	2	100288069	ENST00000506640.2	0	NA	LOC100288069	uncharacterized LOC100288069	A3_KO_VNT.narrow_peaks