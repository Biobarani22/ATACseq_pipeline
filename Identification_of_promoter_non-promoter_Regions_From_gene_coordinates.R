

rm(list = ls())

library(GenomicRanges)
library(rtracklayer)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

consensus <- import("~/Downloads/consensus.bed")  # must match counts row order
promoters_gr <- promoters(genes(txdb), upstream = 1000, downstream = 100)
consensus$region_class <- ifelse(overlapsAny(consensus, promoters_gr),
                                 "promoter", "non_promoter")
write.csv(consensus$region_class, "~/Downloads/promoter_non-promoters_list.csv")



### input format 

chr1	9997	10657
chr1	28886	29862
chr1	34748	35090
chr1	91329	91496
chr1	99124	99441
chr1	140052	140359
chr1	180748	181165
chr1	181308	181536
chr1	181629	182240
chr1	199184	200390
chr1	205269	205602
chr1	267420	268250
chr1	372032	372234
chr1	381229	381928
chr1	402613	402750
chr1	432823	434713


## output

chr1	9997	10657	non_promoter
chr1	28886	29862	promoter
chr1	34748	35090	non_promoter
chr1	91329	91496	non_promoter
chr1	99124	99441	non_promoter
chr1	140052	140359	promoter
chr1	180748	181165	non_promoter
chr1	181308	181536	non_promoter
chr1	181629	182240	promoter