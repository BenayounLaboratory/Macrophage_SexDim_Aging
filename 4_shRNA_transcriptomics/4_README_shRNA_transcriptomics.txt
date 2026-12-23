################################################################
##############  README -- 4_shRNA_transcriptomics ##############
################################################################


##### 1_RAW267.4     : processing of mRNA-seq datasets following TF shRNA in RAW267.4 macrophages #####
		++ 1_Trim_Map           : scripts to quality trim FASTQ reads and map them to the mouse genome
		++ 2_DESeq2             : script to perform differential gene expression analysis with DESeq2
		++ 3_Aging_Comparison   : GSEA of shTF regulated genes in RAW267.4 macrophages vs female aging peritoneal macrophage RNA-seq
		++ 4_TF_GSEA            : GSEA of GO/Reactome genesets in RAW267.4 macrophages in shTF RNA-seq datasets

##### 2_J774A.1      : processing of mRNA-seq datasets following TF shRNA in J774A.1  macrophages #####
		++ 1_Trim_Map           : scripts to quality trim FASTQ reads and map them to the mouse genome
		++ 2_DESeq2             : script to perform differential gene expression analysis with DESeq2
		++ 3_TF_GSEA            : GSEA of GO/Reactome genesets in J774A.1 macrophages in shIrf2 RNA-seq datasets

##### 3_Overlap_Irf2 : comparison of the transcriptomic impact of Irf2 shRNA in RAW267.4 vs J774A.1  macrophages at FDR < 1E-4  #####
