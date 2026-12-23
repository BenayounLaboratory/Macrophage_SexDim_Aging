############################################################
##############  README -- 1_scRNAseq_analyses ##############
############################################################


##### 0_Preprocessing: preprocessing of each independent scRNAseq dataset #####
		++ 1_Cell_Ranger: cellranger scripts to obtain gene count matrices and perform HTO quantification
		++ 2_SoupX_Seurat: scripts for data processing in Seurat (ambient RNA removal, doublet removal)


##### 1_Annotation: joint annotation of the 3 scRNAseq datasets #####
		++ 1_annotate_peritoneal_scRNAseq_v2.R : script to annotate cells using SingleR/ImmGen and marker expression


##### 2_Augur_Cell_Proportions: Augur cell prioritization and cell proportion analyses #####
		++ 1_New_COMBINED_analysis_peritoneal_allCohorts_v2.R : script to perform Augur analysis as well as cell proportion analysis with scProportionTest
		++ 2_Peritoneal_Cells_Aging_Propeller.R               : script to perform propeller analysis
		

##### 3_muscat_DEseq2: Pseudobulk DEG analyses #####
		++ 1_MUSCAT_DESeq2_Combined_NEW_v2.R: script to perform DEseq2 DEG analysis on muscat-pseudobulked data for each of the 3 scRNAseq datasets
		++ 2_meta_RNAseq_analysis.R         : script to apply metaRNAseq to identify consistently regulated genes with female aging and with male aging in key cell types

##### 4_LPM_PB: Pseudobulk analyses in LPMs #####
		++ 1_compare_PM_bulk_LPM_PB.R         : script to compare LPM pseudobulk metaRNAseq results with bulk DEseq2 analysis DEGs
		++ 2_GSEA                             : scripts to perform GSEA analysis on LPM pseudobulk data
		++ 3_scRNAseq_Plot_Top_Genes_NEW_v2.R : script to plot gene expression violins from scRNAseq datasets


	