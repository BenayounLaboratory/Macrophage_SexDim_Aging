setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Macrophage_Analysis/GSEA/GO_GSEA')
options(stringsAsFactors = F)

# 2026-07-10
# Run GSEA on PB LPMs

# 2026-07-17
# had run only JAXv3 - use the median of the 3 cohorts instead

source('Functions_GSEA_v3.R')

load('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/Functional_enrichment/GSEA_v2/2022-12-21_GeneSetCollections_for_Phenotest_GSEA.RData')

######################## A. Load cohort median sorted GeneLists ######################## 
# load DEseq2 results
load('../2026-07-17_LPM_aging_geneLists_for_GSEA.RData')

ls()
# [1] "LPM.F.geneList"  "LPM.M.geneList"  "run_enrich"      "Sym.ENS.GO.ALL"  "Sym.m2.reactome" "Sym.m3.gtrd"     "Sym.mh.all"      "Sym.TFlink" 

######################## B. Gene Set Enrichment Analysis ######################## 
LPM.aging.F.m2.reactome   <-  run_enrich(LPM.F.geneList, "LPM_Aging_Females",  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )
LPM.aging.F.m5.go         <-  run_enrich(LPM.F.geneList, "LPM_Aging_Females",  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL        , my.ontology.name = "EMSEMBL_GO"               )

LPM.aging.M.m2.reactome   <-  run_enrich(LPM.M.geneList, "LPM_Aging_Males"  ,  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )
LPM.aging.M.m5.go         <-  run_enrich(LPM.M.geneList, "LPM_Aging_Males"  ,  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL        , my.ontology.name = "EMSEMBL_GO"               )
#######################

#######################
sink(file = paste0(Sys.Date(),"_GSEA_Sex_session_Info_STRINGENT_LPM_PB.txt"))
sessionInfo()
sink()

