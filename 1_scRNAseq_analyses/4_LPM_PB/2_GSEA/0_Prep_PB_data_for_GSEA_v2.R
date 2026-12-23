setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Macrophage_Analysis/GSEA/')
options(stringsAsFactors = F)

# 2026-07-17
# Prep data cross the 3 datasets for GSEA (can't use metaRNAseq for that)
# for simplicity, we will use the average stat across the 3 datasets

################################################################################################
## 0. Load DESeq2 results for LPMs

load('../../Muscat_DEseq2/2026-06-30_JAXv3_pseudobulk_AllData_DEseq2_objects.RData')
JAXv3.F <- deseq.res.list.perit.F$LPM
JAXv3.M <- deseq.res.list.perit.M$LPM
rm(deseq.res.list.perit.F, deseq.res.list.perit.M, deseq.res.list.perit)

load('../../Muscat_DEseq2/2026-06-30_NIAv2_pseudobulk_AllData_DEseq2_objects.RData')
NIAv2.F <- deseq.res.list.perit.F$LPM
NIAv2.M <- deseq.res.list.perit.M$LPM
rm(deseq.res.list.perit.F, deseq.res.list.perit.M, deseq.res.list.perit)


load('../../Muscat_DEseq2/2026-06-30_NIAv3_pseudobulk_AllData_DEseq2_objects.RData')
NIAv3.F <- deseq.res.list.perit.F$LPM
NIAv3.M <- deseq.res.list.perit.M$LPM
rm(deseq.res.list.perit.F, deseq.res.list.perit.M, deseq.res.list.perit)
################################################################################################

################################################################################################
## 1. Combine

# rename for combination
colnames(JAXv3.F) <- paste0(colnames(JAXv3.F),"_JAXv3")
colnames(NIAv2.F) <- paste0(colnames(NIAv2.F),"_NIAv2")
colnames(NIAv3.F) <- paste0(colnames(NIAv3.F),"_NIAv3")

colnames(JAXv3.M) <- paste0(colnames(JAXv3.M),"_JAXv3")
colnames(NIAv2.M) <- paste0(colnames(NIAv2.M),"_NIAv2")
colnames(NIAv3.M) <- paste0(colnames(NIAv3.M),"_NIAv3")

### get merged objects
F.tmp <- merge(NIAv2.F,NIAv3.F, by = "row.names")
F.LPM <- merge(F.tmp, JAXv3.F, by.x = "Row.names", by.y = "row.names")

M.tmp <- merge(NIAv2.M,NIAv3.M, by = "row.names")
M.LPM <- merge(M.tmp, JAXv3.M, by.x = "Row.names", by.y = "row.names")

### create the median
F.LPM$mean_stat <- apply(F.LPM[,c( "stat_NIAv2", "stat_NIAv3", "stat_JAXv3")],1,mean)
M.LPM$mean_stat <- apply(M.LPM[,c( "stat_NIAv2", "stat_NIAv3", "stat_JAXv3")],1,mean)


# make genelists for GSEA
LPM.F.geneList         <- F.LPM$mean_stat
names(LPM.F.geneList)  <- F.LPM$Row.names
LPM.F.geneList         <- sort(LPM.F.geneList , decreasing = TRUE)

LPM.M.geneList         <- M.LPM$mean_stat
names(LPM.M.geneList)  <- M.LPM$Row.names
LPM.M.geneList         <- sort(LPM.M.geneList , decreasing = TRUE)

save(LPM.F.geneList, LPM.M.geneList, file = paste0(Sys.Date(),"_LPM_aging_geneLists_for_GSEA.RData"))
################################################################################################

#######################
sink(file = paste0(Sys.Date(),"_Prep_LPM_GSEA_genelists_session_Info.txt"))
sessionInfo()
sink()