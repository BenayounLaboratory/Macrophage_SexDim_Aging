setwd('/Volumes/BB_HQ_1/Immune_sex_dimorphism_Aging/Macrophages/Clean_Macrophage_Data/Intervention_Data/shRNA_analyses/Comparison')
options(stringsAsFactors = F)

library(bitops)
library(UpSetR)
# # devtools::install_github("yanlinlin82/ggvenn")
library(ggvenn)

library(clusterProfiler)
library(ReactomePA)

# 2025-01-30
# Compare J774 and RAW sh IRF2 RNAseq

################################################################################################################
##### 1. Read DESeq2 results
j774.sh <- read.table('../J774_cells/DESeq2/2025-01-30_J774_sh_Irf2_data_DESeq2_shIrf2_DEseq2_results_COMBINED_FDR1e-4_genes_statistics.txt' , header = T)
raw.sh  <- read.table('../RAW267_cells/DEseq2/2024-08-16_RAW_sh_Irf2_data_DESeq2_shIrf2_DEseq2_results_COMBINED_FDR1e-4_genes_statistics.txt', header = T)

j774.sh.all <- read.table('../J774_cells/DESeq2/2025-01-30_J774_sh_Irf2_data_DESeq2_shIrf2_DEseq2_results_COMBINED_all_genes_statistics.txt' , header = T)
raw.sh.all  <- read.table('../RAW267_cells/DEseq2/2024-08-16_RAW_sh_Irf2_data_DESeq2_shIrf2_DEseq2_results_COMBINED_all_genes_statistics.txt', header = T)
################################################################################################################

################################################################################################################
##### 2. prepare upset
listInput <- list("RAW264.7_UP"    = raw.sh$Row.names[raw.sh$log2FoldChange.sh1 >0],
                  "RAW264.7_DWN"   = raw.sh$Row.names[raw.sh$log2FoldChange.sh1 <0],
                  "J774A.1_UP"     = j774.sh$Row.names[j774.sh$log2FoldChange.sh1 >0],
                  "J774A.1_DWN"    = j774.sh$Row.names[j774.sh$log2FoldChange.sh1 <0])

inputData <- fromList(listInput)

pdf(paste0(Sys.Date(),"_J774_RAW_shIrf2_Upset.pdf"), height = 4, width = 5)
upset(inputData, 
      order.by = "freq", 
      keep.order= T,
      nsets = length(listInput),       # Ensure all sets are displayed
      nintersects = NA,                # Show all possible intersections
      main.bar.color = "peru", 
      point.size = 3, 
      line.size = 1)
dev.off()
################################################################################################################

################################################################################################################
##### 3. Venn diagrams

# genes expressed robustly in either dataset
universe <- unique(j774.sh.all$Row.names, raw.sh.all$Row.names  )
length(universe) # 14281

### UP/UP
my.ups <- list("RAW264.7_UP"    = raw.sh$Row.names[raw.sh$log2FoldChange.sh1 >0],
               "J774A.1_UP"     = j774.sh$Row.names[j774.sh$log2FoldChange.sh1 >0])

overlap.up.test <- fisher.test(matrix(c(180,831,452,14281-180-831-452),2,2))
overlap.up.test$p.value ### 3.977346e-64

pdf(paste0(Sys.Date(),"_J774_RAW_shIrf2_UP_Venn.pdf"))
ggvenn(my.ups, 
       fill_color = c("seagreen1", "seagreen"),
       stroke_size = 0.5, set_name_size = 4,
       auto_scale = T, show_stats = "c") + ggtitle(paste0("p = ",signif(overlap.up.test$p.value,3)))
dev.off()


consistent.up <- intersect(raw.sh$Row.names[raw.sh$log2FoldChange.sh1 >0],j774.sh$Row.names[j774.sh$log2FoldChange.sh1 >0]) # 180

write.table(consistent.up, file = paste0(Sys.Date(),"_J774_RAW_shIrf2_UP_consistently.txt"), quote = F, col.names = F, row.names = F)

### DOWN/DOWN
my.dwns <- list("RAW264.7_DWN"   = raw.sh$Row.names[raw.sh$log2FoldChange.sh1 <0],
                "J774A.1_DWN"    = j774.sh$Row.names[j774.sh$log2FoldChange.sh1 <0])

overlap.dwn.test <- fisher.test(matrix(c(131,915,500,14281-131-915-500),2,2))
overlap.dwn.test$p.value ### 5.833139e-29

pdf(paste0(Sys.Date(),"_J774_RAW_shIrf2_DWN_Venn.pdf"))
ggvenn(my.dwns, 
       fill_color = c("seagreen1", "seagreen"),
       stroke_size = 0.5, set_name_size = 4,
       auto_scale = T, show_stats = "c") + ggtitle(paste0("p = ",signif(overlap.dwn.test$p.value,3)))
dev.off()

consistent.dwn <- intersect(raw.sh$Row.names[raw.sh$log2FoldChange.sh1 <0],j774.sh$Row.names[j774.sh$log2FoldChange.sh1 <0]) # 131

write.table(consistent.dwn, file = paste0(Sys.Date(),"_J774_RAW_shIrf2_DWN_consistently.txt"), quote = F, col.names = F, row.names = F)
################################################################################################################


################################################################################################################
##### 4. Functional enrichment

source('ORA_support_functions.R')

### Load genesets of interest
Sym.m2.reactome        <- read.gmt("/Volumes/BB_HQ_1/PATHWAY_ANNOT/MSigDB/m2.cp.reactome.v2022.1.Mm.symbols.gmt"  )
Sym.ENS.GO.ALL         <- read.gmt("/Volumes/BB_HQ_1/PATHWAY_ANNOT/ENSEMBL/2022-12-21_mouse_Ens108_GO_ALL.gmt"    ) 

### Run ORA
cons.up.react     <-  run_enrich(consistent.up   , universe, "shIRF2_consistent_UP ", Sym.m2.reactome, "MSigDB_Reactome")
cons.dwn.react    <-  run_enrich(consistent.dwn  , universe, "shIRF2_consistent_DWN", Sym.m2.reactome, "MSigDB_Reactome")

cons.up.go        <-  run_enrich(consistent.up   , universe, "shIRF2_consistent_UP ", Sym.ENS.GO.ALL, "ENSEMBL_GO")
cons.dwn.go       <-  run_enrich(consistent.dwn  , universe, "shIRF2_consistent_DWN", Sym.ENS.GO.ALL, "ENSEMBL_GO")

dotplot(cons.up.go)

# export results
chipseeker.res <- list("REACTOME" = data.frame(pathway1),
                       "GO_ALL"   = data.frame(pathway2))
write.xlsx(chipseeker.res, rowNames = F, file = paste0(my.outprefix,"_ClusterProfiler_REACTOME_GO_Results.xlsx"))


#######################
sink(file = paste(Sys.Date(),"shIrf2_Comparison_RNAseq_session_Info.txt", sep =""))
sessionInfo()
sink()



