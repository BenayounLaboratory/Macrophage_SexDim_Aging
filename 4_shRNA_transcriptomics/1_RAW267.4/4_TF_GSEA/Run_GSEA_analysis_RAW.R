setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Intervention_Data/shRNA_analyses/RAW267_cells/GSEA')
options(stringsAsFactors = F)

# 2026-06-25
# Run GSEA analysis for TF shRNA data in RAW cells
# plot top 5 for supplementary figure 

# load function (same as aging/sex)
source('Functions_GSEA_v3.R')

# load gene sets
load('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/Functional_enrichment/GSEA_v2/2022-12-21_GeneSetCollections_for_Phenotest_GSEA.RData')

######################## A. Load DEseq2 results for analysis ######################## 

# Read combined hairpin DEseq2 results
shIrf2.res    <- read.csv("../DEseq2/2024-08-16_RAW_sh_Irf2_data_DESeq2_shIrf2_DEseq2_results_COMBINED_all_genes_statistics.txt",header = T, sep = "\t")
shMef2c.res   <- read.csv("../DEseq2/2024-08-22_RAW_sh_Mef2c_data_DESeq2_shMef2c_DEseq2_results_COMBINED_all_genes_statistics.txt",header = T, sep = "\t")
shMeis1.res   <- read.csv("../DEseq2/2024-08-16_RAW_sh_Meis1_data_DESeq2_shMeis1_DEseq2_results_COMBINED_all_genes_statistics.txt",header = T, sep = "\t")
shTal1.res    <- read.csv("../DEseq2/2024-08-16_RAW_sh_Tal1_data_DESeq2_shTal1_DEseq2_results_COMBINED_all_genes_statistics.txt",header = T, sep = "\t")
shTbl1xr1.res <- read.csv("../DEseq2/2024-08-16_RAW_sh_Tbl1xr1_data_DESeq2_shTbl1xr1_DEseq2_results_COMBINED_all_genes_statistics.txt",header = T, sep = "\t")

# get mean t-statistic for ranking
shIrf2.res   $stat.av <- apply(shIrf2.res   [,c("stat.sh1","stat.sh2")],1,mean)
shMef2c.res  $stat.av <- apply(shMef2c.res  [,c("stat.sh1","stat.sh2")],1,mean)
shMeis1.res  $stat.av <- apply(shMeis1.res  [,c("stat.sh1","stat.sh2")],1,mean)
shTal1.res   $stat.av <- apply(shTal1.res   [,c("stat.sh1","stat.sh2")],1,mean)
shTbl1xr1.res$stat.av <- apply(shTbl1xr1.res[,c("stat.sh1","stat.sh2")],1,mean)


######################## B. Prepare GeneLists using DEseq2 t-statistic to rank genes ######################## 

irf2.geneList            <- shIrf2.res$stat.av
names(irf2.geneList)     <- shIrf2.res$Row.names
irf2.geneList            <- sort(irf2.geneList , decreasing = TRUE)
  
Mef2c.geneList           <- shMef2c.res$stat.av
names(Mef2c.geneList)    <- shMef2c.res$Row.names
Mef2c.geneList           <- sort(Mef2c.geneList , decreasing = TRUE)
  
Meis1.geneList           <- shMeis1.res$stat.av
names(Meis1.geneList)    <- shMeis1.res$Row.names
Meis1.geneList           <- sort(Meis1.geneList , decreasing = TRUE)
  
Tal1.geneList            <- shTal1.res$stat.av
names(Tal1.geneList)     <- shTal1.res$Row.names
Tal1.geneList            <- sort(Tal1.geneList , decreasing = TRUE)

Tbl1xr1.geneList         <- shTbl1xr1.res$stat.av
names(Tbl1xr1.geneList)  <- shTbl1xr1.res$Row.names
Tbl1xr1.geneList         <- sort(Tbl1xr1.geneList , decreasing = TRUE)


######################## C. Gene Set Enrichment Analysis ######################## 

shIrf2.reactome    <- run_enrich(irf2.geneList   , "RAW_shIrf2"   ,  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )
shMef2c.reactome   <- run_enrich(Mef2c.geneList  , "RAW_shMef2c"  ,  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )
shMeis1.reactome   <- run_enrich(Meis1.geneList  , "RAW_shMeis1"  ,  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )
shTal1.reactome    <- run_enrich(Tal1.geneList   , "RAW_shTal1"   ,  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )
shTbl1xr1.reactome <- run_enrich(Tbl1xr1.geneList, "RAW_shTbl1xr1",  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )

shIrf2.go          <- run_enrich(irf2.geneList   , "RAW_shIrf2"   ,  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL       , my.ontology.name = "EMSEMBL_GO"          )
shMef2c.go         <- run_enrich(Mef2c.geneList  , "RAW_shMef2c"  ,  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL       , my.ontology.name = "EMSEMBL_GO"          )
shMeis1.go         <- run_enrich(Meis1.geneList  , "RAW_shMeis1"  ,  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL       , my.ontology.name = "EMSEMBL_GO"          )
shTal1.go          <- run_enrich(Tal1.geneList   , "RAW_shTal1"   ,  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL       , my.ontology.name = "EMSEMBL_GO"          )
shTbl1xr1.go       <- run_enrich(Tbl1xr1.geneList, "RAW_shTbl1xr1",  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL       , my.ontology.name = "EMSEMBL_GO"          )

######################## D. Write enrichment results ######################## 

options(java.parameters = "-Xmx16g" )
require(openxlsx)

raw.GSEA.res <- list("RAW_shIrf2_GO"          = shIrf2.go         [shIrf2.go         $fdr < 0.05,],
                     "RAW_shMef2c_GO"         = shMef2c.go        [shMef2c.go        $fdr < 0.05,],
                     "RAW_shMeis1_GO"         = shMeis1.go        [shMeis1.go        $fdr < 0.05,],
                     "RAW_shTal1_GO"          = shTal1.go         [shTal1.go         $fdr < 0.05,],
                     "RAW_shTbl1xr1_GO"       = shTbl1xr1.go      [shTbl1xr1.go      $fdr < 0.05,],
                     "RAW_shIrf2_REACTOME"    = shIrf2.reactome   [shIrf2.reactome   $fdr < 0.05,],
                     "RAW_shMef2c_REACTOME"   = shMef2c.reactome  [shMef2c.reactome  $fdr < 0.05,],
                     "RAW_shMeis1_REACTOME"   = shMeis1.reactome  [shMeis1.reactome  $fdr < 0.05,],
                     "RAW_shTal1_REACTOME"    = shTal1.reactome   [shTal1.reactome   $fdr < 0.05,],
                     "RAW_shTbl1xr1_REACTOME" = shTbl1xr1.reactome[shTbl1xr1.reactome$fdr < 0.05,])


data.out <-  paste0(Sys.Date(),"_GO_REACTOME_shTF_RAW_Results.xlsx")

write.xlsx(raw.GSEA.res, rowNames = TRUE, file = data.out)

######################## E. Output top pathways ######################## 
library(bitops)
library(ggplot2)
library(scales)

# get top 5 most significant, tie break on NES
top.go.shIrf2     <- shIrf2.go   [with(shIrf2.go   , order(shIrf2.go$fdr   , abs(shIrf2.go$nes   ), decreasing = c(F,T))),][1:5,]
top.go.shMef2c    <- shMef2c.go  [with(shMef2c.go  , order(shMef2c.go$fdr  , abs(shMef2c.go$nes  ), decreasing = c(F,T))),][1:5,]
top.go.shMeis1    <- shMeis1.go  [with(shMeis1.go  , order(shMeis1.go$fdr  , abs(shMeis1.go$nes  ), decreasing = c(F,T))),][1:5,]
top.go.shTal1     <- shTal1.go   [with(shTal1.go   , order(shTal1.go$fdr   , abs(shTal1.go$nes   ), decreasing = c(F,T))),][1:5,]
top.go.shTbl1xr1  <- shTbl1xr1.go[with(shTbl1xr1.go, order(shTbl1xr1.go$fdr, abs(shTbl1xr1.go$nes), decreasing = c(F,T))),][1:5,]

top.reactome.shIrf2     <- shIrf2.reactome[with(shIrf2.reactome, order(shIrf2.reactome$fdr, shIrf2.reactome$nes, decreasing = c(F,T))),][1:5,]
top.reactome.shMef2c    <- shMef2c.reactome[with(shMef2c.reactome, order(shMef2c.reactome$fdr, shMef2c.reactome$nes, decreasing = c(F,T))),][1:5,]
top.reactome.shMeis1    <- shMeis1.reactome[with(shMeis1.reactome, order(shMeis1.reactome$fdr, shMeis1.reactome$nes, decreasing = c(F,T))),][1:5,]
top.reactome.shTal1     <- shTal1.reactome[with(shTal1.reactome, order(shTal1.reactome$fdr, shTal1.reactome$nes, decreasing = c(F,T))),][1:5,]
top.reactome.shTbl1xr1  <- shTbl1xr1.reactome[with(shTbl1xr1.reactome, order(shTbl1xr1.reactome$fdr, shTbl1xr1.reactome$nes, decreasing = c(F,T))),][1:5,]

# create -log10 FDR for plotting
top.go.shIrf2         $minlog10fdr  <- -log10(top.go.shIrf2   $fdr + 1e-30)
top.go.shMef2c        $minlog10fdr  <- -log10(top.go.shMef2c  $fdr + 1e-30)
top.go.shMeis1        $minlog10fdr  <- -log10(top.go.shMeis1  $fdr + 1e-30)
top.go.shTal1         $minlog10fdr  <- -log10(top.go.shTal1   $fdr + 1e-30)
top.go.shTbl1xr1      $minlog10fdr  <- -log10(top.go.shTbl1xr1$fdr + 1e-30)
top.reactome.shIrf2   $minlog10fdr  <- -log10(top.reactome.shIrf2   $fdr + 1e-30)
top.reactome.shMef2c  $minlog10fdr  <- -log10(top.reactome.shMef2c  $fdr + 1e-30)
top.reactome.shMeis1  $minlog10fdr  <- -log10(top.reactome.shMeis1  $fdr + 1e-30)
top.reactome.shTal1   $minlog10fdr  <- -log10(top.reactome.shTal1   $fdr + 1e-30)
top.reactome.shTbl1xr1$minlog10fdr  <- -log10(top.reactome.shTbl1xr1$fdr + 1e-30)

# create and preserve wanted display order
top.go.shIrf2         $Pathways <- factor(tolower(rownames(top.go.shIrf2         )), levels = tolower(rownames(top.go.shIrf2         )))
top.go.shMef2c        $Pathways <- factor(tolower(rownames(top.go.shMef2c        )), levels = tolower(rownames(top.go.shMef2c        )))
top.go.shMeis1        $Pathways <- factor(tolower(rownames(top.go.shMeis1        )), levels = tolower(rownames(top.go.shMeis1        )))
top.go.shTal1         $Pathways <- factor(tolower(rownames(top.go.shTal1         )), levels = tolower(rownames(top.go.shTal1         )))
top.go.shTbl1xr1      $Pathways <- factor(tolower(rownames(top.go.shTbl1xr1      )), levels = tolower(rownames(top.go.shTbl1xr1      )))
top.reactome.shIrf2   $Pathways <- factor(tolower(rownames(top.reactome.shIrf2   )), levels = tolower(rownames(top.reactome.shIrf2   )))
top.reactome.shMef2c  $Pathways <- factor(tolower(rownames(top.reactome.shMef2c  )), levels = tolower(rownames(top.reactome.shMef2c  )))
top.reactome.shMeis1  $Pathways <- factor(tolower(rownames(top.reactome.shMeis1  )), levels = tolower(rownames(top.reactome.shMeis1  )))
top.reactome.shTal1   $Pathways <- factor(tolower(rownames(top.reactome.shTal1   )), levels = tolower(rownames(top.reactome.shTal1   )))
top.reactome.shTbl1xr1$Pathways <- factor(tolower(rownames(top.reactome.shTbl1xr1)), levels = tolower(rownames(top.reactome.shTbl1xr1)))

# create condition variable
top.go.shIrf2         $Condition <- "RAW_shIrf2"
top.go.shMef2c        $Condition <- "RAW_shMef2c"
top.go.shMeis1        $Condition <- "RAW_shMeis1"
top.go.shTal1         $Condition <- "RAW_shTal1"
top.go.shTbl1xr1      $Condition <- "RAW_shTbl1xr1"
top.reactome.shIrf2   $Condition <- "RAW_shIrf2"
top.reactome.shMef2c  $Condition <- "RAW_shMef2c"
top.reactome.shMeis1  $Condition <- "RAW_shMeis1"
top.reactome.shTal1   $Condition <- "RAW_shTal1"
top.reactome.shTbl1xr1$Condition <- "RAW_shTbl1xr1"

# plotting function
plot_top_path <- function(gsea.tab) {
  # Color scale
  my.max <-  3.5
  my.min <- -3.5
  
  my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
  my.scaled <- rescale(my.values, to = c(0, 1))
  my.color.vector.age <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")
  my.plot <- ggplot(gsea.tab,aes(x=Condition,y=Pathways,colour=nes,size=minlog10fdr))+ theme_bw()+ geom_point(shape = 16)
  my.plot <- my.plot + ggtitle("RAW shRNA") + labs(x = "", y = "")
  my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector.age, na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(-3.5, 3.5))
  my.plot <- my.plot + scale_size_area(limits = c(0,30)) + scale_y_discrete(labels = wrap_format(30))
  return(my.plot)
}

###
pdf( paste(Sys.Date(),"GSEA_RAW_shIrf2_BALLOON_plot_top5_GO_REACTOME.pdf", sep="_"), onefile=T, height = 3, width=9)
print(plot_top_path(top.go.shIrf2))
print(plot_top_path(top.reactome.shIrf2))
dev.off()

pdf( paste(Sys.Date(),"GSEA_RAW_shMef2c_BALLOON_plot_top5_GO_REACTOME.pdf", sep="_"), onefile=T, height = 3, width=7)
print(plot_top_path(top.go.shMef2c))
print(plot_top_path(top.reactome.shMef2c))
dev.off()

pdf( paste(Sys.Date(),"GSEA_RAW_shMeis1_BALLOON_plot_top5_GO_REACTOME.pdf", sep="_"), onefile=T, height = 3, width=7)
print(plot_top_path(top.go.shMeis1))
print(plot_top_path(top.reactome.shMeis1))
dev.off()

pdf( paste(Sys.Date(),"GSEA_RAW_shTal1_BALLOON_plot_top5_GO_REACTOME.pdf", sep="_"), onefile=T, height = 3, width=7)
print(plot_top_path(top.go.shTal1))
print(plot_top_path(top.reactome.shTal1))
dev.off()

pdf( paste(Sys.Date(),"GSEA_RAW_shTbl1xr1_BALLOON_plot_top5_GO_REACTOME.pdf", sep="_"), onefile=T, height = 3, width=7)
print(plot_top_path(top.go.shTbl1xr1))
print(plot_top_path(top.reactome.shTbl1xr1))
dev.off()



#######################
sink(file = paste0(Sys.Date(),"_GSEA_shRNA_RAW_session_Info_STRINGENT.txt"))
sessionInfo()
sink()

