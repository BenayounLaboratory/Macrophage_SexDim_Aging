setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Intervention_Data/shRNA_analyses/J774_cells/GSEA')
options(stringsAsFactors = F)

# 2026-07-13
# Run GSEA analysis for TF shRNA data in J7 cells
# plot top 5 for supplementary figure 

# load function (same as aging/sex)
source('Functions_GSEA_v3.R')

# load gene sets
load('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/Functional_enrichment/GSEA_v2/2022-12-21_GeneSetCollections_for_Phenotest_GSEA.RData')

######################## A. Load DEseq2 results for analysis ######################## 

# Read combined hairpin DEseq2 results
shIrf2.res    <- read.csv("../DEseq2/2025-01-30_J774_sh_Irf2_data_DESeq2_shIrf2_DEseq2_results_COMBINED_all_genes_statistics.txt",header = T, sep = "\t")

# get mean t-statistic for ranking
shIrf2.res   $stat.av <- apply(shIrf2.res   [,c("stat.sh1","stat.sh2")],1,mean)

######################## B. Prepare GeneLists using DEseq2 t-statistic to rank genes ######################## 

irf2.geneList            <- shIrf2.res$stat.av
names(irf2.geneList)     <- shIrf2.res$Row.names
irf2.geneList            <- sort(irf2.geneList , decreasing = TRUE)
  

######################## C. Gene Set Enrichment Analysis ######################## 

shIrf2.reactome    <- run_enrich(irf2.geneList   , "RAW_shIrf2"   ,  my.fdr = 0.05,  my.ontology =  Sym.m2.reactome       , my.ontology.name = "MSigDB_Reactome"          )

shIrf2.go          <- run_enrich(irf2.geneList   , "RAW_shIrf2"   ,  my.fdr = 0.05,  my.ontology =  Sym.ENS.GO.ALL       , my.ontology.name = "EMSEMBL_GO"          )

######################## D. Write enrichment results ######################## 

options(java.parameters = "-Xmx16g" )
require(openxlsx)

j774.GSEA.res <- list("J774_shIrf2_GO"          = shIrf2.go         [shIrf2.go         $fdr < 0.05,],
                     "J774_shIrf2_REACTOME"    = shIrf2.reactome   [shIrf2.reactome   $fdr < 0.05,])


data.out <-  paste0(Sys.Date(),"_GO_REACTOME_shTF_J774_Results.xlsx")

write.xlsx(j774.GSEA.res, rowNames = TRUE, file = data.out)

######################## E. Output top pathways ######################## 
library(bitops)
library(ggplot2)
library(scales)

# get top 5 most significant, tie break on NES
top.go.shIrf2     <- shIrf2.go   [with(shIrf2.go   , order(shIrf2.go$fdr   , abs(shIrf2.go$nes   ), decreasing = c(F,T))),][1:5,]

top.reactome.shIrf2     <- shIrf2.reactome[with(shIrf2.reactome, order(shIrf2.reactome$fdr, shIrf2.reactome$nes, decreasing = c(F,T))),][1:5,]

# create -log10 FDR for plotting
top.go.shIrf2         $minlog10fdr  <- -log10(top.go.shIrf2   $fdr + 1e-30)
top.reactome.shIrf2   $minlog10fdr  <- -log10(top.reactome.shIrf2   $fdr + 1e-30)

# create and preserve wanted display order
top.go.shIrf2         $Pathways <- factor(tolower(rownames(top.go.shIrf2         )), levels = tolower(rownames(top.go.shIrf2         )))
top.reactome.shIrf2   $Pathways <- factor(tolower(rownames(top.reactome.shIrf2   )), levels = tolower(rownames(top.reactome.shIrf2   )))

# create condition variable
top.go.shIrf2         $Condition <- "J774_shIrf2"
top.reactome.shIrf2   $Condition <- "J774_shIrf2"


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
pdf( paste(Sys.Date(),"GSEA_J774_shIrf2_BALLOON_plot_top5_GO_REACTOME.pdf", sep="_"), onefile=T, height = 3, width=9)
print(plot_top_path(top.go.shIrf2))
print(plot_top_path(top.reactome.shIrf2))
dev.off()


#######################
sink(file = paste0(Sys.Date(),"_GSEA_shRNA_J774_session_Info_STRINGENT.txt"))
sessionInfo()
sink()

