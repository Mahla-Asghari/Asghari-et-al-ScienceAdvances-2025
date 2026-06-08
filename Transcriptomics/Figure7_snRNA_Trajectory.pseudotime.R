
#This includes trajectory and gene pseudotime analysis in Reference data, subsetted from proximal tubule cells(PTs)in snRNA seq atlas. 
#The same code was used for AKI and CKD data subsetted from PTs.
#AKI input file: "AKI_PT_snRNA.RDS"
#CKD input file: "CKD_PT_snRNA.RDS"
#Same code was used for Fig.S15 & Fig.S16 

library(Seurat) 
library(SeuratDisk)
library(ggplot2)
suppressPackageStartupMessages({
  library(slingshot)
})
library(tradeSeq)



#Load object
ref=readRDS('REF_PT_snRNA.RDS')


#Trajectory 

#Define colors
colorss <- c("#E4D00A", "#90EE90", "#FF91AF", "#89CFF0", "#B284BE", "#7BA05B","orange", "#C19A6B" ,  '#00b4d8' ,"#FE6F5E", "#7FFFD4","#B2BEB5", "#6082B6", "gray")

# Extract UMAP embeddings
dimred.ref <-ref@reductions[["umap"]]@cell.embeddings

# Retrieve clustering information
clustering.ref <- ref@meta.data$integrated_snn_res.0.5

# Extract the count matrix
counts.ref <- as.matrix(ref@assays$RNA@counts[ref@assays[["integrated"]]@var.features, ])

# Get lineages based on the UMAP embeddings and clustering labels
set.seed(1)
lineages.ref <- getLineages(data = dimred.ref,clusterLabels = clustering.ref,start.clus = 7)
lineages.ref=SlingshotDataSet(lineages.ref)
#Summary of the clusters lineages
lineages.ref

# Fit curves to the identified lineages
curves1.ref <- getCurves(lineages.ref, approx_points = 300, thresh = 0.01, stretch = 0.8, allow.breaks = FALSE, shrink = 0.99)
curves1.ref=SlingshotDataSet(curves1.ref)


#Figure7 A
plot(dimred.ref[, 1:2], col = colorss[clustering.ref], cex = 1.2, pch = 16)
lines(curves1.ref, lwd = 3, col = 'black')
legend("topright", legend = levels(factor(clustering.ref)), col = colorss, 
       pch = 16,pt.cex = 2.6)


#Gene Pseudotime

counts=ref@assays[["RNA"]]@counts
sce1 <- fitGAM(counts = counts,sds = curves1.ref,nknots = 5,genes=c('THY1','PROM1'))

#save object
saveRDS(sce1,file = paste0('REF-pseudotime-THY1-PROM1.RDS'))

#find the row number of THY1 and PROM1 to plot
which(rownames(counts)=='THY1')# 26931
which(rownames(counts)=='PROM1')# 23117

#Figure7 D (THY1 pseudotime)
plotSmoothers(sce1, counts, rownames(counts)[26931])+
  guides(color = guide_legend(override.aes = list(size = 10)))+
  theme(axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20))


#Figure7 E(PROM1 pseudotime)
plotSmoothers(sce1, counts, rownames(counts)[23117])+
  guides(color = guide_legend(override.aes = list(size = 10)))+
  theme(axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20))


