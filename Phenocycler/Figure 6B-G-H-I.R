#Trajectory analysis of PT cells expressing high VCAM1+ from the integrated phenocycler datasets

#load data
pt=readRDS('PT_Phenocycler_Fig6')


#Figure 6A:  Reuse code from Figure 4E 

#Figure 6B:
library(SingleCellExperiment)
library(scater)
library(TSCAN)
library(scran)
library(scuttle)
library(dplyr)
library(slingshot)
library(tradeSeq)
library(ggplot2)
library(slingshot)

umap=as.array(as.matrix(pt[, c('umap1.sub', 'umap2.sub')]))
colnames(umap) <- NULL
rownames(umap) <- NULL
unique(pt$joined.cluster)

pt.1=pt[,6:46]#subset only features
colnames(pt.1)
# Create a SingleCellExperiment object
sce <- SingleCellExperiment(assays = list(counts = t(pt.1)),
                            reducedDims = list(UMAP = umap),
                            metadata = list(louvain =as.factor(pt$joined.cluster)))

# Assign cluster labels to each cell
colLabels(sce) <-  as.factor(pt$joined.cluster)

# Compute basic per-cell quality control metrics 
stats <- perCellQCMetrics(sce)

# Run Slingshot trajectory inference
set.seed(6)
sce.sling <- slingshot(sce, clusterLabels = colLabels(sce),reducedDim=umap,start.clus ="THY1+PROM1+",approx_points=100)
saveRDS(sce.sling,'PT_sce.sling_THY1+PROM1+start')


# Extract pseudotime values from slingshot lineages
pseudo.paths <- slingPseudotime(sce.sling)

# Compute an average pseudotime across all inferred lineages (shared pseudotime)
shared.pseudo <- rowMeans(pseudo.paths, na.rm=TRUE)


# Plot the UMAP colored by shared pseudotime
p4 <- plotUMAP(sce.sling, colour_by=I(shared.pseudo))
embedded <- embedCurves(sce.sling,newDimRed = 'UMAP')
embedded <- slingCurves(embedded)



for (path in embedded) {
  embedded <- data.frame(path$s[path$ord, ])
  p4 <- p4 + geom_path(data=embedded, aes(x=Dim.1, y=Dim.2), size=1.2)
}
p4

####################
#Figure 6G,H,I
fit_pseudo<- fitGAM(sce.sling, nknots = 6)
saveRDS(fit_pseudo,'fit_pseudo_PT_THY1+PROM1+.RDS')


gene_1=c('CD90')
plotSmoothers(fit_pseudo, counts_matrix,gene_1)+
  guides(color = guide_legend(override.aes = list(size = 10)))+
  theme(axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size=20),legend.title = element_text(size=20))+
  ggtitle('CD90')

gene_2=c('PROM1')
plotSmoothers(fit_pseudo, counts_matrix,gene_2)+
  guides(color = guide_legend(override.aes = list(size = 10)))+
  theme(axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size=20),legend.title = element_text(size=20))+
  ggtitle('PROM1')
gene_3=c('VCAM1')
plotSmoothers(fit_pseudo, counts_matrix,gene_3)+
  guides(color = guide_legend(override.aes = list(size = 10)))+
  theme(axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size=20),legend.title = element_text(size=20))+
  ggtitle('VCAM1')
