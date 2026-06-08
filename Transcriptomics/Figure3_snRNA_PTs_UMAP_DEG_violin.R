#Defining  and analysis of THY1+PT clusters in snRNA seq data

library(Seurat)
library(SeuratDisk)
library(ggplot2)
library(ggrepel)
library(EnhancedVolcano)

pts=readRDS('PTs_snRNA_Fig3_FigS14_FigS16.RDS')

#Figure 3G
markers=read.csv('DEG_LRP2-THY1-negbinomial.csv')
EnhancedVolcano(markers,
                lab = markers$Gene,
                x = 'avg_log2FC',
                y = 'p_val_adj',
                pCutoff = 0.05,
                drawConnectors = T,arrowheads = F,
                FCcutoff = 0.25)+xlim(-0.5,0.5)

#Figure 3H
DimPlot(pts, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 0.8,
        label.size = 5,group.by = "integrated_snn_res.0.5")

#Figure 3I
markers=c('PROM1',"THY1","MT1G","ASS1","ZBTB16","FKBP5","XIST"
          ,"UGT2B7","SMIM24","TMEM176A","GSTA1","IGFBP5","IFI27","IGKC",
          "PTGDS","HTRA1","PRAP1","SLC13A3","GPX3","APOE","PDZK1IP1",
          "GATM" ,"ALDOB" )
DotPlot(pts,features=markers,assay = 'RNA')+
  theme(axis.text.x = element_text(angle=90,vjust=.5))



#Figure3J
markers=read.csv('THY1.markers.csv')

EnhancedVolcano(markers,lab =markers$Gene ,
                selectLab = markers$Gene,pCutoff = 0.05,
                x = 'avg_log2FC',y = 'p_val_adj',drawConnectors = T,
                FCcutoff = 0.25,arrowheads = FALSE,xlim = c(-3,2))



##Figure3K
#define new column,rename cluster 5 as THY1+PT and other cluster as THY1-PT
pts@meta.data$thy1=pts@meta.data$integrated_snn_res.0.5

pts@meta.data$thy1 <- ifelse(pts@meta.data$thy1!=5,'THY1- PTs',
                                                  ifelse(pts@meta.data$thy1==5, 'THY1+ PTs',
                                                         pts@meta.data$integrated_snn_res.0.5))

#Define Features of Violin plot
feat = c("PROM1","THY1","MT1G","GATM","GPX3","APOE","PDZK1IP1","ALDOB")
VlnPlot(pts, group.by = "thy1",features = feat,
        cols = c('cyan','#ffee65'),pt.size = 0,assay = 'RNA') + 
  NoLegend()











