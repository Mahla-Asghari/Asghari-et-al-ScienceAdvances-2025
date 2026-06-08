#Alteration of proximal tubules clusters in disease and reference samples

library(ggplot2)
#Load PTs data set
pt=readRDS('PT_Phenocycler_Fig4')

#define colors
newCol=c( "#80B1D3","#FFB7C5","#660000","#008000",
          "#DE3163","#FFD700","#DF73FF","#F57C00",
          "#264980","#CDE645")


#"clusters_pt1" column shows PT clusters.
#THY1+, THY1+/PROM1+, PROM1+, IGFBP7+ and normal PT clusters are merged and renamed in column "joined.cluster"
# 
# THY1+ PT clusters: 4,5,6,7
# PROM1+ PT cluster:11
# PROM1+/THY1+ PT clusters:9,10
# IGFBP7+ PT clusters:8,12
# Normal PT clusters: 0,1,2,3,13,14

  

#Figure4E_combined PTs
ggplot(pt, aes(x = umap1.sub, y = umap2.sub, colour = as.factor(joined.cluster))) +
  geom_point(size = 0.2, stroke = 0.1, alpha = 0.7) +
  theme_classic() + scale_color_manual(values = newCol )  +
  theme(legend.title = element_blank(),            
        legend.key.size = unit(0.6, "cm"),         
        legend.text = element_text(size = 12)      
  ) + guides(colour = guide_legend(override.aes = list(shape = 15, size = 5)))+
  ggtitle('Combined (441509 cells)')




#Figure4F
#Subset Reference from Proximal tubules 
ref=pt[pt$Diagnosis.l3=='REF',]

ggplot(ref, aes(x = umap1.sub, y = umap2.sub, colour = as.factor(joined.cluster))) +
  geom_point(size = 0.5, stroke = 0.1, alpha = 0.7) +
  theme_classic() + scale_color_manual(values = newCol )  +
  theme(legend.title = element_blank(),            
        legend.key.size = unit(0.6, "cm"),         
        legend.text = element_text(size = 12)      
  ) + guides(colour = guide_legend(override.aes = list(shape = 15, size = 5)))+
  ggtitle('REF (190390 cells)')


#Figure4G
#Subset CKD from Proximal tubules 
ckd=pt[pt$Diagnosis.l3=='CKD',]

ggplot(ckd, aes(x = umap1.sub, y = umap2.sub, colour = as.factor(joined.cluster))) +
  geom_point(size = 0.5, stroke = 0.1, alpha = 0.7) +
  theme_classic() + scale_color_manual(values = newCol )  +
  theme(legend.title = element_blank(),            
        legend.key.size = unit(0.6, "cm"),         
        legend.text = element_text(size = 12)      
  ) + guides(colour = guide_legend(override.aes = list(shape = 15, size = 5)))+
  ggtitle('CKD (171972 cells)')
