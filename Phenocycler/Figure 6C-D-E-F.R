#Features/Violin plots of THY1,PROM1 and VCAM1 expression in the integrated phenocycler datasets

#load data
pt=readRDS('PT_Phenocycler_Fig6')

#Fig.6C
ggplot(pt, aes(x = umap1.sub, y = umap2.sub, colour = CD90)) +
  geom_point(size = 0.1, stroke = 0.1,alpha = 1) + theme_classic() + 
  scale_colour_gradientn(colours = c("#d3d3d3", "red") ) + theme(legend.title=element_blank())+ggtitle('CD90')
#Fig.6D
ggplot(pt, aes(x = umap1.sub, y = umap2.sub, colour = PROM1)) +
  geom_point(size = 0.1, stroke = 0.1,alpha = 1) + theme_classic() + 
  scale_colour_gradientn(colours = c("#d3d3d3", "red") ) + theme(legend.title=element_blank())+ggtitle('PROM1') 

#Fig.6E
ggplot(pt, aes(x = umap1.sub, y = umap2.sub, colour = VCAM1)) +
  geom_point(size = 0.1, stroke = 0.1,alpha = 1) + theme_classic() + 
  scale_colour_gradientn(colours = c("#d3d3d3", "red") ) + theme(legend.title=element_blank())+ggtitle('VCAM1')

#Fig.6F
newCol.1=c( "#FFB7C5","#660000","#008000","#DE3163","#FFD700","#DF73FF",
            "#80B1D3","#F57C00","#CDE645","#264980")
##THY1
ggplot(pt, aes(x=pt[,"CD90"], y=joined.cluster, fill=as.factor(joined.cluster))) +
  geom_violin(scale = "width") + theme_classic() +
  coord_flip() + scale_fill_manual(values = newCol.1)+
  labs(x = colnames(pt["CD90"]), y = "cluster")+ theme_classic() +
  theme(axis.title.x = element_text(size = 16, face = "bold"), axis.title.y = element_text(size =30, face = "bold"), 
        axis.text = element_text(size = 10, face = "bold",colour = 'black'),legend.position = "none")
##PROM1
ggplot(pt, aes(x=pt[,"PROM1"], y=joined.cluster, fill=as.factor(joined.cluster))) +
  geom_violin(scale = "width") + theme_classic() +
  coord_flip() + scale_fill_manual(values = newCol.1)+
  labs(x = colnames(pt["PROM1"]), y = "cluster")+ theme_classic() +
  theme(axis.title.x = element_text(size = 16, face = "bold"), axis.title.y = element_text(size =30, face = "bold"), 
        axis.text = element_text(size = 10, face = "bold",colour = 'black'),legend.position = "none")

#VCAM1
ggplot(pt, aes(x=pt[,"VCAM1"], y=joined.cluster, fill=as.factor(joined.cluster))) +
  geom_violin(scale = "width") + theme_classic() +
  coord_flip() + scale_fill_manual(values = newCol.1)+
  labs(x = colnames(pt["VCAM1"]), y = "cluster")+ theme_classic() +
  theme(axis.title.x = element_text(size = 16, face = "bold"), axis.title.y = element_text(size =30, face = "bold"), 
        axis.text = element_text(size = 10, face = "bold",colour = 'black'),legend.position = "none")


