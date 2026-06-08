#pathway analysis of top 33 THY1 cluster upregulated genes in Proximal tubule cells

#Figure3L

#Load CSV file with pathway analysis of top 33 upregulated genes generated using pathfindR 
library(pathfindR)
library(ggplot2)
output_df <- read.csv('Reactome_pathways_up.csv')

#convert NAs to empty cells. Because We did not use down regulated genes
#and the corresponding column will have NA  after loading
output_df[is.na(output_df)] <- ""


enrichment_chart(output_df, top_terms = NULL, plot_by_cluster = F) +
  theme(axis.text = element_text(size = 20,color = 'black'),axis.title = element_text(size = 17),
        legend.title = element_text(size = 17),  # Adjust the legend title size
        legend.text = element_text(size = 17))

