
#Cell-cell communication on snRNAseq data
#The input is REF dataset,subsetted from snRNAseq Atlas
#The same analysis was run for CKD and AKI data subsetted from snRNAseq Atlas
#AKI input file: "AKI-snRNA.RDS"
#CKD input file: "CKD-snRNA.RDS"


library(Seurat)
library(SeuratDisk)
library(ggplot2)
library(readxl)
library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)



#load object
ref <- readRDS('REF_snRNA.RDS')

data.input = ref@assays$RNA@data 
meta = ref@meta.data # a dataframe with rownames containing cell mata data
cell.use=rownames(meta)
data.input = data.input[, cell.use]
meta = meta[cell.use, ]


#Create a CellChat object from a data matrix
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "subclass.l2_thy1_prom1")

#Add cell information into meta slot of the object 
cellchat <- addMeta(cellchat, meta = meta)

#Determine idents column
#In the column "subclass.l2_thy1_prom1", cells from PT cluster 5
#are called "THY1" and clusters 1 and 8 are called "PROM1"
cellchat <- setIdent(cellchat, ident.use = "subclass.l2_thy1_prom1") # set "labels" as default cell identity

# show factor levels of the cell labels
levels(cellchat@idents) 
groupSize <- as.numeric(table(cellchat@idents)) # number of cells in each cell group

#Set the ligand-receptor interaction database-CellChatDB is a manually curated database
CellChatDB <- CellChatDB.human 
#pie charts of database information
showDatabaseCategory(CellChatDB)

# Show the structure of the database
dplyr::glimpse(CellChatDB$interaction)


# use all CellChatDB for cell-cell communication analysis
CellChatDB.use <- CellChatDB 

# set the used database in the object
cellchat@DB <- CellChatDB.use

# subset the expression data of signaling genes for saving computation cost
# This step is necessary even if using the whole database
cellchat <- subsetData(cellchat) 
options(future.globals.maxSize=10485760000000)

# Identify genes that are overexpressed in each cell group in the CellChat object
#It takes a while to run
cellchat <- identifyOverExpressedGenes(cellchat)

# Identify overexpressed ligand-receptor interactions between cell groups in the CellChat object
cellchat <- identifyOverExpressedInteractions(cellchat)

#Compute the communication probability and infer cellular communication network
cellchat <- computeCommunProb(cellchat)

# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 10)


#Compute the communication probability on signaling pathway level by summarizing all related ligands/receptors
cellchat <- computeCommunProbPathway(cellchat)
df.net <- subsetCommunication(cellchat)
df.path <- subsetCommunication(cellchat,slot.name = "netP")
#Save CSVs
write.csv(df.net,paste0('REF.interactions.csv'),quote = F,row.names = F)
write.csv(df.path,paste0('REF.pathways.csv'),quote = F,row.names = F)

#Calculate the aggregated network by counting the number of links or summarizing the communication probability
cellchat <- aggregateNet(cellchat)

#saving cell chat object
save(cellchat,file = paste0('ref_cellchat.RData'))


#define colors of plots
#colors change based on condition
newCol=c(
  "#E6ACAC","#B3716B","#E66A45","#80604D","#E6A267","#FF5800","#FFBF00","#C19A6B","#E97451","#8A3324",
  "#008000","#ADE68A","#00FF7F","#44E5AF","#CDE645","#70804D","#79B336","#3B8026","#45E651","#29AB87",
  "#86AFB3","#39807A","#4997D0","#45E6E6","#67C8E6","#368CB3","#607380","#3457D5","#507EB3","#1237DE",
  "#CFACE6","#6F3980","#8686B3","#504D80","#DF73FF","#9D6BB3","#F77FBE","#562680","#FF0090","#CD45E6",
  "#DE12D4","#8C44E5","#B36B87","#80394F","#E6456A","#B3868D","#C51E3A","#65000B","#FF5800","#F88379",
  "#FE6F5E","#FFD700","#7F1734","#FF7538","#FFA000","#B56917","#C04000","#F1B42F","#BA160C","#FF7F50",
  "#708090","#8ABBE6","#45E6E6","#507EB3","#264980","#138808","#FFA000","#318CE7","#6082B6","#708090",
  "#D2691E", "#65000B","#674846","#C19A6B","#483C32")


levels(cellchat@idents)

#selecting cortical cell for plots
targets=c(1:4,6:17,19:23,25:27,32,33,37,38,41:45,51:75)
#targets for AKI and CKD:c(1:4,6:17,19:23,25:27,32,33,38,39,42:46,52:76)

#Figure 9A,B,C
#load interctions
int1=read_excel('interactions.xlsx',sheet = 'bubble.plot.interactions')

#THY1 and PROM1 are selected as source cells
#The levels of source.use may vary between AKI,REF and CKD dataset
netVisual_bubble(cellchat, sources.use =c(65,72), targets.use = targets, remove.isolate = T,thresh = 0.05,
                 sort.by.target = F,sort.by.source = T,pairLR.use = int1)


