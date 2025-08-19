library(Seurat)
library(SCP)
library(harmony)
load(file = 'sce-PD-NK.RData')
load(file = 'sce-merge-pakinson.RData-all.RData')

DimPlot(sce,label = T,group.by = 'celltype',reduction = 'tsne')

DotPlot(sce,features = c('CD
                         3D','CD8A','CD4','NCAM1','FCGR3A','NKG7','CLIC3'))

HAR_rm_batch<-function(project,split.by){
  print(dim(project))
  project <- NormalizeData(project, normalization.method = "LogNormalize",scale.factor = 1e4)%>% 
    FindVariableFeatures()%>%
    ScaleData()%>%
    RunPCA(features = VariableFeatures(object = project))%>%
    RunHarmony(split.by)%>%
    RunUMAP(dims = 1:15,reduction = "harmony")%>%
    RunTSNE(dims = 1:15,reduction = "harmony",chech_duplicates=F)%>%
    FindNeighbors(reduction = "harmony",dims = 1:15) 
  
  for (res in c(0.5,0.8,1)) {
    project=FindClusters(project,resolution = res, algorithm = 1)
  }
  return(project)
}
#eg
sce<-FindClusters(sce,resolution = 0.5)
sce<-sce[,sce$celltype%in%c('T/NK')]
sce<-HAR_rm_batch(sce,'Group')

#sce<-sce[,sce$seurat_clusters%in%c(0,1,2,4,5,6,7,8,10)]
sce<-sce[,sce$seurat_clusters%in%c(0,1,2,3,5,9,7,8,10,11,15)]
DimPlot(sce,label = T,reduction = 'tsne')

DotPlot(sce,features = CD4_markers_list)
DotPlot(sce,features = CD8_markers_list1)
DotPlot()
FeaturePlot(sce,features = c('CD3D','NKG7','GNLY','CLIC3'))
sce.markers<-FindAllMarkers(sce,only.pos = T,min.pct = 0.3)

DotPlot(sce,c('CD3D','NKG7','GNLY','CLIC3','KLRC2'))
save(sce.markers,sce,file = 'sce_t_nk.RData')

library(stringr)
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'10|11|13','T_Effector')
sce$celltype<-str_replace(sce$celltype,'14','T_Memory')
sce$celltype<-str_replace(sce$celltype,'12','NK_KLRC①')
sce$celltype<-str_replace(sce$celltype,'9','T_Regulatory')
sce$celltype<-str_replace(sce$celltype,'2','NK_CLIC③')
sce$celltype<-str_replace(sce$celltype,'4','NK_KLRC②')
sce$celltype<-str_replace(sce$celltype,'1|5','T_Naive')
sce$celltype<-str_replace(sce$celltype,'3','T_Memory')
sce$celltype<-str_replace(sce$celltype,'0|6|8|7','T_Effector')

DimPlot(sce,group.by = 'celltype',label = T,reduction = 'tsne')
sce$celltype<-str_replace(sce$celltype,'①','1')
sce$celltype<-str_replace(sce$celltype,'②','2')
sce$celltype<-str_replace(sce$celltype,'③','3')


genes<-c('CD3D','CD3E','CD4','CD8A','CD8B','NKG7','GNLY','FGFBP2','CCR7','SELL','FOXP3','CTLA4','GZMK','CLIC3','KLRC1','KLRC2')

DotPlot(sce,features = genes,group.by = 
          'celltype')

GroupHeatmap(sce,group.by = 'celltype',features = genes)

ht4 <- GroupHeatmap(sce,
                    group.by = 'celltype',
                    features = genes,# feature_split = de_top$group1, group.by = "CellType",
                    heatmap_palette = "YlOrRd",
                    #cell_annotation = c("Phase", "G2M_score", "Neurod2"), cell_annotation_palette = c("Dark2", "Paired", "Paired"),
                    #cell_annotation_params = list(height = unit(10, "mm")),
                    #feature_annotation = c("TF", "CSPA"),
                    #feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
                    add_dot = TRUE, add_bg = TRUE, nlabel = 0, show_row_names = TRUE
)
ht4$plot

sce$celltype<-factor(sce$celltype,levels=c('T_Naive','T_Regulatory','T_Memory','T_Effector','NK_CLIC3','NK_KLRC1','NK_KLRC2'))
load(file = 'sce_t_nk.RData')

p1<-CellDimPlot(sce,group.by = 'celltype',split.by = 'Group',bg_color = 'white',
            label = T,show_stat = F,reduction = 'tsne',theme_use = 'theme_blank')
p2<-CellStatPlot(sce,stat.by = 'celltype',group.by = 'Group',label = T)

library(patchwork)
px<-p1+p2+plot_layout(design = 'AAB')

pdf(file = 'NK-1.pdf',height = 5.5,width = 16)
p1+p2+plot_layout(design = 'ABC')
dev.off()


pdf(file = 'NK-2.pdf',height = 6,width = 6)
ht4$plot
dev.off()

p1<-FeatureDimPlot(sce,features = 'CLIC3',split.by = 'Group',
               show_stat = F,reduction = 'tsne')

p2<-FeatureStatPlot(sce,stat.by = 'CLIC3',group.by = 'celltype',
                split.by = 'Group',add_point = T,pt.color = 'gray',pt.size = 0.0001)

DotPlot(sce,features = c('LAMP3','CHRNA10','SLC25A44'),group.by = 'celltype')

pdf(file = 'NK-3.pdf',height = 6,width = 6)
p1/p2
dev.off()


library(clusterProfiler)
sce<-sce[,sce$celltype%in%c('NK_CLIC3','NK_KLRC1','NK_KLRC2')]

table(sce$celltype)
table(sce$Group)
sce<-sce[,sce$Group%in%c('PD')]

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
Idents(sce)<-'celltype'
sce.markers<-FindAllMarkers(sce,min.pct = 0.2,only.pos = T)
ids=bitr(sce.markers$gene,'SYMBOL','ENTREZID','org.Hs.eg.db') ## 将SYMBOL转成ENTREZID
sce.markers=merge(sce.markers,ids,by.x='gene',by.y='SYMBOL')
View(sce.markers)

gcSample=split(sce.markers$ENTREZID, sce.markers$cluster) 
## KEGG
xx <- compareCluster(gcSample,
                     fun = "enrichKEGG",
                     organism = "hsa", pvalueCutoff = 0.05
)
p <- dotplot(xx)
pKEGG<-p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))

xx <- compareCluster(gcSample,
                     fun = "enrichGO",
                     OrgDb = "org.Hs.eg.db",
                     ont = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.01,
                     qvalueCutoff = 0.05
)
p <- dotplot(xx)
pMF<-p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))

p1<-(pKEGG+pBP)|(pCC+pMF)
pdf(file = 'enrichment_NK.pdf',height =7.5 ,width = 20)
p1
dev.off()

library(tidyverse)
library(clusterProfiler)
count <- read_csv("row_count.csv")
name <- bitr(count$gene_id,fromType = 'ENSEMBL',toType = 'SYMBOL',OrgDb = 'org.Hs.eg.db')
count2 <- right_join(name,count,by=c("ENSEMBL"="gene_id"))


BPL<-'6348/11126/51744/11314/969/1524/55619/2207/2268/27086/84868/9466/3684/3689/3716/3726/7462/4067/5293/5336/23228/5729/5730/2185/27342/5880/5971/117157/6775/6813/7305/7494'
BPL<-strsplit(BPL,split = '/')
BPL<-as.data.frame(BPL)
#BP
leukocyte activation involved in immune response
6348/11126/51744/11314/969/1524/55619/2207/2268/27086/84868/9466/3684/3689/3716/3726/7462/4067/5293/5336/23228/5729/5730/2185/27342/5880/5971/117157/6775/6813/7305/7494


#CC
ribonucleoprotein granule
CCR<-'1153/4848/1654/9931/28996/8826/57819/25804/4154/26986/5093/5436/9444/5936/6093/55337/23049/8878/27067/7150/7538/677'
cytoplasmic
ribonucleoprotein granule
CCRI<-'1153/4848/1654/9931/28996/8826/57819/25804/4154/26986/5093/5436/9444/5936/6093/55337/23049/8878/27067/7150/7538/677'


#KEGG
Chemokine signaling pathway
KEGGC<-'10000/6348/6351/1524/7852/9844/2268/54331/2869/4067/5594/4790/4792/4793/5293/23236/5336/57580/2185/5829/5880/6093/10451/6846'


B cell receptor signaling pathway
KEGGB<-'10000/84433/2353/3635/3725/4067/5594/4773/4790/4792/4793/5293/5336/5530/5880/10451'