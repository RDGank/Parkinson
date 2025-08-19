library(Seurat)
library(SCP)
load(file = 'sce-PD-Oligodendrocytes.RData')
load(file = 'sce-PD-Oligodendrocytes.RData')
load(file = 'sce-merge-pakinson.RData-all.RData')
table(sce$celltype)
sce<-sce[,sce$celltype%in%c('Inhibitory neurons')]
library(harmony)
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
sce<-HAR_rm_batch(sce,'orig.ident')


table(sce$celltype)

save(sce,file = 'sce-PD-Oligodendrocytes.RData')

sce<-AddModuleScore(sce,features = list(gene),name = 'Parkinson disease associated score')

FeaturePlot(sce,features = 'Parkinson disease associated score1')

FeatureDimPlot(sce,features = 'Parkinson disease associated score1')
sce<-FindClusters(sce,resolution = 0.3)
DimPlot(sce,label = T)
sce1<-sce[,sce$seurat_clusters%in%c('3')]
DotPlot(sce,features = 'Parkinson disease associated score1')
FeatureDimPlot(sce,features = 'Parkinson disease associated score1')

DotPlot(sce,features = gene)

sce<-FindClusters(sce,resolution = 0.3)
gene<-c('PARK7',#DJ-1
        'LRRK2',
        'GBA1',#GBA
        'PRKN',
        'PINK1',
        'UCHL1',
        'VPS35',
        'SNCA'
)
save(sce,file = 'sce-Inhibitory-neuron.RData')
sce.marker<-FindAllMarkers(sce,min.pct = 0.2,only.pos = T)
library(writexl)
write_xlsx(sce.marker,'')

library(stringr)

sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'12','Oligodendrocytes(RESF①+)')
sce$celltype<-str_replace(sce$celltype,'11','Oligodendrocytes(HCRT+)')
sce$celltype<-str_replace(sce$celltype,'10','Oligodendrocytes(HSPB①+)')
sce$celltype<-str_replace(sce$celltype,'9','Oligodendrocytes(BAG③+)')
sce$celltype<-str_replace(sce$celltype,'8','Oligodendrocytes(GZMH+)')
sce$celltype<-str_replace(sce$celltype,'7','Oligodendrocytes(RFX④+)')
sce$celltype<-str_replace(sce$celltype,'6','Oligodendrocytes(GAD①+)')
sce$celltype<-str_replace(sce$celltype,'5','Oligodendrocytes(PPEF①+)')
sce$celltype<-str_replace(sce$celltype,'4','Oligodendrocytes(KCNIP④+)')
sce$celltype<-str_replace(sce$celltype,'3','Oligodendrocytes(SCL①⑧A②+)')
sce$celltype<-str_replace(sce$celltype,'2','Oligodendrocytes(CPMX②+)')
sce$celltype<-str_replace(sce$celltype,'1','Oligodendrocytes(GFAP+)')
sce$celltype<-str_replace(sce$celltype,'0','Oligodendrocytes(LAMA②+)')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'①','1')
sce$celltype<-str_replace(sce$celltype,'②','2')
sce$celltype<-str_replace(sce$celltype,'③','3')
sce$celltype<-str_replace(sce$celltype,'④','4')
sce$celltype<-str_replace(sce$celltype,'⑤','5')
sce$celltype<-str_replace(sce$celltype,'⑥','6')
sce$celltype<-str_replace(sce$celltype,'⑦','7')
sce$celltype<-str_replace(sce$celltype,'⑧','8')
sce$celltype<-str_replace(sce$celltype,'⑨','9')
DimPlot(sce,group.by = 'celltype')

load(file = 'sce-PD-Oligodendrocytes.RData')

DimPlot(sce,group.by = 'celltype')


pdf(file = 'Oli-1.pdf',height = 3.5,width = 10)
CellDimPlot(sce,group.by = 'celltype',theme_use = 'theme_blank',bg_color = 'white',
            split.by = 'Group',label = T,label_repel = T,label.size = 2,show_na = F,show_stat = F)
dev.off()


pdf(file = 'Oli-2.pdf',height = 3.5,width = 5)
FeatureDimPlot(sce,show_stat = F,features  = 'Parkinson disease associated score1')
dev.off()


ht4 <- GroupHeatmap(sce,
                    features = c(gene,'Parkinson disease associated score1'),  group.by = "celltype",
                    heatmap_palette = "YlOrRd",#split.by = 'Group',
                    ##cell_annotation = c("Phase", "G2M_score", "Neurod2"), cell_annotation_palette = c("Dark2", "Paired", "Paired"),
                    #cell_annotation_params = list(height = unit(10, "mm")),
                    #feature_annotation = c("TF", "CSPA"),
                    #feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
                    add_dot = TRUE, add_bg = TRUE, nlabel = 0, show_row_names = TRUE
)
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
pdf(file = 'Oli-3.pdf',height = 5,width = 10)
ht4$plot
dev.off()


DimPlot(sce,group.by = 'celltype')


table(sce$celltype)
sce<-sce[,sce$celltype%in%c('Oligodendrocytes(GAD1+)',
                            'Oligodendrocytes(SCL18A2+)')]

sce<-sce[,sce$Group%in%c('PD')]
DimPlot(sce)

sce1<-sce[,sce$celltype%in%c('Oligodendrocytes(GAD1+)')]

sce2<-sce[,sce$celltype%in%c(
                            'Oligodendrocytes(SCL18A2+)')]

Idents(sce2)<-'Group'
marker1<-FindAllMarkers(sce1,min.pct = 0.2,only.pos = T)
marker2<-FindAllMarkers(sce2,min.pct = 0.2,only.pos = T)

sce.marker<-marker1
sce.marker<-marker2
TopMarkers2 <- sce.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>%
  top_n(n = 20, wt = avg_log2FC)

TopMarkers2<-rbind(TopMarkers1,TopMarkers2)
ht<-GroupHeatmap(sce,features = TopMarkers2$gene,group.by = 'celltype',
             split.by = 'Group',
             heatmap_palette = "YlOrRd",#split.by = 'Group',
             ##cell_annotation = c("Phase", "G2M_score", "Neurod2"), cell_annotation_palette = c("Dark2", "Paired", "Paired"),
             #cell_annotation_params = list(height = unit(10, "mm")),
             #feature_annotation = c("TF", "CSPA"),
             #feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
             add_dot = TRUE, add_bg = TRUE, nlabel = 0, show_row_names = TRUE)

ht$plot
sce.markers<-marker2
library(clusterProfiler)
library(org.Hs.eg.db)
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
p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))




xx <- compareCluster(gcSample,
                     fun = "enrichGO",
                     OrgDb = "org.Hs.eg.db",
                     ont = "MF",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.01,
                     qvalueCutoff = 0.05
)
p <- dotplot(xx)
p6<-p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))


library(writexl)
write_xlsx(marker1,path = 'Oligo_marker_GAD.xlsx')
write_xlsx(marker2,path = 'Oligo_marker_SLC18A2.xlsx')

pdf(file = 'Oligo_GAD.pdf',height = 6,width = 15)
p1+p2+p3
dev.off()

pdf(file = 'Oligo_SLC18A2.pdf',height = 6,width = 15)
p4+p5+p6
dev.off()
