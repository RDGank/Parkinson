library(Seurat)
library(SCP)
load(file = 'sce-Inhibitory-neuron.RData')

load(file = 'sce-parkinson-Astrocytes.RData')
load(file = 'sce-Inhibitory-neuron.RData')

DimPlot(sce,label = T,group.by = 'celltype')
#sce<-FindClusters(sce,resolution = 0.3)
sce.marker<-FindAllMarkers(sce,only.pos = T,min.pct = 0.2)
library(writexl)
write_xlsx(sce.marker,'inhibitor_marker.xlsx')
library(dplyr)
library(tidyr)
TopMarkers <- sce.marker %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>%
  top_n(n = 2, wt = avg_log2FC)
library(ggplot2)
DotPlot(sce,features = TopMarkers$gene)+coord_flip()

library(stringr)
sce$celltype<-sce$seurat_clusters
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'0','Inhibitory neurons(NELL①+)')
sce$celltype<-str_replace(sce$celltype,'1','Inhibitory neurons(SLC②⑥A③+)')
sce$celltype<-str_replace(sce$celltype,'2','Inhibitory neurons(EYA④+)')
sce$celltype<-str_replace(sce$celltype,'3','Inhibitory neurons(EGR①+)')
sce$celltype<-str_replace(sce$celltype,'4','Inhibitory neurons(SLC①⑧A②+)')
sce$celltype<-str_replace(sce$celltype,'5','Inhibitory neurons(HPSE②+)')
sce$celltype<-str_replace(sce$celltype,'6','Inhibitory neurons(TLR②+)')
sce$celltype<-str_replace(sce$celltype,'7','Inhibitory neurons(LINGO②+)')
sce$celltype<-str_replace(sce$celltype,'8','Inhibitory neurons(FLT①+)')
sce$celltype<-str_replace(sce$celltype,'9','Inhibitory neurons(ADAM③③+)')
sce$celltype<-str_replace(sce$celltype,'①','1')
sce$celltype<-str_replace(sce$celltype,'②','2')
sce$celltype<-str_replace(sce$celltype,'③','3')
sce$celltype<-str_replace(sce$celltype,'④','4')
sce$celltype<-str_replace(sce$celltype,'⑤','5')
sce$celltype<-str_replace(sce$celltype,'⑥','6')
sce$celltype<-str_replace(sce$celltype,'⑦','7')
sce$celltype<-str_replace(sce$celltype,'⑧','8')
sce$celltype<-str_replace(sce$celltype,'⑨','9')
sce$celltype<-str_replace(sce$celltype,'','')
DimPlot(sce,group.by = 'celltype',label = T)
save(sce,file = 'sce-Inhibitory-neuron.RData')
Idents(sce)<-'celltype'
table(sce$celltype)
sce$celltype<-factor(sce$celltype,levels = c(
  'PD associated Inhibitory neurons',
  'Inhibitory neurons(ADAM33+)',
                                             
                                             'Inhibitory neurons(EGR1+)', 
                                            
                                             'Inhibitory neurons(EYA4+)', 
                                             
                                             'Inhibitory neurons(FLT1+)', 
                                             
                                             'Inhibitory neurons(HPSE2+)', 
                                             
                                             'Inhibitory neurons(LINGO2+)', 
                                             
                                             'Inhibitory neurons(NELL1+)', 
                                             
                                             'Inhibitory neurons(SLC26A3+)', 
                                              
                                             'Inhibitory neurons(TLR2+)'
                                             
                                             ))
pdf(file = '',height = ,width = )
CellDimPlot(sce,group.by = 'celltype'
            ,show_stat = F,label = T,show_na = F,
            theme_use = 'theme_blank'
            ,title = 'Inhibitory neurons')

dev.off()


CellStatPlot(sce,stat.by = 'celltype',group.by = 'Group')



pdf(file = 'Inhi-1.pdf',height = 3.5,width = 10)
CellDimPlot(sce,label = T,group.by = 'celltype',
            theme_use = 'theme_blank',
            show_na = F,show_stat = F,split.by = 'Group')
dev.off()

pdf(file = 'Inhi-2.pdf',height = 3.5,width = 5)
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
pdf(file = 'Inhi-3.pdf',height = 5,width = 10)
ht4$plot
dev.off()

load(file = 'sce-Inhibitory-neuron.RData')
table(sce$orig.ident)
table(sce$celltype)
table(sce$Group)
sce<-sce[,sce$celltype%in%c('Inhibitory neurons(SLC18A2+)')]
Idents(sce)<-'Group'
library(Seurat)
library(clusterProfiler)
library(org.Hs.eg.db)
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
p + theme(axis.text.x = element_text(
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
p1<-p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))

xx <- compareCluster(gcSample,
                     fun = "enrichGO",
                     OrgDb = "org.Hs.eg.db",
                     ont = "CC",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.01,
                     qvalueCutoff = 0.05
)
p <- dotplot(xx)
p2<-p + theme(axis.text.x = element_text(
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
p3<-p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))

library(ggplot2)
pdf(file = 'inhibit-enrch-BP_CC_MF.pdf',height = 5,width = 15)
p1+p2+p3
dev.off()
