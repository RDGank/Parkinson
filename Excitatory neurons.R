library(Seurat)
library(SCP)

load(file = 'sce_Excitatory_neurons.RData')
DotPlot(sce,features = c('SLC18A2','CLDN1'),group.by = 'celltype')

DimPlot(sce,label = T)
#sce<-FindClusters(sce,resolution = 0.2)
DimPlot(sce,label = T)

FeatureDimPlot(sce,features  = 'Parkinson disease associated score1')

sce.marker_inhibiter<-sce.marker
library(dplyr)
library(tidyr)
library(ggplot2)
sce.marker<-FindAllMarkers(sce,only.pos = T,min.pct = 0.2)
TopMarkers <- sce.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>%
  top_n(n = 20, wt = avg_log2FC)

DotPlot(sce,features = 'RORB')+coord_flip()
library(stringr)
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'10','Excitatory neurons(F③+)')
sce$celltype<-str_replace(sce$celltype,'11','Excitatory neurons(FEZF②+)')
sce$celltype<-str_replace(sce$celltype,'0','Excitatory neurons(GFAP+)')
sce$celltype<-str_replace(sce$celltype,'1','Excitatory neurons(GLP②R+)')
sce$celltype<-str_replace(sce$celltype,'2','Excitatory neurons(HTR②C+)')
sce$celltype<-str_replace(sce$celltype,'3','Excitatory neurons(SLC①⑧A②+)')
sce$celltype<-str_replace(sce$celltype,'4','Excitatory neurons(LHX⑥+)')
sce$celltype<-str_replace(sce$celltype,'5','Excitatory neurons(VIP+)')
sce$celltype<-str_replace(sce$celltype,'6','Excitatory neurons(RORB+)')
sce$celltype<-str_replace(sce$celltype,'7','Excitatory neurons(MME+)')
sce$celltype<-str_replace(sce$celltype,'8','Excitatory neurons(ROR②+)')
sce$celltype<-str_replace(sce$celltype,'9','Excitatory neurons(CASR+)')

DimPlot(sce,group.by = 'celltype')
sce$celltype<-str_replace(sce$celltype,'①','1')
sce$celltype<-str_replace(sce$celltype,'②','2')
sce$celltype<-str_replace(sce$celltype,'③','3')
sce$celltype<-str_replace(sce$celltype,'④','4')
sce$celltype<-str_replace(sce$celltype,'⑤','5')
sce$celltype<-str_replace(sce$celltype,'⑥','6')
sce$celltype<-str_replace(sce$celltype,'⑦','7')
sce$celltype<-str_replace(sce$celltype,'⑧','8')
sce$celltype<-str_replace(sce$celltype,'⑨','9')

Idents(sce)<-'celltype'

sce.marker<-FindAllMarkers(sce,only.pos = T,min.pct = 0.2)

library(writexl)
write_xlsx(sce.marker,'Excitatory_marker.xlsx')
save(sce,file = 'sce_Excitatory_neurons.RData')



pdf(file = 'EX-2.pdf',height = 3.5,width = 5)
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
pdf(file = 'Ex-3.pdf',height = 5,width = 10)
ht4$plot
dev.off()

Idents(sce)<-'Group'
sce.markers<-FindAllMarkers(sce,only.pos = T,min.pct = 0.3)


library(clusterProfiler)
library(ClusterGVis)

ht <- FeatureHeatmap(
  srt = sce, group.by = "celltype", features = TopMarkers$gene,split.by = 'Group', #feature_split = DEGs$group1,
  #species = "Mus_musculus", db = c("GO_BP", "KEGG", "WikiPathway"), anno_terms = TRUE,
  #feature_annotation = c("TF", "CSPA"), feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
  height = 5, width = 4
)

pdf(file = 'EXT-HEAT.pdf',height = 6,width = 8)
ht$plot
dev.off()

print(ht$plot)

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
p3<-p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))

pdf(file = 'ext-enrch-BP_CC_MF.pdf',height = 5,width = 15)
p1+p2+p3
dev.off()
