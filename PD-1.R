
library(SCP)
library(Seurat)
library(stringr)
DotPlot(sce,features = c('NKG7','GNLY'),assay = 'RNA')
load(file = 'sce-merge-pakinson.RData-all.RData')
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'33|35|42','Astrocytes')
sce$celltype<-str_replace(sce$celltype,'13|21|22|25|39','Endothelial cells')
sce$celltype<-str_replace(sce$celltype,'10|30|34','Microglia')
sce$celltype<-str_replace(sce$celltype,'20','Myeloid cells')
sce$celltype<-str_replace(sce$celltype,'14|31|36','T/NK')
sce$celltype<-str_replace(sce$celltype,'29','B')
sce$celltype<-str_replace(sce$celltype,'17|37','Inhibitory neurons')
sce$celltype<-str_replace(sce$celltype,'12|15|16|19|26|28|32|38|40|41','Excitatory neurons')
#sce$celltype<-str_replace(sce$celltype,'','Oligodendrocytes')
sce$celltype<-str_replace(sce$celltype,'11|23|27|18|24','Oligodendrocytes')

sce$celltype<-str_replace(sce$celltype,'2|9','Astrocytes')
sce$celltype<-str_replace(sce$celltype,'5','Microglia')
sce$celltype<-str_replace(sce$celltype,'6','T/NK')
sce$celltype<-str_replace(sce$celltype,'0|1|3|4|7','Oligodendrocytes')
sce$celltype<-str_replace(sce$celltype,'8','Inhibitory neurons')
sce$celltype<-str_replace(sce$celltype,'11|23|27|18|24','Oligodendrocytes')


dim(sce)


p1<-CellDimPlot(sce,group.by = 'celltype',theme_use = 'theme_blank',show_stat = F,
            label = T)
p2<-CellDimPlot(sce,group.by = 'Group',theme_use = 'theme_blank',show_stat = F,
            label = T)
p3<-CellDimPlot(sce,group.by = 'orig.ident',theme_use = 'theme_blank',show_stat = F)

astrocytes = c("AQP4", "ADGRV1", "GPC5", "RYR3") 
endothelial = c("CLDN5", "ABCB1", "EBF1") 
excitatory = c("CAMK2A", "CBLN2", "LDB2") 
inhibitory = c("GAD1", "LHFPL3", "PCDH15") 
microglia = c("C3", "LRMDA", "DOCK8") 
oligodendrocytes = c("MBP", "PLP1", "ST18")
myeloid = c('CD68','S100A8','S100A9')
TNK<-c('CD3D','NKG7','GNLY')
Bce<-c('MS4A1','CD79A','CD19')
gene_list = list(
  Mic = microglia,
  Oligo = oligodendrocytes,
  T_NK=TNK,
  Excit = excitatory,
  Endo = endothelial,
  Inhib = inhibitory,
  Astro = astrocytes,
  Mye=myeloid
  #,B_cell<-Bce
)

gene[26:28,1]<-c('MS4A1','CD79A','CD19')
gene[26:28,2]<-c(rep('B',3))
gene<-unlist(gene_list)
gene<-as.data.frame(gene)
gene$Group<-rownames(gene)
gene$Group<-str_replace(gene$Group,'1','')
gene$Group<-str_replace(gene$Group,'2','')
gene$Group<-str_replace(gene$Group,'3','')
gene$Group<-str_replace(gene$Group,'4','')
#sce[["RNA"]] <- as(object = sce[["RNA"]], Class = "Assay")
ht4 <- GroupHeatmap(sce,assay = 'RNA',
                    features = gene$gene, feature_split = gene$Group, group.by = "celltype",
                    heatmap_palette = "YlOrRd",
                    #cell_annotation = c("Phase", "G2M_score", "Neurod2"), cell_annotation_palette = c("Dark2", "Paired", "Paired"),
                    ##cell_annotation_params = list(height = unit(10, "mm")),
                    ##feature_annotation = c("TF", "CSPA"),
                    #feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
                    add_dot = TRUE, add_bg = TRUE, nlabel = 0, show_row_names = TRUE
)
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
p4<-ht4$plot
p4
#save(sce,file = 'sce-merge-pakinson.RData-all.RData')

p5<-CellStatPlot(sce,stat.by = 'celltype',group.by = 'Group',label = F)

library(patchwork)
px<-p1+p2+p3
py<-p4+p5+plot_layout(design = 'AAAAAAAAAAAAAAB')


pdf(file = 'PD_scRNA_1.pdf',height = 12,width =17 )
px/py+plot_layout(design = '
                  A
                  B
                  B
                  B
                  ')
dev.off()  


genes<-c(
  'PARK7',#DJ-1
  'GBA1',#GBA
  'LRRK2',
  'PRKN',
  'PINK1',
  'UCHL1',
  'VPS35',
  'APOE','TYROBP','TREM2',
  'P2RY12','CX3CR1','TMEM119','CD33',
  'AXL','CLEC7A','ITGAX','SPP1'
)
genes<-as.data.frame(genes)
genes$Group<-c(rep('Parkinson Disease Markers',7),rep('Disease-Associated Microglia (DAM)',11))

load(file = 'sce-merge-pakinson.RData-all.RData')
ht4 <- GroupHeatmap(sce,assay = 'RNA',
                    features = genes$genes, feature_split = genes$Group, group.by = "celltype",
                    heatmap_palette = "YlOrRd",
                    #cell_annotation = c("Phase", "G2M_score", "Neurod2"), cell_annotation_palette = c("Dark2", "Paired", "Paired"),
                    ##cell_annotation_params = list(height = unit(10, "mm")),
                    ##feature_annotation = c("TF", "CSPA"),
                    #feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
                    add_dot = TRUE, add_bg = TRUE, nlabel = 0, show_row_names = TRUE
)
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
ht4$plot

pdf(file = 'marker.pdf',height =6,width =12 )
ht4$plot
dev.off()

FeatureStatPlot(sce,stat.by = 'CLIC3',assay = 'RNA',group.by = 'celltype',flip = T,split.by = 'Group',pt.size = 0.001,add_point = T)


library(stringr)
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'0','CD⑧_Teff')
sce$celltype<-str_replace(sce$celltype,'1','NK_CLIC③')
sce$celltype<-str_replace(sce$celltype,'2','CD⑧_Teff')
sce$celltype<-str_replace(sce$celltype,'3','CD④_TN')
sce$celltype<-str_replace(sce$celltype,'4','NK_KLRC②')
sce$celltype<-str_replace(sce$celltype,'5','CD④_TN')
sce$celltype<-str_replace(sce$celltype,'6','NKT')
sce$celltype<-str_replace(sce$celltype,'7','NK_PTPRC')
sce$celltype<-str_replace(sce$celltype,'8','Treg')
sce$celltype<-str_replace(sce$celltype,'9','CD④_TN')
sce$celltype<-str_replace(sce$celltype,'⑧','8')
sce$celltype<-str_replace(sce$celltype,'③','3')
sce$celltype<-str_replace(sce$celltype,'④','4')
sce$celltype<-str_replace(sce$celltype,'②','2')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')

DimPlot(sce,label = T,group.by = 'celltype')

p1<-CellDimPlot(sce,group.by = 'celltype',show_stat = F,theme_use = 'theme_blank',label = T)

ht4 <- GroupHeatmap(sce,assay = 'RNA',
                    features = c('CD3D','CD4','CD8A','GZMB','NKG7','GNLY','FOXP3','CCR7','CLIC3','KLRC2','PTPRC'),  group.by = "celltype",
                    heatmap_palette = "YlOrRd",
                    #cell_annotation = c("Phase", "G2M_score", "Neurod2"), cell_annotation_palette = c("Dark2", "Paired", "Paired"),
                    ##cell_annotation_params = list(height = unit(10, "mm")),
                    ##feature_annotation = c("TF", "CSPA"),
                    #feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
                    add_dot = TRUE, add_bg = TRUE, nlabel = 0, show_row_names = TRUE
)
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
p2<-ht4$plot

marker1<-sce.markers[sce.markers$cluster%in%c('1'),]

ht1 <- GroupHeatmap(
  srt = sce, features = marker1[1:20,]$gene, group.by = "celltype",
   cell_split_palette = "Dark2",show_row_names = T
)
p3<-ht1$plot


library(Seurat)
library(ggplot2)
library(dplyr)
library(clusterProfiler)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(ggplot2)
library(stringr)

marker_cosg <- cosg(
  sce,
  groups='all',
  assay='RNA',
  slot='data',
  mu=1,
  n_genes_user=100)


x_BP = compareCluster(marker_cosg[[1]], fun='enrichGO', 
                      OrgDb = 'org.Hs.eg.db', keyType = 'SYMBOL', ont="BP")

p<-dotplot(x_BP) + theme(axis.text.x = element_text(angle=45, hjust=1),
                         axis.text.y = element_text(size=12),
                         panel.spacing = unit(5, "mm"))+
  scale_colour_gradientn(colours =c("#E54924","#498EA4"));p

