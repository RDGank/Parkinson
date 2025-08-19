load(file = 'sce-merge-pakinson.RData')
 HAR_rm_batch<-function(project,split.by){
  print(dim(project))
  project <- NormalizeData(project, assay='RNA',normalization.method = "LogNormalize",scale.factor = 1e4)%>% 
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
library(Seurat)
library(harmony)
 sce<-JoinLayers(sce,assay = 'RNA')
 sce<-HAR_rm_batch(sce,'orig.ident')
 
save(sce.markers,sce,file = 'sce-merge-pakinson-all.RData')

sce<-FindClusters(sce,resolution = 0.5)
sce.markers<-FindAllMarkers(sce,only.pos = T)

DotPlot(sce,features = c('EPCAM','CD3D','MS4A1','CD68'),assay = 'RNA')

DimPlot(sce,label = T)

astrocytes = c("AQP4", "ADGRV1", "GPC5", "RYR3") 
endothelial = c("CLDN5", "ABCB1", "EBF1") 
excitatory = c("CAMK2A", "CBLN2", "LDB2") 
inhibitory = c("GAD1", "LHFPL3", "PCDH15") 
microglia = c("C3", "LRMDA", "DOCK8") 
oligodendrocytes = c("MBP", "PLP1", "ST18")
OPC1= c('TNR', 'IGSF21','NEU4','GPR17')
Ependymal=c('CFAP126','TMEM212','PIFO','TEKT1','DNAH12')
Peri1=c('DCN','LUM','GSNFGF7','MME','ACTA2','RGS5')
gene_list = list(
  Astro = astrocytes,
  Endo = endothelial,
  Excit = excitatory,
  Inhib = inhibitory,
  Mic = microglia,
  Oligo = oligodendrocytes,
  OPC=OPC1,
  Epend=Ependymal,
  Peri=Peri1
)

DotPlot(sce,features = gene_list,assay = 'RNA')

sce1<-sce
load(file = 'sce-merge-pakinson2.RData')

sce<-merge(sce,sce1)

save(sce,file = 'sce-merge-pakinson.RData-all.RData')

sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = "^MT-")


table(sce$orig.ident)

library(stringr)
sce$Group<-sce$orig.ident
sce$Group<-str_replace(sce$Group,'07HC|101HC|10HC|13HC|30HC|99HC|A10Control|A2Control|B5Control|B9Control|C1Control|C8Control|D3Control|D8Control|HC127|HC128|HC129|HC130|HC131|HC142|HC147|HC151|HC152|HC153|HC154|HC158|HC159|HC165|Normal1|Normal2','HC')
sce$Group<-str_replace(sce$Group,'1PD|142PD|148PD|51PD|197PD|199PD|208PD|A15Parkinson|A18Parkinson|A22Parkinson|A29Parkinson|A31Parkinson|A38Parkinson|AdvancedPD1|AdvancedPD2|B13Parkinson|B19Parkinson|B25Parkinson|B28Parkinson|B33Parkinson|C11Parkinson|C18Parkinson|C20Parkinson|C26Parkinson|D14Parkinson|D16Parkinson|D20Parkinson|D27Parkinson|D29Parkinson|D33Parkinson|EarlyPD1|EarlyPD2|p12Parkinson|p4Control|p5Control|p7Parkinson|p9Parkinson|PD096|PD098|PD100|PD102|PD103|PD104|PD105|PD107|PD109|PD110|PD111|PD116|PD118|PD119|PD120','PD')
DimPlot(sce,group.by = 'Group')


sce$group<-sce$orig.ident
sce$group<-str_replace(sce$group,'07HC|101HC|10HC|13HC|30HC|99HC|A10Control|A2Control|B5Control|B9Control|C1Control|C8Control|D3Control|D8Control|HC127|HC128|HC129|HC130|HC131|HC142|HC147|HC151|HC152|HC153|HC154|HC158|HC159|HC165','HC-Brain')
sce$group<-str_replace(sce$group,'1PD|142PD|148PD|51PD|197PD|199PD|208PD|A15Parkinson|A18Parkinson|A22Parkinson|A29Parkinson|A31Parkinson|A38Parkinson|B13Parkinson|B19Parkinson|B25Parkinson|B28Parkinson|B33Parkinson|C11Parkinson|C18Parkinson|C20Parkinson|C26Parkinson|D14Parkinson|D16Parkinson|D20Parkinson|D27Parkinson|D29Parkinson|D33Parkinson|p12Parkinson|p4Control|p5Control|p7Parkinson|p9Parkinson|PD096|PD098|PD100|PD102|PD103|PD104|PD105|PD107|PD109|PD110|PD111|PD116|PD118|PD119|PD120','PD-Brain')
sce$group<-str_replace(sce$group,'07HC|101HC|10HC|13HC|30HC|99HC|A10Control|A2Control|B5Control|B9Control|C1Control|C8Control|D3Control|D8Control|HC127|HC128|HC129|HC130|HC131|HC142|HC147|HC151|HC152|HC153|HC154|HC158|HC159|HC165|Normal1|Normal2','HC-PBMC')
sce$group<-str_replace(sce$group,'1PD|142PD|148PD|51PD|197PD|199PD|208PD|A15Parkinson|A18Parkinson|A22Parkinson|A29Parkinson|A31Parkinson|A38Parkinson|AdvancedPD1|AdvancedPD2|B13Parkinson|B19Parkinson|B25Parkinson|B28Parkinson|B33Parkinson|C11Parkinson|C18Parkinson|C20Parkinson|C26Parkinson|D14Parkinson|D16Parkinson|D20Parkinson|D27Parkinson|D29Parkinson|D33Parkinson|EarlyPD1|EarlyPD2|p12Parkinson|p4Control|p5Control|p7Parkinson|p9Parkinson|PD096|PD098|PD100|PD102|PD103|PD104|PD105|PD107|PD109|PD110|PD111|PD116|PD118|PD119|PD120','PD-PBMC')

table(sce$group)

sce$group<-str_replace(sce$group,'1PD','PD')
DimPlot(sce,group.by = 'group',label = T)

VlnPlot(sce,features = c('percent.mt','nFeature_RNA'),group.by = 'Group',assay = 'RNA',pt.size = 0)

sce<-subset(sce,subset = percent.mt<25&nFeature_RNA>200)

genes_to_check = c('PTPRC', 'CD3D', 'CD3E', 'CD4','CD8A',
                   'CD19', 'CD79A', 'MS4A1' ,
                   'IGHG1', 'MZB1', 'SDC1',
                   'CD68', 'CD163', 'CD14', 
                   'TPSAB1' , 'TPSB2',  # mast cells,
                   'RCVRN','FPR1' , 'ITGAM' ,
                   'C1QA',  'C1QB',  # mac
                   'S100A9', 'S100A8', 'MMP19',# monocyte
                   'FCGR3A',
                   'LAMP3', 'IDO1','IDO2',## DC3 
                   'CD1E','CD1C', # DC2
                   'KLRB1','NCR1', # NK 
                   'FGF7','MME', 'ACTA2', ## human  fibo 
                   'DCN', 'LUM',  'GSN' , ## mouse PDAC fibo 
                   'MKI67' , 'TOP2A', 
                   'PECAM1', 'VWF',  ## endo 
                   'EPCAM' , 'KRT19','KRT7', # epi 
                   'FYXD2', 'TM4SF4', 'ANXA4',# cholangiocytes
                   'APOC3', 'FABP1',  'APOA1',  # hepatocytes
                   'Serpina1c',
                   'PROM1', 'ALDH1A1' )

DotPlot(sce,features =genes_to_check,assay = 'RNA' )

DotPlot(sce,features = c('DDC', 'TBR1',  'SLC18A2','TUBB3B'),assay = 'RNA')
library(SCP)


DimPlot(sce,label = T)
load(file = 'sce-merge-pakinson.RData-all.RData')
DimPlot(sce,reduction = 'tsne',label = T)
DotPlot(sce,features = c('SKAP1','CD3D'),assay = 'RNA')
library(stringr)
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'33|35|42','Astrocytes')
sce$celltype<-str_replace(sce$celltype,'13|21|22|25|39','Endothelial cells')
sce$celltype<-str_replace(sce$celltype,'10|20|30|34','Microglia')
sce$celltype<-str_replace(sce$celltype,'14|31|36','T')
sce$celltype<-str_replace(sce$celltype,'29','B')
sce$celltype<-str_replace(sce$celltype,'17|37','Inhibitory neurons')
sce$celltype<-str_replace(sce$celltype,'12|15|16|19|26|28|32|38|40|41','Excitatory neurons')
#sce$celltype<-str_replace(sce$celltype,'','Oligodendrocytes')
sce$celltype<-str_replace(sce$celltype,'11|23|27|18|24','Oligodendrocytes')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')

sce$celltype<-str_replace(sce$celltype,'2|9','Astrocytes')
sce$celltype<-str_replace(sce$celltype,'5','Microglia')
sce$celltype<-str_replace(sce$celltype,'6','T')
sce$celltype<-str_replace(sce$celltype,'0|1|3|4|7','Oligodendrocytes')
sce$celltype<-str_replace(sce$celltype,'8','Inhibitory neurons')
sce$celltype<-str_replace(sce$celltype,'11|23|27|18|24','Oligodendrocytes')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')
sce$celltype<-str_replace(sce$celltype,'','')


load(file = 'sce-merge-pakinson.RData-all.RData')

FeaturePlot(sce,features = c('CLIC3','LAMB3'))

DimPlot(sce,group.by = 'celltype',label = T)


library(harmony)
DotPlot(sce,features = 'CLIC3',assay = 'RNA',group.by = 'celltype')

sce<-sce[,sce@meta.data$celltype%in%c('T')]

sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
DimPlot(sce)

FeaturePlot(sce,features = c('CD3D','CD4','CD8A','NKG7'),reduction = 'tsne')

DotPlot(sce,features = c('CD3D','CLIC3','NKG7','GNLY'),assay = 'RNA')

DimPlot(sce,reduction = 'tsne')


sce<-sce[,sce$seurat_clusters%in%c(0:9,11:14,16,18:21,26:31)]

sce<-HAR_rm_batch(sce,split.by = 'orig.ident')

p1<-DimPlot(sce,label = T)
p2<-DotPlot(sce,features = c('CD3D','CD4','CD8A','NKG7','CLIC3'),assay = 'RNA')
p1+p2
sce[["RNA"]] <- as(object = sce[["RNA"]], Class = "Assay")

sce<-sce[,sce$seurat_clusters%in%c(0:11,13:17,20,21)]
sce<-HAR_rm_batch(sce,split.by = 'orig.ident')

DimPlot(sce)

FeaturePlot(sce,features = 'CLIC3')
p1<-DotPlot(sce,features = c('CD3D','NKG7','CLIC3','GNLY','CD4','CD8A','CCR7','FOXP3'),assay = 'RNA')
p2<-DimPlot(sce,label = T)
p1+p2
sce<-FindClusters(sce,resolution = 0.3)

sce.markers<-FindAllMarkers(sce,only.pos = T,min.pct = 0.3)
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'0','CD⑧_Teff')
sce$celltype<-str_replace(sce$celltype,'1','NK_CLIC③')
sce$celltype<-str_replace(sce$celltype,'2','CD⑧_Teff')
sce$celltype<-str_replace(sce$celltype,'3','CD④_TN')
sce$celltype<-str_replace(sce$celltype,'4','NK_')
sce$celltype<-str_replace(sce$celltype,'5','CD④_TN')
sce$celltype<-str_replace(sce$celltype,'6','NKT')
sce$celltype<-str_replace(sce$celltype,'7','NK')
sce$celltype<-str_replace(sce$celltype,'8','Treg')
sce$celltype<-str_replace(sce$celltype,'9','CD④_TN')

save(sce,sce.markers,file = 'sce-PD-NK.RData')


load(file = 'sce-merge-pakinson.RData-all.RData')

genes<-c(
  'PARK7',#DJ-1
  'GBA1',#GBA
  'LRRK2',
  'PRKN',
  'PINK1',
  'UCHL1',
  'VPS35'
     )

genes<-c('APOE','TYROBP','TREM2',
         'P2RY12','CX3CR1','TMEM119','CD33')

genes<-c('TREM2','AXL','CLEC7A','ITGAX','SPP1')
DotPlot(sce1,features = genes,assay = 'RNA')
DimPlot(sce1,label = T)

sce1<-FindClusters(sce1,resolution = 0.5)

library(Seurat)
DimPlot(sce,group.by = 'celltype')
table(sce$celltype)
sce[["RNA"]] <- as(object = sce[["RNA"]], Class = "Assay")


sce<-sce[,sce$celltype%in%c('Oligodendrocytes')]
sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
save(sce,file = 'sce-PD-Oligodendrocytes.RData')


sceOligo<-sce[,sce$seurat_clusters%in%c(3,5,6,15)]
sceMicro<-sce1[,sce1$seurat_clusters%in%c(0,5)]
load(file = 'sce-PD-NK.RData')
sceNK<-sce[,sce$seurat_clusters%in%c(1)]

sceOligo$celltype<-'DA-Oligo'
sceMicro$celltype<-'DA-Micro'
sceNK$celltype<-'NK_CLIC3'

sce<-merge(sceNK,sceOligo)
sce<-merge(sce,sceMicro)
sce<-JoinLayers(sce,assay = 'RNA')


