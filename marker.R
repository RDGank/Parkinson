load(file = 'sce-merge-pakinson.RData-all.RData')
library(SCP)
library(Seurat)
load(file = 'sce-parkinson-Astrocytes.RData')
load(file = 'sce-parkinson-Myeloid.RData')
DimPlot(sce,label = T)

DotPlot(sce,features = c('CD1C','CD1D','CD68','CD163',
                         'S100A8','S100A9',''))

sce<-FindClusters(sce,resolution = 0.5)
DimPlot(sce,label = T)

gene<-c('PARK7',#DJ-1
        'LRRK2',
        'GBA1',#GBA
        'PRKN',
        'PINK1',
        'UCHL1',
        'VPS35',
        'SNCA'
        )

DotPlot(sce,features = gene,group.by = 'celltype')