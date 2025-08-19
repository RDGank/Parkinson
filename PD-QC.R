library(SCP)
library(Seurat)
library(dplyr)
library(ggplot2)

sce.data <- Read10X(data.dir ='GSE202210_RAW/07HC/')
sce1 <- CreateSeuratObject(counts = sce.data, 
                           project = "07HC", 
                           min.cells = 3, 
                           min.features = 200)

sce.data <- Read10X(data.dir ='GSE202210_RAW/101HC/')
sce2 <- CreateSeuratObject(counts = sce.data, 
                             project = "101HC", 
                           min.cells = 3, 
                           min.features = 200)

sce.data <- Read10X(data.dir ='GSE202210_RAW/10HC/')
sce3 <- CreateSeuratObject(counts = sce.data, 
                           project = "10HC", 
                           min.cells = 3, 
                           min.features = 200)

#sce.data <- Read10X(data.dir ='GSE188545_RAW/')#2020-12-29_45d CXCL13和空载病毒滴鼻AJ鼠_第二次送样/2020-12-29_45d CXCL13鍜岀┖杞界梾姣掓淮榧籄J榧燺绗簩娆￠€佹牱/b13-601-3 filtered_feature_bc_matrix/')
sce.data <- Read10X(data.dir ='GSE202210_RAW/13HC/')
sce4 <- CreateSeuratObject(counts = sce.data, 
                           project = "13HC", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/142PD/')#2020-12-29_45d CXCL13和空载病毒滴鼻AJ鼠_第二次送样/2020-12-29_45d CXCL13鍜岀┖杞界梾姣掓淮榧籄J榧燺绗簩娆￠€佹牱/b13-604-3 filtered_feature_bc_matrix/')
sce5 <- CreateSeuratObject(counts = sce.data, 
                           project = "142PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/148PD/')#2020-12-29_45d CXCL13和空载病毒滴鼻AJ鼠_第二次送样/2020-12-29_45d CXCL13鍜岀┖杞界梾姣掓淮榧籄J榧燺绗簩娆￠€佹牱/b13-608-3 filtered_feature_bc_matrix/')
sce6 <- CreateSeuratObject(counts = sce.data, 
                           project = "148PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/151PD/')#2022-12-31-AJ-CXCL13-12M/2022-12-31-AJ-CXCL13-12M/nc-518 filtered_feature_bc_matrix/')
sce7 <- CreateSeuratObject(counts = sce.data, 
                           project = "151PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/197PD/')#2022-12-31-AJ-CXCL13-12M/2022-12-31-AJ-CXCL13-12M/nc-524 filtered_feature_bc_matrix/')
sce8 <- CreateSeuratObject(counts = sce.data, 
                           project = "197PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/208PD/')#2022-12-31-AJ-CXCL13-12M/2022-12-31-AJ-CXCL13-12M/nc-548 filtered_feature_bc_matrix/')
sce9 <- CreateSeuratObject(counts = sce.data, 
                           project = "208PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/30HC/')#12个月/12涓湀/B13-16-3LIB/')
sce10 <- CreateSeuratObject(counts = sce.data, 
                            project = "30HC", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/99HC/')#12个月/12涓湀/B13-25-3LIB/')
sce11 <- CreateSeuratObject(counts = sce.data, 
                            project = "99HC", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE202210_RAW/199PD/')#12个月/12涓湀/B13-36-3LIB/')
sce12 <- CreateSeuratObject(counts = sce.data, 
                            project = "199PD", 
                            min.cells = 3, 
                            min.features = 200)

sce.data <- Read10X(data.dir ='GSE223138_RAW/AdvancedPD1/')
sce13 <- CreateSeuratObject(counts = sce.data, 
                            project = "AdvancedPD1", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE223138_RAW/AdvancedPD2/')
sce14 <- CreateSeuratObject(counts = sce.data, 
                            project = "AdvancedPD2", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE223138_RAW/EarlyPD1/')
sce15 <- CreateSeuratObject(counts = sce.data, 
                            project = "EarlyPD1", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE223138_RAW/EarlyPD2/')
sce16 <- CreateSeuratObject(counts = sce.data, 
                            project = "EarlyPD2", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE223138_RAW/Normal1/')
sce17 <- CreateSeuratObject(counts = sce.data, 
                            project = "Normal1", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE223138_RAW/Normal2/')
sce18 <- CreateSeuratObject(counts = sce.data, 
                            project = "Normal2", 
                            min.cells = 3, 
                            min.features = 200)

sce.data <- Read10X(data.dir ='GSE243639_RAW/HC127/')
sce19 <- CreateSeuratObject(counts = sce.data, 
                            project = "HC127", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC128/')
sce20 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC128", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC129/')
sce21 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC129", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC130/')
sce22 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC130", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC131/')
sce23 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC131", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC142/')
sce24 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC142", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC147/')
sce25 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC147", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC151/')
sce26 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC151", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC152/')
sce27 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC152", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC153/')
sce28 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC153", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC154/')
sce29 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC154", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC158/')
sce30 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC158", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC159/')
sce31 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC159", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/HC165/')
sce32 <- CreateSeuratObject(counts = sce.data, 
                          project = "HC165", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD096/')
sce33 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD096", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD098/')
sce34 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD098", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD100/')
sce35 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD100", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD102/')
sce36 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD102", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD103/')
sce37 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD103", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD104/')
sce38 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD104", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD105/')
sce39 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD105", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD107/')
sce40 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD107", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD109/')
sce41 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD109", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD110/')
sce42 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD110", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD111/')
sce43 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD111", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD116/')
sce44 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD116", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD118/')
sce45 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD118", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD119/')
sce46 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD119", 
                          min.cells = 3, 
                          min.features = 200)
sce.data <- Read10X(data.dir ='GSE243639_RAW/PD120/')
sce47 <- CreateSeuratObject(counts = sce.data, 
                          project = "PD120", 
                          min.cells = 3, 
                          min.features = 200)

scelist<-list(
  sce1,sce2,sce3,sce4,sce5,sce6,sce7,sce8,sce9,
  sce10,sce11,sce12,sce13,sce14,sce15,sce16,sce17,
  sce18,sce19,sce20,sce21,sce22,sce23,sce24,sce25,sce26,
  sce27,sce28,sce29,sce30,sce31,sce32,sce33,sce34,sce35,
  sce36,sce37,sce38,sce39,sce40,sce41,sce42,sce43,sce44,
  sce45,sce46,sce47
)


for (i in 1:47) {
  
  if(i==1)
    sce<-scelist[[1]]
  else
  {
    sce<-merge(sce,scelist[[i]])
    sce<-JoinLayers(sce,assay = 'RNA')
  }
  if(i==47)
    return(sce)
}
table(sce$orig.ident)

save(sce,file = 'sce-merge-pakinson.RData')
