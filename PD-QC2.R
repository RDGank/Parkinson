library(Seurat)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602315_A10//filtered_feature_bc_matrix')#'GSE184950_RAW/'
sce1 <- CreateSeuratObject(counts = sce.data, 
                           project ='A10Control',# "07HC", 
                           min.cells = 3, 
                           min.features = 200)

sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602316_A15//filtered_feature_bc_matrix')#'GSE202210_RAW/101HC/'
sce2 <- CreateSeuratObject(counts = sce.data, 
                           project ='A15Parkinson',# "101HC", 
                           min.cells = 3, 
                           min.features = 200)

sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602317_A18//filtered_feature_bc_matrix')#'GSE202210_RAW/10HC/'
sce3 <- CreateSeuratObject(counts = sce.data, 
                           project ='A18Parkinson',# "10HC", 
                           min.cells = 3, 
                           min.features = 200)

#sce.data <- Read10X(data.dir ='GSE184950_RAW//filtered_feature_bc_matrix')#'GSE188545_RAW/')#2020-12-29_45d CXCL13和空载病毒滴鼻AJ鼠_第二次送样/2020-12-29_45d CXCL13鍜岀┖杞界梾姣掓淮榧籄J榧燺绗簩娆￠€佹牱/b13-601-3 //filtered_feature_bc_matrix/')
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602318_A2//filtered_feature_bc_matrix')#'GSE202210_RAW/13HC/'
sce4 <- CreateSeuratObject(counts = sce.data, 
                           project ='A2Control',# "13HC", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602319_A29//filtered_feature_bc_matrix')#'GSE202210_RAW/142PD/'#2020-12-29_45d CXCL13和空载病毒滴鼻AJ鼠_第二次送样/2020-12-29_45d CXCL13鍜岀┖杞界梾姣掓淮榧籄J榧燺绗簩娆￠€佹牱/b13-604-3 //filtered_feature_bc_matrix/')
sce5 <- CreateSeuratObject(counts = sce.data, 
                           project ='A29Parkinson',# "142PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602320_A31//filtered_feature_bc_matrix')#'GSE202210_RAW/148PD/'#2020-12-29_45d CXCL13和空载病毒滴鼻AJ鼠_第二次送样/2020-12-29_45d CXCL13鍜岀┖杞界梾姣掓淮榧籄J榧燺绗簩娆￠€佹牱/b13-608-3 //filtered_feature_bc_matrix/')
sce6 <- CreateSeuratObject(counts = sce.data, 
                           project ='A31Parkinson',# "148PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602321_A38//filtered_feature_bc_matrix')#'GSE202210_RAW/151PD/'#2022-12-31-AJ-CXCL13-12M/2022-12-31-AJ-CXCL13-12M/nc-518 //filtered_feature_bc_matrix/')
sce7 <- CreateSeuratObject(counts = sce.data, 
                           project ='A38Parkinson',# "151PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602322_B13//filtered_feature_bc_matrix')#'GSE202210_RAW/197PD/'#2022-12-31-AJ-CXCL13-12M/2022-12-31-AJ-CXCL13-12M/nc-524 //filtered_feature_bc_matrix/')
sce8 <- CreateSeuratObject(counts = sce.data, 
                           project ='B13Parkinson',# "197PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602323_B19//filtered_feature_bc_matrix')#'GSE202210_RAW/208PD/'#2022-12-31-AJ-CXCL13-12M/2022-12-31-AJ-CXCL13-12M/nc-548 //filtered_feature_bc_matrix/')
sce9 <- CreateSeuratObject(counts = sce.data, 
                           project ='B19Parkinson',# "208PD", 
                           min.cells = 3, 
                           min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602324_B25//filtered_feature_bc_matrix')#'GSE202210_RAW/30HC/'#12个月/12涓湀/B13-16-3LIB/'
sce10 <- CreateSeuratObject(counts = sce.data, 
                            project ='B25Parkinson',# "30HC", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602325_B28//filtered_feature_bc_matrix')#'GSE202210_RAW/99HC/'#12个月/12涓湀/B13-25-3LIB/'
sce11 <- CreateSeuratObject(counts = sce.data, 
                            project ='B28Parkinson',# "99HC", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602326_B33//filtered_feature_bc_matrix')#'GSE202210_RAW/199PD/'#12个月/12涓湀/B13-36-3LIB/'
sce12 <- CreateSeuratObject(counts = sce.data, 
                            project ='B33Parkinson',# "199PD", 
                            min.cells = 3, 
                            min.features = 200)

sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602327_B5//filtered_feature_bc_matrix')#'GSE223138_RAW/AdvancedPD1/'
sce13 <- CreateSeuratObject(counts = sce.data, 
                            project ='B5Control',# "AdvancedPD1", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602328_B9//filtered_feature_bc_matrix')#'GSE223138_RAW/AdvancedPD2/'
sce14 <- CreateSeuratObject(counts = sce.data, 
                            project ='B9Control',# "AdvancedPD2", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602329_C1//filtered_feature_bc_matrix')#'GSE223138_RAW/EarlyPD1/'
sce15 <- CreateSeuratObject(counts = sce.data, 
                            project ='C1Control',# "EarlyPD1", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602330_C11//filtered_feature_bc_matrix')#'GSE223138_RAW/EarlyPD2/'
sce16 <- CreateSeuratObject(counts = sce.data, 
                            project ='C11Parkinson',# "EarlyPD2", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM6042297_A22//filtered_feature_bc_matrix')#'GSE223138_RAW/Normal1/'
sce17 <- CreateSeuratObject(counts = sce.data, 
                            project ='A22Parkinson',# "Normal1", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602331_C18//filtered_feature_bc_matrix')#'GSE223138_RAW/Normal2/'
sce18 <- CreateSeuratObject(counts = sce.data, 
                            project ='C18Parkinson',# "Normal2", 
                            min.cells = 3, 
                            min.features = 200)

sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602332_C20//filtered_feature_bc_matrix')#'GSE243639_RAW/HC127/'
sce19 <- CreateSeuratObject(counts = sce.data, 
                            project ='C20Parkinson',# "HC127", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602333_C26//filtered_feature_bc_matrix')#'GSE243639_RAW/HC128/'
sce20 <- CreateSeuratObject(counts = sce.data, 
                            project ='C26Parkinson',# "HC128", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602335_C8//filtered_feature_bc_matrix')#'GSE243639_RAW/HC129/'
sce21 <- CreateSeuratObject(counts = sce.data, 
                            project ='C8Control',# "HC129", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602336_D16//filtered_feature_bc_matrix')#'GSE243639_RAW/HC130/'
sce22 <- CreateSeuratObject(counts = sce.data, 
                            project ='D16Parkinson',# "HC130", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602337_D20//filtered_feature_bc_matrix')#'GSE243639_RAW/HC131/
sce23 <- CreateSeuratObject(counts = sce.data, 
                            project ='D20Parkinson',# "HC131", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602338_D27//filtered_feature_bc_matrix')#'GSE243639_RAW/HC142/'
sce24 <- CreateSeuratObject(counts = sce.data, 
                            project ='D27Parkinson',# "HC142", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602339_D29//filtered_feature_bc_matrix')#'GSE243639_RAW/HC147/'
sce25 <- CreateSeuratObject(counts = sce.data, 
                            project ='D29Parkinson',# "HC147", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602340_D3//filtered_feature_bc_matrix')#'GSE243639_RAW/HC151/'
sce26 <- CreateSeuratObject(counts = sce.data, 
                            project ='D3Control',# "HC151", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602341_D33//filtered_feature_bc_matrix')#'GSE243639_RAW/HC152/'
sce27 <- CreateSeuratObject(counts = sce.data, 
                            project ='D33Parkinson',# "HC152", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602342_D8//filtered_feature_bc_matrix')#'GSE243639_RAW/HC153/'
sce28 <- CreateSeuratObject(counts = sce.data, 
                            project ='D8Control',# "HC153", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM6042298_D14//filtered_feature_bc_matrix')#'GSE243639_RAW/HC154/'
sce29 <- CreateSeuratObject(counts = sce.data, 
                            project ='D14Parkinson',# "HC154", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602343_p12/filtered_feature_bc_matrix')#'GSE243639_RAW/HC158/'
sce30 <- CreateSeuratObject(counts = sce.data, 
                            project ='p12Parkinson',# "HC158", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602344_p4//filtered_feature_bc_matrix')#'GSE243639_RAW/HC159/'
sce31 <- CreateSeuratObject(counts = sce.data, 
                            project ='p4Control',# "HC159", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602345_p5//filtered_feature_bc_matrix')#'GSE243639_RAW/HC165/'
sce32 <- CreateSeuratObject(counts = sce.data, 
                            project ='p5Control',# "HC165", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602346_p7//filtered_feature_bc_matrix')#'GSE243639_RAW/PD096/'
sce33 <- CreateSeuratObject(counts = sce.data, 
                            project ='p7Parkinson',# "PD096", 
                            min.cells = 3, 
                            min.features = 200)
sce.data <- Read10X(data.dir ='GSE184950_RAW/GSM5602347_p9//filtered_feature_bc_matrix')#'GSE243639_RAW/PD098/'
sce34 <- CreateSeuratObject(counts = sce.data, 
                            project ='p9Parkinson',# "PD098", 
                            min.cells = 3, 
                            min.features = 200)

scelist<-list(
  sce1,sce2,sce3,sce4,sce5,sce6,sce7,sce8,sce9,
  sce10,sce11,sce12,sce13,sce14,sce15,sce16,sce17,
  sce18,sce19,sce20,sce21,sce22,sce23,sce24,sce25,sce26,
  sce27,sce28,sce29,sce30,sce31,sce32,sce33,sce34
)


for (i in 1:34) {
  
  if(i==1)
    sce<-scelist[[1]]
  else
  {
    sce<-merge(sce,scelist[[i]])
    sce<-JoinLayers(sce,assay = 'RNA')
  }
  if(i==34)
    return(sce)
}
table(sce$orig.ident)
save(sce,file = 'sce-merge-pakinson2.RData')
