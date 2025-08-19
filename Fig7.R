load(file = 'sce-cellchat-new.RData')
sce1<-sce
sce<-sce[,sce$Group%in%c('PD')]

pdf(file = 'cellchat-marker.pdf',height = 8,width =5.5,onefile = T )
FeatureStatPlot(sce,stat.by  = c('IFNG','TNF','TGFB1','THY1','ADGRE5',
                         'GZMA','PARD3',
                         "ULBP1"#MULT1
                         ),split.by = 'Group',add_point = T,pt.size = 0.00001,
                group.by = 'celltype',bg.by = 'celltype',
                stack = T,comparisons = T)
dev.off()
