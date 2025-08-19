table(sce$orig.ident)

DotPlot(sce,features = c('TMEM246','CLIC3'),group.by = 'celltype')

pdf(file = 'PD-2.pdf',height = 3.5,width = 5)
CellDimPlot(sce,group.by = 'group',show_stat = F,theme_use = 'theme_blank',label = T)
dev.off()

pdf(file = 'PD-3.pdf',height = 6,width = 5)
FeatureStatPlot(sce,stat.by = 'CLIC3',bg.by ='celltype',
                group.by = 'celltype',flip = T,add_point = T,pt.size = 0.0001,pt.color = 'grey')
dev.off()
