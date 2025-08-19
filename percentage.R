table(sce$orig.ident)
table(sce$Group)
meta<-sce@meta.data
meta<-meta[,c(1,9)]
#<-(meta$orig.ident)
k<-!duplicated(meta$orig.ident)
meta<-meta[k,]
#Idents(sce)<-'celltype'
table(sce$Group)
#sce$Group<-factor(sce$Group,levels = c('NC-1.5M',  'Cxcl13-1.5M'  ,'NC>9M', 'Cxcl13>9M'))
#Idents(sce)<-'celltype'
#sce<-sce
table(sce$celltype)#查看各组细胞数
prop.table(table(Idents(sce)))
table(Idents(sce), sce$Group)#各组不同细胞群细胞数
Cellratio <- prop.table(table(Idents(sce), sce$orig.ident), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- data.frame(Cellratio)
library(reshape2)
cellper <- dcast(Cellratio,Var2~Var1, value.var = "Freq")#长数据转为宽数据
rownames(cellper) <- cellper[,1]
cellper <- cellper[,-1]

table(sce$orig.ident)
###添加分组信息

samples<-meta
rownames(samples)=samples$orig.ident
rownames(meta)[1]<-'sample'
rownames(meta)[2]<-'Group'
cellper$sample <- samples[rownames(cellper),'sample']#R添加列
cellper$Group <- samples[rownames(cellper),'Group']#R添加列

###作图展示
library(ggsci)
color<-pal_npg()(10)
pplist = list()
#sce_Groups = c('MΦ-Plet1-Spp1','MΦ-Ecm1-Spp1','MΦ-Mgl2','MΦ-Cxcl10','MΦ-Folr2')
sce_Groups<-unique(sce$celltype)
cellper$sample<-rownames(cellper)
library(ggplot2)
library(dplyr)
library(ggpubr)
for(Group_ in sce_Groups){
  cellper_  = cellper %>% select(one_of(c('sample','Group',Group_)))#选择一组数据
  colnames(cellper_) = c('sample','Group','percent')#对选择数据列命名
  cellper_$percent = as.numeric(cellper_$percent)#数值型数据
  cellper_ <- cellper_ %>% group_by(Group) %>% mutate(upper =  quantile(percent, 0.75), 
                                                      lower = quantile(percent, 0.25),
                                                      mean = mean(percent),
                                                      median = median(percent))#上下分位数
  print(Group_)
  print(cellper_$median)
  cellper_$Group<-factor(cellper_$Group,levels = c('HC','PD'))
  pp1 = ggplot(cellper_,aes(x=Group,y=percent)) + #ggplot作图
    geom_jitter(shape = 21,width = 0.25,colour =   c("grey60"  )) + geom_boxplot(colour = c("#4FBD81" ,"#ADE0B4" ),fill =c("#4FBD81" ,"#ADE0B4" ) )+
    stat_summary(fun=mean, geom="point", color="grey60") +
    theme_cowplot() +
    theme(axis.text = element_text(size = 10),axis.title = element_text(size = 10),legend.text = element_text(size = 10),
          legend.title = element_text(size = 10),plot.title = element_text(size = 10,face = 'plain'),legend.position = 'none') + 
    labs(title = Group_,y='Percentage') +
    geom_errorbar(aes(ymin = lower, ymax = upper),col = "grey60",width =  1)
  
  ###组间t检验分析
  labely = max(cellper_$percent)
  compare_means(percent ~ Group,  data = cellper_)
  my_comparisons <- list( c('HC','PD') )
  pp1 = pp1 + stat_compare_means(comparisons = my_comparisons,size = 3,method = "t.test")
  pplist[[Group_]] = pp1
}
library(dplyr)
library(tidyr)
library(ggpubr)
library(cowplot)
p_per<-plot_grid(pplist[['Inhibitory neurons(ADAM33+)']],
                 pplist[['Inhibitory neurons(EGR1+)']],
                 pplist[['Inhibitory neurons(EYA4+)']],
                 pplist[['Inhibitory neurons(FLT1+)']],
                 pplist[['Inhibitory neurons(HPSE2+)']],
                 pplist[['Inhibitory neurons(LINGO2+)']],
                 pplist[['Inhibitory neurons(NELL1+)']],
                 pplist[['Inhibitory neurons(SLC18A2+)']],
                 pplist[['Inhibitory neurons(SLC26A3+)']],
                 pplist[['Inhibitory neurons(TLR2+)']]
                 ,ncol = 5)

p_per<-plot_grid(pplist[['Astrocytes(ADAM28+)']],
                 pplist[['Astrocytes(ANXA8+)']],
                 pplist[['Astrocytes(CCDDC129+)']],
                 pplist[['Astrocytes(LGR6+)']],
                 pplist[['Astrocytes(MTRNR2L8+)']],
                 pplist[['Astrocytes(PAX3+)']],
                 pplist[['Astrocytes(SLC18A2+)']],
                 pplist[['Astrocytes(SLC26A3+)']],
                 pplist[['Astrocytes(ST18+)']],
                 pplist[['Astrocytes(WIF1+)']],ncol = 5
)
p_per<-plot_grid(pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']],
                 pplist[['']])

p_per<-plot_grid(pplist[['Oligodendrocytes(GFAP+)']],
                 pplist[['Oligodendrocytes(PPEF1+)']],
                 pplist[['Oligodendrocytes(KCNIP4+)']],
                 pplist[['Oligodendrocytes(LAMA2+)']],
                 pplist[['Oligodendrocytes(CPMX2+)']],
                 pplist[['Oligodendrocytes(RFX4+)']],
                 pplist[['Oligodendrocytes(BAG3+)']],
                 pplist[['Oligodendrocytes(SCL18A2+)']],
                 pplist[['Oligodendrocytes(GAD1+)']],
                 pplist[['Oligodendrocytes(GZMH+)']],
                 pplist[['Oligodendrocytes(HCRT+)']],
                 pplist[['Oligodendrocytes(HSPB1+)']], ncol = 6)


#'MΦ-Spp1','MΦ-Mgl2','MΦ-Cxcl10','MΦ-Folr2'
p_per<-plot_grid(pplist[['Excitatory neurons(CASR+)']],
                 pplist[['Excitatory neurons(CLDN1+)']],
                 pplist[['Excitatory neurons(F3+)']],
                 pplist[['Excitatory neurons(FEZF2+)']],
                 pplist[['Excitatory neurons(GFAP+)']],
                 pplist[['Excitatory neurons(GLP2R+)']],
                 pplist[['Excitatory neurons(HTR2C+)']],
                 pplist[['Excitatory neurons(LHX6+)']],
                 pplist[['Excitatory neurons(MME+)']],
                 pplist[['Excitatory neurons(ROR2+)']],
                 pplist[['Excitatory neurons(RORB+)']],
                 pplist[['Excitatory neurons(VIP+)']],
                 #pplist[['']],
                 ncol = 6)
p_per


table(sce$celltype)

p_per<-plot_grid(pplist[['MΦ-Plet1-Spp1']],
                 pplist[['MΦ-Ecm1-Spp1']],
                 .ncol = 1)
p_per
cairo_pdf(file = 'Ex_neuron_percentage.pdf',height = 7,width = 13)
p_per
dev.off()

pdf(file = 'Ex-1.pdf',height = 3.5,width = 10)
CellDimPlot(sce,label = T,group.by = 'celltype',
            theme_use = 'theme_blank',
            show_na = F,show_stat = F,split.by = 'Group')
dev.off()

cairo_pdf(file = 'Oli_neuron_percentage.pdf',height = 7,width = 13)
p_per
dev.off()
cairo_pdf(file = 'inhib_neuron_percentage.pdf',height = 7,width = 12)
p_per
dev.off()

cairo_pdf(file = 'Ast_neuron_percentage.pdf',height = 7,width = 12)
p_per
dev.off()



