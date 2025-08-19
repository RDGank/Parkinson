library(devtools)
devtools::install_github("Moonerss/CIBERSORT")
#Sys.setenv(GITHUB_PAT = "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")
library(CIBERSORT)
library(devtools)
devtools::install_github("Moonerss/CIBERSORT")
library(CIBERSORT)
library(ggplot2)
library(dplyr)
library(ggthemes)
library(pheatmap)
library(tibble)
library(tidyr)
library(ggpubr)
library(ggsci)
library(ggthemes)

txt_files <- list.files(path = 'GSE114517_RAW/allcount/')

# 3. 检查是否有txt文件
if (length(txt_files) == 0) {
  stop("未找到任何txt文件，请检查路径是否正确。")
}
setwd('GSE114517_RAW/allcount')
combined_data <- do.call(rbind, lapply(txt_files, function(file) {
  # 读取单个文件
  data <- read.table(file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  # 添加一列记录文件名
  data$source_file <- file
  return(data)
}))

for (i in txt_files) {
  data<-read.table(i,header = T,row.names = 1)
  colnames(data)[1]<-i
  if (i==txt_files[1]) {
    exp<-data
  }
  if(i!=txt_files[1]){
    exp<-cbind(exp,data)
  }  
  if(i==txt_files[75]){
    return(exp)
  }
}



#读取LM22文件（免疫细胞特征基因文件）

#res0<-res[,-c(6:8,11,15,17:19)]
sig_matrix <- system.file("extdata", "LM22.txt", package = "CIBERSORT")
#表达矩阵文件
exp<-read.table(file = 'expgse23676clean.txt',row.names = 1,header = T)

exp<-expp
colnames(exp)<-c("SN1",
       "SN2",
       "SN3",
       "SN4",
       "SN5",
       "SN6",
       "SN7",
       "SN8",
       "SN9",
       "SN10",
       "SN11",
       "SN12",
       "SN13",
       "SN14",
       "SN15",
       "SN16",
       "SN17",
       "SN18",
       "SN19",
       "SN20",
       "SN21",
       "SN22",
       "SN23",
       "SN24",
       "SN25",
       "SN26",
       "SN27",
       "SN28",
       "SN29",
       "AM1",
       "AM2",
       "AM3",
       "AM4",
       "AM5",
       "AM6",
       "AM7",
       "AM8",
       "AM9",
       "AM10",
       "AM11",
       "AM12",
       "AM13",
       "AM14",
       "AM15",
       "AM16",
       "AM17",
       "AM18",
       "AM19",
       "AM20",
       "AM21",
       "AM22",
       "AM23",
       "MTG1",
       "MTG2",
       "MTG3",
       "MTG4",
       "MTG5",
       "MTG6",
       "MTG7",
       "MTG8",
       "MTG9",
       "MTG10",
       "MTG11",
       "MTG12",
       "MTG13",
       "MTG14",
       "MTG15",
       "MTG16",
       "MTG17",
       "MTG18",
       "MTG19",
       "MTG20",
       "MTG21",
       "MTG22",
       "MTG23")

#exp <- read.table(file="exp-GSE23676.txt")
library(clusterProfiler)
library(clusterProfiler)
library(org.Hs.eg.db)

x<-rownames(exp)
x<-as.data.frame(x)
expp<-exp
write.table(x,file = 'genename.txt')
name<-read.table(file = 'gensname1.txt')
rownames(exp)<-name$V1
keytypes(org.Hs.eg.db)
s2ens = bitr(name$V1, fromType="ENSEMBL", toType="SYMBOL", OrgDb="org.Hs.eg.db")
s2ens
k<-rownames(exp)%in%s2ens$ENSEMBL
table(k)
exp<-exp[k,]

k<-s2ens$ENSEMBL%in%rownames(exp)
table(k)
k<-!duplicated(s2ens$SYMBOL)
s2ens<-s2ens[k,]

rownames(exp)<-s2ens$SYMBOL
#res <- cibersort(sig_matrix, expres <- cibersort(sig_matrix, exp, perm = 1000, QN = F))

res <- cibersort(sig_matrix, exp, perm = 1000, QN = F)

#QN如果是芯片设置为T，如果是测序就设置为F
write.table(res, "res114.txt", 
            sep = "\t", row.names = T, col.names = T, quote = F)

res<-read.table(file = 'res.txt',row.names = 1,header = T)

exp1<-exp
exp<-log2(exp+1)
group1<-c("SNCont",
         "SNCont",
         "SNPD",
         "SNCont",
         "SNCont",
         "SNCont",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNCont",
         "SNCont",
         "SNPD",
         "SNPD",
         "SNCont",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNPD",
         "SNCont",
         "SNCont",
         "SNPD",
         "SNCont",
         "SNPD",
         "SNCont",
         "AMCont",
         "AMCont",
         "AMCont",
         "AMCont",
         "AMCont",
         "AMCont",
         "AMCont",
         "AMCont",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "AMPD",
         "MTGCont",
         "MTGCont",
         "MTGCont",
         "MTGCont",
         "MTGCont",
         "MTGCont",
         "MTGCont",
         "MTGCont",
         "MTGCont",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD",
         "MTGPD")

#1.H和D组箱线图

res1 <- data.frame(res[,1:22])%>%
  mutate(group = group1)%>%
  rownames_to_column("sample")%>%
  pivot_longer(cols = colnames(.)[2:23],
               names_to = "cell.type",
               values_to = 'value')


pdf(file = 'esti_1.pdf',height = 6 ,width = 15,onefile = T)
ggplot(res1,aes(cell.type,value,fill = group)) + 
  geom_boxplot(outlier.shape = 21,color = "black") + 
  theme_bw() + 
  labs(x = "Cell Type", y = "Estimated Proportion") +
  theme(legend.position = "top") + 
  theme(axis.text.x = element_text(angle=80,vjust = 0.5,size = 14,face = "italic",colour = 'black'),
        axis.text.y = element_text(face = "italic",size = 14,colour = 'black'))+
  scale_fill_nejm()+
  stat_compare_means(aes(group = group),label = "p.format",size=3,method = "kruskal.test")

dev.off()

#2.热图
#展示所有的免疫细胞
normalize <- function(x) {
  if((max(x) - min(x)) == 0){
    return(mean(x))
  }else{
    return((x - min(x)) / (max(x) - min(x)))
  }
}


res1 <- res[,-(23:25)]
res2 <- apply(res1, 2,normalize)
res2 <- t(as.data.frame(res2))

pheatmap(res2,
         angle_col = "45",
         show_colnames = T,
         cluster_cols = F,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50))


pdf(file = 'esti_2.pdf',height = 10,width = 15,onefile = T)
pheatmap(res2,
         angle_col = "45",
         show_colnames = T,
         cluster_cols = F,
         cluster_rows = F,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
dev.off()


#展示在一半以上样本里丰度大于0的免疫细胞
k <- apply(res1,2,function(x) {sum(x == 0) < nrow(exp)/2})
table(k)
#FALSE  TRUE 
#11    11 
res3 <- as.data.frame(t(res1[,k]))
pheatmap(res3,scale = "row",
         angle_col = "45",
         show_colnames = T,
         cluster_cols = F,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50))



#3.柱状图
res4 <- exp %>%
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  pivot_longer(cols = 2:23,
               names_to = "CellType",
               values_to = "Composition")
ggbarplot(
  res4,
  x = "sample",
  y = "Composition",
  size = 0.5,
  fill = "CellType",
  color = "CellType") +
  theme_base() +
  theme(axis.text.x = element_text(
    angle = 45,
    hjust = 1,
    vjust = 1,
    size = 20),
    legend.position = "bottom",
    legend.key.size = unit(10,"pt")
  )
