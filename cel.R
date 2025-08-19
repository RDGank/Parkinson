library(oligo)
library(dplyr)
library(tidyr)
library(stringr)
library(limma)
ids1<-read.csv(file = 'data-DBS/PakinsonsDBS/GPL-GSE23676.csv')
ids<- str_split_fixed(ids1$gene_assignment, '/',10)
exp<-read.table(file = 'data-DBS/PakinsonsDBS/GSE23676_series_matrix.txt',header = T,row.names = 1)
exp[,28]<-rownames(exp)

k<-exp$V28%in%ids1$ID
table(k)
exp<-exp[k,]
colnames(ids1)<-c('V28','ID')
exp1<-inner_join(exp,ids1,by = 'V28')
ids1$V28<-as.character(ids1$V28)

Group<-c('PD','HC',rep('PD',9),'HC',rep('PD',3),
         'HC','PD','PD','PD','PD',rep('HC',3),rep('PD',4))
Group<-factor(Group,levels = c('HC','PD'))
Group
write.table(exp,file = 'exp-GSE23676.txt')

exp<-read.table(file = 'exp-GSE23676.txt',header = T,row.names = 1)

Group<-c('PDS1', 'HC', 'PDS2', 'PDS3', 'PDS2', 'PDS1', 'PDS3', 'PDS1', 'PDS1', 'PDS2', 'PDS3', 'HC', 'PDS1', 'PDS2', 'PDS3', 'HC', 'PDS2', 'PDS2', 'PDS1', 'PDS3', 'HC', 'HC', 'HC', 'PDS1', 'PDS2', 'PDS3', 'PDS3')
HC<-c(2,
      12,
      16,
      21,
      22,
      23
)
PDS1<-c(1,
        6,
        9,
        8,
        19,
        13,
        24
)
PDS2<-c(3,
        5,
        10,
        18,
        14,
        17,
        25
)
PDS3<-c(4,
        7,
        11,
        27,
        15,
        20,
        26
)
exp3<-exp[,c(PDS1,PDS3)]

Group<-c(rep('HC',6),rep('PDS3',7))
Group<-factor(Group,levels = c('HC','PDS3'))

Group<-c(rep('PDS1',7),rep('PDS3',7))
Group<-factor(Group,levels = c('PDS1','PDS3'))

Group<-factor(Group,levels = c('HC','PDS1','PDS2','PDS3'))
Group
table(Group)

exp[2,]<-Group
exp1<-exp[exp[2,]%in%c('HC','PDS1')]
exp1<-exp1[-2,]
Group<-c('PDS1', 'HC',  'PDS1', 'PDS1', 'PDS1',  'HC', 'PDS1', 'HC', 'PDS1', 'HC', 'HC', 'HC', 'PDS1')
Group<-factor(Group,levels = c('HC','PDS1'))


exp2<-exp[exp[2,]%in%c('HC','PDS2')]
exp2<-exp2[-2,]
Group<-c( 'HC', 'PDS2', 'PDS2', 'PDS2', 'HC', 'PDS2', 'HC', 'PDS2', 'PDS2',  'HC', 'HC', 'HC', 'PDS2')
Group<-factor(Group,levels = c('HC','PDS2'))


exp3<-exp[exp[2,]%in%c('HC','PDS3')]
exp3<-exp3[-2,]
Group<-c('HC', 'PDS3', 'PDS3', 'PDS3', 'HC',  'PDS3', 'HC',  'PDS3', 'HC', 'HC', 'HC',  'PDS3', 'PDS3')
Group<-factor(Group,levels = c('HC','PDS3'))

