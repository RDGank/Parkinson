library(TwoSampleMR)
library(ieugwasr)
remotes::install_github("MRCIEU/TwoSampleMR")
PSMB8<-extract_instruments(outcomes = 'eqtl-a-ENSG00000204264')
PSMB9<- extract_instruments(outcomes = 'eqtl-a-ENSG00000240065')
PSMB10<-extract_instruments(outcomes = 'eqtl-a-ENSG00000205220')
options(ieugwasr_api = 'gwas-api.mrcieu.ac.uk/')
usethis::edit_r_environ()
AD_out_dat <- extract_outcome_data(snps = PSMB8$SNP, outcomes = 'ieu-b-5067')
AD_out_dat <- extract_outcome_data(snps = PSMB9$SNP, outcomes = 'ieu-b-5067')
AD_out_dat <- extract_outcome_data(snps = PSMB10$SNP, outcomes = 'ieu-b-5067')
#AD_out_dat <- extract_outcome_data(snps = CLIC3$SNP, outcomes = 'finn-b-G6_PARKSCND')


AD_out_dat <- extract_outcome_data(snps = PSMB8$SNP, outcomes = 'ebi-a-GCST90027158')
AD_out_dat <- extract_outcome_data(snps = PSMB9$SNP, outcomes = 'ebi-a-GCST90027158')
AD_out_dat <- extract_outcome_data(snps = PSMB10$SNP, outcomes = 'ebi-a-GCST90027158')

AD_out_dat <- extract_outcome_data(snps = PSMB8$SNP, outcomes = 'ieu-b-2')
AD_out_dat <- extract_outcome_data(snps = PSMB9$SNP, outcomes = 'ieu-b-2')
AD_out_dat <- extract_outcome_data(snps = PSMB10$SNP, outcomes = 'ieu-b-2')


dat <- harmonise_data(
  exposure_dat = PSMB10, 
  outcome_dat = AD_out_dat
)
res <- mr(dat)
res
mr_method_list()##查看mr支持的MR分析方法
#mr(dat, method_list = c("mr_egger_regression", "mr_ivw"))#

mr_heterogeneity(dat)
mr_pleiotropy_test(dat)

res_loo <- mr_leaveoneout(dat)
p3 <- mr_leaveoneout_plot(res_loo)
res <- mr(dat)
p1 <- mr_scatter_plot(res, dat)
p1
p1 <- mr_scatter_plot(res, dat)
p1 <- p1[[1]] + theme_bw() + 
  guides(color=guide_legend(ncol =1)) + 
  theme(
    text = element_text(size = 10)
  )
p1

res_single <- mr_singlesnp(dat)
p2 <- mr_forest_plot(res_single)
p2

pdf(file = 'MR-AD-3.pdf',height =5.5 ,width =5.5)
p1
dev.off()
