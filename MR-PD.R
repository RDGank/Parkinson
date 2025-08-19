library(TwoSampleMR)
CLIC3<-extract_instruments(outcomes = 'eqtl-a-ENSG00000169583')

CLIC3 <- extract_instruments(
  outcomes = "eqtl-a-ENSG00000169583",         # 指定 GWAS 数据集
  p1 = 5e-04,                       # 过滤 SNP 的 p 值阈值
  clump = TRUE,                     # 进行 SNP clumping
  r2 = 0.001,                       # clumping 的 r^2 阈值
  kb = 10000                        # clumping 的窗口大小
)

PD_out_dat <- extract_outcome_data(snps = CLIC3$SNP, outcomes = 'ieu-a-812')
PD_out_dat <- extract_outcome_data(snps = CLIC3$SNP, outcomes = 'finn-b-PD_DEMENTIA')
PD_out_dat <- extract_outcome_data(snps = CLIC3$SNP, outcomes = 'finn-b-PD_DEMENTIA_EXMORE')
PD_out_dat <- extract_outcome_data(snps = CLIC3$SNP, outcomes = 'finn-b-G6_PARKSCND')
dat <- harmonise_data(
  exposure_dat = CLIC3, 
  outcome_dat = PD_out_dat
)
res <- mr(dat)
res
mr_method_list()##查看mr支持的MR分析方法
mr(dat, method_list = c("mr_egger_regression", "mr_ivw"))#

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

