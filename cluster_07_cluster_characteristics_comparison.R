###########
# This script creates figure 7,8,9, supplemental figure s2, s3, s4, s5, s6, s7, s8
library(dplyr)
library(purrr)
library(stringr)
library(ggplot2)
library(tidyverse)
library(survey)
library(tableone)
library(rpart)     # For decision tree
library(cluster)
library(ggpubr)
library(reshape2)
library(factoextra)
library(Rtsne)
source("cluster_functions.R")
source("sol_metabolomics_functions.R")

# System parameters
options(scipen = 999, stringsAsFactors = F)
options(survey.lonely.psu="remove")

# read in phenotype data
pheno<-read.csv("data/metsleep_covariates_20220126.csv",header = T,sep=",") # add menopause variables
# recode empty cell value and "N" to missing
recode_cont_var<-c("LABA91","INSULIN_FAST","LABA69","LABA68","LABA66","SLEA2A_2401","SLEA1A_2401","SLEA2C_2401","SLEA1C_2401")
pheno[,recode_cont_var]<-sapply(pheno[,recode_cont_var], function(x){ifelse(x=="",NA,ifelse(x%in%c("N","L","Z","H"),NA,x))})
# recode missing values in categorical variables
recode_var<-c("OCEA13","SLEA4","SLEA5","SLEA6","SLEA7","SLEA8","SLEA11")
pheno[,recode_var]<-sapply(pheno[,recode_var], function(x){ifelse(is.na(x),NA,ifelse(x%in%c(1:7),x,NA))})
# Define the weight used in the analysis
pheno$WEIGHT<-pheno$WEIGHT_FINAL_NORM_OVERALL
pheno<-pheno%>% 
  unique()%>%
  dplyr::mutate(
    ALCOHOL_USE=factor(ALCOHOL_USE,levels=c(1,2,3),labels=c("never","former","current")),
    CIGARETTE_USE=factor(CIGARETTE_USE,levels=c(1,2,3),labels=c("never","former","current")),
    GENDER=factor(GENDER,levels = c("F","M"),labels = c("Female","Male")),
    OSA=ifelse(is.na(SLPA54)==0,ifelse(SLPA54>15,1,0),NA),
    OSA_status=factor(OSA,levels=c(0,1),labels = c("Non-OSA","OSA")),
    Per90=transformation(SLPA97),
    Per90_status=factor(Per90,levels=c(0,1),labels=c("Non-hypoxia","Hypoxia")),
    bkgrd1_clean=ifelse(BKGRD1_C7%in%c("","Q"),NA,as.character(BKGRD1_C7)),
    background=factor(bkgrd1_clean,levels=c(0:6),labels=c("Dominican","Central_American","Cuban","Mexican","Puerto_Rican", "South American","Multi")),
    # 0: Dominican
    # 1: Central American
    # 2: Cuban
    # 3: Mexican
    # 4: Puerto Rican
    # 5: South American
    # 6: More than one/Other heritage
    # Q: Unknown
    DYSLIPIDEMIA=factor(DYSLIPIDEMIA,levels=c(0,1),labels=c("No","Yes")),
    LABA91=ifelse(!is.na(LABA91),ifelse(LABA91%in%c("","N","L","Z","H"),NA,as.numeric(as.character(LABA91))),NA), # fix to as.numeric rounding up numbers
    INCIDENT_DM_V1V2=ifelse(is.na(DIABETES3),NA, # if baseline is missing, then incident DM is missing
                            ifelse(is.na(DIABETES3_INDICATOR_V2),# if follow up is missing, then incident DM is missing
                                   NA,
                                   ifelse(DIABETES3%in%c(1,2)&DIABETES3_INDICATOR_V2==1,1,0))), # if baseline is 1 or 2, while follow up indicator is 1, then incident =1, otherwise incident =0
    DIABETES3_INDICATOR=ifelse(!is.na(DIABETES3),ifelse(DIABETES3==3,1,0),NA),
    DIABETES3_INDICATOR=factor(DIABETES3_INDICATOR,levels=c(0,1),labels=c("No","Yes")),
    DIABETES3_INDICATOR_V2=factor(DIABETES3_INDICATOR_V2,levels=c(0,1),labels=c("No","Yes")),
    # If diabetes3 missing AND diabetes3_v2 missing, then set as missing; 
    # Otherwise if diabetes3 NE 3 and Diabetes3_v2=3 then set incidDM_v1v2=1; 
    # Otherwise incidDM_v1v2=0. 
    HTN=dplyr::case_when(
      HYPERTENSION2==1|SBPA6>90|SBPA5>140            ~"Yes",
      is.na(HYPERTENSION2)|is.na(SBPA6)|is.na(SBPA5) ~ NA_character_,
      TRUE                                          ~ "NO"
    ), 
    OBSES=ifelse(!is.na(BMI),ifelse(BMI>=30,1,0),NA),
    OBSES_FCT=factor(OBSES,levels=c(0,1),labels=c("No","Yes")),
    HYPERTENSION=factor(HYPERTENSION2,levels=c(0,1),labels=c("No","Yes")), # overwrite hypertension with factor hypertension2
    HIGH_TOTAL_CHOL=factor(HIGH_TOTAL_CHOL,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTIHYPERT=factor(MED_ANTIHYPERT,levels=c(0,1),labels=c("No","Yes")),
    MED_LLD=factor(MED_LLD,levels=c(0,1),labels=c("No","Yes")),
    INSULIN_FAST=ifelse(!is.na(INSULIN_FAST),ifelse(INSULIN_FAST%in%c("N","L",""),NA,as.numeric(INSULIN_FAST)),NA),
    LABA69=ifelse(!is.na(LABA69),ifelse(LABA69%in%c("N","L","","Z","H"),NA,as.numeric(as.character(LABA69))),NA), # fix to as.numeric rounding up numbers
    LABA68=ifelse(!is.na(LABA68),ifelse(LABA68%in%c("N","L","","Z","H"),NA,as.numeric(as.character(LABA68))),NA), # fix to as.numeric rounding up numbers
    LABA66=ifelse(!is.na(LABA66),ifelse(LABA66%in%c("N","L","","Z","H"),NA,as.numeric(as.character(LABA66))),NA), # fix to as.numeric rounding up numbers
    NO_MED=ifelse(!is.na(MUEA2),ifelse(MUEA2=="1",1,ifelse(MUEA2%in%c("S","2"),0,NA)),NA),
    MED_CURRENT_HRT=factor(MED_CURRENT_HRT,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTIANGINAL=factor(MED_ANTIANGINAL,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTIASTHMATICS=factor(MED_ANTIASTHMATICS,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTIARRHYTHMICS=factor(MED_ANTIARRHYTHMICS,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTICOAG=factor(MED_ANTICOAG,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTIDIAB=factor(MED_ANTIDIAB,levels=c(0,1),labels=c("No","Yes")),
    MED_ASPIRIN=factor(MED_ASPIRIN,levels=c(0,1),labels=c("No","Yes")),
    MED_BB_OPHTHALMIC=factor(MED_BB_OPHTHALMIC,levels=c(0,1),labels=c("No","Yes")),
    MED_CARDIACGLYCOSIDES=factor(MED_CARDIACGLYCOSIDES,levels=c(0,1),labels=c("No","Yes")),
    MED_CHEMO=factor(MED_CHEMO,levels=c(0,1),labels=c("No","Yes")),
    MED_FIBARES_NICOACID=factor(MED_FIBARES_NICOACID,levels=c(0,1),labels=c("No","Yes")),
    MED_NSAID=factor(MED_NSAID,levels=c(0,1),labels=c("No","Yes")),
    MED_OI_STEROID=factor(MED_OI_STEROID,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTIANXI=factor(MED_ANTIANXI,levels=c(0,1),labels=c("No","Yes")),
    MED_ANTIDEPRESS=factor(MED_ANTIDEPRESS,levels=c(0,1),labels=c("No","Yes")),
    HTN_NEW=ifelse(!is.na(HYPERTENSION2),
                   ifelse(!is.na(HYPERTENSION2_V2),
                          ifelse(HYPERTENSION2==0&HYPERTENSION2_V2==1,1,0),
                          0),
                   NA),
    incident_cvd=factor(INCIDENT_CVD_V1V2),
    incident_dm=factor(INCIDENT_DM_V1V2),
    incident_htn=factor(HTN_NEW),
    baseline_htn=factor(ifelse(!is.na(HYPERTENSION),ifelse(HYPERTENSION=="Yes",1,0),NA)),
    baseline_dm=factor(ifelse(!is.na(DIABETES3_INDICATOR),ifelse(DIABETES3_INDICATOR=="Yes",1,0),NA)),
    slp_short=ifelse(!is.na(SLPDUR),ifelse(SLPDUR<=6,1,0),NA),
    # slp_short_wd=ifelse(!is.na(wddur),ifelse(wddur<=5,1,0),NA),
    slp_long=ifelse(!is.na(SLPDUR),ifelse(SLPDUR==9,1,0),NA),
    short_sleep=factor(slp_short,levels=c(0,1),labels=c("No","Yes")),
    long_sleep=factor(slp_long,levels=c(0,1),labels=c("No","Yes"))
  )
#######
# 12.2.2020
# clean min_o2, avg_o2: if >100 set to missing, if <=0 set to missing
pheno[which(pheno$SLPA91>100),"SLPA91"]<-100
pheno[which(pheno$SLPA92<=0),"SLPA92"]<-NA

# Define the weight used in the analysis
pheno$WEIGHT<-pheno$WEIGHT_FINAL_NORM_OVERALL

# derive sleep traits
pheno<-pheno%>%
  dplyr::mutate(
    snore=factor(ifelse(SLEA13==4,1,ifelse(SLEA13%in%c(1,2,3),0,NA))), #always or almost always (6-7 nights a week)=1, less than 6-7 nights a weeek=0,dont know and others =NA
    pill=factor(ifelse(!is.na(SLEA8),ifelse(SLEA8%in%c("4","5",4,5),1,0),NA)), # 3 or more times a week=1
    restless=factor(ifelse(!is.na(SLEA11),ifelse(SLEA11%in%c("3","4",3,4),1,0),NA)), # restless or very restless=1
    backtosleep=factor(ifelse(!is.na(SLEA7),ifelse(SLEA7%in%c("4","5",4,5),1,0),NA)), # 3 or more times a week=1
    earlywake=factor(ifelse(!is.na(SLEA6),ifelse(SLEA6%in%c("4","5",4,5),1,0),NA)), # 3 or more times a week=1
    freqwake=factor(ifelse(!is.na(SLEA5),ifelse(SLEA5%in%c("4","5",4,5),1,0),NA)), # 3 or more times a week=1
    fallasleep=factor(ifelse(!is.na(SLEA4),ifelse(SLEA4%in%c("4","5",4,5),1,0),NA)), # 3 or more times a week=1
    CKD=ifelse(!is.na(CKD),ifelse(CKD==5,1,0),NA),
    CKD_fct=factor(CKD,levels=c(0,1),labels=c("No","Yes")),
    ASTHMA_CURR=factor(ASTHMA_CURR,levels=c(0,1),labels=c("No","Yes")),
    COPD_EVER=factor(COPD_EVER,levels=c(0,1),labels=c("No","Yes")),
    current_smoke=factor(ifelse(!is.na(CIGARETTE_USE),ifelse(CIGARETTE_USE=="current",1,0),NA)),
    current_alcohol=factor(ifelse(!is.na(ALCOHOL_USE),ifelse(ALCOHOL_USE=="current",1,0),NA)),
    sex_female=factor(ifelse(!is.na(GENDER),ifelse(GENDER=="Female",1,0),NA)),
    essgt10=factor(essgt10,levels=c(0,1),labels=c("No","Yes"))
  )%>%
  tidyr::separate(SLEA2A_2401,c("wdwake_hr","wdwake_mn"),":",remove = FALSE)%>%
  tidyr::separate(SLEA1A_2401,c("wdbed_hr","wdbed_mn"),":",remove = FALSE)%>%
  tidyr::separate(SLEA2C_2401,c("wewake_hr","wewake_mn"),":",remove = FALSE)%>%
  tidyr::separate(SLEA1C_2401,c("webed_hr","webed_mn"),":",remove = FALSE)%>%
  dplyr::mutate(wdwake_time=as.numeric(wdwake_hr)+as.numeric(wdwake_mn)/60, # convert character timet to numeric time (in hr)
                wdbed_time=as.numeric(wdbed_hr)+as.numeric(wdbed_mn)/60,    # convert character timet to numeric time (in hr)
                wewake_time=as.numeric(wewake_hr)+as.numeric(wewake_mn)/60, # convert character timet to numeric time (in hr)
                webed_time=as.numeric(webed_hr)+as.numeric(webed_mn)/60,    # convert character timet to numeric time (in hr)
                wddur=ifelse(is.na(wdbed_time)|is.na(wdwake_time),NA,ifelse(wdbed_time>wdwake_time,wdwake_time+24-wdbed_time,wdwake_time-wdbed_time)), # if wake time>bed time then add 24
                wedur=ifelse(is.na(webed_time)|is.na(wewake_time),NA,ifelse(webed_time>wewake_time,wewake_time+24-webed_time,wewake_time-webed_time)), # if wake time>bed time then add 24
                wdmid=ifelse(is.na(wdwake_time)|is.na(wddur),NA,ifelse(wdbed_time+0.5*wddur>24,wdbed_time+0.5*wddur-24,wdbed_time+0.5*wddur)),
                wemid=ifelse(is.na(wewake_time)|is.na(wedur),NA,ifelse(webed_time+0.5*wedur>24,webed_time+0.5*wedur-24,webed_time+0.5*wedur)),
                we_minus_wd=ifelse(is.na(wdbed_time)|is.na(wdwake_time)|is.na(webed_time)|is.na(wewake_time),NA,ifelse(wemid-wdmid<(-12),wemid-wdmid+24,ifelse(wemid-wdmid>12,wemid-wdmid-24,wemid-wdmid)))
  )

# change variable names to uppercase
colnames(pheno)<-tolower(colnames(pheno))

# build sleep trait list (based on the atlas paper)
time_var<-c("wddur","wedur","slpdur","we_minus_wd")
disturb_var<-c("whiirs","ess")
ah_var<-c("slpa36","slpa54","slpa39","slpa42","slpa91","slpa92","slpa97","per90")
endo_var<-c("event_length_sec")
# endo_var<-c("event_length_sec","hypoxicburden_harmonized")
hr_var<-c("slpa111","slpa112","slpa113","slpa114")
sleep_var<-c(time_var,disturb_var,ah_var,endo_var,hr_var)
covar<-c("age","sex_female","bmi")
feature_var<-c("age","sex_female","bmi",sleep_var)

disturb_cat_var<-c("restless","pill","backtosleep","earlywake","freqwake","fallasleep","essgt10","snore","short_sleep","long_sleep")
med_var<-c("med_antihypert","med_antidiab","med_lld","med_antianginal","med_antiarrhythmics","med_anticoag","med_aspirin","med_current_hrt","med_bb_ophthalmic","med_cardiacglycosides","med_chemo","med_nsaid","med_oi_steroid","med_antianxi","med_antidepress")

covariates<-tolower(c("AGE", "sex_female","background", "CENTER", "BMI", "ALCOHOL_USE", "CIGARETTE_USE","GPAQ_TOTAL_MET","AHEI2010","OSA_status","copd_ever","waist_hip","asthma_curr","baseline_dm", "baseline_htn","incident_dm","incident_htn","incident_cvd", "LABA67", "LABA68", "LABA69", "LABA70", "INSULIN_FAST", "HOMA_IR", "LABA66", "SBPA5", "SBPA6"))
var<-c(covariates,sleep_var,med_var,disturb_cat_var)

non_feature_var<-c("alcohol_use", "cigarette_use", "gpaq_total_met","ahei2010" ,"osa_status" ,"copd_ever" ,"asthma_curr" ,"baseline_dm" ,
                   "baseline_htn" ,"incident_dm" ,"incident_htn","hypoxicburden_harmonized","short_sleep","long_sleep","restless" ,"pill", "backtosleep", "earlywake", "freqwake",
                   "fallasleep", "snore", "essgt10", "med_antidepress" ,"med_antihypert" ,"med_antidiab" ) # comprehensive list
# non_feature_cat_var<-c("alcohol_use", "cigarette_use", "osa_status" ,"copd_ever" ,"asthma_curr" ,"baseline_dm" ,"baseline_htn" ,"incident_dm" ,"incident_htn" ,"incident_cvd" ,"restless" ,"pill", "backtosleep", "earlywake", "freqwake", "fallasleep", "snore", "essgt10", "med_antidepress" ,"med_antihypert" ,"med_antidiab" )
non_feature_cat_var<-c("alcohol_use", "cigarette_use", "osa_status","short_sleep","long_sleep","copd_ever" ,"asthma_curr" ,"baseline_dm" ,"baseline_htn" ,"incident_dm" ,"incident_htn" ,"restless" ,"pill", "backtosleep", "earlywake", "freqwake", "fallasleep", "snore", "essgt10", "med_antidepress" ,"med_antihypert" ,"med_antidiab" )

radar_var_labels <- c(
  we_minus_wd      = "soc_jet",
  slpa36           = "rei0",
  slpa54           = "rei3",
  slpa39           = "reCount",
  slpa42           = "reDur",
  slpa91           = "minSpO2",
  slpa92           = "avgSpO2",
  slpa97           = "per90Dur",
  slpa111          = "minHR",
  slpa112          = "maxHR",
  slpa113          = "avgHR",
  slpa114          = "stdHR",
  event_length_sec = "avgReDur"
)

cols <- c("age","sex_female","bmi",sleep_var)

# create label vector:
axis_labels <- ifelse(
  cols %in% names(radar_var_labels),
  radar_var_labels[cols],
  cols
)

# keep names aligned with original columns (important!)
names(axis_labels) <- cols

##############
# Kmeans + PCA
# load the cluster assignment in traing and testing dataset
train_ahi0_assignment<-read.csv("output/cluster/imp_cart/permutations_0/train_cluster/pca_kmeans.csv")%>%
  dplyr::rename(ahi0_cluster=train_model.cluster)
train_ahi5_assignment<-read.csv("output/cluster/imp_cart/permutations_5/train_cluster/pca_kmeans.csv")%>%
  dplyr::rename(ahi5_cluster=train_model.cluster)
train_ahi15_assignment<-read.csv("output/cluster/imp_cart/permutations_15/train_cluster/pca_kmeans.csv")%>%
  dplyr::rename(ahi15_cluster=train_model.cluster)
test_ahi0_assignment<-read.csv("output/cluster/imp_cart/permutations_0/test_cluster/pca_kmeans.csv")%>%
  dplyr::rename(ahi0_unsupervised=cluster,
                ahi0_supervised=predicted_cluster)
test_ahi5_assignment<-read.csv("output/cluster/imp_cart/permutations_5/test_cluster/pca_kmeans.csv")%>%
  dplyr::rename(ahi5_unsupervised=cluster,
                ahi5_supervised=predicted_cluster)
test_ahi15_assignment<-read.csv("output/cluster/imp_cart/permutations_15/test_cluster/pca_kmeans.csv")%>%
  dplyr::rename(ahi15_unsupervised=cluster,
                ahi15_supervised=predicted_cluster)
all_train_assignment<-merge(train_ahi0_assignment,train_ahi5_assignment,by="id",all.x=T)%>%
  merge(.,train_ahi15_assignment,by="id",all.x=T)%>%
  dplyr::mutate(datasplit="training")
all_test_assignment<-merge(test_ahi0_assignment,test_ahi5_assignment,by="id",all.x=T)%>%
  merge(.,test_ahi15_assignment,by="id",all.x=T)%>%
  dplyr::mutate(datasplit="testing")
all_assignment<-plyr::rbind.fill(all_train_assignment,all_test_assignment)
all_assignment$ahi0_train_unsupervised<-ifelse(all_assignment$datasplit=="training",all_assignment$ahi0_cluster,all_assignment$ahi0_unsupervised)
all_assignment$ahi0_train_supervised<-ifelse(all_assignment$datasplit=="training",all_assignment$ahi0_cluster,all_assignment$ahi0_supervised)
all_assignment$ahi5_train_unsupervised<-ifelse(all_assignment$datasplit=="training",all_assignment$ahi5_cluster,all_assignment$ahi5_unsupervised)
all_assignment$ahi5_train_supervised<-ifelse(all_assignment$datasplit=="training",all_assignment$ahi5_cluster,all_assignment$ahi5_supervised)
all_assignment$ahi15_train_unsupervised<-ifelse(all_assignment$datasplit=="training",all_assignment$ahi15_cluster,all_assignment$ahi15_unsupervised)
all_assignment$ahi15_train_supervised<-ifelse(all_assignment$datasplit=="training",all_assignment$ahi15_cluster,all_assignment$ahi15_supervised)
# load imputed dataset dataset
pheno_sleep <- readRDS("data/pheno_sleep_trait_imputed_cart.rds")

# Compare the characteristics of different clusters
ahi0_comparison<-pca_kmeans_across_ahi(population="AHI0",
                                       data=pheno_sleep[,!colnames(pheno_sleep)%in%c("hypoxicburden_harmonized")],
                                       cluster_assignment=all_assignment,
                                       unsupervised_col="ahi0_train_unsupervised", 
                                       supervised_col="ahi0_train_supervised",
                                       all_var=c(covariates,sleep_var,med_var,disturb_cat_var),
                                       feature_var=c("age","sex_female","bmi",sleep_var),
                                       # output_path="output/cluster/table1_pcakmeans_ahi5_train_merged.csv",
                                       full_data=pheno,
                                       anchor_var="slpa54",
                                       flip_pc=NULL,
                                       anchor_pc   = c("PC1"),  
                                       anchor_rule = c(PC1 = -1) , # align positively PC with the anchor variable
                                       palette_base = c("#00AFBB", "#FC4E07", "#012AB0", "#FAFC00"),
                                       col_name_other = T,
                                       col_name_list = axis_labels,
                                       legend_position="none"
                                       )
ahi5_comparison<-pca_kmeans_across_ahi(population="AHI5",
                      data=pheno_sleep[,!colnames(pheno_sleep)%in%c("hypoxicburden_harmonized")],
                      cluster_assignment=all_assignment,
                      unsupervised_col="ahi5_train_unsupervised", 
                      supervised_col="ahi5_train_supervised",
                      all_var=c(covariates,sleep_var,med_var,disturb_cat_var),
                      feature_var=c("age","sex_female","bmi",sleep_var),
                      # output_path="output/cluster/table1_pcakmeans_ahi5_train_merged.csv",
                      full_data=pheno,
                      anchor_var="slpa54",
                      flip_pc=NULL,
                      anchor_pc   = c("PC1"),  
                      anchor_rule = c(PC1 = -1) ,  
                      palette_base = c("#00AFBB", "#FC4E07", "#012AB0", "#FAFC00"),
                      col_name_other = T,
                      col_name_list = axis_labels
                      )
ahi15_comparison<-pca_kmeans_across_ahi(population="AHI15",
                                       data=pheno_sleep[,!colnames(pheno_sleep)%in%c("hypoxicburden_harmonized")],
                                       cluster_assignment=all_assignment,
                                       unsupervised_col="ahi15_train_unsupervised", 
                                       supervised_col="ahi15_train_supervised",
                                       all_var=c(covariates,sleep_var,med_var,disturb_cat_var),
                                       feature_var=c("age","sex_female","bmi",sleep_var),
                                       # output_path="output/cluster/table1_pcakmeans_ahi5_train_merged.csv",
                                       full_data=pheno,
                                       anchor_var="slpa54",
                                       flip_pc=NULL,
                                       anchor_pc   = c("PC1"),  
                                       anchor_rule = c(PC1 = -1) ,
                                       palette_base = c("#00AFBB", "#FC4E07", "#012AB0", "#FAFC00"),
                                       col_name_other = T,
                                       col_name_list = axis_labels
                                       )
cluster_characteristics_comparison<-list(ahi0_comparison,ahi5_comparison,ahi15_comparison)


saveRDS(cluster_characteristics_comparison,file="output/cluster/cluster_characteristics_comparison.rds")
#############
# Radar plot 
radar_plots<-wrap_plots(
  list(ahi0_comparison$radar_unsupervised_plot$plot, ahi5_comparison$radar_unsupervised_plot$plot, ahi15_comparison$radar_unsupervised_plot$plot),
  nrow = 2, heights = c(0.9, 0.4))+
  plot_layout(guides = 'collect')&
  theme(legend.position = "bottom")&
  plot_annotation(tag_levels = 'A')&
  theme(plot.tag = element_text(size = 15, face = 'bold'))

ggsave("figure9_radar_plots.png", plot = radar_plots, width = 13, height = 10, units = "in", dpi = 300)
ggsave("figure9_radar_plots.pdf", plot = radar_plots, width = 13, height = 10, units = "in", dpi = 300)

#############
# plot the individuals from AHI5 PCA to AHi0 PCA
comparison_ahi0_5_15<-merge(ahi0_comparison$pcs,ahi5_comparison$pcs,by="id",all.x=T,suffixes = c(".ahi0",".ahi5"))%>%
  merge(.,ahi15_comparison$pcs,by="id",all.x=T,suffixes = c("",".ahi15"))%>%
  dplyr::rename(PC1.ahi15="PC1",
                PC2.ahi15="PC2")%>%
  merge(.,all_assignment,by="id",all.x=T)
comparison_ahi0_5_15 <- comparison_ahi0_5_15 %>%
  dplyr::mutate(in_ahi5 = !is.na(ahi5_cluster),
                in_ahi15= !is.na(ahi15_cluster))

# Create the plot to show assiangment of AHI5 in AHI0 study population
overlap_ahi0_ahi5_pca<-ggplot(comparison_ahi0_5_15, aes(x = PC1.ahi0, y = PC2.ahi0)) +
  # base layer: all individuals in grey
  geom_point(color = "grey80", alpha = 0.6, size = 1) +
  # overlay: only those in AHI5 subset, colored by their AHI5 cluster
  geom_point(data = subset(comparison_ahi0_5_15, in_ahi5),
             aes(color = factor(ahi5_cluster)),
             size = 1, alpha = 0.9) +
  # scale_color_brewer(palette = "Set1", name = "REIb	%5 Cluster") +
  scale_color_manual(values =  c("#00AFBB", "#FC4E07", "#012AB0", "#FAFC00"), name = "REIb	%5 Cluster", drop = FALSE)+
  labs(
    # title = "Individuals in AHIb	%5 sample overlaid on full population PCA space",
    # subtitle = "Base coordinates: PCA from AHI0 (whole sample)",
    x = "PC1",
    y = "PC2"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )
# plot the individuals from AHI15 PCA to AHi0 PCA
overlap_ahi0_ahi15_pca<-ggplot(comparison_ahi0_5_15, aes(x = PC1.ahi0, y = PC2.ahi0)) +
  # base layer: all individuals in grey
  geom_point(color = "grey80", alpha = 0.6, size = 1) +
  # overlay: only those in AHI5 subset, colored by their AHI5 cluster
  geom_point(data = subset(comparison_ahi0_5_15, in_ahi15),
             aes(color = factor(ahi15_cluster)),
             size = 1, alpha = 0.9) +
  # scale_color_brewer(palette = "Set1", name = "REIb	%15 Cluster") +
  scale_color_manual(values =  c("#00AFBB",  "#FAFC00"), name = "REIb	%15 Cluster", drop = FALSE)+
  labs(
    # title = "Individuals in AHIb	%15 sample overlaid on full population PCA space",
    # subtitle = "Base coordinates: PCA from AHI0 (whole sample)",
    x = "PC1",
    y = "PC2"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )


p1_labeled <- gridExtra::arrangeGrob(
  textGrob("A) Full study sample",
           gp = gpar(fontsize = 12, fontface = "bold")),
  ahi0_comparison$individual_plot,
  ncol = 1,
  heights = c(0.1, 1)
)

p2_labeled <- gridExtra::arrangeGrob(
  textGrob("B) Moderate-to-severe OSA",
           gp = gpar(fontsize = 12, fontface = "bold")),
  ahi5_comparison$individual_plot,
  ncol = 1,
  heights = c(0.1, 1)
)
p3_labeled <- gridExtra::arrangeGrob(
  textGrob("C) Severe OSA",
           gp = gpar(fontsize = 12, fontface = "bold")),
  ahi15_comparison$individual_plot,
  ncol = 1,
  heights = c(0.1, 1)
)
p4_labeled <- gridExtra::arrangeGrob(
  textGrob("D) Full study sample\n (moderate-to-severe OSA cluster assignment)",
           gp = gpar(fontsize = 12, fontface = "bold")),
  overlap_ahi0_ahi5_pca,
  ncol = 1,
  heights = c(0.1, 1)
)
p5_labeled <- gridExtra::arrangeGrob(
  textGrob("E) Moderate-to-severe OSA\n (severe OSA cluster assignment)",
           gp = gpar(fontsize = 12, fontface = "bold")),
  overlap_ahi0_ahi15_pca,
  ncol = 1,
  heights = c(0.1, 1)
)
combined_pca_mapping<-gridExtra::grid.arrange(p1_labeled, p2_labeled, p3_labeled,p4_labeled,p5_labeled, nrow = 2)
ggsave("figure8_pca_mapping.pdf", plot = combined_pca_mapping, width = 9, height = 8, units = "in", dpi = 300)

# scree plot
library(gridExtra)
combined_scree_plot<-gridExtra::grid.arrange(
  grobs = list(
    arrangeGrob(
      textGrob("AHI0", gp = gpar(fontface = "bold", cex = 1.2)),
      ahi0_comparison$scree_plot,
      ncol = 1,
      heights = c(0.1, 1)
    ),
    arrangeGrob(
      textGrob("AHI5", gp = gpar(fontface = "bold", cex = 1.2)),
      ahi5_comparison$scree_plot,
      ncol = 1,
      heights = c(0.1, 1)
    ),
    arrangeGrob(
      textGrob("AHI15", gp = gpar(fontface = "bold", cex = 1.2)),
      ahi15_comparison$scree_plot,
      ncol = 1,
      heights = c(0.1, 1)
    )
  ),
  nrow = 1
)
ggsave("suppl_figure_s5_pca_scree.pdf", plot = combined_scree_plot, width = 9, height = 8, units = "in", dpi = 300)

# PCA contribution plot
library(gridExtra)
combined_pca_contribution<-gridExtra::grid.arrange(
  grobs = list(
    arrangeGrob(
      textGrob("AHI0", gp = gpar(fontface = "bold", cex = 1.2)),
      ahi0_comparison$variable_plot,
      ncol = 1,
      heights = c(0.1, 1)
    ),
    arrangeGrob(
      textGrob("AHI5", gp = gpar(fontface = "bold", cex = 1.2)),
      ahi5_comparison$variable_plot,
      ncol = 1,
      heights = c(0.1, 1)
    ),
    arrangeGrob(
      textGrob("AHI15", gp = gpar(fontface = "bold", cex = 1.2)),
      ahi15_comparison$variable_plot,
      ncol = 1,
      heights = c(0.1, 1)
    )
  ),
  nrow = 1
)
ggsave("suppl_figure_s6_pca_contribution.pdf", plot = combined_pca_contribution, width = 9, height = 8, units = "in", dpi = 300)

#############
# make heatmap based on the t-test and chi-square test based on p value
# variable label
var_label_df <- data.frame(
  variable = c(
    "age", "bmi", "ess", "event_length_sec", "per90", "sex_female",
    "slpa111", "slpa112", "slpa113", "slpa114",
    "slpa36", "slpa39", "slpa42", "slpa54",
    "slpa91", "slpa92", "slpa97",
    "slpdur", "wddur", "we_minus_wd", "wedur", "whiirs"
  ),
  label = c(
    "Age",
    "BMI",
    "ESS",
    "Average respiratory event length",
    "Hypoxia Status (b	%5% sleep <90% saturation)",
    "Sex (Female)",
    "Min heart rate during sleep",
    "Max heart rate during sleep",
    "Average heart rate during sleep",
    "Standard deviation of heart rate during sleep",
    "Respiratory Event Index (all desat)",
    "Total count of respiratory events",
    "Total length of respiratory events",
    "Respiratory Event Index (3% desat)",
    "Min SpO2",
    "Average SpO2",
    "Percentage sleep time SpO2 <90%",
    "Sleep duration",
    "Sleep Duration: Work/School Days (in hours)",
    "Social jetlag (mid point at weekends - weekdays hours)",
    "Sleep Duration: Non-Work/School Days (in hours)",
    "WHIIRS"
  ),
  stringsAsFactors = FALSE
)
# 1. Prepare a long-to-wide significance table
  ahi0_heatmap_data <- ahi0_comparison$ttest_supervised_raw %>%
  select(variable, cluster, p_value) %>%
  pivot_wider(names_from = cluster, values_from = p_value) %>%
  arrange(variable)
# 2. Convert back to long for ggplot heatmap
# AHI0
ahi0_heatmap_long <- ahi0_heatmap_data %>%
  pivot_longer(
    cols = -variable,
    names_to = "cluster",
    values_to = "p_value"
  )%>%
  mutate(sig_flag = ifelse(p_value < 0.05, "x", ""),
        p_plot = -log10(p_value))%>%
  merge(.,var_label_df,by="variable",all.x=T)
#AHI5
  ahi5_heatmap_data <- ahi5_comparison$ttest_supervised_raw %>%
  select(variable, cluster, p_value) %>%
  pivot_wider(names_from = cluster, values_from = p_value) %>%
  arrange(variable)
ahi5_heatmap_long <- ahi5_heatmap_data %>%
  pivot_longer(
    cols = -variable,
    names_to = "cluster",
    values_to = "p_value"
  )%>%
  mutate(sig_flag = ifelse(p_value < 0.05, "x", ""),
         p_plot = -log10(p_value))%>%
  merge(.,var_label_df,by="variable",all.x=T)
# AHI15
  ahi15_heatmap_data <- ahi15_comparison$ttest_supervised_raw %>%
  select(variable, cluster, p_value) %>%
  pivot_wider(names_from = cluster, values_from = p_value) %>%
  arrange(variable)
ahi15_heatmap_long <- ahi15_heatmap_data %>%
  pivot_longer(
    cols = -variable,
    names_to = "cluster",
    values_to = "p_value"
  )%>%
  mutate(sig_flag = ifelse(p_value < 0.05, "x", ""),
         p_plot = -log10(p_value))%>%
  merge(.,var_label_df,by="variable",all.x=T)

# 3. Compute a global max for the shared scale across all three
max_neglogp <- max(
  ahi0_heatmap_long$p_plot,
  ahi5_heatmap_long$p_plot,
  ahi15_heatmap_long$p_plot,
  na.rm = TRUE
)
# 4. Define one shared fill scale (reuse in all three plots)
shared_fill_scale <- scale_fill_viridis(
  option   = "A",
  direction = -1,                        # darker = more significant (higher -log10 p)
  limits   = c(0, max_neglogp),        
  oob      = squish,                    # clamp out-of-bounds to ends
  name     = expression("-log"[10]*"(p)")
)
# 5. Plot heatmap
library(viridis)
ahi0_heatmap_plot<-ggplot(ahi0_heatmap_long, aes(x = cluster, y = label, fill = p_plot)) +
  geom_tile(color = "grey90") +
  geom_text(aes(label = sig_flag), color = "black", size =3) +  # <-- flag significant cells
  shared_fill_scale +
  labs(
    x = "Cluster",
    y = "Feature",
    title = "Feature significance by cluster (All)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )
# Ahi5
# Plot heatmap
ahi5_heatmap_plot<-ggplot(ahi5_heatmap_long, aes(x = cluster, y = label, fill = p_plot)) +
  geom_tile(color = "grey90") +
  geom_text(aes(label = sig_flag), color = "black", size = 3) +  # <-- flag significant cells
   shared_fill_scale+
  labs(
    x = "Cluster",
    y = "Feature",
    title = "Feature significance by cluster (Moderate-Severe OSA)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )
# Ahi15
# Plot heatmap
ahi15_heatmap_plot<-ggplot(ahi15_heatmap_long, aes(x = cluster, y = label, fill = p_plot)) +
  geom_tile(color = "grey90") +
  geom_text(aes(label = sig_flag), color = "black", size = 3) +  # <-- flag significant cells
  shared_fill_scale+
  labs(
    x = "Cluster",
    y = "Feature",
    title = "Feature significance by cluster (Severe OSA)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )
# ttest and chi-square test heatmap
library(patchwork)

combined_plot <- (
  ahi0_heatmap_plot +
    ahi5_heatmap_plot +
    ahi15_heatmap_plot
) +
  plot_layout(ncol = 1, guides = "collect") &  
  theme(legend.position = "bottom")            

combined_plot
ggsave("suppl_figure_s8_comparison_heatmap.pdf", plot = combined_plot, width = 9, height = 8, units = "in", dpi = 300)
