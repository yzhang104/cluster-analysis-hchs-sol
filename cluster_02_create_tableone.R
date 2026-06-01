# This script creates table 3
library(tidyverse)
library(dplyr)
library(labelled)
library(survey)
library(tableone)
source("sol_metabolomics_functions.R")
# prepare datasets
load("data/hchs_cluster_full_data.RData")
# derive sleep traits
pheno<-pheno%>%
  tidyr::separate(slea2a_2401,c("wdwake_hr","wdwake_mn"),":",remove = FALSE)%>%
  tidyr::separate(slea1a_2401,c("wdbed_hr","wdbed_mn"),":",remove = FALSE)%>%
  tidyr::separate(slea2c_2401,c("wewake_hr","wewake_mn"),":",remove = FALSE)%>%
  tidyr::separate(slea1c_2401,c("webed_hr","webed_mn"),":",remove = FALSE)%>%
  dplyr::mutate(wdwake_time=as.numeric(wdwake_hr)+as.numeric(wdwake_mn)/60, # convert character timet to numeric time (in hr)
                wdbed_time=as.numeric(wdbed_hr)+as.numeric(wdbed_mn)/60,    # convert character timet to numeric time (in hr)
                wewake_time=as.numeric(wewake_hr)+as.numeric(wewake_mn)/60, # convert character timet to numeric time (in hr)
                webed_time=as.numeric(webed_hr)+as.numeric(webed_mn)/60,    # convert character timet to numeric time (in hr)
                wddur=ifelse(is.na(wdbed_time)|is.na(wdwake_time),NA,ifelse(wdbed_time>wdwake_time,wdwake_time+24-wdbed_time,wdwake_time-wdbed_time)), # if wake time>bed time then add 24
                wedur=ifelse(is.na(webed_time)|is.na(wewake_time),NA,ifelse(webed_time>wewake_time,wewake_time+24-webed_time,wewake_time-webed_time)), # if wake time>bed time then add 24
                wdmid=ifelse(is.na(wdwake_time)|is.na(wddur),NA,ifelse(wdbed_time+0.5*wddur>24,wdbed_time+0.5*wddur-24,wdbed_time+0.5*wddur)),
                wemid=ifelse(is.na(wewake_time)|is.na(wedur),NA,ifelse(webed_time+0.5*wedur>24,webed_time+0.5*wedur-24,webed_time+0.5*wedur)),
                we_minus_wd=ifelse(is.na(wdbed_time)|is.na(wdwake_time)|is.na(webed_time)|is.na(wewake_time),NA,ifelse(wemid-wdmid<(-12),wemid-wdmid+24,ifelse(wemid-wdmid>12,wemid-wdmid-24,wemid-wdmid))),
                baseline_htn=factor(ifelse(!is.na(hypertension),ifelse(hypertension=="Yes",1,0),NA)),
                baseline_dm=factor(ifelse(!is.na(diabetes3_indicator),ifelse(diabetes3_indicator=="Yes",1,0),NA)),
                incident_cvd=incident_cvd_v1v2,
                incident_dm=factor(incident_dm_v1v2),
                incident_htn=factor(htn_new),
                slp_short_wd=ifelse(!is.na(wddur),ifelse(wddur<=6,1,0),NA),
                # slp_short_wd=ifelse(!is.na(wddur),ifelse(wddur<=5,1,0),NA),
                slp_long_wd=ifelse(!is.na(wddur),ifelse(wddur==9,1,0),NA),
                short_sleep_wd=factor(slp_short_wd,levels=c(0,1),labels=c("No","Yes")),
                long_sleep_wd=factor(slp_long_wd,levels=c(0,1),labels=c("No","Yes"))
  )

# build sleep trait list (based on the atlas paper)
time_var<-c("wddur","wedur","slpdur","we_minus_wd")
disturb_var<-c("whiirs","ess")
ah_var<-c("slpa36","slpa54","slpa39","slpa42","slpa91","slpa92","slpa97","per90_status")
endo_var<-c("event_length_sec")
# endo_var<-c("event_length_sec","hypoxicburden_harmonized")
hr_var<-c("slpa111","slpa112","slpa113","slpa114")
sleep_var<-c(time_var,disturb_var,ah_var,endo_var,hr_var)
covar<-c("age","gender","bmi")
non_feature_var<-c("center","background","alcohol_use", "cigarette_use", "gpaq_total_met","ahei2010" ,"osa_status" ,"restless" ,
                   "pill", "backtosleep", "earlywake", "freqwake","fallasleep", "snore", "essgt10","short_sleep_wd","long_sleep_wd","copd_ever" ,"asthma_curr" ,"baseline_dm" ,
                   "baseline_htn" ,"incident_dm" ,"incident_htn", "med_antidepress" ,"med_antihypert" ,"med_antidiab" ) # comprehensive list
non_feature_cat_var<-c("center","background","alcohol_use", "cigarette_use", "osa_status" ,"copd_ever" ,"asthma_curr" ,"baseline_dm" ,"baseline_htn" ,"incident_dm" ,
                       "incident_htn" ,"restless" ,"pill", "backtosleep", "earlywake", "freqwake", "fallasleep","short_sleep_wd","long_sleep_wd", "snore", "essgt10", "med_antidepress" ,
                       "med_antihypert" ,"med_antidiab" )
# subset phenotype data for only sleep traits and covariates
pheno_sleep_all <- readRDS("data/pheno_sleep_trait_imputed_cart.rds")

# merge original pheno dataset (excluding clustering features) and imputed phenotype data
pheno_imp<-merge(pheno[,c("id","psu_id","strat","weight","gender","per90_status",non_feature_var)],pheno_sleep_all,by="id",all.x=T)

# Variable label
tbl_list<-list(
  age="Age",
  gender="Gender",
  center="Study center",
  background="Latino background",
  cigarette_use="Smoking status",
  alcohol_use="Alcohol drinking status",
  osa_status="OSA status",
  per90="Hypoxia Status(>=5% sleep <90% saturation)",
  per90_status="Hypoxia Status(>=5% sleep <90% saturation)",
  baseline_dm="Baseline Diabetes status (ADA)",
  baseline_htn="Baseline Hypertension status",
  # HIGH_TOTAL_CHOL="Hypercholesterolemia status",
  # laba70="Fasting glucose",
  # insulin_fast="Fasting insulin",
  # laba69="LDL",
  # laba66 ="Total cholesterol",
  # laba68="HDL",
  # laba69="LDL",
  # laba67="Triglycerides",
  # sbpa5="Systolic Blood Pressure",
  # sbpa6="Diastolic Blood Pressure",
  med_antihypert="Current use of antihypertensives",
  # med_lld="Current use of antihyperlipidemics(LLD)",
  gpaq_total_met="Physical activity (MET-min/day)",
  ahei2010="The Alternate Healthy Eating Index (2010)",
  ess="Epworth Sleepiness Scale (ESS) total score",
  whiirs="Womens's Health Initiative Insomnia Rating Scale (WHIIRS) total score",
  fallasleep="Trouble falling asleep (3 or more times a week)",
  freqwake="Wake up several times at night (3 or more times a week)",
  earlywake="Wake up earlier than you plan (3 or more times a week)",
  backtosleep="Trouble getting back to sleep (3 or more times a week)",
  pill="Take sleeping pills",
  restless="Typical night???s sleep in past 4 weeks(restless or very restless)",
  snore="Self-reported snoring (6-7 nights a week)",
  wddur="Sleep Duration: Work/School Days (in hours)",
  wedur="Sleep Duration: Non-Work/School Days (in hours)",
  we_minus_wd="Social jetlag (mid point at weekends - weekdays hours)",
  essgt10="ESS>10",
  # slp_short_wd="Short sleep on weekdays (<=5hrs)",
  # slp_long_wd="Long sleep on weekdays (=9hrs)",
  # short_sleep_wd="Short sleep on weekdays (<=5hrs)",
  short_sleep_wd="Short sleep on weekdays (<=6hrs)",
  long_sleep_wd="Long sleep on weekdays (=9hrs)",
  slpdur="Sleep duration",
  # osa_ess="OSA syndrome (OSA+ESS10)",
  slpa36="Respiratory Event Index (all desat)",
  slpa54="Respiratory Event Index (3% desat)",
  # slpa36gt5="Respiratory Event Index (all desat)>=5",
  # slpa36gt15="Respiratory Event Index (all desat)>=15",
  # slpa54gt5="Respiratory Event Index (3% desat)>=5",
  # slpa54gt15="Respiratory Event Index (3% desat)>=15",
  slpa39="Total count of respiratory events",
  slpa42="Total length of respiratory events",
  slpa91="Min SpO2",
  slpa92="Average SpO2",
  slpa97="Percentage sleep time SpO2<90%",
  slpa111="Min heart rate during sleep",
  slpa112="Max heart rate during sleep",
  slpa113="Average heart rate during sleep",
  slpa114="Standard deviation of heart rate during sleep",
  event_length_sec="Average respiratory event length",
  hypoxicburden_harmonized="Hypoxic Burden",
  we_minus_wd="Social jetlag",
  med_antihypert="Current use of any antihypertensives ",
  # med_current_hrt="Current use of any hormone replacement therapy",
  # med_antianginal="Current use of antianginals",
  # med_antiasthmatics="Current use of antiasthmatics",
  # med_antiarrhythmics="Current use of antiarrhythmics",
  # med_anticoag="Current use of anticoagulants",
  med_antidiab="Current use of antidiabetics",
  # med_aspirin="Current use of aspirin-containing analgesics",
  # med_bb_ophthalmic="Current use of ophthalmic beta blockers",
  # med_cardiacglycosides="Current use of cardiac glycosides",
  # med_chemo="Current use of chemotherapy",
  # med_nsaid="Current use of NSAIDS",
  # med_oi_steroid="Current use of oral or inhalable glucocorticosteroids",
  # med_antianxi="Current use of antianxiety agents",
  med_antidepress="Current use of antidepressants"
)

labelled::var_label(pheno_imp)<-tbl_list

# study design that include all obs
survey.design.total<-svydesign(id=~psu_id, strata=~strat,weights=~weight,data=pheno_imp)
# AHI0
# clustering features
tblone_weighted_ahi0_feature<- print(svyCreateTableOne(vars = c(covar,sleep_var), strata = "gender", 
                                                       data = subset(survey.design.total,id%in%pheno_sleep_all[,"id"])),
                                     missing=TRUE, varLabels = TRUE,digits = 3,pDigits=3)
tblone_nonweighted_ahi0_feature<- print(CreateTableOne(vars = c(covar,sleep_var), strata = "gender",
                                                       data = pheno_imp[which(pheno_imp[,"id"]%in%pheno_sleep_all$id),]), 
                                        missing=TRUE, varLabels = TRUE,digits = 3,pDigits=3)
tblone_label_feature<- print(CreateTableOne(vars = c(covar,sleep_var), strata = "gender",
                                            data = pheno_imp), 
                             missing=TRUE, varLabels = TRUE,digits = 3,pDigits=3)
tblone_label_all_feature<- print(CreateTableOne(vars = c(covar,non_feature_var), strata = "gender",
                                                data = pheno_imp), 
                                 missing=TRUE, varLabels = TRUE,digits = 3,pDigits=3)
write.csv(tblone_weighted_ahi0_feature, file = "output/cluster/tableone/table1_ahi0_feature_weighted.csv",row.names = T)
write.csv(tblone_nonweighted_ahi0_feature, file = "output/cluster/tableone/table1_ahi0_feature_nonweighted.csv",row.names = T)
write.csv(tblone_label_feature, file = "output/cluster/tableone/table1_ahi0_feature_label.csv",row.names = T)
write.csv(tblone_label_all_feature, file = "output/cluster/tableone/table1_ahi0_all_feature_label.csv",row.names = T)

merge_table1_label(tbl_nonweight=tblone_nonweighted_ahi0_feature,tbl_weight=tblone_weighted_ahi0_feature,tbl_label=tblone_label_feature,out_path="output/cluster/tableone/table1_ahi0_feature_merged.csv")  
