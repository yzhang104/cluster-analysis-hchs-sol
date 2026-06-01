# run the clustering workflows on null-data (correlations among features removed by permutation)
library(tidyverse)
library(cluster)
library(dplyr)
library(cluster)       # Silhouette, PCA
library(factoextra)    # Gap statistic, visualization
library(mclust)         # Latent Class Analysis
library(glmnet)        # LASSO
library(ggplot2)
library(stats)     # For kmeans and hclust
library(rpart)     # For decision tree
library(magrittr)
library(caret)
library(clusterSim)

distance_method="euclidean"

######################
source("cluster_functions.R")
#read in param input
param_grid<-read.csv("data/permutation_param_grid.csv",stringsAsFactors = F,header = T)
# read in performance metrics from the observed data clustering
combined_metrics_all_permutations<-read.csv("output/cluster/combined_metrics_all_permutations.csv")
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
                we_minus_wd=ifelse(is.na(wdbed_time)|is.na(wdwake_time)|is.na(webed_time)|is.na(wewake_time),NA,ifelse(wemid-wdmid<(-12),wemid-wdmid+24,ifelse(wemid-wdmid>12,wemid-wdmid-24,wemid-wdmid)))
  )


# build sleep trait list (based on the atlas paper)
time_var<-c("wddur","wedur","slpdur","we_minus_wd")
disturb_var<-c("whiirs","ess")
ah_var<-c("slpa36","slpa54","slpa39","slpa42","slpa91","slpa92","slpa97","per90")
endo_var<-c("event_length_sec")
# endo_var<-c("event_length_sec","hypoxicburden_harmonized")
hr_var<-c("slpa111","slpa112","slpa113","slpa114")
sleep_var<-c(time_var,disturb_var,ah_var,endo_var,hr_var)
covar<-c("age","sex_female","bmi")

# subset phenotype data for only sleep traits and covariates
pheno_sleep_all<-pheno[,c("id",covar,sleep_var)]
# drop obs if all psg data is missing
pheno_sleep_all<- pheno_sleep_all[rowSums(is.na(pheno_sleep_all[, ah_var])) != length(ah_var), ]

if (is.null(load_dataset_by_path(output_path))){
  # complete case analysis
  pheno_sleep<-pheno_sleep_all[complete.cases(pheno_sleep_all),]
  all_complete_ids <- unique(pheno_sleep_all[complete.cases(pheno_sleep_all), "id"])
  set.seed(123)
  complete_train_ids <- sample(all_complete_ids, size = floor(0.8 * length(all_complete_ids)))
  train_ids<-complete_train_ids
} else {
  pheno_sleep <- load_dataset_by_path(output_path)
  # Build the training data split id list
  # Random split (80%) in complete dataset while all of the complete case dataset training split id 
  # are included in the imputed dataset training split plus additional ids to satisfy the total number of obs
  # 1. Get unique IDs from the complete-case dataset
  all_complete_ids <- unique(pheno_sleep_all[complete.cases(pheno_sleep_all), "id"])
  # 2. Get unique IDs from the imputed dataset 
  all_imp_ids <- unique(pheno_sleep[, "id"])
  # 3. Sample 80% of complete-case IDs
  set.seed(123)
  complete_train_ids <- sample(all_complete_ids, size = floor(0.8 * length(all_complete_ids)))
  # 4. Ensure the sampled B IDs include all of complete_train_ids
  # Determine how many more IDs you need to sample from B
  n_b <- floor(0.8 * length(all_imp_ids))
  remaining_needed <- n_b - length(complete_train_ids)
  # Get candidate ids that are not already in complete_train_ids
  eligible_additional_ids <- setdiff(all_imp_ids, complete_train_ids)
  # Sample the remaining IDs
  set.seed(123)
  additional_train_ids <- sample(eligible_additional_ids, size = remaining_needed)
  # Combine to form final B training set
  train_ids <- c(complete_train_ids, additional_train_ids)
}
##################
# Combined processing
for (p in c(1:nrow(param_grid))){

  if (ahi_cutoff==0){
  # create a null model by permutating all features except REI3(SLPA54)
  full_data <- cbind(pheno_sleep[,c("id","slpa54")],generate_null(data = pheno_sleep, feature_vars = colnames(pheno_sleep)[!colnames(pheno_sleep)%in%c("id","slpa54")],seed=repeat_num))
  colnames(full_data)[1]<-"id"
} else {
  # create a null model by permutating all features except REI3(SLPA54) and then subsetting by ahi_cutoff value
  full_data <- cbind(pheno_sleep[,c("id","slpa54")],generate_null(data = pheno_sleep, feature_vars = colnames(pheno_sleep)[!colnames(pheno_sleep)%in%c("id","slpa54")],seed=repeat_num))
  colnames(full_data)[1]<-"id"
  full_data<-full_data[which(full_data$slpa54>=ahi_cutoff),]
} 
  
set.seed(123)
train_data <-  full_data[full_data$id%in%train_ids, ]
test_data <-full_data[!full_data$id%in%train_ids, ]

# normalize training and testing datasets (done separately while using the training dataset mean and std in scaling test dataset)
normalized <- normalize_train_test(train_data, test_data)
train_data <- normalized$train
test_data  <- normalized$test

# Preprocess training data
# 
preprocessed_train <- select_features(data=train_data,method=param_grid$descriptor[p], ahi_var="slpa54",id_col="id",threshold_perc=0.5,
                                      threshold_lasso_coef=0.01,threshold_collinearity=0.6)
if (param_grid$var_selection[p]=="lasso"){
  if (length(preprocessed_train$selected)<2){
    preprocessed_train$data<-train_data # if LASSO doesn't pick any features or only pick one feature, use the original dataset (without any feature reduction)
  } else {
    preprocessed_train$data<-train_data[,c("id",preprocessed_train$selected)]
  }
} else {
  preprocessed_train$data<-preprocessed_train$selected
}

# Find optimal K (load the optimal K from observed dataset, and match the dataset, model, method, population)
ahi_val<-paste0("ahi",ahi_cutoff)
k_optimal<-combined_metrics_all_permutations[which(combined_metrics_all_permutations$population==ahi_val&combined_metrics_all_permutations$dataset=="train_data"&combined_metrics_all_permutations$method==imp_method&combined_metrics_all_permutations$model==param_grid[p,"model"]),"cluster_number"]
# k_optimal_output <- estimate_k(preprocessed_train$data[,!colnames(preprocessed_train$data)%in%c("id")], param_grid$cluster_method[p])

 # save the output
saveRDS(k_optimal_output,file=paste0(output_path,"optimal_k/",param_grid[p,"model"],".rds"))
# Construct the directory and file path
output_dir <- file.path(output_path, "optimal_k")
output_file <- file.path(output_dir, paste0(param_grid[p, "model"], ".rds"))

# Create the folder if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Save the RDS file
# saveRDS(k_optimal_output, file = output_file)

# Train clustering

if (param_grid$cluster_method[p]=="hc") {
  train_cluster<-run_clustering_defensive(data=preprocessed_train$data,id_col="id", method=param_grid$cluster_method[p],optimal_k= k_optimal)
  train_model<-list(cluster=train_cluster)
} else {
  train_model <- run_clustering_defensive(data=preprocessed_train$data,id_col="id", method=param_grid$cluster_method[p],optimal_k= k_optimal)
  
}

# Check if clustering failed (returned NULL)
if (is.null(train_model)) {
  metric_names <- c("Silhouette", "Davies_Bouldin", "Calinski_Harabasz", "AIC", "BIC", "Entropy", "cluster_number")
  na_vector <- rep(NA, length(metric_names))
  
  combined_metrics <- data.frame(
    metric = metric_names,
    train_data = na_vector,
    test_unsupervised = na_vector,
    test_supervised = na_vector
  ) %>% dplyr::mutate(model = param_grid[p, "model"])
  
  cat("Skipping all steps for replicate:", repl, "workflow:", param_grid[p, "model"], "- Clustering failed after", max_attempts, "attempts.\n")
  
  # Jump to the end of the inner loop to save the NA results and skip projection
  next 
}  
# save the training model
# saveRDS(train_model,
#           file=paste0(output_path,"train_model/",param_grid[p,"model"],".rds"))
# Construct the directory and file path
output_dir <- file.path(output_path, "train_model")
output_file <- file.path(output_dir, paste0(param_grid[p, "model"], ".rds"))

# Create the folder if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Save the RDS file
# saveRDS(train_model, file = output_file)

if (param_grid$cluster_method[p]=="lpa"){
  train_data_cluster<-cbind(preprocessed_train$data,train_model$classification)
} else {
  train_data_cluster<-cbind(preprocessed_train$data,train_model$cluster)
}
colnames(train_data_cluster)[length(colnames(train_data_cluster))]<-"cluster"


train_eval_output<-assess_clusters(data=preprocessed_train$data[,!colnames(preprocessed_train$data)%in%c("id")],
                                   clusters=train_data_cluster$cluster,model = train_model, distance_matrix = NULL)

# Test set projection
if (param_grid$var_selection[p]=="pca"){
  test_processed<-preprocess_pca_test(data=test_data,
                                      pca_result=preprocessed_train$pca_model, 
                                      scale_data = TRUE,
                                      train_means=preprocessed_train$pca_model$center,
                                      train_std=preprocessed_train$pca_model$scale)
  test_processed<-cbind(test_data[,c("id")],test_processed[,1:preprocessed_train$n_components])
  colnames(test_processed)[1]<-"id"
} else {
  test_processed<-test_data[,colnames(preprocessed_train$data)]
}

# Project the clusters in the test dataset using unsupervised method (same method as the original clustering method)
test_clusters_unsupervised <- project_clusters(model=train_model, 
                                               test_data=test_processed[,!colnames(test_processed)%in%c("id")], 
                                               method=param_grid$cluster_method[p], 
                                               training_data = preprocessed_train$data[,!colnames(preprocessed_train$data)%in%c("id")])%>%
  dplyr::bind_cols(test_processed,.)

test_clusters_supervised<-tree_predict_clusters(train_data=train_data_cluster[,!colnames(train_data_cluster)%in%c("id")], test_data=test_processed[,!colnames(test_processed)%in%c("id")],
                                                cluster_col="cluster",pred_col = "predicted_cluster",return_model = FALSE)
test_clusters_supervised<-cbind(test_processed$id,test_clusters_supervised)
colnames(test_clusters_supervised)[1]<-"id"

# Metric calculation for the testing dataset

test_eval_output_unsupervised<-assess_clusters(data=test_clusters_unsupervised[,!colnames(test_clusters_unsupervised)%in%c("id","distance","cluster")],
                                               clusters=test_clusters_unsupervised$cluster,model = NULL,
                                               distance_matrix = NULL)
test_eval_output_supervised<-assess_clusters(data=test_clusters_supervised[,!colnames(test_clusters_supervised)%in%c("id","predicted_cluster")],
                                             clusters=as.integer(test_clusters_supervised$predicted_cluster),model = NULL, distance_matrix = NULL)


#combine the metrics from trainig, testing datasets
combined_metrics<-data.frame(train_data=unlist(train_eval_output),test_unsupervised=unlist(test_eval_output_unsupervised),test_supervised=unlist(test_eval_output_supervised))%>%
  tibble::rownames_to_column(., "metric")%>%
  dplyr::mutate(model=param_grid[p,"model"])
combined_metrics[(nrow(combined_metrics)+1),]<-c("cluster_number",
                                                 max(length(unique(train_model$classification)),length(unique(train_model$cluster))), # kmeans and lpa output "classification", hc outputs "cluster" in the train_model
                                                 length(unique(test_clusters_unsupervised$cluster)),
                                                 length(unique(as.integer(test_clusters_supervised$predicted_cluster))),
                                                 max(length(unique(train_model$classification)),length(unique(train_model$cluster))))
if (param_grid$cluster_method[p]=="lpa"){
  # write.csv(cbind(preprocessed_train$data[,1,drop=F],train_model$classification),
  #           file=paste0(output_path,"train_cluster/",param_grid[p,"model"],".csv"),row.names=F)
  # Construct directory and file path
  output_dir <- file.path(output_path, "train_cluster")
  output_file <- file.path(output_dir, paste0(param_grid[p, "model"], ".csv"))
  
  # Create the folder if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Export the CSV
  write.csv(
    cbind(preprocessed_train$data[, 1, drop = FALSE], train_model$classification),
    file = output_file,
    row.names = FALSE
  )
}else {
 # write.csv(cbind(preprocessed_train$data[,1,drop=F],train_model$cluster),
 #          file=paste0(output_path,"train_cluster/",param_grid[p,"model"],".csv"),row.names=F)
  # Construct directory and file path
  output_dir <- file.path(output_path, "train_cluster")
  output_file <- file.path(output_dir, paste0(param_grid[p, "model"], ".csv"))
  
  # Create the folder if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Export the CSV
  write.csv(
    cbind(preprocessed_train$data[, 1, drop = FALSE], train_model$cluster),
    file = output_file,
    row.names = FALSE
  )  
}


#save the metric output
# write.csv(combined_metrics,
#           file=paste0(output_path,"metrics/",param_grid[p,"model"],".csv"),row.names=F)
# Construct directory and file path
output_dir <- file.path(output_path, "metrics")
output_file <- file.path(output_dir, paste0(param_grid[p, "model"], ".csv"))

# Create the folder if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Export the CSV
write.csv(combined_metrics, file = output_file, row.names = FALSE)
#save cluster assignment
# write.csv(merge(test_clusters_unsupervised[,c("id","cluster")],test_clusters_supervised[,c("id","predicted_cluster")],by="id"),
#           file=paste0(output_path,"test_cluster/",param_grid[p,"model"],".csv"),row.names=F)
# Construct directory and file path
output_dir <- file.path(output_path, "test_cluster")
output_file <- file.path(output_dir, paste0(param_grid[p, "model"], ".csv"))

# Create the folder if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Merge the data
merged_test_clusters <- merge(
  test_clusters_unsupervised[, c("id", "cluster")],
  test_clusters_supervised[, c("id", "predicted_cluster")],
  by = "id"
)

# Export the CSV
write.csv(merged_test_clusters, file = output_file, row.names = FALSE)

}
