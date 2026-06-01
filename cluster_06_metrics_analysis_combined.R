##############################
# This script creates: figure4, figure5, figure6, supplemental figure s1, supplemental table s5.

library(dplyr)
library(readr)
library(purrr)
library(stringr)
library(patchwork)
library(ggplot2)
library(tidyr)
source("cluster_functions.R")
# combine all populations
#read in param input
param_grid<-read.csv("data/permutation_param_grid.csv",stringsAsFactors = F,header = T)
param_grid<-param_grid%>%
  dplyr::mutate(variable_selection=ifelse(k_validation=="no",var_selection,paste0(var_selection,"_cv")))
# parameter grid
input_grid <- expand.grid(
  missing_value_ind = c("imp_cart","complete_case", "imp_rf"),
  ahi_cutoff=c(0,5,15)
  # distance_method=c("euclidean","spearman")
)%>%
  dplyr::mutate(output_path=paste0("output/cluster/",missing_value_ind,"/permutations_",ahi_cutoff,"/metrics"))%>%
  dplyr::mutate(train_path=paste0("output/cluster/",missing_value_ind,"/permutations_",ahi_cutoff,"/train_cluster"))%>%
  dplyr::mutate(test_path=paste0("output/cluster/",missing_value_ind,"/permutations_",ahi_cutoff,"/test_cluster"))%>%
  dplyr::mutate(parent_path=paste0("output/cluster/",missing_value_ind,"/permutations_",ahi_cutoff,"/"))%>%
  dplyr::arrange(desc(ahi_cutoff))
# Read and bind all data
all_metrics <- map_dfr(input_grid$output_path, read_and_annotate)
all_metrics<-all_metrics[,-1] # drop the first column
write.csv(all_metrics, file="output/cluster/combined_metrics_all_permutations.csv",row.names = F)


all_metrics<-read.csv(file="output/cluster/combined_metrics_all_permutations.csv")
# calculate normalized entropy
all_metrics$Norm_Entropy<-ifelse(all_metrics$cluster_number > 1, all_metrics$Entropy/log(all_metrics$cluster_number),all_metrics$Entropy)

#########################
# Combine all metrics for the null model (repeat 50 times)
# parameter grid for null model
input_grid_null_repeat <- expand.grid(
  missing_value_ind = c("imp_cart","complete_case", "imp_rf"),
  ahi_cutoff=c(0,5,15),
  repeat_num=c(1:50)
  # distance_method=c("euclidean","spearman")
)%>%
  dplyr::mutate(output_path=paste0("output/cluster/null/",repeat_num,"/",missing_value_ind,"/permutations_",ahi_cutoff,"/"))%>%
  dplyr::mutate(train_path=paste0("output/cluster/null/",repeat_num,"/",missing_value_ind,"/permutations_",ahi_cutoff,"/train_cluster"))%>%
  dplyr::mutate(test_path=paste0("output/cluster/null/",repeat_num,"/",missing_value_ind,"/permutations_",ahi_cutoff,"/test_cluster"))%>%
  dplyr::mutate(parent_path=paste0("output/cluster/null/",repeat_num,"/",missing_value_ind,"/permutations_",ahi_cutoff,"/"))%>%
  dplyr::arrange(desc(ahi_cutoff))
all_null_repeat_metrics <- map_dfr(input_grid_null_repeat$output_path, read_and_annotate_repeat)
all_null_repeat_metrics<-all_null_repeat_metrics[,-1] # drop the first column
write.csv(all_null_repeat_metrics, file="output/cluster/null/combined_metrics_all_permutations_repeat.csv",row.names = F)

all_null_repeat_metrics<-read.csv(file="output/cluster/null/combined_metrics_all_permutations_repeat.csv")
all_null_repeat_metrics$Norm_Entropy<-ifelse(all_null_repeat_metrics$cluster_number > 1, all_null_repeat_metrics$Entropy/log(all_null_repeat_metrics$cluster_number),all_null_repeat_metrics$Entropy)
#############
# Test if the clustering results from the observed and the null are the same
# combine observed and null restuls together
all_metrics$repeat_num=1
metrics_append<-rbind(all_metrics,all_null_repeat_metrics)
metrics<-c("Silhouette","Davies_Bouldin","Calinski_Harabasz", "Norm_Entropy") 

# Metrics where LOWER is better. Everything else is treated as HIGHER is better.
lower_better <- c("Davies_Bouldin", "Norm_Entropy") # use normalized shannon's entropy

# Default grouping keys that define a "workflow/context"
group_key <- c("dataset", "model", "cluster_number", "method", "population")

# compare the observed versus null for each workflow per controlled comparison group
results_by_metric <- test_against_null(df=metrics_append,metrics=metrics,keys=group_key, ridge_sd=1e-6)
# only keep the imp_cart for simplicity
# FDR correction is done based only the imp_cart, for each of the 6 metrics separately
results_by_metric_cart <- test_against_null(df=metrics_append[which(metrics_append$method=="imp_cart"),],metrics=metrics,keys=group_key, ridge_sd=1e-6)

# 1) Percentile ranks per (dataset, population, metric)
# Ignore cluster_number
# Higher pr = better
ranked <- results_by_metric_cart %>%
  filter(!is.na(z_like)) %>%
  group_by(dataset, population,  metric) %>% # not including k in calculating percentile all workflows are grouped together
    mutate(
    n_workflows = sum(!is.na(z_like)),              
    r  = rank(-z_like, ties.method = "average"),    
    pr = 1 - (r - 0.5) / n_workflows                # percentile rank in (0,1]; ~1 = best
  ) %>%
  ungroup()

# QC: stratum size check
ranked %>%
  count(dataset, population, metric, name = "n_workflows") %>%
  arrange(n_workflows) %>%
  head()


# Composite across metrics (still in percentile units)
ranks_composite <- ranked %>%
  group_by(dataset, population, model) %>%
  summarize(
    composite_mean_pr   = mean(pr, na.rm = TRUE),
    composite_median_pr = median(pr, na.rm = TRUE),
    metrics_covered     = n_distinct(metric[!is.na(pr)]),
    .groups = "drop"
  ) %>%
  group_by(dataset, population) %>%
  arrange(desc(composite_mean_pr), .by_group = TRUE) %>%
  mutate(final_rank = row_number()) %>%
  ungroup() %>%
  merge(., param_grid[,c("cluster_method","variable_selection","model")],all.x=T)

# Presence from the UNFILTERED results table 
rc_map_full <- results_by_metric_cart %>%
  dplyr::left_join(param_grid %>% dplyr::select(model, variable_selection, cluster_method),
                   by = "model")

presence <- rc_map_full %>%
  dplyr::group_by(dataset, population, variable_selection, cluster_method) %>%
  dplyr::summarize(
    any_row = dplyr::n() > 0,                 
    any_z   = any(!is.na(z_like)),            
    .groups = "drop"
  )

obs_grid <- ranks_composite %>%
  dplyr::group_by(dataset, population, variable_selection, cluster_method) %>%
  dplyr::summarize(
    composite_mean_pr = mean(composite_mean_pr, na.rm = TRUE),
    any_score         = any(is.finite(composite_mean_pr)),
    .groups = "drop"
  )

# Valid combos from the param_grid 
valid_combos <- param_grid %>%
  dplyr::distinct(variable_selection, cluster_method)

# Scenario = (dataset C population) C valid combos
scenario_levels <- ranks_composite %>%
  dplyr::distinct(dataset, population) %>%
  dplyr::mutate(population = factor(population, levels = c("ahi0","ahi5","ahi15")))

expected_grid <- tidyr::crossing(scenario_levels, valid_combos)

# Join expected grid with presence + observed to tag statuses
full_grid <- expected_grid %>%
  dplyr::left_join(presence,
                   by = c("dataset","population","variable_selection","cluster_method")) %>%
  dplyr::left_join(obs_grid,
                   by = c("dataset","population","variable_selection","cluster_method")) %>%
  dplyr::mutate(
    any_row   = tidyr::replace_na(any_row, FALSE),
    any_z     = tidyr::replace_na(any_z,   FALSE),
    missing_status = dplyr::case_when(
      any_row & is.finite(composite_mean_pr) ~ "observed",
      any_row & !is.finite(composite_mean_pr) ~ "unexpected_missing",
      !any_row ~ "expected_missing",
      TRUE ~ "expected_missing"
    )
  )

# Final plotting frame: expected grid + outside runs (unchanged from your plotting downstream)
plot_df <- full_grid %>%
  dplyr::group_by(variable_selection) %>%
  dplyr::mutate(var_mean = mean(composite_mean_pr, na.rm = TRUE)) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(cluster_method) %>%
  dplyr::mutate(method_mean = mean(composite_mean_pr, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    # make sure join keys are characters, not factors yet
    across(c(dataset, population, variable_selection, cluster_method), as.character),
    population = factor(
      population,
      levels = c("ahi0", "ahi5", "ahi15"),
      labels = c("Full\nPopulation", "Moderate-Severe\nOSA", "Severe\nOSA")
    ),
    variable_selection = forcats::fct_reorder(variable_selection, var_mean),
    cluster_method     = forcats::fct_reorder(cluster_method, method_mean),
    dataset = factor(
      dataset,
      levels = c("train_data", "test_unsupervised", "test_supervised"),
      labels = c("Train", "Test (Structure)", "Test (Tree)")
    ),
    missing_status = factor(
      missing_status,
      levels = c("observed", "unexpected_missing", "expected_missing", "outside_param_grid")
    )
  )
  
write.csv(plot_df,file="output/cluster/composite_percentile_ranks.csv")
# calculate the mean and sd for pca-kmeans
DescTools::Desc(plot_df[which(plot_df$variable_selection=="pca"&plot_df$cluster_method=="kmeans"),"composite_mean_pr"])
# replace "univariate" with regression while preserving the original level order
plot_df_bk<-plot_df
lev <- levels(plot_df$variable_selection)
lev[lev == "univariate"] <- "regression"
levels(plot_df$variable_selection) <- lev

composite_pr_heatmap<-ggplot(plot_df, aes(x = cluster_method, y = variable_selection)) +
  # Base tiles: use fill from performance; NA -> grey for all missing types
  geom_tile(aes(fill = composite_mean_pr),
            color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(
    name      = "Composite PR",
    option    = "C",
    direction = -1,          # darker = better
    limits    = c(0, 1),
    oob       = scales::squish,
    na.value  = "grey90"
  ) +
  # Emphasize unexpected & outside with colored borders
  geom_tile(
    data = subset(plot_df, missing_status %in% c("unexpected_missing","outside_param_grid")),
    aes(x = cluster_method, y = variable_selection,
        color = missing_status),
    fill = NA, linewidth = 0.9, inherit.aes = FALSE
  ) +
  scale_color_manual(
    name   = "Missingness",
    values = c(
      unexpected_missing = "#D55E00",   # red/orange
      outside_param_grid = "#CC79A7"    # magenta
    ),
    guide  = guide_legend(override.aes = list(fill = NA, linewidth = 1))
  ) +
  # Add text labels for composite PR
  geom_text(
    aes(
      label = ifelse(is.finite(composite_mean_pr),
                     sprintf("%.2f", composite_mean_pr),  # round to 2 decimals
                     "")
    ),
    size = 3,
    color = "black"
  )+
  facet_grid(rows = vars(population), cols = vars(dataset),
             scales = "free_y", space = "free_y") +
  labs(
    # title    = "Workflow performance and missingness (darker = better)",
    # subtitle = "Gray = missing; red border = unexpected missing; blank white borders = expected missing per workflow design",
    x = "Clustering method",
    y = "Variable selection"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid  = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text  = element_text(face = "bold"),
    legend.position = "right"
  )
ggsave("figure4_cpr_heatmap.pdf", plot = composite_pr_heatmap, width = 9, height = 10, units = "in", dpi = 300)

####################
# calculate the number of times observed results lie outside the range of null model results
obs_vs_null_range <- results_by_metric_cart %>%
  dplyr::mutate(within_range = observed_mean >= null_min & observed_mean <= null_max) %>%
  group_by(dataset, population, model) %>%
  dplyr::summarize(
    n_within  = sum(within_range, na.rm = TRUE),
    n_outside = sum(!within_range & !is.na(observed_mean), na.rm = TRUE),
    n_total   = sum(!is.na(observed_mean)),
    frac_within = n_within / n_total,
    .groups = "drop"
  ) %>%
  left_join(param_grid %>% dplyr::select(cluster_method, variable_selection, model),
            by = "model") %>%
  dplyr::mutate(
    across(c(dataset, population, variable_selection, cluster_method), as.character),
    dataset = factor(
      dataset,
      levels = c("train_data", "test_unsupervised", "test_supervised"),
      labels = c("Train", "Test (Structure)", "Test (Tree)")
    ),
    population = factor(
      population,
      levels = c("ahi0", "ahi5", "ahi15"),
      labels = c("Full\nPopulation", "Moderate-Severe\nOSA", "Severe\nOSA")
    )
  )
final_df <- obs_vs_null_range %>%
  left_join(
    plot_df_bk %>%
      dplyr::select(dataset, population, variable_selection, cluster_method,
             missing_status, var_mean, method_mean) %>%
      dplyr::mutate(across(c(variable_selection, cluster_method), as.character)),
    by = c("dataset", "population", "variable_selection", "cluster_method")
  ) %>%
  dplyr::mutate(
    variable_selection=factor(variable_selection),
    cluster_method=factor(cluster_method),
    variable_selection = forcats::fct_reorder(variable_selection, var_mean, .na_rm = TRUE),
    cluster_method     = forcats::fct_reorder(cluster_method, method_mean, .na_rm = TRUE),
    perc_outside = ifelse(missing_status == "unexpected_missing", NA, 1 - frac_within)
  )

# replace "univariate" with regression while preserving the original level order
levels(final_df$variable_selection)[levels(final_df$variable_selection) == "univariate"] <- "regression"

perc_outside_heatmap<-ggplot(final_df, aes(x = cluster_method, y = variable_selection)) +
  # Base tiles: use fill from performance; NA -> grey for all missing types
  geom_tile(aes(fill = perc_outside),
            color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(
    name      = "Percentage fall outside of null",
    option    = "C",
    direction = -1,          # darker = better
    limits    = c(0, 1),
    oob       = scales::squish,
    na.value  = "grey90"
  ) +
  # Emphasize unexpected & outside with colored borders
  geom_tile(
    data = subset(plot_df, missing_status %in% c("unexpected_missing","outside_param_grid")),
    aes(x = cluster_method, y = variable_selection,
        color = missing_status),
    fill = NA, linewidth = 0.9, inherit.aes = FALSE
  ) +
  scale_color_manual(
    name   = "Missingness",
    values = c(
      unexpected_missing = "#D55E00",   # red/orange
      outside_param_grid = "#CC79A7"    # magenta
    ),
    guide  = guide_legend(override.aes = list(fill = NA, linewidth = 1))
  ) +
  # Add text labels for composite PR
  geom_text(
    aes(
      label = ifelse(is.finite(perc_outside),
                     sprintf("%.2f", perc_outside),  # round to 2 decimals
                     "")
    ),
    size = 3,
    color = "black"
  )+
  facet_grid(rows = vars(population), cols = vars(dataset),
             scales = "free_y", space = "free_y") +
  labs(
    # title    = "Percentage of metrics outside of null range per workflow (darker = better)",
    # subtitle = "gray: missing; red border = unexpected missing; without borders = expected missing per workflow design",
    x = "Clustering method",
    y = "Variable selection"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid  = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text  = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave("figure5_perc_out_of_range.pdf", plot = perc_outside_heatmap, width = 9, height = 8, units = "in", dpi = 300)

##########
# generate heatmap of the cluster number by workflow
cluster_number_cart <- all_metrics %>%
  dplyr::filter(method=="imp_cart") %>%
  group_by(dataset, population, model)%>%
  dplyr::summarize(
  cluster_number_unique = list(unique(cluster_number))
  )%>%
  left_join(param_grid %>% dplyr::select(cluster_method, variable_selection, model),
            by = "model") %>%
  dplyr::mutate(
    dataset = factor(
      dataset,
      levels = c("train_data", "test_unsupervised", "test_supervised"),
      labels = c("Train", "Test (Structure)", "Test (Tree)")
    ),
    population = factor(
      population,
      levels = c("ahi0", "ahi5", "ahi15"),
      labels = c("Full\nPopulation", "Moderate-Severe\nOSA", "Severe\nOSA")
    )
  )
cluster_number_cart_plot <- cluster_number_cart %>%
  left_join(
    plot_df %>%
      dplyr::select(dataset, population, variable_selection, cluster_method,
                    missing_status, var_mean, method_mean) %>%
      dplyr::mutate(across(c(variable_selection, cluster_method), as.character)),
    by = c("dataset", "population", "variable_selection", "cluster_method")
  ) %>%
  dplyr::mutate(
    variable_selection=factor(variable_selection),
    cluster_method=factor(cluster_method),
    variable_selection = forcats::fct_reorder(variable_selection, var_mean),
    cluster_method     = forcats::fct_reorder(cluster_method, method_mean),
    cluster_number_factor = factor(unlist(cluster_number_unique),sort(unique(unlist(cluster_number_unique)))),
    cluster_number=unlist(cluster_number_unique),
    dataset = factor(dataset,
                        levels = c("Train", "Test (Structure)", "Test (Tree)"))
  )

# generate heatmap for the cluster number
ggplot(cluster_number_cart_plot, aes(x = cluster_method, y = variable_selection)) +
  geom_tile(aes(fill = cluster_number_factor), color = "white") +
  geom_text(aes(label = cluster_number_factor), color = "white", size = 4) + # Add cluster numbers as text
  facet_grid(rows = vars(population), cols = vars(dataset),
             scales = "free_y", space = "free_y")+
  scale_fill_viridis_d(option = "C", name = "Clusters (count)", na.value = "grey90")  +
  scale_fill_viridis_d(
    option = "C",
    name = "Clusters (count)",
    na.value = "grey90",
    labels = sort(unique(unlist(cluster_number_cart_plot$cluster_number_unique)))
  )+
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "gray90"),
    legend.position = "right"
  ) +
  labs(
    title = "Training Dataset Cluster Numbers by Method Combinations",
    x = "Clustering Method",
    y = "Variable Selection Method with CV Status",
    caption = "Numbers in tiles show actual cluster counts"
  ) 
heatmap_cluster_num_list<-list()
for (i in 1:length(unique(all_metrics$method))) {
  cluster_vis <- merge(all_metrics[all_metrics$method==unique(all_metrics$method)[i],],param_grid[,-1], by="model") %>%
  filter(!is.na(cluster_number)) %>%
  mutate(
    dataset = factor(dataset,
                     levels = c("train_data", "test_unsupervised", "test_supervised"),
                     labels = c("Train", "Test Unsup", "Test Sup")
    ),
    population = factor(population,
                        levels = c("ahi5", "ahi15", "ahi0"),
                        labels = c("Moderate-Severe\nOSA", "Severe\nOSA", "Whole\nPopulation")
    )
  )
  # Prepare data - filter to training dataset and create combination labels
  heatmap_data <- cluster_vis %>%
    filter(dataset == "Train") %>%
    mutate(
      method_combo = paste0(var_selection, " (", ifelse(k_validation == "yes", "CV", "No CV"), ")")
    ) %>%
    distinct(population, cluster_method, method_combo, cluster_number)
  
  # Create heatmap
  heatmap_cluster_num<-ggplot(heatmap_data, aes(x = cluster_method, y = reorder(method_combo, desc(method_combo)))) +
    geom_tile(aes(fill = cluster_number), color = "white") +
    geom_text(aes(label = cluster_number), color = "white", size = 4) + # Add cluster numbers as text
    facet_grid(. ~ population) + # Horizontal facets for populations
    scale_fill_viridis_c(option = "viridis", name = "Cluster Number", direction = 1) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      axis.text.y = element_text(face = "bold"),
      strip.text = element_text(size = 10, face = "bold"),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "gray90"),
      legend.position = "right"
    ) +
    labs(
      title = "Training Dataset Cluster Numbers by Method Combinations",
      x = "Clustering Method",
      y = "Variable Selection Method with CV Status",
      caption = "Numbers in tiles show actual cluster counts"
    ) +
    coord_equal() # Keep tiles square
  heatmap_cluster_num_list[[i]]<-heatmap_cluster_num
  ggsave(heatmap_cluster_num, file =paste0("output/cluster/",unique(all_metrics$method)[i],"/combined_cluster_number_heatmap.pdf"), width = 14, height = 8, units = "in")
  ggsave(heatmap_cluster_num, file =paste0("output/cluster/",unique(all_metrics$method)[i],"/combined_cluster_number_heatmap.png"), width = 14, height = 8, units = "in")
}
###########################

# combine all heatmaps
cluster_vis_all <- merge(all_metrics,param_grid[,-1], by="model") %>%
  filter(!is.na(cluster_number)) %>%
  mutate(
    dataset = factor(dataset,
                     levels = c("train_data", "test_unsupervised", "test_supervised"),
                     labels = c("Train", "Test Unsup", "Test Sup")
    ),
    population = factor(population,
                        levels = c("ahi5", "ahi15", "ahi0"),
                        labels = c("Moderate-Severe\nOSA", "Severe\nOSA", "Whole\nPopulation")
    ),
    method = factor(method,
                     levels = c("imp_cart", "imp_rf", "complete_case"),
                     labels = c("CART Imputed", "RF Imputed", "Complete Case")
    )
  )
# Prepare data - filter to training dataset and create combination labels
heatmap_data_all <- cluster_vis_all %>%
  filter(dataset == "Train") %>%
  mutate(
    method_combo = paste0(var_selection, " (", ifelse(k_validation == "yes", "CV", "No CV"), ")")
  ) %>%
  distinct(population, method,cluster_method, method_combo, cluster_number)

# Create heatmap
heatmap_cluster_num_all<-ggplot(heatmap_data_all, aes(x = cluster_method, y = reorder(method_combo, desc(method_combo)))) +
  geom_tile(aes(fill = cluster_number), color = "white") +
  geom_text(aes(label = cluster_number), color = "white", size = 4) + # Add cluster numbers as text
  facet_grid(method ~ population) + # Horizontal facets for populations
  scale_fill_viridis_c(option = "viridis", name = "Cluster Number", direction = 1) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "gray90"),
    legend.position = "right"
  ) +
  labs(
    title = "Training Dataset Cluster Numbers by Method Combinations",
    x = "Clustering Method",
    y = "Variable Selection Method with CV Status",
    caption = "Numbers in tiles show actual cluster counts"
  ) +
  coord_equal() # Keep tiles square
ggsave(heatmap_cluster_num_all, file =paste0("output/cluster/suppl_fig_s1_cluster_num.pdf"), width = 9, height = 13, units = "in")
ggsave(heatmap_cluster_num_all, file =paste0("output/cluster/suppl_fig_s1_cluster_num.png"), width = 9, height = 13, units = "in")

####################
# calcualte Rand Index for all permutations for each population and imp dataset
library(mclust)
library(aricode)

all_train_cluster_df<-data.frame(id=NA)
all_test_unsupervised_cluster_df<-data.frame(id=NA)
all_test_supervised_cluster_df<-data.frame(id=NA)
train_all_df_list<-list()
test_all_df_unsupervised_list<-list()
test_all_df_supervised_list<-list()
for (i in 1:nrow(input_grid)){
  train_all_path <- input_grid[i,"train_path"]
  train_all_files <- list.files(path = train_all_path, pattern = "*.csv", full.names = TRUE)
  
  # Read all CSV files into a list of data frames and add filename column
  train_all_list <- lapply(train_all_files, function(file) {
    df <- read.csv(file)
    df$file_name <- basename(file)  # Add just the file name, not full path
    df$imp<-dirname(file)
    colnames(df)[2]<-"train_model.cluster"
    return(df)
  })
  train_all_df <- do.call(rbind, train_all_list)%>%
    dplyr::mutate(file_name=gsub(".csv", "",file_name),
                  imp_name=sub("^[^/]+/[^/]+/([^/]+)/.*", "\\1", imp),
                  population=sub("^[^/]+/[^/]+/[^/]+/([^/]+)/.*", "\\1", imp))
  train_all_df_list[[i]]<-train_all_df
  train_all_cluster<-train_all_df%>%
    tidyr::pivot_wider(names_from=file_name,
                       values_from=train_model.cluster)
  if (is.na(all_train_cluster_df$id[1])){
    all_train_cluster_df<-train_all_cluster
  } else {
    all_train_cluster_df<-merge(all_train_cluster_df, all_train_cluster_df,by="id",all.x=T, all.y=T,suffixes = c("",paste0(input_grid[i,"missing_value_ind"],"_",input_grid[i,"ahi_cutoff"])))
  }
  # ##################
  # test cluster
  test_all_path <- input_grid[i,"test_path"]
  test_all_files <- list.files(path = test_all_path, pattern = "*.csv", full.names = TRUE)
  # Read all CSV files into a list of data frames and add filename column
  test_all_list <- lapply(test_all_files, function(file) {
    df <- read.csv(file)
    df$file_name <- basename(file)  # Add just the file name, not full path
    colnames(df)[2]<-"unsupervised_cluster"
    colnames(df)[3]<-"supervised_cluster"
    df$file_name <- basename(file)  # Add just the file name, not full path
    df$imp<-dirname(file)
    return(df)
  })
  test_all_df <- do.call(rbind, test_all_list)%>%
    dplyr::mutate(file_name=gsub(".csv", "",file_name),
                  imp_name=sub("^[^/]+/[^/]+/([^/]+)/.*", "\\1", imp),
                  population=sub("^[^/]+/[^/]+/[^/]+/([^/]+)/.*", "\\1", imp))
  test_unsupervised_cluster<-test_all_df[,-3]%>%
    tidyr::pivot_wider(names_from=file_name,
                       values_from=unsupervised_cluster)
  test_supervised_cluster<-test_all_df[,-2]%>%
    tidyr::pivot_wider(names_from=file_name,
                       values_from=supervised_cluster)
  if (is.na(all_test_unsupervised_cluster_df$id[1])){
    all_test_unsupervised_cluster_df<-test_unsupervised_cluster
  } else {
    all_test_unsupervised_cluster_df<-merge(all_test_unsupervised_cluster_df, test_unsupervised_cluster,by="id",all.x=T, all.y=T,suffixes = c("",paste0(input_grid[i,"missing_value_ind"],"_",input_grid[i,"ahi_cutoff"])))
  }
  if (is.na(all_test_supervised_cluster_df$id[1])){
    all_test_supervised_cluster_df<-test_supervised_cluster
  } else {
    all_test_supervised_cluster_df<-merge(all_test_supervised_cluster_df, test_supervised_cluster,by="id",all.x=T, all.y=T,suffixes = c("",paste0(input_grid[i,"missing_value_ind"],"_",input_grid[i,"ahi_cutoff"])))
  }
  test_all_df_unsupervised_list[[i]]<-test_all_df[,-3]
  test_all_df_supervised_list[[i]]<-test_all_df[,-2]
  
  # generate_ari_nmi_output(cluster_table=test_unsupervised_cluster,dataset_name="test_unsupervised",parent_path=input_grid[i,"parent_path"])
  # generate_ari_nmi_output(cluster_table=test_supervised_cluster,dataset_name="test_supervised",parent_path=input_grid[i,"parent_path"])
}
saveRDS(train_all_df_list,file="output/cluster/all_cluster_assignment.rds")
saveRDS(test_all_df_unsupervised_list,file="output/cluster/all_cluster_assignment_unsupervised_test.rds")
saveRDS(test_all_df_supervised_list,file="output/cluster/all_cluster_assignment_supervised_test.rds")

# Process each dataframe in the list
train_all_df_list_edited <- purrr::map(train_all_df_list, function(df) {
  
  # Extract scalar values of imp_name and population (assumes single value)
  imp <- unique(df$imp_name)[1]
  pop <- unique(df$population)[1]
  
  # Construct new column name
  new_colname <- paste0(imp,"_", pop)
  
  # Select and rename
  df %>%
    dplyr::select(id,file_name, train_model.cluster) %>%
    dplyr::mutate(file_name=paste0(imp,"_", pop,"_",file_name))%>%
    tidyr::pivot_wider(names_from=file_name,values_from=train_model.cluster)
})
test_all_df_unsupervised_list_edited <- purrr::map(test_all_df_unsupervised_list, function(df) {
  
  # Extract scalar values of imp_name and population (assumes single value)
  imp <- unique(df$imp_name)[1]
  pop <- unique(df$population)[1]
  
  # Construct new column name
  new_colname <- paste0(imp,"_", pop)
  
  # Select and rename
  df %>%
    dplyr::select(id,file_name, unsupervised_cluster) %>%
    dplyr::mutate(file_name=paste0(imp,"_", pop,"_",file_name))%>%
    tidyr::pivot_wider(names_from=file_name,values_from=unsupervised_cluster)
})
test_all_df_supervised_list_edited <- purrr::map(test_all_df_supervised_list, function(df) {
  
  # Extract scalar values of imp_name and population (assumes single value)
  imp <- unique(df$imp_name)[1]
  pop <- unique(df$population)[1]
  
  # Construct new column name
  new_colname <- paste0(imp,"_", pop)
  
  # Select and rename
  df %>%
    dplyr::select(id,file_name, supervised_cluster) %>%
    dplyr::mutate(file_name=paste0(imp,"_", pop,"_",file_name))%>%
    tidyr::pivot_wider(names_from=file_name,values_from=supervised_cluster)
})
# Merge all data frames by "id"
train_all_merged_df <- purrr::reduce(train_all_df_list_edited, full_join, by = "id")
test_unsupervised_merge_df<-purrr::reduce(test_all_df_unsupervised_list_edited, full_join, by = "id")
test_supervised_merge_df<-purrr::reduce(test_all_df_supervised_list_edited, full_join, by = "id")
# save all cluster assignment into rds file
all_assignement_list<-list(train_all_merged_df=train_all_merged_df,test_unsupervised_merge_df=test_unsupervised_merge_df,test_supervised_merge_df=test_supervised_merge_df)
saveRDS(all_assignement_list,file="output/cluster/all_cluster_assignment_as_df.rds")

###########################
# Calculate similarity (adjusted rand index, ARI) among three imputed datasets
library(mclust)
all_cluster_assignment_as_df<-readRDS(file="output/cluster/all_cluster_assignment_as_df.rds")
permutation_ari <- bind_rows(
  compute_permutation_ari_dataset(all_cluster_assignment_as_df$train_all_merged_df,            "train_data"),
  compute_permutation_ari_dataset(all_cluster_assignment_as_df$test_supervised_merge_df,  "test_supervised"),
  compute_permutation_ari_dataset(all_cluster_assignment_as_df$test_unsupervised_merge_df,"test_unsupervised")
)%>%
  left_join(param_grid, by = c("permutation" = "model"))

plot_df_raw <- dplyr::bind_rows(full_grid, outside_pg) %>%
  dplyr::group_by(variable_selection) %>%
  dplyr::mutate(var_mean = mean(composite_mean_pr, na.rm = TRUE)) %>%
  dplyr::ungroup()%>%
  dplyr::group_by(cluster_method) %>%
  dplyr::mutate(method_mean = mean(composite_mean_pr, na.rm = TRUE))

permutation_ari <- merge(permutation_ari,plot_df_raw, by=c("population","dataset","cluster_method","variable_selection"))%>%
  dplyr::mutate(
    population = factor(
      population,
      levels = c("ahi0", "ahi5", "ahi15"),
      labels = c("Full\nPopulation", "Moderate-Severe\nOSA", "Severe\nOSA")
    ),
    variable_selection = forcats::fct_reorder(variable_selection, var_mean),
    cluster_method     = forcats::fct_reorder(cluster_method, method_mean),
    dataset = factor(
      dataset,
      levels = c("train_data", "test_unsupervised", "test_supervised"),
      labels = c("Train", "Test (Structure)", "Test (Tree)")
    )
  )
write.csv(permutation_ari,file="output/cluster/supplemental_table_s5.csv",row.names=F)

# replace "univariate" with regression while preserving the original level order
levels(permutation_ari$variable_selection)[levels(permutation_ari$variable_selection) == "univariate"] <- "regression"


ari_heatmap<-ggplot(permutation_ari, aes(x = cluster_method, y = variable_selection)) +
  # Base tiles: use fill from performance; NA -> grey for all missing types
  geom_tile(aes(fill = ari_mean),
            color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(
    name      = "Average pair-wise ARI",
    option    = "C",
    direction = -1,          # darker = better
    limits    = c(0, 1),
    oob       = scales::squish,
    na.value  = "grey90"
  ) +
  # Emphasize unexpected & outside with colored borders
  geom_tile(
    data = subset(plot_df, missing_status %in% c("unexpected_missing","outside_param_grid")),
    aes(x = cluster_method, y = variable_selection,
        color = missing_status),
    fill = NA, linewidth = 0.9, inherit.aes = FALSE
  ) +
  scale_color_manual(
    name   = "Missingness",
    values = c(
      unexpected_missing = "#D55E00",   # red/orange
      outside_param_grid = "#CC79A7"    # magenta
    ),
    guide  = guide_legend(override.aes = list(fill = NA, linewidth = 1))
  ) +
  # Add text labels for composite PR
  geom_text(
    aes(
      label = ifelse(is.finite(ari_mean),
                     sprintf("%.2f", ari_mean),  # round to 2 decimals
                     "")
    ),
    size = 3,
    color = "black"
  )+
  facet_grid(rows = vars(population), cols = vars(dataset),
             scales = "free_y", space = "free_y") +
  labs(
    # title    = "Average pair-wise ARI across three imputed datasets (darker = better)",
    # subtitle = "Gray = missing; red border = unexpected missing; blank white borders = expected missing per workflow design",
    x = "Clustering method",
    y = "Variable selection"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid  = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text  = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave("figure6_avg_ari.pdf", plot = ari_heatmap, width = 9, height = 8, units = "in", dpi = 300)
