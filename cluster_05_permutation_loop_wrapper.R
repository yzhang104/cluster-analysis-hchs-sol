# wrapper script to run cluster_03_permutation_loop.R and cluster_04_permutation_null.R with different parameters
library(dplyr)
library(tidyr)
# Vector of input parameters
# parameter grid
input_grid <- expand.grid(
  missing_value_ind = c("imp_cart","complete_case", "imp_rf"),
  ahi_cutoff=c(0,5,15)
  # distance_method=c("euclidean","spearman")
)%>%
  dplyr::mutate(output_path=paste0("output/cluster/",missing_value_ind,"/permutations_",ahi_cutoff,"/"))%>%
  dplyr::arrange(desc(ahi_cutoff))


# parameter grid for null model (repeat 50 times)
input_grid_null_repeat <- expand.grid(
  missing_value_ind = c("imp_cart","complete_case", "imp_rf"),
  ahi_cutoff=c(0,5,15),
  repeat_num=c(1:50)
  # distance_method=c("euclidean","spearman")
)%>%
  dplyr::mutate(output_path=paste0("output/cluster/null/",repeat_num,"/",missing_value_ind,"/permutations_",ahi_cutoff,"/"))%>%
  dplyr::arrange(desc(ahi_cutoff))


# Script to run the clustering analysis pipelines over all populations and imputed methods
for (i in 1:nrow(input_grid)) {
  osa_only<-ifelse(input_grid[i,"ahi_cutoff"]==0,FALSE,TRUE)
  ahi_cutoff <- input_grid[i,"ahi_cutoff"]
  output_path<- input_grid[i,"output_path"]
  # run the permutation script
  source("cluster_03_permutation_loop.R")
}


# Script to run the cluster analysis pipeline over null model (permutated data) and repeat 50 times
for (i in 1:nrow(input_grid_null_repeat)) {
  osa_only<-ifelse(input_grid_null_repeat[i,"ahi_cutoff"]==0,FALSE,TRUE)
  ahi_cutoff <- input_grid_null_repeat[i,"ahi_cutoff"]
  output_path<- input_grid_null_repeat[i,"output_path"]
  imp_method<-input_grid_null_repeat[i,"missing_value_ind"]
  repeat_num<-input_grid_null_repeat[i,"repeat_num"]
  # run the permutation script
  source("cluster_04_permutation_null.R")
}

#########
# script to run repeated null model with progress tracker
# Define the log file path
log_file <- "null_cluster_run_log.txt"

# Create the log file with a header (optional)
if (!file.exists(log_file)) {
  writeLines("timestamp\ti\tahi_cutoff\timp_method\trepeat_num\toutput_path\tstatus", log_file)
}

for (i in 1:nrow(input_grid_null_repeat)) {
  osa_only   <- ifelse(input_grid_null_repeat[i, "ahi_cutoff"] == 0, FALSE, TRUE)
  ahi_cutoff <- input_grid_null_repeat[i, "ahi_cutoff"]
  output_path <- input_grid_null_repeat[i, "output_path"]
  imp_method  <- input_grid_null_repeat[i, "missing_value_ind"]
  repeat_num  <- input_grid_null_repeat[i, "repeat_num"]
  
  # Try-catch to handle errors and record the result
  status <- "success"
  start_time <- Sys.time()
  
  tryCatch({
    source("cluster_04_permutation_null.R")
  }, error = function(e) {
    status <<- paste("error:", conditionMessage(e))
  })
  
  # Append log entry
  log_entry <- paste(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    i,
    ahi_cutoff,
    imp_method,
    repeat_num,
    output_path,
    status,
    sep = "\t"
  )
  write(log_entry, file = log_file, append = TRUE)
}

