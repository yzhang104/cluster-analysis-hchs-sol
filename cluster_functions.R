# helper functions and wrapper functions

# transformation function
transformation <- function(x){
  val <- rep(0, length(x))
  val[which(x >=5)] <- 1
  val[which(is.na(x))] <- NA
  return(val)
}

# uni_regression_selection: univariate regression model to loop over all features, and select a subset of features based on customizable rules
select_univariate_regression <- function(df, dep_var, parameter, threshold) {
  
  id_col <- names(df)[grepl("id", tolower(names(df)))]
  
  # Get independent variables (all columns except ID and dependent variable)
  ind_vars <- setdiff(names(df), c(id_col, dep_var))
  
  # Create a copy of the dataframe for standardization
  df_std <- df
  
  # Standardize all numeric columns (excluding ID)
  numeric_cols <- sapply(df, is.numeric)
  numeric_cols[id_col] <- FALSE  # Exclude ID column from standardization
  df_std[, numeric_cols] <- scale(df_std[, numeric_cols])
  
  # Initialize results storage
  results <- data.frame(
    variable = ind_vars,
    beta = numeric(length(ind_vars)),
    pvalue = numeric(length(ind_vars))
  )
  
  # Loop through each independent variable
  for (i in 1:length(ind_vars)) {
    # Create formula for regression
    formula <- as.formula(paste(dep_var, "~", ind_vars[i]))
    
    # Run regression
    model <- lm(formula, data = df)
    summary_model <- summary(model)
    
    # Store beta coefficient and p-value
    results$beta[i] <- coef(model)[2]  # Second coefficient is the slope
    results$pvalue[i] <- summary_model$coefficients[2, 4]  # p-value for slope
  }
  
  # Selection based on parameter
  if (parameter == "pvalue") {
    # Sort by p-value ascending
    results <- results[order(results$pvalue), ]
    # Calculate number of variables to keep
    n_keep <- ceiling(nrow(results) * threshold)
    # Select top threshold% smallest p-values
    selected <- results$variable[1:n_keep]
  } else if (parameter == "beta") {
    # Sort by absolute beta descending
    results <- results[order(abs(results$beta), decreasing = TRUE), ]
    # Calculate number of variables to keep
    n_keep <- ceiling(nrow(results) * threshold)
    # Select top threshold% largest absolute betas
    selected <- results$variable[1:n_keep]
  } else {
    stop("Parameter must be either 'pvalue' or 'beta'")
  }
  return(selected)
}

# Apply PCA on the data frame and allow for either automatically determine the number of PCS retained using elbow method, or use a manually determined threshld for total variance explained
perform_pca <- function(df, method = "elbow", variance_threshold = 0.9, scale_data = FALSE) {
  # Identify ID column 
  id_col <- names(df)[grepl("id", tolower(names(df)))]
  
  # Select numeric columns excluding ID
  numeric_cols <- sapply(df, is.numeric)
  numeric_cols[id_col] <- FALSE
  analysis_data <- df[, numeric_cols, drop = FALSE]
  
  # Remove any columns with zero variance
  analysis_data <- analysis_data[, apply(analysis_data, 2, stats::var) != 0, drop = FALSE]
  
  # Scale data if needed
  if (scale_data) {
    analysis_data <- scale(analysis_data)
  }
  
  # Perform PCA
  pca_result <- prcomp(analysis_data, center = FALSE, scale. = FALSE)  
  
  # Get variance explained
  variance_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2)
  cumulative_variance <- cumsum(variance_explained)
  
  # Determine number of components to keep
  if (method == "elbow") {
    # Calculate differences in variance explained
    diffs <- c(diff(variance_explained), 0)
    second_diffs <- c(diff(diffs), 0)
    
    # Find elbow point
    elbow_point <- which.max(abs(second_diffs)) + 1
    n_components <- max(2, elbow_point) 
    
  } else if (method == "variance") {
    # Find number of components explaining desired variance
    n_components <- which(cumulative_variance >= variance_threshold)[1]
    
  } else {
    stop("Method must be either 'elbow' or 'variance'")
  }
  
  # Extract PCs
  pcs <- as.data.frame(pca_result$x[, 1:n_components, drop = FALSE])
  names(pcs) <- paste0("PC", 1:n_components)
  
  # Add ID column back to PCs
  if (!is.null(df[[id_col]])) {
    pcs <- cbind(df[id_col], pcs)
  }
  
  # Prepare output
  output <- list(
    selected = pcs,                   
    pca_model = pca_result,      
    n_components = n_components, 
    variance_explained = variance_explained[1:n_components],  
    cumulative_variance = cumulative_variance[n_components]  
  )
  
  return(output)
}

# Use LASSO to conduct feature selection
select_lasso <- function(df, dep_var, lambda_method = "cv", threshold = 0.001, scale_data = FALSE) {
  
  id_col <- names(df)[grepl("id", tolower(names(df)))]
  
  # Prepare data
  numeric_cols <- sapply(df, is.numeric)
  numeric_cols[id_col] <- FALSE
  X <- as.matrix(df[, numeric_cols & names(df) != dep_var, drop = FALSE])
  y <- df[[dep_var]]
  
  # Remove zero-variance columns
  nonzero_var <- apply(X, 2, stats::var) != 0
  X <- X[, nonzero_var, drop = FALSE]
  
  # Scale data if requested
  if (scale_data) {
    X <- scale(X)
    y <- scale(y)
  }
  
  # Handle missing values
  complete_cases <- complete.cases(X) & !is.na(y)
  X <- X[complete_cases, , drop = FALSE]
  y <- y[complete_cases]
  
  # Perform LASSO
  if (lambda_method == "cv") {
    # Cross-validation to find optimal lambda
    set.seed(123)
    cv_model <- glmnet::cv.glmnet(X, y, alpha = 1)  # alpha = 1 for LASSO
    lambda_opt <- cv_model$lambda.min
  } else if (lambda_method == "1se") {
    set.seed(123)
    # Use lambda within 1 standard error of minimum
    cv_model <- glmnet::cv.glmnet(X, y, alpha = 1)
    lambda_opt <- cv_model$lambda.1se
  } else {
    stop("lambda_method must be 'cv' or '1se'")
  }
  
  # Fit final model with optimal lambda
  lasso_model <- glmnet::glmnet(X, y, alpha = 1, lambda = lambda_opt)
  
  # Extract coefficients
  coef_matrix <- as.matrix(coef(lasso_model))
  selected_features <- rownames(coef_matrix)[abs(coef_matrix) > threshold]
  selected_features <- setdiff(selected_features, "(Intercept)")  # Remove intercept
  
  # Prepare output
  output <- list(
    selected = selected_features,  
    lasso_model = lasso_model,            
    cv_model = if(lambda_method %in% c("cv", "1se")) cv_model else NULL,  
    lambda = lambda_opt,                  
    coefficients = coef_matrix            
  )
  
  return(output)
}

# two stage post-clustering feature selection:
# if the subsequent clustering algorithm is k-means, use k means to identify variables with the top x% silhouette coefficients
select_kmeans <- function(df, threshold, max_k = 10) {

  id_cols <- names(df)[grepl("id", tolower(names(df)))]
  df <- df[, !names(df) %in% id_cols, drop = FALSE]
  
  # Get numeric columns
  numeric_cols <- names(df)[sapply(df, is.numeric)]

  # Initialize results
  results <- data.frame(variable = character(), 
                        silhouette_score = numeric(),
                        stringsAsFactors = FALSE)
  
  compute_wss <- function(x, k) {
    if (k == 1) return(sum((x - mean(x))^2))
    kmeans(matrix(x, ncol = 1), centers = k, nstart = 10)$tot.withinss
  }
  
  find_optimal_k <- function(wss) {
    if (length(wss) < 3) return(2)
    diffs <- diff(wss)
    if (length(diffs) < 2) return(2)
    optimal_k <- which.max(diff(diffs)) + 2
    min(max(optimal_k, 2), length(wss))
  }
  
  # Process variables
  for (col in numeric_cols) {
    x <- na.omit(df[[col]])
    n_unique <- length(unique(x))
    
    # Skip variables with insufficient unique values
    if (n_unique < 2) next
    
    # Calculate safe maximum k
    actual_max_k <- min(max_k, n_unique)
    if (actual_max_k < 2) next
    
    tryCatch({
      # Compute WSS and find optimal k
      wss <- sapply(1:actual_max_k, function(k) compute_wss(x, k))
      optimal_k <- find_optimal_k(wss)
      
      # Ensure k doesn't exceed unique values
      optimal_k <- min(optimal_k, n_unique)
      
      # Clustering with optimal k
      set.seed(123)
      km <- kmeans(matrix(x, ncol = 1), centers = optimal_k, nstart = 10)
      
      # Silhouette calculation
      if (optimal_k == 1) {
        avg_sil <- 0 
      } else {
        sil <- cluster::silhouette(km$cluster, stats::dist(x))
        avg_sil <- mean(sil[, "sil_width"])
      }
      
      results <- rbind(results, data.frame(
        variable = col, 
        silhouette_score = avg_sil
      ))
    }, error = function(e) message("Skipped ", col, ": ", e$message))
  }
  
  # Select top variables
  if (nrow(results) == 0) stop("No valid results")
  n_select <- if(threshold >= 1) min(threshold, nrow(results)) else 
    max(1, ceiling(threshold * nrow(results)))
  
  results[order(-results$silhouette_score), ] |>
    head(n_select) |>
    (\(x) as.character(x$variable))()
}

# two stage post-clustering feature selection:
# if the subsequent clustering algorithm is k-means, use k means to identify variables with the top x% silhouette coefficients 
# using cross validation (silhouette coefficients are evaluated in the testing data split)
select_kmeans_cv <- function(df, threshold, max_k = 10, cv_folds = 5, cv_repeats = 1) {
 
  id_cols <- names(df)[grepl("id", tolower(names(df)))]
  df <- df[, !names(df) %in% id_cols, drop = FALSE]
  
  # Get numeric columns
  numeric_cols <- names(df)[sapply(df, is.numeric)]

  # Initialize results
  results <- data.frame(variable = character(), 
                        avg_silhouette = numeric(),
                        stringsAsFactors = FALSE)
  
  compute_wss <- function(x, k) {
    if (k == 1) return(sum((x - mean(x))^2))
    kmeans(matrix(x, ncol = 1), centers = k, nstart = 10)$tot.withinss
  }
  
  find_optimal_k <- function(wss) {
    if (length(wss) < 3) return(2)
    diffs <- diff(wss)
    if (length(diffs) < 2) return(2)
    min(max(which.max(diff(diffs)) + 2, 2), length(wss))
  }
  
  # Main processing loop
  for (col in numeric_cols) {
    x <- na.omit(df[[col]])
    n_unique <- length(unique(x))
    n <- length(x)
    
    if (n_unique < 2 || n < cv_folds) next
    
    tryCatch({
      cv_scores <- numeric(cv_folds * cv_repeats)
      valid_folds <- 0
      
      for (rep in 1:cv_repeats) {
        folds <- caret::createFolds(x, k = cv_folds)
        
        for (fold in seq_along(folds)) {
          test_idx <- folds[[fold]]
          train_x <- x[-test_idx]
          test_x <- x[test_idx]
          
          # Skip if test set too small
          if (length(test_x) < 2) next
          
          # Find optimal k on training data
          n_unique_train <- length(unique(train_x))
          actual_max_k <- min(max_k, n_unique_train)
          if (actual_max_k < 2) next
          
          wss <- sapply(1:actual_max_k, function(k) compute_wss(train_x, k))
          optimal_k <- find_optimal_k(wss)
    optimal_k <- min(optimal_k, n_unique_train)
    
    # Train clustering model
    set.seed(123)
    km_train <- kmeans(matrix(train_x, ncol = 1), centers = optimal_k, nstart = 10)

    distances_test <- sapply(km_train$centers, function(c) abs(test_x - c))
    cluster_assignment_test <- apply(distances_test, 1, which.min)
    
    # Check cluster validity in test set
    cluster_counts <- table(cluster_assignment_test)
    if (any(cluster_counts < 2)) next 
        
        # Calculate TEST-ONLY silhouette
        dist_matrix_test <- stats::dist(test_x)
        sil_test <- cluster::silhouette(cluster_assignment_test, dist_matrix_test)
        cv_scores[valid_folds + 1] <- mean(sil_test[, "sil_width"])
        valid_folds <- valid_folds + 1
        }
      }
      
      if (valid_folds > 0) {
        avg_score <- mean(cv_scores[1:valid_folds])
        results <- rbind(results, data.frame(
          variable = col, 
          avg_silhouette = avg_score
        ))
      }
    }, error = function(e) message("Error processing ", col, ": ", e$message))
  }
  
  # Select top variables
  if (nrow(results) == 0) stop("No valid results")
  n_select <- if (threshold >= 1) min(threshold, nrow(results)) else 
    max(1, ceiling(threshold * nrow(results)))
  
  results[order(-results$avg_silhouette), ] |>
    head(n_select) |>
    (\(x) as.character(x$variable))()
}
# two stage post-clustering feature selection:
# if the subsequent clustering algorithm is HC, 
# use HC clustering to identify variables with the top x% silhouette coefficients without cross validation
select_hclust <- function(df, threshold, max_k = 10,dist_method="euclidean") {

  id_cols <- grep("^id$", names(df), ignore.case = TRUE, value = TRUE)
  df <- df[, !names(df) %in% id_cols, drop = FALSE]
  
  numeric_cols <- names(df)[sapply(df, is.numeric)]

  results <- data.frame(variable = character(), 
                        silhouette = numeric(),
                        stringsAsFactors = FALSE)
  
  for (col in numeric_cols) {
    x <- na.omit(df[[col]])
    if (length(unique(x)) < 2) next
    
    tryCatch({
      # Hierarchical clustering
      if (distance_method=="euclidean"){
        dist_matrix <- stats::dist(x, method = distance_method)
      }else if (distance_method=="spearman"){
        dist_matrix <- factoextra::get_dist(x, stand = TRUE, method = "spearman")
      }
      hc <- hclust(dist_matrix, method = "ward.D2")
      
      # Elbow method for optimal k
      wss <- sapply(2:max_k, function(k) {
        clusters <- cutree(hc, k)
        sum(sapply(1:k, function(cl) {
          points <- x[clusters == cl]
          sum((points - mean(points))^2)
        }))
      })
      
      # Find optimal k
      diffs <- diff(wss)
      optimal_k <- which.max(diff(diffs)) + 2
      optimal_k <- min(max(optimal_k, 2), max_k)
      
      # Final clustering
      clusters <- cutree(hc, optimal_k)
      if (length(unique(clusters)) == 1) next
      
      # Silhouette calculation
      sil <- cluster::silhouette(clusters, dist_matrix)
      avg_sil <- mean(sil[, "sil_width"])
      
      results <- rbind(results, data.frame(
        variable = col, 
        silhouette = avg_sil
      ))
    }, error = function(e) message("Skipped ", col, ": ", e$message))
  }
  
  # Select top variables
  n_select <- if (threshold >= 1) min(threshold, nrow(results)) else 
    max(1, ceiling(threshold * nrow(results)))
  
  results[order(-results$silhouette), ][1:n_select, "variable", drop = TRUE]
}
# two stage post-clustering feature selection with cross-validation:
# if the subsequent clustering algorithm is HC, 
# use HC clustering to select variables with the top x% silhouette coefficients with cross validation (silhouette coefficients calculated in the testing data split)
select_hclust_cv <- function(df, threshold, max_k = 10,cv_folds = 5, cv_repeats = 1) {
  id_cols <- grep("^id$", names(df), ignore.case = TRUE, value = TRUE)
  df <- df[, !names(df) %in% id_cols, drop = FALSE]
  
  numeric_cols <- names(df)[sapply(df, is.numeric)]

  results <- data.frame(variable = character(), 
                        avg_silhouette = numeric(),
                        stringsAsFactors = FALSE)
  
  for (col in numeric_cols) {
    x <- na.omit(df[[col]])
    if (length(unique(x)) < 2) next
    
    tryCatch({
      fold_scores <- numeric()
      
      for (rep in 1:cv_repeats) {
        folds <- caret::createFolds(x, k = cv_folds)
        
        for (fold in folds) {
          # Data splitting
          train_x <- x[-fold]
          test_x <- x[fold]
          if (length(test_x) < 2) next
          
          # Train clustering
          
          if (distance_method=="euclidean"){
            train_dist <- stats::dist(train_x, method = distance_method)
          }else if (distance_method=="spearman"){
            train_dist <- factoextra::get_dist(train_x, stand = TRUE, method = "spearman")
          }
          hc_train <- hclust(train_dist, method = "ward.D2")
          
          # Find optimal k using elbow method
          wss <- sapply(2:max_k, function(k) {
            clusters <- cutree(hc_train, k)
            sum(sapply(1:k, function(cl) {
              sum((train_x[clusters == cl] - mean(train_x[clusters == cl]))^2)
            }))
          })
          
          diffs <- diff(wss)
          optimal_k <- which.max(diff(diffs)) + 2
          optimal_k <- min(max(optimal_k, 2), max_k)
          
          # Assign test clusters using nearest neighbor
          train_clusters <- cutree(hc_train, optimal_k)
          test_clusters <- sapply(test_x, function(point) {
            distances <- abs(train_x - point)
            train_clusters[which.min(distances)]
          })
          
          # Calculate test silhouette
          if (length(unique(test_clusters)) < 2) next
          # test_dist <- stats::dist(test_x)
          if (distance_method=="euclidean"){
            test_dist <- stats::dist(test_x, method = distance_method)
          }else if (distance_method=="spearman"){
            test_dist <- factoextra::get_dist(test_x, stand = TRUE, method = "spearman")
          }
          sil_test <- cluster::silhouette(test_clusters, test_dist)
          fold_scores <- c(fold_scores, mean(sil_test[, "sil_width"]))
        }
      }
      
      if (length(fold_scores) > 0) {
        results <- rbind(results, data.frame(
          variable = col,
          avg_silhouette = mean(fold_scores)
        ))
      }
    }, error = function(e) message("Skipped ", col, ": ", e$message))
  }
  
  # Select top variables
  n_select <- if (threshold >= 1) min(threshold, nrow(results)) else 
    max(1, ceiling(threshold * nrow(results)))
  
  results[order(-results$avg_silhouette), ][1:n_select, "variable", drop = TRUE]
}

# two stage post-clustering feature selection:
# if the subsequent clustering algorithm is LPA, 
# then use latent profile analysis as the clustering algorithm to select the top variables with top importance
select_lpa <- function(df, threshold, max_classes = 5, standardization = FALSE) {
  require("cluster")
  require("mclust")
  # Validate inputs and prepare data
  df <- df[, !grepl("^id$", names(df), ignore.case = TRUE), drop = FALSE]
  df <- as.data.frame(lapply(df, as.numeric))  
  
  # Standardize data
  if (standardization) {
    df <- as.data.frame(scale(df))
  }
  
  # Fit LPA model with automatic class selection
  lpa_model <- mclust::Mclust(df, G = 1:max_classes, verbose = FALSE)
  # validate the number of class identified 
  if (length(table(lpa_model$classification))==1) {
    return(colnames(df))
  } else {
    # Calculate variable importance
    var_importance <- sapply(colnames(df), function(var) {
      # Calculate between-class/within-class variance ratio
      means <- tapply(df[[var]], lpa_model$classification, mean)
      vars <- tapply(df[[var]], lpa_model$classification, stats::var)
      
      between_var <- stats::var(means) * (length(means) - 1)
      within_var <- mean(vars, na.rm = TRUE)
      
      if (within_var == 0) 0 else between_var / within_var
    })
    
    # Handle missing/zero variance variables
    var_importance[is.na(var_importance)] <- 0
    
    # Determine selection count
    n_select <- if (threshold >= 1) {
      min(threshold, length(var_importance))
    } else {
      max(1, ceiling(threshold * length(var_importance)))
    }
    
    # Return sorted selected variables
    names(sort(var_importance, decreasing = TRUE))[1:n_select]
  }
  
}
# two stage post-clustering feature selection with cross validation:
# if the subsequent clustering algorithm is LPA, 
# use Latent profile analysis with cross validation for variable selection
select_lpa_cv <- function(df, threshold, max_classes = 5,cv_folds = 5, cv_repeats = 1,standardization = FALSE) {
  require("cluster")
  require("mclust")

  df <- df[, !grepl("^id$", names(df), ignore.case = TRUE), drop = FALSE]
  df <- as.data.frame(lapply(df, as.numeric))  # Ensure numeric data
  
  # Standardize data
  if (standardization) {
    df <- as.data.frame(scale(df))
  }
  
  # Initialize results storage
  criteria_results <- array(NA, dim = c(max_classes, 3, cv_folds * cv_repeats),
                            dimnames = list(NULL, c("AIC", "BIC", "aBIC"), NULL))
  
  # Cross-validation loop
  fold_counter <- 1
  for (rep in 1:cv_repeats) {
    folds <- caret::createFolds(1:nrow(df), k = cv_folds)
    for (fold in folds) {
      train_data <- df[-fold, , drop = FALSE]
      test_data <- df[fold, , drop = FALSE]
      
      # Fit models across class numbers
      for (k in 1:max_classes) {
        tryCatch({
          # Train LPA model
          lpa_model <- mclust::Mclust(train_data, G = k, verbose = FALSE)
          # validate the number of class identified 
          if (length(table(lpa_model$classification))==1){
            criteria_results[k, "AIC", fold_counter] <- NA
            criteria_results[k, "BIC", fold_counter] <- NA
            criteria_results[k, "aBIC", fold_counter] <- NA
          } else {
          # Calculate test log-likelihood
          test_ll <- sum(mclust::dens(lpa_model$modelName, test_data, 
                                      parameters = lpa_model$parameters))
          
          # Calculate information criteria
          n_params <- lpa_model$df
          n_test <- nrow(test_data)
          
          criteria_results[k, "AIC", fold_counter] <- -2*test_ll + 2*n_params
          criteria_results[k, "BIC", fold_counter] <- -2*test_ll + n_params*log(n_test)
          criteria_results[k, "aBIC", fold_counter] <- -2*test_ll + n_params*log((n_test + 2)/24)
          }
        }, error = function(e) NULL)
      }
      fold_counter <- fold_counter + 1
    }
  }
  
  # Validate the number of class identified
  if (all(is.na(criteria_results))==TRUE) {
    return(colnames(df))
  } else {
  # Aggregate results
  avg_criteria <- apply(criteria_results, 1:2, mean, na.rm = TRUE)
  
  # Find optimal classes by majority vote
  optimal_ks <- apply(avg_criteria, 2, function(x) {
    valid <- which(!is.na(x))
    if (length(valid) == 0) NA else valid[which.min(x[valid])]
  })
  optimal_k <- as.numeric(names(sort(table(optimal_ks), decreasing = TRUE))[1])
  
  # Fit final model
  final_model <- mclust::Mclust(df, G = optimal_k, verbose = FALSE)
  
  # Calculate variable importance
  var_importance <- sapply(colnames(df), function(var) {
    # Calculate between-class variance / within-class variance ratio
    means <- tapply(df[[var]], final_model$classification, mean)
    vars <- tapply(df[[var]], final_model$classification, stats::var)
    between_var <- stats::var(means)
    within_var <- mean(vars)
    if (within_var == 0) 0 else between_var / within_var
  })
  
  # Select variables
  n_select <- if (threshold >= 1) min(threshold, length(var_importance)) else 
    max(1, ceiling(threshold * length(var_importance)))
  selected_vars <- names(sort(var_importance, decreasing = TRUE))[1:n_select]
  
  return(selected_vars)
  }

}
# LPA-collinearity screening:
# drop variables with high colliearity. use hierarchical clustering method to first group variables into correlation clusters
# and select representative variable from each cluster, less representative variables can also be included if the collinearity
# measure is above threshold
select_lpa_collinearity <- function(df, cluster_threshold = 0.7, cor_threshold = 0.6,method = "pearson", importance_metric = "variance") {

  require("dynamicTreeCut")
  require("dplyr")
  require("stats")

    df <- df %>%
    dplyr::select(where(is.numeric)) %>%
    dplyr::select(-matches("^id$", ignore.case = TRUE))
  
  # Calculate correlation matrix
  cor_matrix <- cor(df, method = method)
  dissim_matrix <- as.dist(1 - abs(cor_matrix))
  
  # Perform hierarchical clustering
  hc <- stats::hclust(dissim_matrix, method = "average")
  
  # Cut tree to create clusters using dynamic tree cut
  clusters <- dynamicTreeCut::cutreeDynamic(
    hc, 
    distM = as.matrix(dissim_matrix),
    minClusterSize = 1,
    cutHeight = 1 - cluster_threshold,  
    verbose = 0
  )
  
  # Name the clusters with variable names
  names(clusters) <- colnames(df)
  
  # Calculate variable importance
  var_importance <- switch(importance_metric,
                           "variance" = apply(df, 2, stats::var),
                           "mean" = colMeans(df),
                           "mad" = apply(df, 2, mad)
  )
  
  # Select initial representatives from each cluster
  selected_vars <- purrr::map_chr(unique(clusters), function(cl) {
    vars_in_cluster <- names(clusters[clusters == cl])
    if (length(vars_in_cluster) == 0) return(NA_character_)
    vars_in_cluster[which.max(var_importance[vars_in_cluster])]
  }) %>% stats::na.omit() %>% as.character()
  
  # Include additional variables below correlation threshold
  remaining_vars <- setdiff(colnames(df), selected_vars)
  remaining_vars <- names(sort(var_importance[remaining_vars], decreasing = TRUE))
  
  for (var in remaining_vars) {
    if (length(selected_vars) == 0) {
      selected_vars <- var
      next
    }
    
    max_corr <- max(abs(cor_matrix[var, selected_vars]), na.rm = TRUE)
    if (max_corr < cor_threshold) {
      selected_vars <- c(selected_vars, var)
    }
  }
  
  return(selected_vars)
}

# function to identify the optimal number of cluster using mclust LPA function with a voting system
optimal_profiles_mclust <- function(data, 
                                    min_classes = 1, 
                                    max_classes = 5,
                                    scale_data = FALSE) {
  require("mclust")
    # Preprocess data
  if (scale_data) {
    data <- scale(data) %>% as.data.frame()
  }
  
  metrics <- data.frame()
  successful_models <- list()
  
  for (k in min_classes:max_classes) {
    tryCatch({
      # Fit Mclust model with k components
      fit <- mclust::Mclust(data, G = k)
      SABIC <- (-2 * fit$loglik) + log((fit$n + 2)/24) * fit$df
      
      # Store successful model
      successful_models[[as.character(k)]] <- fit
      
      # Add model selection metrics
      metrics <- bind_rows(metrics, data.frame(
        model=fit$modelName,
        k = k,
        # AIC = fit$aic,
        BIC = fit$bic,
        adj_BIC = SABIC, 
        converged = TRUE
      ))
    }, error = function(e) {
      # In case of fitting error
      metrics <<- bind_rows(metrics, data.frame(
        model=NA,
        k = k,
        AIC = NA,
        BIC = NA,
        adj_BIC = NA,
        converged = FALSE
      ))
    })
  }
  
  # Filter failed models
  valid_metrics <- metrics %>% filter(converged == TRUE)
  
  if (nrow(valid_metrics) == 0) {
    return(list(
      optimal_k = NA,
      metrics = NA,
      votes = NA,
      successful_models = NA
    ))
  } else {
    # Voting system (adj_BIC not used here)
    votes <- c(
      valid_metrics$k[which.min(valid_metrics$AIC)],
      valid_metrics$k[which.min(valid_metrics$BIC)]
    )
    
    optimal_k <- names(sort(table(votes), decreasing = TRUE))[1] %>% as.numeric()
    
    list(
      optimal_k = optimal_k,
      metrics = valid_metrics,
      votes = table(votes),
      successful_models = successful_models
    )
  }
}

# Function to find optimal k using voting system
optimal_kmeans <- function(data, 
                             max_k = 10, 
                             metrics = c("elbow", "silhouette", "gap", "calinski")) {
  
  # Helper function to calculate mode
  Mode <- function(x) {
    ux <- unique(x)
    ux[which.max(tabulate(match(x, ux)))]
  }
  
  results <- list()
  candidate_ks <- list()
  
  # Elbow Method (WSS)
  if ("elbow" %in% metrics) {
    wss <- sapply(1:max_k, function(k) {
      kmeans(data, k, nstart = 10)$tot.withinss
    })
    elbow_diff <- diff(wss)
    optimal_elbow <- which.min(abs(elbow_diff - mean(elbow_diff))) + 1
    candidate_ks$elbow <- optimal_elbow
    results$wss_plot <- factoextra::fviz_nbclust(data, kmeans, method = "wss", k.max = max_k)
  }
  
  # Silhouette Method
  if ("silhouette" %in% metrics) {
    sil_scores <- sapply(2:max_k, function(k) {
      mean(silhouette(kmeans(data, k, nstart = 10)$cluster, stats::dist(data))[, 3])
    })
    candidate_ks$silhouette <- which.max(sil_scores) + 1
    results$silhouette_plot <- factoextra::fviz_nbclust(data, kmeans, method = "silhouette", k.max = max_k)
  }
  
  # Gap Statistic
  if ("gap" %in% metrics) {
    gap_stat <- clusGap(data, FUN = kmeans, K.max = max_k, B = 50, nstart = 10)
    candidate_ks$gap <- maxSE(gap_stat$Tab[, "gap"], gap_stat$Tab[, "SE.sim"])
    results$gap_plot <- fviz_gap_stat(gap_stat)
  }
  
  # Calinski-Harabasz Index
  if ("calinski" %in% metrics) {
    ch_scores <- sapply(2:max_k, function(k) {
      fpc::calinhara(data, kmeans(data, k, nstart = 10)$cluster)
    })
    candidate_ks$calinski <- which.max(ch_scores) + 1
  }
  
  # Voting system with tie-breaker
  final_candidates <- unlist(candidate_ks)
  optimal_k <- Mode(final_candidates)
  
  return(list(
    optimal_k = optimal_k,
    candidates = final_candidates,
    plots = results,
    metrics = data.frame(
      k = 2:max_k,
      WSS = wss[-1],
      Silhouette = sil_scores,
      Gap = ifelse("gap" %in% metrics,gap_stat$Tab[-1, "gap"],NA),
      Calinski = ifelse("calinski" %in% metrics,ch_scores,NA)
    )
  ))
}

# identify the optimal number of clusters using a voting system
optimal_hc <- function(data,
                                   max_k = 10,
                                   metrics = c("elbow", "silhouette", "gap", "calinski"),
                                   linkage_method = "ward.D",
                                   distance_method = "euclidean") {
  
  # Create distance matrix
  if (distance_method=="euclidean"){
    dist_matrix <- stats::dist(data, method = distance_method)
  }else if (distance_method=="spearman"){
    dist_matrix <- factoextra::get_dist(data, stand = TRUE, method = "spearman")
  }
  
  # Perform hierarchical clustering
  hc <- stats::hclust(dist_matrix, method = linkage_method)
  
  results <- list()
  candidate_ks <- list()
  
  # Elbow Method (Within SS)
  if ("elbow" %in% metrics) {
    wss <- sapply(1:max_k, function(k) {
      clusters <- cutree(hc, k)
      sum(sapply(1:k, function(cl) {
        sum(scale(data[clusters == cl, ], scale = FALSE)^2)
      }))
    })
    elbow_diff <- diff(wss)
    optimal_elbow <- which.min(abs(elbow_diff - mean(elbow_diff))) + 1
    candidate_ks$elbow <- optimal_elbow
    results$wss_plot <- factoextra::fviz_nbclust(data, FUN = factoextra::hcut, method = "wss", k.max = max_k)
  }
  
  # Silhouette Method
  if ("silhouette" %in% metrics) {
    sil_scores <- sapply(2:max_k, function(k) {
      clusters <- cutree(hc, k)
      mean(cluster::silhouette(clusters, dist_matrix)[, 3])
    })
      candidate_ks$silhouette <- which.max(sil_scores) + 1
      results$silhouette_plot <- factoextra::fviz_nbclust(data, FUN = factoextra::hcut, method = "silhouette", k.max = max_k)
  }
  
  # Gap Statistic
  if ("gap" %in% metrics) {
    hclust_func <- function(x, k) {
      # list(cluster = stats::cutree(hclust(stats::dist(x, method = distance_method), k)))
      if (distance_method=="euclidean"){
        dist_matrix <- stats::dist(data, method = distance_method)
      }else if (distance_method=="spearman"){
        dist_matrix <- factoextra::get_dist(data, stand = TRUE, method = "spearman")
      }
      hc <- stats::hclust(dist_matrix, method = linkage_method)
      list(cluster = stats::cutree(hc, k = k))
    }
    gap_stat <- cluster::clusGap(data, FUN = hclust_func, K.max = max_k, B = 50,verbose=TRUE)
    candidate_ks$gap <- cluster::maxSE(gap_stat$Tab[, "gap"], gap_stat$Tab[, "SE.sim"])
    results$gap_plot <- factoextra::fviz_gap_stat(gap_stat)
  }
  
  # Calinski-Harabasz Index
  if ("calinski" %in% metrics) {
    ch_scores <- sapply(2:max_k, function(k) {
      clusters <- cutree(hc, k)
      fpc::calinhara(data, clusters)
    })
    candidate_ks$calinski <- which.max(ch_scores) + 1
  }
  
  # Voting system with tie-breaker
  final_candidates <- unlist(candidate_ks)
  optimal_k <- as.numeric(names(sort(table(final_candidates), decreasing = TRUE)[1]))
  
  return(list(
    optimal_k = optimal_k,
    candidates = final_candidates,
    dendrogram = factoextra::fviz_dend(hc, k = optimal_k),
    metrics = data.frame(
      k = 2:max_k,
      WSS = wss[-1],
      Silhouette = sil_scores,
      Gap = if(exists("gap_stat")) gap_stat$Tab[-1, "gap"] else NA,
      Calinski = ch_scores
    ),
    plots = results
  ))
}

# cluster quality assessment
assess_clusters <- function(data, 
                            clusters, 
                            model = NULL,
                            distance_matrix = NULL,
                            distance_method="euclidean") {
  # Calculating sum of squared errors (SSE)
  compute_SSE <- function(data, clusters) {
    centroids <- aggregate(data, by = list(cluster = clusters), FUN = mean)
    sum(sapply(unique(clusters), function(k) {
      sum(scale(data[clusters == k, ], 
                center = centroids[centroids$cluster == k, -1], 
                scale = FALSE)^2)
    }))
  }

  # Prepare data for ClusterSim::index.DB() 
  compute_DBI_clustersim <- function(
    data,
    clusters,
    centrotypes = "centroids",   # "centroids" or "medoids"
    p = 2,                        # 1 = Manhattan, 2 = Euclidean (between centers)
    q = 1,                        # 1 mean distance-to-center, 2 means SD of distances
    d = NULL,                     # optional distance matrix (used if centrotypes = "medoids")
    scale_data = TRUE,           
    numeric_only = TRUE           # keep only numeric variables
  ) {
   
    X <- data
    if (numeric_only) {
      X <- X[, sapply(X, is.numeric), drop = FALSE]
    }
    if (scale_data && ncol(X) > 0) X <- scale(X)
    
    cl_int <- as.integer(as.factor(clusters))
    
    # distance matrix handling for medoids
    # If using medoids and no 'd' is given, compute a compatible distance matrix.
    if (identical(centrotypes, "medoids") && is.null(d)) {
      # Choose a base distance that aligns with p when possible.
      if (p == 2) {
        d <- dist(X, method = "euclidean")
      } else if (p == 1) {
        d <- dist(X, method = "manhattan")
      } else {
        # Fallback: Euclidean (the manual defines p as Minkowski power for centers
        d <- dist(X, method = "euclidean")
        warning("Computed 'd' with Euclidean; custom Minkowski p>2 not directly supported by dist().")
      }
    }
    # compute DBI 
    out <- clusterSim::index.DB(
      x = X,
      cl = cl_int,
      d = d,                       # used only if centrotypes = "medoids"
      centrotypes = centrotypes,
      p = p,
      q = q
    )
    
    # return the full object (DB, r, R, d, S, centers)
    out
  }
  
  # Silhouette Score
  if (is.null(distance_matrix)) {
    if (distance_method=="euclidean"){
      distance_matrix <- stats::dist(as.matrix(data), method = distance_method)
    } else if (distance_method=="spearman"){
      distance_matrix <- factoextra::get_dist(as.matrix(data), stand = TRUE, method = "spearman")
    }
    
  }
  if (length(unique(clusters))==1){
    sil_score<-NA
    dbi_score<-NA
    ch_score<-NA
    aic<-NA
    bic<-NA
    entropy<-NA
  } else {
   # sil_score <- mean(cluster::silhouette(clusters, distance_matrix)[, 3])
   sil_score <- mean(cluster::silhouette(as.integer(as.factor(clusters)), distance_matrix)[, 3],na.rm = TRUE)
   # Davies-Bouldin Index
   # dbi_score <- compute_DBI(data, clusters)
   dbi_output<- compute_DBI_clustersim(data, clusters)
   dbi_score<-dbi_output$DB
   # Calinski-Harabasz Index
   ch_score <- fpc::calinhara(data, clusters)
   
   # AIC/BIC (handle different model types)
   if (!is.null(model)) {
     if ("BIC" %in% names(model)){
       aic <- AIC(model)
       bic <- BIC(model)
     } else {
       aic<-NA
       bic<-NA
     }

   } else {
     aic<-NA
     bic<-NA
   }
   
   # Entropy
   cluster_probs <- prop.table(table(clusters))
   entropy <- -sum(cluster_probs * log(cluster_probs))
  }

  
  return(list(
    Silhouette = sil_score,
    Davies_Bouldin = dbi_score,
    Calinski_Harabasz = ch_score,
    AIC = aic,
    BIC = bic,
    Entropy = entropy
  ))
}

# project clusters onto new unseen data
project_clusters <- function(model, test_data, method, training_data = NULL,hc_approach="centroid",dist_method="euclidean") {
  switch(method,
         "kmeans" = {
           # Calculate distances to k-means cluster centers
           distances <- as.matrix(stats::dist(rbind(model$centers, test_data)))
           distances <- distances[-(1:nrow(model$centers)), 1:nrow(model$centers)]
           cluster_assignments<-apply(distances, 1 , which.min)
           result <- data.frame(
             cluster = cluster_assignments,
             distance = apply(distances, 1, min)  # Distance to assigned centroid
           )
         },
         "lpa" = {
           # Predict using mclust component (assuming model is Mclust object)
           if (!requireNamespace("mclust", quietly = TRUE)) {
             stop("mclust package required for LPA predictions")
           }
            result <- data.frame(
             cluster = mclust::predict.Mclust(model, newdata = test_data)$classification
            )
         },
         "hc" = {
           if (is.null(training_data)) {
             stop("Training data required for hierarchical projection")
           }
           if (hc_approach=="centroid"){
             # option 1: centroids-based approach (similar to k means) as an approximated approach
             # Calculate centroids from training clusters
             centroids <- aggregate(training_data, 
                                  by = model[names(model)[1]], # assuming the first element in the list stores the cluster assignment
                                  FUN = mean)[,-1]
             if (dist_method=="euclidean"){
               distances <- as.matrix(stats::dist(rbind(centroids, test_data)))
             }else if (dist_method=="spearman"){
               distances <- as.matrix(factoextra::get_dist(rbind(centroids, test_data)),stand = TRUE, method = "spearman")
             }
             
             distances <- distances[-(1:nrow(centroids)), 1:nrow(centroids)]
             cluster_assignments<-apply(distances, 1, which.min)
             result <- data.frame(
               cluster = cluster_assignments,
               distance = apply(distances, 1, min)  # Distance to assigned centroid
             )
           } else {
             # option 2: use the original distance metric and linkage criteria to assign new points (by computing distance to all training points and applying the linkage rule)
             # distances <- as.matrix(dist(rbind(training_data, test_data)))
             if (dist_method=="euclidean"){
               distances <- as.matrix(stats::dist(rbind(centroids, test_data)))
             }else if (dist_method=="spearman"){
               distances <- as.matrix(factoextra::get_dist(rbind(centroids, test_data)),stand = TRUE, method = "spearman")
             }
             distances <- distances[-(1:nrow(training_data)), 1:nrow(training_data)]
             cluster_assignments <- apply(distances, 1, function(row) {
               closest_point_idx <- which.min(row)
               model_labels[closest_point_idx]
             })
           }
         },
         stop("Invalid method. Use 'kmeans', 'lpa', or 'hierarchical'")
  )
}

# Use decision tree to predict cluster assignment
tree_predict_clusters <- function(train_data, test_data, cluster_col, 
                             pred_col = "predicted_cluster", 
                             return_model = FALSE) {
  # Prepare formula and verify predictor alignment
  predictors <- setdiff(colnames(train_data), cluster_col)
  if (!all(predictors %in% colnames(test_data))) {
    missing <- setdiff(predictors, colnames(test_data))
    stop(paste("Missing predictors in test data:", paste(missing, collapse = ", ")))
  }
  
  # Convert cluster assignments to factor
  train_data[[cluster_col]] <- as.factor(train_data[[cluster_col]])
  
  if (length(unique(train_data[[cluster_col]]))==1){
    # if the train data only has one cluster, set the predicted clusters in testing data to be 1
    test_data[[pred_col]] <- 1
    return(test_data)
  } else {
  # Train decision tree
  formula <- as.formula(paste(cluster_col, "~ ."))
  tree_model <- rpart(formula, 
                      data = train_data, 
                      method = "class",
                      control = rpart.control(minsplit = 10, cp = 0.01))
  
  # Generate predictions
  test_data[[pred_col]] <- predict(tree_model, test_data, type = "class")
  # Return results
  if(return_model) {
    return(list(
      test_data = test_data,
      model = tree_model
    ))
  } else {
    return(test_data)
  }
  }
  

}

###########################
# process wrapper functions
###########################
# wrapper function for feature selection step
select_features <- function(data, method, ahi_var="slpa54",id_col="id",threshold_perc=0.5,threshold_lasso_coef=0.01,threshold_collinearity=0.6) {
  switch(method,
         "none" = list(selected = data, model = NULL),
         "univariate"={
           selected<-select_univariate_regression(df=data, dep_var=ahi_var, parameter = "beta", threshold = threshold_perc) # use top 50% beta
           list(selected=data[, c(id_col,ahi_var,selected)],model=NULL) # $data
         },
         "pca" = {
           selected<-perform_pca(df=data, method = "elbow", variance_threshold = 0.9, scale_data = FALSE) # use elbow method
           return(selected) # $selected
         },
         "lasso" = {
           selected<-select_lasso(df=data, dep_var=ahi_var, lambda_method = "cv", threshold = threshold_lasso_coef, scale_data = FALSE)
           return(selected) # $selected
         },
         "lpa_collinear" = {
           selected<-select_lpa_collinearity(df=data, cluster_threshold = 0.7, cor_threshold = threshold_collinearity,method = "pearson", importance_metric = "variance" )
           list(selected=data[, c(id_col,selected)],model=NULL)
         },
         "two_stage_kmeans" = {
           selected<-select_kmeans(df=data, threshold=threshold_perc, max_k=30)
           list(selected=data[, c(id_col,selected)],model=NULL)
         },
         "two_stage_kmeans_cv"={
           selected<-select_kmeans_cv(df=data, threshold=threshold_perc, max_k = 30, cv_folds = 5, cv_repeats = 1) 
           list(selected=data[, c(id_col,selected)],model=NULL)
         },
         "two_stage_hc" = {
           selected<-select_hclust(df=data, threshold=threshold_perc, max_k = 10)
           list(selected=data[, c(id_col,selected)],model=NULL)
         },
         "two_stage_hc_cv" = {
           selected<-select_hclust_cv(df=data, threshold=threshold_perc,max_k = 10,cv_folds = 5, cv_repeats = 1)
           list(selected=data[, c(id_col,selected)],model=NULL)
         },
         "two_stage_lpa" = {
           selected<-select_lpa(df=data, threshold=threshold_perc, max_classes = 5, standardization = FALSE)
           if (exists("selected")==FALSE){
             return(NA)
           } else {
             list(selected=data[, c(id_col,selected)],model=NULL)
           }
         },
         "two_stage_lpa_cv" = {
           selected<-select_lpa_cv(df=data, threshold=threshold_perc,max_classes = 5, cv_folds = 5, cv_repeats = 1)
           if (exists("selected")==FALSE){
             return(NA)
           } else {
             list(selected=data[, c(id_col,selected)],model=NULL)
           }
         }
  )
}
#######################
# wrapper function for Optimal cluster estimation
estimate_k <- function(data, method,dis_method="euclidean") {
  if (method == "lpa") {
    optimized_lpa_k<-optimal_profiles_mclust(data=data,min_classes = 1, max_classes = 5,scale_data=FALSE)
    return(optimized_lpa_k)
  } else if (method == "kmeans")  {
    # optimized_kmeans_k<-optimal_kmeans(data=data, max_k = 10,metrics = c("elbow", "silhouette","calinski"))
    optimized_kmeans_k<-optimal_kmeans(data=data, max_k = 10,metrics = c("elbow", "silhouette","calinski","gap"))
    
    return(optimized_kmeans_k)
  } else if (method == "hc") {
    # optimized_hc_k<-optimal_hc(data=data,max_k = 10,metrics = c("elbow", "silhouette", "calinski"),linkage_method = "ward.D",distance_method = "euclidean")
    optimized_hc_k<-optimal_hc(data=data,max_k = 10,metrics = c("elbow", "silhouette","calinski", "gap"),linkage_method = "ward.D",distance_method = dis_method)
    
    return(optimized_hc_k)
  }
}

###################
# wrapper function to run clustering methods
run_clustering<-function(data,id_col,method,optimal_k,dist_method="euclidean"){
  switch(method,
         "lpa" = mclust::Mclust(data[,!colnames(data)%in%c(id_col)],G = optimal_k),
         "kmeans" = kmeans(data[,!colnames(data)%in%c(id_col)], centers = optimal_k),
         "hc" = cutree(hclust(stats::dist(data[,!colnames(data)%in%c(id_col)],method=dist_method)), optimal_k)
  )
}
# run clustering methods (defensive, used in running the null-model)
run_clustering_defensive <- function(data, id_col, method, optimal_k, dist_method = "euclidean", max_attempts = 3) {
  # Ensure the input data is a dataframe or matrix without the id column
  cluster_data <- data[, !colnames(data) %in% c(id_col), drop = FALSE]
  
  # Function to attempt clustering
  attempt_clustering <- function() {
    switch(method,
           "lpa" = {
             model <- mclust::Mclust(cluster_data, G = optimal_k, verbose = FALSE)
             if (is.null(model)) stop("Mclust returned NULL")
             model
           },
           "kmeans" = kmeans(cluster_data, centers = optimal_k),
           "hc" = cutree(hclust(stats::dist(cluster_data, method = dist_method)), optimal_k)
    )
  }
  
  result <- NULL
  attempt <- 1
  
  while (is.null(result) && attempt <= max_attempts) {
    result <- tryCatch(
      {
        attempt_clustering()
      },
      error = function(e) {
        message("Clustering attempt ", attempt, " failed for method '", method, "' with k=", optimal_k, ".")
        message("Error message: ", conditionMessage(e))
        if (attempt == max_attempts) {
          message("All attempts failed. Returning NULL.")
        }
        return(NULL) # Return NULL on error
      }
    )
    attempt <- attempt + 1
  }
  
  return(result)
}
################
# Preprocess testing dataset
preprocess_pca_test <- function(data, pca_result, scale_data = FALSE,train_means,train_std) {
  data<-data[, !grepl("^id$", names(data), ignore.case = TRUE), drop = FALSE]  

  # Extract the principal components (loadings)
  pc_loadings <- pca_result$rotation
  # standardize the test dataset using the means and std of the training dataset
  test_scaled <- scale(data, 
                       center = train_means, 
                       scale = train_std)
  # Project test data onto the PCs from training data
  test_scores <- as.data.frame(test_scaled %*% pc_loadings)
  colnames(test_scores) <- paste0("PC", 1:ncol(test_scores))
  return(test_scores)
}


# function to normalize numeric variables in training and testing dataset
normalize_train_test <- function(train_data, test_data) {
  # Separate id column
  train_id <- train_data[, 1, drop = FALSE]
  test_id  <- test_data[, 1, drop = FALSE]
  
  # Features (excluding id)
  train_features <- train_data[, -1]
  test_features  <- test_data[, -1]
  
  # Identify binary variables (0/1 only)
  is_binary <- function(x) all(na.omit(unique(x)) %in% c(0, 1)) && is.numeric(x)
  binary_cols <- sapply(train_features, is_binary)
  
  # Continuous columns (to be scaled)
  cont_cols <- !binary_cols
  
  # Convert to numeric where needed
  train_features <- as.data.frame(lapply(train_features, as.numeric))
  test_features  <- as.data.frame(lapply(test_features, as.numeric))
  
  # Scale only continuous features
  train_scaled <- scale(train_features[, cont_cols, drop = FALSE])
  test_scaled  <- scale(test_features[, cont_cols, drop = FALSE],
                        center = attr(train_scaled, "scaled:center"),
                        scale  = attr(train_scaled, "scaled:scale"))
  
  # Combine scaled and unscaled features
  train_final <- cbind(train_id,
                       train_features[, binary_cols, drop = FALSE],
                       as.data.frame(train_scaled))
  test_final  <- cbind(test_id,
                       test_features[, binary_cols, drop = FALSE],
                       as.data.frame(test_scaled))
  
  # Keep column order consistent
  train_final <- train_final[, c(names(train_id), names(train_features))]
  test_final  <- test_final[, c(names(test_id), names(test_features))]
  
  return(list(train = train_final, test = test_final))
}

# function to determine which dataset to load 
load_dataset_by_path <- function(output_path) {
  # Determine which keyword is present
  if (grepl("complete_case", output_path)) {
    # message("Detected complete-case analysis")
    data <- NULL
    
  } else if (grepl("imp_cart", output_path)) {
    message("Detected categorical imputation")
    data <- readRDS("data/pheno_sleep_trait_imputed_cart.rds")
    
  } else if (grepl("imp_rf", output_path)) {
    message("Detected random forest imputation")
    data <- readRDS("data/pheno_sleep_trait_imputed_rf.rds")
    
  } else {
    stop("No recognized keyword found in output_path.")
  }
  
  return(data)
}

generate_ari_nmi_output<-function(cluster_table,dataset_name,parent_path){
  
  # Remove id column
  clustering_df <- cluster_table[, -1]
  
  # Get method names
  method_names <- colnames(clustering_df)
  n_methods <- length(method_names)
  
  # Initialize empty matrix to store ARI values
  ari_matrix <- matrix(NA, nrow = n_methods, ncol = n_methods,
                       dimnames = list(method_names, method_names))
  
  # Loop over all pairs of methods to compute ARI
  for (i in 1:n_methods) {
    for (j in i:n_methods) {
      ari <- adjustedRandIndex(clustering_df[[i]], clustering_df[[j]])
      ari_matrix[i, j] <- ari
      ari_matrix[j, i] <- ari  # fill the symmetric entry
    }
  }
  write.csv(ari_matrix,file=paste0(parent_path,"ari_matrix_",dataset_name,".csv"),row.names = FALSE)
  
  # Plot
  pheatmap_ari<-pheatmap::pheatmap(ari_matrix, display_numbers = TRUE, color = colorRampPalette(c("white", "steelblue"))(100))
  ggsave(pheatmap_ari, file =paste0(parent_path,"ari_matrix_heatmap_",dataset_name,".pdf"), width = 14, height = 8, units = "in")
  ggsave(pheatmap_ari, file =paste0(parent_path,"ari_matrix_heatmap_",dataset_name,".png"), width = 14, height = 8, units = "in") 
  
  # Create empty NMI matrix
  nmi_matrix <- matrix(NA, nrow = n_methods, ncol = n_methods,
                       dimnames = list(method_names, method_names))
  
  # Loop to compute NMI
  for (i in 1:n_methods) {
    for (j in i:n_methods) {
      nmi <- NMI(clustering_df[[i]], clustering_df[[j]])
      nmi_matrix[i, j] <- nmi
      nmi_matrix[j, i] <- nmi
    }
  }
  
  # Show rounded NMI matrix
  # print(round(nmi_matrix, 3))
  write.csv(nmi_matrix,file=paste0(parent_path,"nmi_matrix_",dataset_name,".csv"),row.names = FALSE)
  
  pheatmap_nmi<-pheatmap::pheatmap(nmi_matrix, display_numbers = TRUE, color = colorRampPalette(c("white", "steelblue"))(100))
  ggsave(pheatmap_nmi, file =paste0(parent_path,"nmi_matrix_heatmap_",dataset_name,".pdf"), width = 14, height = 8, units = "in")
  ggsave(pheatmap_nmi, file =paste0(parent_path,"nmi_matrix_heatmap_",dataset_name,".png"), width = 14, height = 8, units = "in") 
  
} 


# function to merge two table 1 (sampling weighted and nonweighted) and to write into a csv. specific to HCHS/SOL
merge_table1<-function(tbl_nonweight,tbl_weight,out_path){
  # options(stringsAsFactors = FALSE)
  tbl_weight<-as.data.frame(tbl_weight, stringsAsFactors = FALSE)
  tbl_nonweight<-as.data.frame(tbl_nonweight, stringsAsFactors = FALSE)
  new_tbl<-tbl_weight # use the weighted table as base (including the p, test, missing)
  rownames(new_tbl)<-rownames(tbl_nonweight)
  if (ncol(tbl_weight)==2){
    end_col<-1
  } else {
    end_col<-ncol(tbl_weight)-2
  }
  for (i in 1:end_col){ # loop over each strata
    for (j in 1:nrow(tbl_weight)){ # loop over each row
      if (stringr::str_detect(rownames(tbl_weight)[j],"mean..SD")){ # if "mean  (SD)" is detected in the rowname
        new_tbl[j,i]<-new_tbl[j,i] # then don't modify the weighted table
      } else if (stringr::str_detect(new_tbl[j,i],"^\\s+$")) { # if the cell is empty (only contains white spaces)
        new_tbl[j,i]<-new_tbl[j,i]
      } else { 
        if (str_split_fixed(tbl_nonweight[j,i], '[(]', 2)[,2]==""){ # if no percentage is calculated (for the "n" row)
          new_tbl[j,i]<-tbl_nonweight[j,i] # then paste only the nonweighted count number
        } else { # otherwise stitch the count from the nonweighted and the percentage from the weighted together
          new_tbl[j,i]<-paste0(str_split_fixed(tbl_nonweight[j,i], '[(]', 2)[,1],"(",str_split_fixed(tbl_nonweight[j,i], '[(]', 2)[,2])
        }
        
      }
    }
  }
  write.csv(new_tbl, file = out_path)
}

# updated function to merge two table 1 (weighted and nonweighted) and to write into a csv, and then merge with full variable labels
merge_table1_label<-function(tbl_nonweight,tbl_weight,tbl_label,out_path){
  # options(stringsAsFactors = FALSE)
  tbl_weight<-as.data.frame(tbl_weight, stringsAsFactors = FALSE)
  tbl_nonweight<-as.data.frame(tbl_nonweight, stringsAsFactors = FALSE)
  new_tbl<-tbl_weight # use the weighted table as base (including the p, test, missing)
  rownames(new_tbl)<-rownames(tbl_nonweight)
  if (ncol(tbl_weight)==2){
    end_col<-1
  } else {
    end_col<-ncol(tbl_weight)-2
  }
  for (i in 1:end_col){ # loop over each strata
    for (j in 1:nrow(tbl_weight)){ # loop over each row
      if (stringr::str_detect(rownames(tbl_weight)[j],"mean..SD")){ # if "mean  (SD)" is detected in the rowname
        new_tbl[j,i]<-new_tbl[j,i] # then don't modify the weighted table
      } else if (stringr::str_detect(new_tbl[j,i],"^\\s+$")) { # if the cell is empty (only contains white spaces)
        new_tbl[j,i]<-new_tbl[j,i]
      } else { 
        if (str_split_fixed(tbl_nonweight[j,i], '[(]', 2)[,2]==""){ # if no percentage is calculated (for the "n" row)
          new_tbl[j,i]<-tbl_nonweight[j,i] # then paste only the nonweighted count number
        } else { # otherwise stitch the count from the nonweighted and the percentage from the weighted together
          new_tbl[j,i]<-paste0(str_split_fixed(tbl_nonweight[j,i], '[(]', 2)[,1],"(",str_split_fixed(tbl_nonweight[j,i], '[(]', 2)[,2])
        }
        
      }
    }
  }
  row.names(new_tbl)=row.names(tbl_label)
  write.csv(new_tbl, file = out_path)
}

