

group_ages <- function(df, age_range, filter1_col='gender' , filter1='Female', filter2_col='drugs', filter2='female_hormones'){
  age_grouped = with(df, ifelse(
    get(filter1_col) == filter1 & get(filter2_col) == filter2,
    paste0(floor(age / age_range) * age_range, "-", floor(age / age_range) * age_range + (age_range - 1)),
    as.character(age)  # Keep exact age for others
  ))
}

add_age_labels <- function(df, age_col = "age", label_col = "age_label") {
  df[[label_col]] <- NA
  even_age_idx <- df[[age_col]] %% 2 == 0
  df[even_age_idx, label_col] <- df[even_age_idx, age_col]
  
  # Remove labels that are not multiples of 10
  ageremove <- setdiff(17:80, seq(20, 80, by = 10))
  df[df[[label_col]] %in% ageremove, label_col] <- NA
  
  return(df)
}

aggregate_and_pca <- function(df, vlist, fun, return_data = FALSE, weights = NULL) {
  
  if (!is.null(weights)) {
    unique_combines <- unique(df$combine)
    df1m <- data.frame(Group.1 = unique_combines)
    
    # Weighted mean for each variable + age
    for (var in c(vlist, "age")) {
      df1m[[var]] <- sapply(unique_combines, function(grp) {
        idx <- df$combine == grp
        weighted.mean(df[[var]][idx], df[[weights]][idx], na.rm = FALSE)
      })
    }
    

  } else {
    
    # unweighted aggregation
    df1m <- aggregate(df[, c(vlist, "age")],
                      by = list(df$combine),
                      FUN = fun)
  }
  
  
  df1m$age <- round(df1m$age)
  df1m$gender_pop <- as.factor(sub(".*£", "", df1m$Group.1))
  df1m$gender <- as.factor(sub("=.*", "", df1m$gender_pop))
  df1m$population <- as.character(sub(".*=", "", df1m$Group.1))
  
  # Add N
  combine_counts <- as.data.frame(table(df$combine))
  names(combine_counts) <- c("combine", "n")
  df1m <- merge(df1m, combine_counts,
                by.x = "Group.1",
                by.y = "combine",
                all.x = TRUE)
  
  # Add age labels
  df1m <- add_age_labels(df1m, age_col = "age", label_col = "age_label")
  
  
  data <- df1m[, vlist]
  row.names(data) <- df1m[, "Group.1"]
  
  # avoid conflict with object named "age"
  data <- data[, which(sapply(data, function(x) var(x, na.rm = TRUE)) > 0)]
  
  
  data.pca <- prcomp(data, scale. = TRUE)
  
  if (return_data) {
    return(list(df1m = df1m, data = data))
  } else {
    return(list(df1m = df1m, pca = data.pca))
  }
}

get_cos2_melted <- function(pca_result, dims = c(1, 2)) {
  # Extract cos2 for the specified dimensions
  cos2 <- get_pca_var(pca_result)$cos2[, dims, drop = FALSE]
  # Convert to data frame and order by the first dimension
  cos2 <- as.data.frame(cos2[order(cos2[,1], decreasing = TRUE),])
  cos2$name <- row.names(cos2)
  # Melt for long format
  cos2m <- melt(cos2, id.vars = 'name', measure.vars = paste0("Dim.", dims))
  # Clean up variable names (optional: remove trailing text in parentheses)
  cos2m$name <- sub(' \\(.*', '', cos2m$name)
  # Preserve order for plotting
  cos2m <- cos2m %>%
    arrange(variable) %>%
    mutate(name = fct_inorder(name))
  return(cos2m)
}

get_coords <- function(data.pca, n_dimensions = 2, df1m) {
  coords = as.data.frame(get_pca_ind(data.pca)$coord[,1:n_dimensions])
  coords$Group.1 = row.names(coords)
  coords = merge(coords, df1m[,c('Group.1','gender','age','gender_pop','population')], by='Group.1', all.x = TRUE)
  return(coords)
}

calculate_speed_by_group <- function(df, group_col, x_col = "Dim.1", y_col = "Dim.2") {
  group_sym <- sym(group_col)
  x_sym <- sym(x_col)
  y_sym <- sym(y_col)
  
  df <- df %>%
    arrange(!!group_sym, age) %>%
    group_by(!!group_sym) %>%
    mutate(
      speed = sqrt((!!x_sym - lag(!!x_sym))^2 + 
                     (!!y_sym - lag(!!y_sym))^2)
    ) %>%
    ungroup()
  
  return(df)
}

calculate_weighted_speed_by_group <- function(df, group_col, 
                                              x_col = "Dim.1", 
                                              y_col = "Dim.2",
                                              w_x = 1, 
                                              w_y = 1) {
  group_sym <- sym(group_col)
  x_sym <- sym(x_col)
  y_sym <- sym(y_col)
  
  df <- df %>% 
    arrange(!!group_sym, age) %>% 
    group_by(!!group_sym) %>% 
    mutate( speed = sqrt( 
      w_x * ((!!x_sym - lag(!!x_sym))^2) + w_y * ((!!y_sym - lag(!!y_sym))^2) ) ) %>% 
    ungroup()
  return(df)
}

compute_age_gap <- function(df, population_col, match_var = "value") {
  
  subset <- df %>% filter(.data[[population_col]] != "total")
  total_df <- df %>% filter(.data[[population_col]] == "total")
  
  find_closest_match <- function(row, total_df, match_var) {
    
    gender_val <- row$gender
    metric_val <- row[[match_var]]
    
    total_subset <- total_df %>%
      filter(gender == gender_val)
    
    closest_row <- total_subset %>%
      mutate(diff = abs(.data[[match_var]] - metric_val)) %>%
      arrange(diff) %>%
      slice(1)
    
    tibble(matched_age = closest_row$age)
  }
  
  subset_matches <- subset %>%
    rowwise() %>%
    mutate(match = list(find_closest_match(cur_data(), total_df, match_var))) %>%
    unnest(cols = c(match)) %>%
    ungroup()
  
  subset_matches$age_gap <- subset_matches$matched_age - subset_matches$age
  
  return(subset_matches)
}


rmse <- function(actual, predicted) {
  sqrt(mean((actual - predicted)^2))
}

generate_test_splits <- function(df) {
  splits <- list()
  for (i in 1:3) {
    test_idxs <- which(df$age %% 3 == i %% 3)
    train_idxs <- setdiff(1:nrow(df), test_idxs)
    splits[[i]] <- list(train = df[train_idxs, ], test = df[test_idxs, ])
  }
  return(splits)
}

fit_segmented_model <- function(train, npsi, response_col, n_starts = 5, jitter_width = 3, min_distance = 3) {
  
  # If no breakpoints are requested, fit a simple linear model
  if (npsi == 0) {
    formula <- as.formula(paste(response_col, "~ age"))
    model <- lm(formula, data = train)
    return(list(model, 0))
  }
  
  # Subset required columns
  train <- train[, c(response_col, "age"), drop = FALSE]
  formula <- as.formula(paste(response_col, "~ age"))
  
  # Base linear model
  base_model <- tryCatch(
    lm(formula, data = train),
    error = function(e) NULL
  )
  if (is.null(base_model)) return(list(NA, NA))
  
  # Fixed age domain
  age_range <- range(train$age, na.rm = TRUE)
  
  # Generate starting values with jitter
  base_psi <- seq(age_range[1], age_range[2], length.out = npsi + 2)[-c(1, npsi + 2)]
  start_psi_list <- lapply(1:n_starts, function(i) {
    jittered <- base_psi + runif(npsi, -jitter_width, jitter_width)
    # Keep breakpoints inside age_range
    pmin(pmax(jittered, age_range[1] + 1), age_range[2] - 1)
  })
  
  best_model <- NA
  best_npsi <- NA
  best_rmse <- Inf
  
  for (psi_try in start_psi_list) {
    seg_model <- tryCatch({
      model <- segmented(base_model, seg.Z = ~ age, psi = psi_try)
      if (!inherits(model, "segmented")) return(NULL)
      # Check minimum distance between estimated breakpoints
      est_psi <- sort(model$psi[, "Est."])
      if (any(diff(est_psi) < min_distance)) return(NULL)  # reject this fit
      # RMSE on training data
      preds <- predict(model, newdata = train)
      rmse_val <- sqrt(mean((train[[response_col]] - preds)^2, na.rm = TRUE))
      list(model, length(model$psi[, "Est."]), rmse_val)
    }, error = function(e) NULL)
    
    if (!is.null(seg_model) && seg_model[[3]] < best_rmse) {
      best_model <- seg_model[[1]]
      best_npsi <- seg_model[[2]]
      best_rmse <- seg_model[[3]]
    }
  }
  
  # Fallback to automatic npsi if all jittered starts fail
  if (is.null(seg_model)) {
    seg_model <- tryCatch({
      model <- segmented(base_model, seg.Z = ~ age, npsi = npsi)
      list(model, length(model$psi[, "Est."]))
    }, error = function(e2) list(NA, NA))
  }
  
  return(seg_model)
}


fit_polynomial_model <- function(train, degree, response_col) {
  train <- train[, c(response_col, "age"), drop = FALSE]
  formula <- as.formula(paste(response_col, "~ poly(age,", degree, ", raw = FALSE)"))
  
  model <- tryCatch(
    lm(formula, data = train),
    error = function(e) {
      message("Error fitting polynomial model: ", conditionMessage(e))
      return(NULL)
    }
  )
  
  if (is.null(model)) {
    return(list(NA, NA))
  }
  
  return(list(model, degree))
}

calculate_rmse = function(model, test, response_col){
  test <- test[, c(response_col, "age"), drop = FALSE]
  preds <- tryCatch(
    predict(model, newdata = test),
    error = function(e) return(rep(NA, nrow(test)))
  )
  return(rmse(test[[response_col]], preds))
}

evaluate_model_rmse <- function(df, model_func, param_values, response_col = "Dim.1", model_type,
                                group_label = NA) {
  results <- data.frame()
  df_splits <- generate_test_splits(df)
  
  for (param in param_values) {
    for (i in 1:3) {
      train <- df_splits[[i]]$train
      test <- df_splits[[i]]$test
      
      model_list = model_func(train, param, response_col)
      model = model_list[[1]]
      param_used = model_list[[2]]
      if (is.null(param_used)) param_used <- NA
      rmse_val = calculate_rmse(model, test, response_col)
      
      results <- rbind(results, data.frame(
        param = param,
        param_used = param_used,
        repetition = i,
        rmse = rmse_val,
        model = model_type,
        group = group_label,
        response = response_col
      ))
    }
  }
  return(results)
}

run_model_comparisons <- function(coords,
                                  npsi_values = 1:10,
                                  degrees = 1:10,
                                  dimensions = 1:2,
                                  group_var = "gender") {
  # Ensure grouping variable exists
  if (!group_var %in% names(coords)) {
    stop(paste("Column", group_var, "not found in coords"))
  }
  
  # Preserve the original levels
  coords[[group_var]] <- factor(coords[[group_var]], levels = unique(coords[[group_var]]))
  
  groups <- unique(coords[[group_var]])
  all_results <- NULL
  
  for (grp in groups) {
    # Subset without dropping factor levels
    coords_group <- coords[coords[[group_var]] == grp, , drop = FALSE]
    
    for (d in dimensions) {
      response_col <- paste0("Dim.", d)
      
      # Segmented model
      seg_results <- evaluate_model_rmse(
        coords_group, 
        fit_segmented_model, 
        npsi_values, 
        response_col, 
        model_type = "segmented", 
        group_label = grp
      )
      
      # Polynomial model
      poly_results <- evaluate_model_rmse(
        coords_group, 
        fit_polynomial_model, 
        degrees, 
        response_col, 
        model_type = "polynomial", 
        group_label = grp
      )
      
      temp <- rbind(seg_results, poly_results)
      
      if (is.null(all_results)) {
        all_results <- temp
      } else {
        all_results <- rbind(all_results, temp)
      }
    }
  }
  
  return(all_results)
}


summarise_mean_rmse <- function(full_results_df) {
  full_results_df %>%
    group_by(model, group, response, param) %>%
    summarise(mean_rmse = mean(rmse, na.rm = TRUE), .groups = "drop")
}


test_store_segmented_models <- function(coords, selected_model_dict, fit_segmented_model_func, group_col) {
  models <- list()
  group_sym <- rlang::sym(group_col)
  
  for (grp in names(selected_model_dict)) {
    train <- coords %>% filter(!!group_sym == grp)
    models[[grp]] <- list()  # Initialize sublist
    
    for (dim in names(selected_model_dict[[grp]])) {
      param <- selected_model_dict[[grp]][[dim]]$param
      
      # Try model
      model_list <- fit_segmented_model_func(train, npsi = param, response_col = dim)
      model <- model_list[[1]]
      
      # Reduce npsi if it fails
      while ((is.null(model) || (length(model) == 1 && is.na(model))) && param > 0) {
        message(sprintf("%s_%s - npsi: %d failed, trying with npsi = %d",
                        grp, dim, param, param - 1))
        param <- param - 1
        model_list <- fit_segmented_model_func(train, npsi = param, response_col = dim)
        model <- model_list[[1]]
      }
      
      message(sprintf("%s_%s - final npsi: %d", grp, dim, param))
      
      # Store final param and model
      selected_model_dict[[grp]][[dim]]$param <- param
      models[[grp]][[dim]] <- model
    }
  }
  
  return(list(models = models, updated_dict = selected_model_dict))
}


predict_segmented_models <- function(coords, models, selected_model_dict, group_col) {
  age_grid <- seq.int(min(coords$age), max(coords$age))
  predicted_values <- list()
  group_sym <- rlang::sym(group_col)
  
  for (grp in names(selected_model_dict)) {
    predicted_values[[grp]] <- list()
    for (dim in names(selected_model_dict[[grp]])) {
      model <- models[[grp]][[dim]]
      
      # Skip invalid models
      if (is.null(model) || (length(model) == 1 && is.na(model))) {
        next
      }
      
      # Create prediction data frame with age + group col
      pred_df <- data.frame(age = age_grid)
      pred_df[[group_col]] <- factor(grp, levels = unique(coords[[group_col]]))
      
      preds <- tryCatch(
        predict(model, newdata = pred_df),
        error = function(e) return(rep(NA, length(age_grid)))
      )
      
      predicted_values[[grp]][[dim]] <- data.frame(
        age = age_grid,
        group = grp,
        dim = dim,
        value = preds
      )
    }
  }
  
  coords_predicted <- predicted_values %>%
    map_dfr(~ bind_rows(.x), .id = group_col) %>%
    pivot_wider(names_from = "dim", values_from = "value") %>%
    arrange(!!group_sym, age)
  
  return(coords_predicted)
}

compute_anova_percent_contributions <- function(coords, selected_model_dict) {
  # Initialize empty list to store ANOVA results
  anova_data <- list()
  
  # Loop over each dimension (e.g., Dim.1, Dim.2)
  for (dim in names(selected_model_dict$Male)) {
    # Get breakpoints for each gender
    npsi_male   <- selected_model_dict$Male[[dim]]$param
    npsi_female <- selected_model_dict$Female[[dim]]$param
    
    # Use the minimum of the two
    npsi_combined <- min(npsi_male, npsi_female, na.rm = TRUE)
    cat("Fitting combined model for", dim, "with npsi =", npsi_combined, "\n")
    
    # Create formula: response ~ age * gender
    formula_combined <- as.formula(paste(dim, "~ age * gender"))
    
    base_model <- lm(formula_combined, data = coords)
    seg_model <- segmented(base_model, seg.Z = ~ age, npsi = npsi_combined)
    
    # Get ANOVA and tidy up
    anova_results <- anova(seg_model)
    anova_results$factor <- rownames(anova_results)
    anova_results$dim <- dim
    
    anova_data[[dim]] <- anova_results
  }
  
  # Combine all into one data frame
  anova_df <- bind_rows(anova_data)
  
  # Calculate % variance explained for each key factor
  anova_percent <- anova_df %>%
    filter(factor %in% c("age", "gender", "age:gender")) %>%
    group_by(dim) %>%
    mutate(percent = 100 * `Sum Sq` / sum(`Sum Sq`)) %>%
    ungroup()
  
  return(anova_percent)
}


predict_model_over_grid <- function(df, model, x_col, y_cols = NULL) {
  # Create a grid of x values to predict over
  x_grid <- seq.int(min(df[[x_col]], na.rm = TRUE),
                    max(df[[x_col]], na.rm = TRUE))
  
  # Try to predict
  preds <- tryCatch(
    predict(model, newdata = setNames(data.frame(x_grid), x_col)),
    error = function(e) rep(NA, length(x_grid))
  )
  
  # Output as data frame
  result <- data.frame(
    x = x_grid,
    predicted = preds
  )
  names(result)[1] <- x_col  # Rename x column to match input
  
  return(result)
}

extract_breakpoints <- function(fitted_models) {
  breakpoint_list <- list()
  
  for (gender in names(fitted_models)) {
    for (dim in names(fitted_models[[gender]])) {
      model <- fitted_models[[gender]][[dim]]
      
      # Check if model has breakpoints
      if (!is.null(model$psi)) {
        bp <- model$psi[, "Est."]
        bp_se <- model$psi[, "St.Err"]
        bp_names <- rownames(model$psi)
        
        breakpoint_list[[paste(gender, dim, sep = "_")]] <- data.frame(
          gender = gender,
          dim = dim,
          breakpoint_name = bp_names,
          breakpoint_value = as.numeric(bp),
          breakpoint_se = as.numeric(bp_se)
        )
      }
    }
  }
  
  # Combine all into one dataframe
  breakpoint_df <- dplyr::bind_rows(breakpoint_list)
  return(breakpoint_df)
}

euclidean_distance <- function(ax,ay,bx,by) {
  return(sqrt((ax - bx)^2 + (ay - by)^2))
}

euclidean_distance_between_ages <-function(df, filter_column, filter_a, filter_b, x_col='Dim.1', y_col='Dim.2') {
  # Filter the data for the two groups
  group_a <- df[df[[filter_column]] == filter_a, ]
  group_b <- df[df[[filter_column]] == filter_b, ]
  
  # Check that both groups have data
  if (nrow(group_a) == 0 || nrow(group_b) == 0) {
    warning("One or both groups are empty.")
    return(NA)
  }
  
  # Ensure both groups have the same ages
  common_ages <- intersect(group_a$age, group_b$age)
  group_a <- group_a[group_a$age %in% common_ages, ]
  group_b <- group_b[group_b$age %in% common_ages, ]
  
  # Calculate Euclidean distance for each age
  distances <- mapply(euclidean_distance,
                      ax = group_a[[x_col]],
                      ay = group_a[[y_col]],
                      bx = group_b[[x_col]],
                      by = group_b[[y_col]])
  distances <- as.data.frame(cbind(distances, group_a$age))
  names(distances) = c('distance', 'age')
  return(distances)
}

find_closest_match <- function(nonchronic_row, total_df) {
  gender <- nonchronic_row$gender
  speed_val <- nonchronic_row$speed_accumulated
  
  # Subset total population for same gender
  total_subset <- total_df %>% filter(gender == !!gender)
  
  # Find the row with the minimum absolute difference in accumulated speed
  closest_row <- total_subset %>%
    mutate(speed_diff = abs(speed_accumulated - speed_val)) %>%
    arrange(speed_diff) %>%
    slice(1)
  
  return(tibble(matched_age = closest_row$age))
}

add_phase_from_age <- function(
    df,
    breakpoints,
    age_col = "age",
    phase_prefix = "phase_",
    right = FALSE
) {
  breaks <- c(-Inf, sort(breakpoints), Inf)
  labels <- paste0(phase_prefix, seq_len(length(breaks) - 1))
  
  df$phase <- cut(
    df[[age_col]],
    breaks = breaks,
    labels = labels,
    right = right
  )
  
  df$phase <- as.character(df$phase)
  df
}


agg_and_pca_total_and_subset <- function(
    laboratory_bloods,
    df_status,
    vlist,
    readable_value_change_list,
    weight_col = "exam_2y_wgts",
    status_col = "status",
    status_subset = "subset",
    n_dimensions = 2
) {
  
  ## ---- merge + prep (total population) ----
  df1 <- merge(
    laboratory_bloods,
    df_status[, c("SEQN", status_col)],
    by = "SEQN",
    all.x = FALSE,
    all.y = FALSE
  )
  
  df1$combine <- paste0(df1$age, "£", df1$gender, "=total")
  
  ## ---- aggregate + PCA base data ----
  result_list <- aggregate_and_pca(
    df1,
    vlist,
    fun = mean,
    weights = weight_col,
    return_data = TRUE
  )
  
  df1m <- result_list[[1]]
  data <- result_list[[2]]
  row.names(data) <- df1m[, "Group.1"]
  
  # remove zero-variance variables
  data <- data[, apply(data, 2, var) > 0, drop = FALSE]
  vlist <- names(data)
  
  ## ---- scaling parameters ----
  scalar <- data.frame(
    variable = vlist,
    mean = colMeans(data),
    sd = apply(data, 2, sd)
  )
  
  # scale PCA training data
  if (all(vlist == scalar$variable)) {
    for (c in seq_along(vlist)) {
      data[, c] <- (data[, c] - scalar$mean[c]) / scalar$sd[c]
    }
  }
  
  ## ---- PCA ----
  data.pca <- prcomp(data, scale. = FALSE)
  
  ## ---- subset population ----
  df2 <- df1[df1[[status_col]] == status_subset, ]
  df2$combine <- paste0(df2$age, "£", df2$gender, "=", df2[[status_col]])
  
  if (!is.null(weight_col)){
    unique_combines <- unique(df2$combine)
    df2m <- data.frame(Group.1 = unique_combines)
    
    # Weighted mean for each variable + age
    for (var in c(vlist, "age")) {
      df2m[[var]] <- sapply(unique_combines, function(grp) {
        idx <- df2$combine == grp
        weighted.mean(df2[[var]][idx], df2[[weight_col]][idx], na.rm = FALSE)
      })
    }
    

  } else {
    
    # unweighted aggregation
    df2m <- aggregate(df2[, c(vlist, "age")],
                      by = list(df2$combine),
                      FUN = fun)
  }
  row.names(df2m) <- df2m$Group.1
  
  df2m$age <- as.numeric(sub("£.*", "", df2m$Group.1))
  df2m$gender_pop <- as.factor(sub(".*£", "", df2m$Group.1))
  df2m$gender <- as.factor(sub("=.*", "", df2m$gender_pop))
  df2m$population <- sub(".*=", "", df2m$Group.1)
  
  datanew <- df2m[, vlist, drop = FALSE]
  
  # scale new data using original scalar
  if (all(vlist == scalar$variable)) {
    for (c in seq_along(vlist)) {
      datanew[, c] <- (datanew[, c] - scalar$mean[c]) / scalar$sd[c]
    }
  }
  
  ## ---- project subset into PCA space ----
  predicted <- as.data.frame(predict(data.pca, datanew))
  predicted$Group.1 <- row.names(datanew)
  
  predicted <- merge(
    predicted,
    df2m[, c("Group.1", "gender", "age", "gender_pop", "population")],
    by = "Group.1",
    all.x = TRUE
  )
  
  predicted$Dim.1 <- predicted$PC1
  predicted$Dim.2 <- predicted$PC2
  
  ## ---- coordinates + eigenvalues ----
  coords <- get_coords(data.pca, n_dimensions = n_dimensions, df1m)
  coords <- rbind(coords, predicted[, names(coords)])
  
  eigenvalues <- get_eig(data.pca)
  
  coords$age_sex <- paste0(coords$age, "_", coords$gender)
  
  ## ---- readable labels ----
  
  for (i in seq_along(readable_value_change_list[[1]])) {
    coords[coords$gender_pop == readable_value_change_list[[1]][i], "gender_pop_readable"] <-
      readable_value_change_list[[2]][i]
  }
  
  coords <- add_age_labels(coords, age_col = "age", label_col = "age_label")
  
  coords <- add_phase_from_age(
    coords,
    age_col = "age",
    breakpoints = distance_breakpoints,
    phase_prefix = "phase_",
    right = FALSE
  )
  
  ## ---- return ----
  list(
    pca = data.pca,
    coords = coords,
    eigenvalues = eigenvalues,
    scalar = scalar,
    vlist = vlist
  )
}

compute_gender_distance_change <- function(
    coords,
    female_all,
    male_all,
    female_subset,
    male_subset,
    distance_breakpoints,
    distance_ratio = TRUE,
    x_col = "Dim.1",
    y_col = "Dim.2"
) {
  
  ## ---- total population distance ----
  gender_distance_total <- euclidean_distance_between_ages(
    df = coords,
    filter_column = "gender_pop",
    filter_a = female_all,
    filter_b = male_all,
    x_col = x_col,
    y_col = y_col
  )
  names(gender_distance_total)[names(gender_distance_total) == "distance"] <-
    "distance_total"
  
  ## ---- subset population distance ----
  gender_distance_subset <- euclidean_distance_between_ages(
    df = coords,
    filter_column = "gender_pop",
    filter_a = female_subset,
    filter_b = male_subset,
    x_col = x_col,
    y_col = y_col
  )
  names(gender_distance_subset)[names(gender_distance_subset) == "distance"] <-
    "distance_subset"
  
  ## ---- merge + change ----
  gender_distance <- merge(
    gender_distance_total,
    gender_distance_subset,
    by = "age"
  )
  
  gender_distance$distance_change <-
    gender_distance$distance_subset - gender_distance$distance_total
  
  if (distance_ratio) {
    gender_distance$distance_change <-
      gender_distance$distance_change / gender_distance$distance_total
  }
  
  ## ---- phase assignment ----
  gender_distance <- add_phase_from_age(gender_distance,
                                        age_col = "age",
                                        breakpoints = distance_breakpoints,
                                        phase_prefix = "phase_",
                                        right = FALSE)
  
  ## ---- mean change per phase ----
  phase_means <- aggregate(
    distance_change ~ phase,
    data = gender_distance,
    FUN = mean,
    na.rm = TRUE
  )
  names(phase_means)[names(phase_means) == "distance_change"] <-
    "mean_phase_distance_change"
  
  gender_distance <- merge(
    gender_distance,
    phase_means,
    by = "phase",
    all.x = TRUE
  )
  
  gender_distance
}

compute_phase_vectors <- function(
    coords_df,
    distance_breakpoints,
    age_col = "age",
    gender_col = "gender",
    population_col = "population",
    total_population_value = "total",
    dim1_col = "Dim.1",
    dim2_col = "Dim.2",
    age_sex_col = "age_sex"
) {
  
  ## 1. Create age-to-age segments (ordered by age)
  
  
  pop_values = unique(coords_df[[population_col]])
  if(!(total_population_value %in% pop_values & length(pop_values) == 2 )){
    stop("Error: population_col must contain exactly two unique values,
         one of which is defined as the total_population_value")
    }
  
  segments_df <- coords_df %>%
    arrange(
      .data[[age_sex_col]],
      .data[[age_col]],
      .data[[population_col]] != total_population_value
    ) %>%
    group_by(.data[[age_sex_col]]) %>%
    mutate(
      x_end = lead(.data[[dim1_col]]),
      y_end = lead(.data[[dim2_col]])
    ) %>%
    filter(!is.na(x_end)) %>%
    ungroup() %>%
    mutate(
      d_dim1 = x_end - .data[[dim1_col]],
      d_dim2 = y_end - .data[[dim2_col]],
      shift_length = sqrt(d_dim1^2 + d_dim2^2)
    )
  
  ## 2. Assign age phases

  
  segments_df <- add_phase_from_age(
    segments_df,
    age_col = age_col,
    breakpoints = distance_breakpoints,
    phase_prefix = "phase_",
    right = FALSE
  )
  
  

  ## 3. Mean phase vectors (per gender × phase)

  
  phase_vectors_df <- segments_df %>%
    group_by(phase, .data[[gender_col]]) %>%
    summarise(
      n_segments = n(),
      start_age  = min(.data[[age_col]]),
      end_age    = max(.data[[age_col]]),
      
      mean_dim1_start = mean(.data[[dim1_col]], na.rm = TRUE),
      mean_dim2_start = mean(.data[[dim2_col]], na.rm = TRUE),
      mean_dim1_end   = mean(x_end, na.rm = TRUE),
      mean_dim2_end   = mean(y_end, na.rm = TRUE),
      
      mean_d_dim1 = mean(d_dim1, na.rm = TRUE),
      mean_d_dim2 = mean(d_dim2, na.rm = TRUE),
      
      .groups = "drop"
    )
  

  ## 4. Baseline age trajectory directions
  ##    (gender-specific, phase-specific)

  
  baseline_directions_df <- coords_df %>%
    filter(.data[[population_col]] == total_population_value) %>%
    add_phase_from_age(
      age_col = age_col,
      breakpoints = distance_breakpoints,
      phase_prefix = "phase_",
      right = FALSE
    ) %>%
    group_by(phase, .data[[gender_col]]) %>%
    summarise(
      age_slope_dim1 = coef(lm(.data[[dim1_col]] ~ .data[[age_col]]))[2],
      age_slope_dim2 = coef(lm(.data[[dim2_col]] ~ .data[[age_col]]))[2],
      .groups = "drop"
    ) %>%
    mutate(
      baseline_length = sqrt(age_slope_dim1^2 + age_slope_dim2^2),
      baseline_dx = age_slope_dim1 / baseline_length,
      baseline_dy = age_slope_dim2 / baseline_length
    )
  

  ## 5. Angle + magnitude of phase shifts

  
  phase_vectors_df <- phase_vectors_df %>%
    left_join(
      baseline_directions_df,
      by = c("phase", gender_col)
    ) %>%
    mutate(
      shift_length = sqrt(mean_d_dim1^2 + mean_d_dim2^2),
      
      cos_theta =
        (mean_d_dim1 * baseline_dx +
           mean_d_dim2 * baseline_dy) / shift_length,
      
      angle_deg =
        acos(pmax(pmin(cos_theta, 1), -1)) * 180 / pi
    )
  

  ## Return results

  
  return(list(
    segments = segments_df,
    phase_vectors = phase_vectors_df,
    baseline_directions = baseline_directions_df
  ))
}

plot_phase_vectors <- function(
    phase_vectors_df,
    baseline_directions_df,
    plot_title = "",
    plot_subtitle = "",
    gender_col = "gender",
    phase_col = "phase",
    dim1_delta_col = "mean_d_dim1",
    dim2_delta_col = "mean_d_dim2",
    baseline_dx_col = "baseline_dx",
    baseline_dy_col = "baseline_dy",
    arrow_scale = 1,
    base_size = 13
) {
  

  ## Baseline vectors (unit direction)

  
  baseline_plot_df <- baseline_directions_df %>%
    transmute(
      phase = .data[[phase_col]],
      gender = .data[[gender_col]],
      x = 0,
      y = 0,
      xend = .data[[baseline_dx_col]] * arrow_scale,
      yend = .data[[baseline_dy_col]] * arrow_scale,
      type = "Baseline"
    )
  

  ## Mean movement vectors (true magnitude)

  
  movement_plot_df <- phase_vectors_df %>%
    transmute(
      phase = .data[[phase_col]],
      gender = .data[[gender_col]],
      x = 0,
      y = 0,
      xend = .data[[dim1_delta_col]],
      yend = .data[[dim2_delta_col]],
      type = "Movement"
    )
  
  plot_df <- bind_rows(baseline_plot_df, movement_plot_df)
  

  ## Plot

  
  ggplot(plot_df) +
    geom_segment(
      aes(
        x = x, y = y,
        xend = xend, yend = yend,
        color = type,
        linetype = type
      ),
      linewidth = 1.2,
      arrow = arrow(length = unit(0.2, "cm"), type="closed")
    ) +
    facet_grid(
      rows = vars(gender),
      cols = vars(phase)
    ) +
    coord_equal() +
    theme_minimal(base_size = base_size) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle,
      x = "Dim.1",
      y = "Dim.2",
      color = "",
      linetype = ""
    )
}

plot_phase_vectors_combined <- function(
    phase_vectors_df,
    arrow_scale = 1,
    base_size = 13,
    title = ""
) {
  
  # Create a new column combining gender and type
  movement_plot_df <- phase_vectors_df %>%
    transmute(
      phase,
      gender,
      x = mean_dim1_start,
      y = mean_dim2_start,
      xend = mean_dim1_end,
      yend = mean_dim2_end,
      type = paste0(tolower(gender), "_movement")  # e.g., male_movement
    )
  
  baseline_plot_df <- phase_vectors_df %>%
    transmute(
      phase,
      gender,
      x = mean_dim1_start,
      y = mean_dim2_start,
      xend = mean_dim1_start + baseline_dx * arrow_scale,
      yend = mean_dim2_start + baseline_dy * arrow_scale,
      type = paste0(tolower(gender), "_baseline")  # e.g., female_baseline
    )
  
  # Combine
  plot_df <- bind_rows(movement_plot_df, baseline_plot_df)
  
  # Phase labels (centered at mean end positions)
  phase_labels <- phase_vectors_df %>%
    group_by(phase) %>%
    summarise(
      label_x = mean(mean_dim1_end, na.rm = TRUE),
      label_y = mean(mean_dim2_end, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Define colors
  color_values <- c(
    "male_movement" = "#E03603",
    "male_baseline" = "#03E0CA",
    "female_movement" = "#FF8903",
    "female_baseline" = "#1003FF"
  )
  
  # Plot
  ggplot(plot_df) +
    geom_segment(aes(x = x, y = y, xend = xend, yend = yend, color = type, linetype = type),
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed"),
                 size = 0.6) +
    geom_text(data = phase_labels, aes(x = label_x, y = label_y, label = phase),
              vjust = -0.5, size = base_size * 0.3) +
    theme_minimal(base_size = base_size) +
    labs(
      title = title,
      x = "PC1",
      y = "PC2",
      color = "",
      linetype = ""
    ) +
    scale_color_manual(values = color_values) +
    scale_linetype_manual(values = c(
      "male_movement" = "solid",
      "male_baseline" = "longdash",
      "female_movement" = "solid",
      "female_baseline" = "longdash"
    )) +
    coord_equal()
}

run_pca_comparison_pipeline <- function(
    df,
    vlist,
    readable_value_change_list,
    distance_breakpoints,
    params_npsi_values,
    params_degrees,
    colours_list,
    shapes_list,
    color_grad1,
    color_grad2,
    status_subset = "Normal",
    weight_col = "exam_2y_wgts",
    status_col = "status",
    selected_model = "segmented",
    n_dimensions = 2,
    plot_title = "",
    seed = 42
) {
  
  ## 1. Aggregation + PCA------------
  agg_pca_results <- agg_and_pca_total_and_subset(
    laboratory_bloods = df[, c("SEQN", "age", "gender", weight_col, vlist)],
    df_status = df[, c("SEQN", status_col)],
    vlist = vlist,
    readable_value_change_list = readable_value_change_list,
    weight_col = weight_col,
    status_col = status_col,
    status_subset = status_subset,
    n_dimensions = n_dimensions
  )
  
  vlist        <- agg_pca_results[["vlist"]]
  coords       <- agg_pca_results[["coords"]]
  data.pca     <- agg_pca_results[["data.pca"]]
  eigenvalues  <- agg_pca_results[["eigenvalues"]]
  
  # calculate relative change
  relative_change_results = compute_relative_year_distance(coords)
  relative_change_boxplot = relative_change_results$boxplot
  relative_change_poly = relative_change_results$relative_change_poly
  cumulative_distance_plot = relative_change_results$cumulative_distance_plot
  cumulative_distance_boxplot =relative_change_results$cumulative_distance_boxplot
  
  ## 2. Phase vectors -----
  results_phase_vectors <- compute_phase_vectors(
    coords,
    distance_breakpoints
  )
  
  ## 3. Figure F2A ----
  F2A <- ggplot() +
    geom_segment(
      data = results_phase_vectors[["segments"]],
      aes(x = Dim.1, y = Dim.2,
          xend = x_end, yend = y_end,
          colour = age),
      arrow = arrow(type = "closed", length = unit(0.15, "cm")),
      size = 0.4
    ) +
    geom_point(
      data = coords,
      aes(x = Dim.1, y = Dim.2,
          colour = age,
          shape = gender_pop_readable)
    ) +
    scale_colour_gradient(low = color_grad1, high = color_grad2) +
    scale_shape_manual(values = shapes_list) +
    geom_label_repel(
      data = coords,
      aes(x = Dim.1, y = Dim.2, label = age_label),
      max.overlaps = 10,
      size = 2,
      fill = fill_alpha("white", 0.5),
      colour = "grey35",
      box.padding = 0.5,
      label.padding = 0.15,
      point.padding = 0,
      force = 2,
      max.time = 1,
      na.rm = TRUE,
      min.segment.length = 0
    ) +
    labs(
      x = paste0("PC1 (", round(eigenvalues[1, "variance.percent"], 2), "%)"),
      y = paste0("PC2 (", round(eigenvalues[2, "variance.percent"], 2), "%)"),
      title = plot_title,
      shape = "Group:",
      colour = "Age (years):"
    ) +
    royall_theme() +
    theme(legend.position = "right")
  
    ## 4. Figure F2B ----

  F2B <- plot_phase_vectors_combined(
    results_phase_vectors[["phase_vectors"]],
    arrow_scale = 1
  ) +
    labs(title = plot_title) +
    royall_theme() +
    theme(legend.position = "right")
  

  ## 5. Gender distance analysis -----
  results_gender_distance <- compute_gender_distance_change(
    coords,
    female_all    = "Female=total",
    male_all      = "Male=total",
    female_subset = paste0("Female=", status_subset),
    male_subset   = paste0("Male=", status_subset),
    distance_breakpoints = distance_breakpoints,
    distance_ratio = TRUE,
    x_col = "Dim.1",
    y_col = "Dim.2"
  )
  
  melted_gender_distance <- melt(
    results_gender_distance,
    id.vars = c("age", "phase"),
    measure.vars = c("distance_total", "distance_subset"),
    variable.name = "population",
    value.name = "distance"
  )
  
  melted_gender_distance$population <- recode(
    as.character(melted_gender_distance$population),
    distance_total  = "Full Cohort",
    distance_subset = paste0(status_subset, " Subset")
  )
  melted_gender_distance$population <- factor(melted_gender_distance$population)
  
  ## 6. Figure F2C ----

  F2C <- ggplot(melted_gender_distance, aes(x = age, y = distance)) +
    geom_vline(
      data = data.frame(age = distance_breakpoints),
      aes(xintercept = age, linetype = "breakpoints"),
      size = 1
    ) +
    geom_point(aes(colour = population)) +
    royall_theme() +
    theme(legend.position = "right") +
    labs(
      x = "Age (years)",
      y = str_wrap("Distance between Males and Females (AU)", 25),
      colour = "Population:",
      linetype = "Breakpoints:"
    ) +
    scale_linetype_manual(values = c(breakpoints = "dashed"))
  
  ## 7. Figure SF2D ---- 

  comparisons <- list(c("Full Cohort", paste0(status_subset, " Subset")))
  
  SF2D <- ggplot(
    melted_gender_distance,
    aes(x = population, y = distance, fill = population)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 1, alpha = 0.6, color = "black") +
    stat_compare_means(
      method = "t.test",
      comparisons = comparisons,
      label = "p.signif",
      hide.ns = FALSE
    ) +
    facet_wrap(~ phase, scales = "free_x") +
    labs(
      x = "Cohort Type",
      y = "Distance between males and females (AU)",
      fill = "Cohort"
    ) +
    royall_theme() +
    scale_fill_manual(values = colours_list)
  
  ## 8. Model fitting -----

  set.seed(seed)
  
  model_results <- run_model_comparisons(
    coords,
    npsi_values = params_npsi_values,
    degrees = params_degrees,
    dimensions = 1:2,
    group_var = "gender_pop"
  )
  
  model_results$response <- as.factor(model_results$response)
  
  model_results_filtered <- model_results %>%
    group_by(model, group, response, param) %>%
    filter(sum(!is.na(rmse)) >= 2) %>%
    ungroup()
  
  model_results_mean <- summarise_mean_rmse(model_results_filtered)
  
  temp <- coords[!duplicated(coords[["gender_pop"]]),
                 c("gender_pop", "gender", "gender_pop_readable", "population")]
  temp$group <- temp$gender_pop
  
  model_results_mean <- merge(model_results_mean, temp, on = "gender_pop")
  
  best_by_population_dim_model <- model_results_mean %>%
    group_by(group, response, model) %>%
    filter(mean_rmse == min(mean_rmse, na.rm = TRUE)) %>%
    ungroup()
  
  selected_model_dict <- best_by_population_dim_model %>%
    filter(model == selected_model) %>%
    group_split(group) %>%
    setNames(unique(best_by_population_dim_model$group)) %>%
    lapply(function(df) split(df, df$response))
  
  res_gender_pop <- test_store_segmented_models(
    coords,
    selected_model_dict,
    fit_segmented_model,
    "gender_pop"
  )
  
  coords_predicted <- predict_segmented_models(
    coords,
    res_gender_pop$models,
    res_gender_pop$updated_dict,
    "gender_pop"
  )
  
  coords_predicted <- merge(coords_predicted, temp, on = "gender_pop")
  
  coords_predicted <- add_phase_from_age(
    coords_predicted,
    breakpoints = distance_breakpoints
  )
  
  coords_predicted <- calculate_weighted_speed_by_group(
    coords_predicted,
    group_col = "gender_pop",
    w_x = eigenvalues[1, "eigenvalue"],
    w_y = eigenvalues[2, "eigenvalue"]
  )
  
  ## 9. Figure F2F -----
  F2F <- ggplot(
    coords_predicted,
    aes(x = age, y = speed,
        color = gender_pop_readable,
        shape = gender_pop_readable)
  ) +
    geom_vline(
      data = data.frame(age = distance_breakpoints),
      aes(xintercept = age, linetype = "breakpoints"),
      size = 1,
      alpha = 0.2
    ) +
    geom_point() +
    geom_line() +
    labs(
      x = "Age (years)",
      y = str_wrap("Weighted Euclidean speed (AU)", 25)
    ) +
    royall_theme() +
    royall_legend_inside() +
    scale_color_manual(values = colours_list) +
    scale_shape_manual(values = shapes_list) +
    scale_linetype_manual(values = c(breakpoints = "dashed"))
  
  # 10: combining plots -----
  fix_title <- theme(
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0.5, size = 14, margin = margin(b = 10))
  )
  
  combined_plot <- arrangeGrob(
    F2A + ggtitle("A") + fix_title,
    F2B + ggtitle("B") + fix_title,
    F2C + ggtitle("C") + fix_title,
    SF2D + ggtitle("D") + fix_title,
    F2F + ggtitle("E") + fix_title,
    relative_change_boxplot + ggtitle("F") + fix_title,
    relative_change_poly + ggtitle("G") + fix_title,
    cumulative_distance_plot + ggtitle("H") + fix_title,
    ncol = 2,
    top = textGrob(
      plot_title,
      gp = gpar(fontsize = 16, fontface = "bold"),
      just = "center"
    )
  )
  ## 10. Return everything ----
  return(list(
    pca = list(
      vlist = vlist,
      coords = coords,
      data.pca = data.pca,
      eigenvalues = eigenvalues
    ),
    phase_vectors = results_phase_vectors,
    gender_distance = results_gender_distance,
    model_results = res_gender_pop,
    coords = coords,
    coords_predicted = coords_predicted,
    relative_change_results = relative_change_results,
    plots = list(
      pca = F2A,
      vectors = F2B,
      gender_distance = F2C,
      gender_distance_boxplot = SF2D,
      speed = F2F,
      combined_plot = combined_plot
    )
  ))
}

compute_relative_year_distance <- function(coords_df) {
  
  # Prepare data: identify total vs subset -----
  df <- coords_df %>%
    dplyr::mutate(
      type = ifelse(population == "total", "total", "subset")
    ) %>%
    dplyr::filter(!is.na(age))
  
  # Create lookup table for next-year TOTAL points -----
  next_totals <- df %>%
    dplyr::filter(population == "total") %>%
    dplyr::select(
      gender,
      age_next = age,
      Dim.1_next = Dim.1,
      Dim.2_next = Dim.2
    ) %>%
    dplyr::mutate(age_next = age_next - 1)
  
  # Join current year to next-year TOTAL -----
  distances <- df %>%
    dplyr::left_join(
      next_totals,
      by = c("gender" = "gender", "age" = "age_next")
    ) %>%
    dplyr::filter(!is.na(Dim.1_next))
  
  # Compute distances to next year -----
  distances <- distances %>%
    dplyr::mutate(
      distance = euclidean_distance(Dim.1, Dim.2, Dim.1_next, Dim.2_next)
    )
  
  # Compare subset vs total and compute relative change -----
  relative_change <- distances %>%
    dplyr::select(gender, age, type, distance) %>%
    tidyr::pivot_wider(
      names_from = type,
      values_from = distance,
      values_fill = NA
    ) %>%
    dplyr::filter(!is.na(total) & !is.na(subset)) %>%
    dplyr::mutate(
      relative_difference = (total - subset) / total
    )
  
  # Add phase labelling
  relative_change = add_phase_from_age(relative_change, distance_breakpoints)
  
  # Winsorize relative differences to reduce impact of outliers on visualization
  relative_change <- relative_change %>%
    mutate(
      low = quantile(relative_difference, 0.025, na.rm = TRUE),
      high = quantile(relative_difference, 0.975, na.rm = TRUE),
      relative_difference_w = pmin(pmax(relative_difference, low), high)
    ) %>%
    ungroup()
  
  # Cumulative calculations
  relative_change <- relative_change %>%
    dplyr::arrange(gender, age) %>%
    dplyr::group_by(gender) %>%
    dplyr::mutate(
      cumulative_relative_change = cumsum(relative_difference_w),
      cumulative_total_distance = cumsum(total),
      cumulative_distance_with_change =
        cumulative_total_distance + cumulative_relative_change
    ) %>%
    dplyr::ungroup()
  
  # Melt for plotting
  relative_change_melted <- reshape2::melt(
    relative_change,
    id.vars = c("age", "gender"),
    measure.vars = c(
      "cumulative_total_distance",
      "cumulative_distance_with_change"
    )
  )
  relative_change_melted <- relative_change_melted %>%
    dplyr::mutate(
      type = ifelse(grepl("total", variable), "total", "subset")
    )    %>%
    left_join(df[!duplicated(df$gender_pop_readable), c('gender','type', 'gender_pop_readable')],
              by = c("gender" = "gender", "type" = "type")
    )
  relative_change_melted = add_phase_from_age(relative_change_melted, distance_breakpoints)
  
  # adding a total of all phases to relative change 
  temp = relative_change
  temp$phase = "all_phases"
  relative_change_with_total = rbind(relative_change, temp)
  
  # Stats for box plot
  stat_df <- relative_change_with_total %>%
    group_by(phase, gender) %>%
    wilcox_test(relative_difference_w ~ 1, mu = 0) %>%
    mutate(
      label = case_when(
        p < 0.001 ~ "***",
        p < 0.01  ~ "**",
        p < 0.05  ~ "*",
        TRUE      ~ "ns"
      )
    )
  stat_df <- stat_df %>%
    left_join(
      relative_change_with_total %>%
        group_by(phase, gender) %>%
        summarise(
          y.position = max(relative_difference_w, na.rm = TRUE) * 1.1,
          .groups = "drop"
        ),
      by = c("phase", "gender")
    )
  
  # boxplot
  boxplot <- ggplot(relative_change_with_total, aes(x = phase, y = relative_difference_w)) +
    geom_boxplot(outlier.shape = NA, aes(color = gender)) +
    geom_jitter(width = 0.15, alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey20") +
    stat_pvalue_manual(
      stat_df,
      x = "phase",          # ← THIS fixes the x = 1 problem
      label = "label",
      y.position = "y.position",
      inherit.aes = FALSE   # ← ALSO essential
    ) +
    labs(
      x = "",
      y = "Relative change in distance to next year (AU)"
    ) +
    facet_wrap(~ gender) +
    royall_theme() +
    theme(axis.text.x = element_text(angle = -45, hjust=0))
  
  relative_change_poly = ggplot(relative_change, aes(x=age, y=relative_difference_w, color=gender)) +
    geom_point() +
    geom_smooth(method='lm', formula=y ~ poly(x, 4), se=F) +
    royall_theme() +
    theme(legend.position = 'right') +
    labs(x='Age (Years)',
         y="Relative change in distance to next year (AU)",
         legend = 'Gender:') +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red")
  
  
  # Create male and female models and extract the p value
  male_data <- relative_change_melted %>% filter(gender == "Male")
  female_data <- relative_change_melted %>% filter(gender == "Female")
  male_model <- lm(value ~ poly(age,3) + type, data = male_data)
  male_null  <- lm(value ~ poly(age,3), data = male_data)
  female_model <- lm(value ~ poly(age,3) + type, data = female_data)
  female_null  <- lm(value ~ poly(age,3), data = female_data)
  male_p <- anova(male_null, male_model)$`Pr(>F)`[2]
  female_p <- anova(female_null, female_model)$`Pr(>F)`[2]
  model_labels <- c(
    paste0("Male: p = ", signif(male_p,2)),
    paste0("Female: p = ", signif(female_p,2))
  )
  
  cumulative_distance_plot = ggplot(relative_change_melted, aes(x = age, y = value,
                                                           color = gender_pop_readable)) +
    geom_point() +
    geom_smooth(method='loess', se=F) + 
    annotate(
      "text",
      x = 20,
      y = 50,
      label = paste(model_labels, collapse = "\n"),
      hjust = 0,
      size = 3.5,
      color = "black"
    ) +
    labs(x = 'Age (years)',
         y = 'Cumulative distance moved (AU)',
         color = 'Population:') + 
    royall_theme() +
    theme(legend.position = 'right') +
    scale_color_manual(values= colours_list) 
  
  cumulative_distance_boxplot = ggplot(relative_change_melted[relative_change_melted$phase=='phase_5',], aes(x = type, y = value)) +
    geom_boxplot(outlier.shape = NA, aes(color=gender)) +
    geom_jitter(width = 0.15, alpha = 0.6) +
    stat_compare_means(
      method = "t.test",
      label = "p.signif"
    ) +
    labs(
      x = "",
      y = "Cumulative distance moved for phase 5 (AU)"
    ) +
    facet_wrap(~ gender) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    royall_theme()
  
  age_gap_melted <- compute_age_gap(relative_change_melted, population_col = 'type', match_var = "value")
  age_gap_plot<-ggplot(age_gap_melted, aes(x=age, y=age_gap, colour=gender)) +
    geom_line(linewidth = 1) +
    labs(x = 'Age (years)',
         y = 'Matched Age - Chronological Age (ears)',
         shape = 'Population:') + 
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    scale_colour_manual(values = colours_list) +
    royall_theme() +
    royall_legend_inside() 
  
  
  
  results = list(
    relative_change = relative_change,
    relative_change_melted = relative_change_melted,
    age_gap_melted = age_gap_melted,
    #anova_results = anova_results,
    #sig_genders = sig_genders,
    boxplot = boxplot,
    relative_change_poly = relative_change_poly,
    cumulative_distance_plot = cumulative_distance_plot,
    cumulative_distance_boxplot = cumulative_distance_boxplot,
    age_gap_plot = age_gap_plot
  )
  return(results)
}

calculate_etd <- function(df, dims, weights = NULL, group_col = "gender", order_col = "age") {
  
  if (is.null(weights)) {
    weights <- rep(1, length(dims))
  }
  
  if (length(weights) != length(dims)) {
    stop("weights must have the same length as dims")
  }
  
  # ensure ordering
  df <- df[order(df[[group_col]], df[[order_col]]), ]
  

  df$etd <- NA_real_
  
  groups <- split(seq_len(nrow(df)), df[[group_col]])
  
  for (idx in groups) {
    
    dist_sq <- rep(0, length(idx))
    
    for (k in seq_along(dims)) {
      
      x <- df[[dims[k]]][idx]
      
      dx <- x - c(NA, x[-length(x)])  # lag manually
      
      dist_sq <- dist_sq + weights[k] * (dx^2)
    }
    
    df$etd[idx] <- sqrt(dist_sq)
  }
  
  df
}