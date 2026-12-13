#' Combine the multiply imputed data sets of all layers into one data.frame per imputation
#' @param imputed_data named list (one element per layer) of lists of m imputed data sets
#' @return list of m data.frames with columns named "layer___feature"
#' @noRd
stack_imputed <- function(imputed_data){
  m <- length(imputed_data[[1]])
  lapply(seq_len(m), function(i){
    parts <- lapply(names(imputed_data), function(layer){
      dat <- as.data.frame(imputed_data[[layer]][[i]])
      colnames(dat) <- paste0(layer, '___', colnames(dat))
      dat
    })
    do.call(cbind, unname(parts))
  })
}

#' Extract and scale x and y of one model from each imputed data set
#' @param var_y data.table with one column, the target
#' @param var_x data.table with the predictors
#' @param all_imputed output of stack_imputed
#' @return list with x (list of matrices), y (list of vectors) and x_names, or NULL
#' @noRd
prepare_imputed_xy <- function(var_y, var_x, all_imputed){
  y_name <- colnames(var_y)[1]
  if (!y_name %in% colnames(all_imputed[[1]]))
    return(NULL)

  x_names <- intersect(colnames(var_x), colnames(all_imputed[[1]]))
  # drop features that are constant in any imputed data set
  informative <- vapply(x_names, function(f){
    all(vapply(all_imputed, function(d) isTRUE(stats::sd(d[[f]]) > 0), logical(1)))
  }, logical(1))
  x_names <- x_names[informative]

  if (length(x_names) == 0 || !all(vapply(all_imputed, function(d) isTRUE(stats::sd(d[[y_name]]) > 0), logical(1))))
    return(NULL)

  list(x = lapply(all_imputed, function(d) scale(as.matrix(d[, x_names, drop = FALSE]))),
       y = lapply(all_imputed, function(d) as.vector(scale(d[[y_name]]))),
       x_names = x_names)
}

#' Adaptive weights (Zou & Zhang, 2009): (||beta_j|| + eps)^(-gamma), gamma = ceiling(2v / (1 - v)) + 1
#' @param beta_norm vector, norm of each coefficient across imputations
#' @param v log ratio of dimension to sample size; for v >= 1 gamma falls back to 1
#' @param eps small offset to avoid infinite weights
#' @noRd
adaptive_weights <- function(beta_norm, v, eps){
  gamma <- if (is.finite(v) && v < 1) ceiling(2 * v / (1 - v)) + 1 else 1
  (beta_norm + eps)^(-gamma)
}

#' Convert coefficients returned by coef() of miselect fits to a (p + 1) x m matrix
#' @param cv_coef list of vectors, vector or matrix
#' @param m number of imputed data sets
#' @noRd
coef_to_matrix <- function(cv_coef, m){
  if (is.list(cv_coef)) {
    mat <- do.call(cbind, lapply(cv_coef, as.vector))
  } else if (is.matrix(cv_coef)) {
    mat <- cv_coef
  } else {
    mat <- matrix(rep(as.vector(cv_coef), m), ncol = m)
  }
  unname(mat)
}

#' Fit statistics averaged over the imputed data sets
#' @noRd
imputed_fit_stats <- function(x, y, coef_mat){
  stats <- vapply(seq_along(x), function(k){
    beta <- coef_mat[, min(k, ncol(coef_mat))]
    y_hat <- as.vector(x[[k]] %*% beta[-1]) + beta[1]
    c(calc_r_square(y[[k]], y_hat), calc_mse(y[[k]], y_hat))
  }, numeric(2))
  list(r_squared = mean(stats[1, ]), mse = mean(stats[2, ]))
}

#' Build the edge list returned by galasso / salasso
#' @noRd
imputed_result <- function(x_names, coef_vector, fit_stats){
  tmp_names <- parsing_name(x_names)
  tibble("predictor" = c('(Intercept)', tmp_names$id),
         "value" = coef_vector,
         "r_squared" = fit_stats$r_squared,
         "mse" = fit_stats$mse,
         "predictor_layer" = c('(Intercept)', tmp_names$prefix)
  )
}

#' Stacked adaptive elastic net (SALasso) over multiply imputed data
#' @param var_y data.table - feature to predict (with NAs, used for observation weights)
#' @param var_x data.table - input features (with NAs, used for observation weights)
#' @param all_imputed output of stack_imputed
#' @param ADW_calculation if adaptive weights should be calculated
#' @param set_seed seed
#' @return edge list for a given input y and x
#' @noRd
salasso <- function(var_y, var_x, all_imputed, ADW_calculation, set_seed = 1234){
  set.seed(set_seed)

  xy <- prepare_imputed_xy(var_y, var_x, all_imputed)
  if (is.null(xy)) return(NULL)

  x <- xy$x
  y <- xy$y
  p <- length(xy$x_names)
  n <- nrow(x[[1]])
  m <- length(x)

  # observations with more missing values get less weight
  observed <- cbind(as.matrix(var_x)[, xy$x_names, drop = FALSE], as.matrix(var_y))
  weights <- 1 - rowMeans(is.na(observed))

  pf <- rep(1, p)
  fit <- miselect::cv.saenet(x, y, pf, adWeight = rep(1, p), weights = weights, nlambda = 50, alpha = 1)

  if (ADW_calculation) {
    beta <- as.vector(stats::coef(fit))[-1]
    v <- log(p) / log(n * m)
    ai <- adaptive_weights(abs(beta), v, eps = m / n)
    fit <- miselect::cv.saenet(x, y, pf, adWeight = ai, weights = weights, nlambda = 50, alpha = 1)
  }

  coef_mat <- coef_to_matrix(stats::coef(fit), m)

  imputed_result(xy$x_names, coef_mat[, 1], imputed_fit_stats(x, y, coef_mat))
}


#' Grouped adaptive lasso (GALasso) over multiply imputed data
#' @param var_y data.table - feature to predict
#' @param var_x data.table - input features
#' @param all_imputed output of stack_imputed
#' @param ADW_calculation if adaptive weights should be calculated
#' @param set_seed seed
#' @return edge list for a given input y and x; value is the mean coefficient across imputations
#' @noRd
galasso <- function(var_y, var_x, all_imputed, ADW_calculation, set_seed = 1234){
  set.seed(set_seed)

  xy <- prepare_imputed_xy(var_y, var_x, all_imputed)
  if (is.null(xy)) return(NULL)

  x <- xy$x
  y <- xy$y
  p <- length(xy$x_names)
  n <- nrow(x[[1]])
  m <- length(x)

  pf <- rep(1, p)
  fit <- miselect::cv.galasso(x, y, pf, adWeight = rep(1, p), nlambda = 50)

  if (ADW_calculation) {
    coef_mat <- coef_to_matrix(stats::coef(fit), m)
    beta_norm <- sqrt(rowSums(coef_mat[-1, , drop = FALSE]^2))
    v <- log(p * m) / log(n * m)
    ai <- adaptive_weights(beta_norm, v, eps = m / n)
    fit <- miselect::cv.galasso(x, y, pf, adWeight = ai, nlambda = 50)
  }

  coef_mat <- coef_to_matrix(stats::coef(fit), m)

  imputed_result(xy$x_names, rowMeans(coef_mat), imputed_fit_stats(x, y, coef_mat))
}

#' Calculate tau based on the frobenius norm
#' @param x matrix/dataframe. must have at least rows & cols > 2
#' @return 10^-frobenius norm, 1 if it can not be computed
#' @noRd
calc_tau <- function(x){
  fr_norm <- calc_frobenius_norm(x)
  if (!is.finite(fr_norm)) return(1)
  10^(-fr_norm)
}

#' Calculate alpha based on frobenius norm and group information
#' @param x matrix/dataframe. must have at least rows & cols > 2
#' @param group vector of group numbers
#' @return 10^-mean within group frobenius norm, 1 if it can not be computed
#' @noRd
calc_alpha <- function(x, group){
  fr_norm <- vapply(unique(group), function(g){
    calc_frobenius_norm(as.matrix(x[, which(group == g), drop = FALSE]))
  }, numeric(1))
  fr_norm <- fr_norm[is.finite(fr_norm)]
  if (length(fr_norm) == 0) return(1)
  10^mean(-fr_norm)
}

#' Lambda chosen by the one-standard-error rule
#' @param lambdas vector of lambdas
#' @param error_cv matrix with nrow == folds and ncol == length(lambdas)
#' @return the largest lambda whose cv error is within one standard error (across folds) of the minimum
#' @noRd
calc_lambda1.se <- function(lambdas, error_cv){
  cv <- colMeans(error_cv, na.rm = TRUE)
  n_folds <- colSums(!is.na(error_cv))
  se <- apply(error_cv, 2, stats::sd, na.rm = TRUE) / sqrt(n_folds)
  i_min <- which.min(cv)
  threshold <- cv[i_min] + ifelse(is.na(se[i_min]), 0, se[i_min])
  max(lambdas[which(cv <= threshold)])
}

#' Extract group numbers from the layer prefix of the feature names
#' @param names vector like c("methylation___cg0123123", "rppa___MTOR")
#' @return vector of numeric groups
#' @noRd
parse_prior_groups <- function(names, sep = "___"){
  as.numeric( as.factor( parsing_name(names, sep = sep)$prefix ) )
}

#' Detect non informative (constant) features
#' @param x matrix
#' @return vector of bool
#' @noRd
is_underpowered <- function(x){
  v <- apply(as.matrix(x), 2, stats::var)
  is.na(v) | v == 0
}

#' Test error for each lambda
#' @param Y_hat predicted matrix with one y_hat per column
#' @return vector of mse
#' @noRd
calc_cv_error <- function(Y_hat, y){
  apply( Y_hat , 2, calc_mse, y )
}

#' Split "layer___feature" names into prefix (layer) and id (feature)
#' @param string input names
#' @param sep separator; split at the first occurrence
#' @return data.frame with prefix and id; names without separator are returned unchanged in both columns
#' @noRd
parsing_name <- function(string, sep = "___"){
  string <- as.character(string)
  has_sep <- grepl(sep, string, fixed = TRUE)

  result <- data.frame('prefix' = string, "id" = string, stringsAsFactors = FALSE)
  if (any(has_sep)) {
    pos <- regexpr(sep, string[has_sep], fixed = TRUE)
    result$prefix[has_sep] <- substr(string[has_sep], 1, pos - 1)
    result$id[has_sep] <- substr(string[has_sep], pos + nchar(sep), nchar(string[has_sep]))
  }

  result
}

#' Cross-validation to estimate lambda1.se & identify underpowered features
#' @param y data.table - feature to predict
#' @param x data.table - input features with prior names attached to features
#' @param model penalty passed to oem
#' @param intercept boolean
#' @param seed_cv int - remove randomness for crossvalidation
#' @param folds_cv int - defining the amount of folds
#' @return list containing lambda1.se and feature names excluding underpowered ones
#' @noRd
calc_cv_sgl <- function(y, x, model = "sparse.grp.lasso", intercept = TRUE, seed_cv = 1234, folds_cv = 5){

  x <- as.data.table(x)
  y <- as.matrix(y)

  set.seed(seed_cv) # set seed to reproduce cv folds
  fold_idx <- sample( rep( 1:folds_cv, length.out = nrow(x) ) )

  #remove underpowered features by testing the variance in all training and test sets
  underpowered <- rep(FALSE, ncol(x))
  for (fold in 1:folds_cv) {
    underpowered <- underpowered |
      is_underpowered(x[which(fold_idx == fold)]) |
      is_underpowered(x[which(fold_idx != fold)])
  }
  x <- x[ , !underpowered, with = FALSE ]

  if (ncol(x) < 2) # in case we exclude all features return empty list
    return(list())

  x <- as.matrix(x)
  group <- parse_prior_groups(colnames(x))

  # one lambda path from the full data so that the cv errors of all folds are comparable
  # supressing warnings since oem warns for all "p > n -> it might be slow for small sample sizes".
  full_fit <- suppressWarnings(
    oem(x = x, y = y, penalty = model, alpha = calc_alpha(x, group), tau = calc_tau(x),
        groups = group, intercept = intercept)
  )
  lambdas <- full_fit$lambda[[1]]

  error_cv <- matrix(NA_real_, ncol = length(lambdas), nrow = folds_cv)

  for (fold in 1:folds_cv) {

    #define test and training sets
    test_idx <- which(fold_idx == fold)
    train_x  <- x[-test_idx, , drop = FALSE]
    train_y  <- y[-test_idx, , drop = FALSE]

    fit_cv <- suppressWarnings(
      oem(x = train_x ,
          y = train_y ,
          penalty =  model,
          lambda = lambdas,
          alpha = calc_alpha(train_x, group),
          tau = calc_tau(train_x),
          groups = group,
          intercept = intercept)
    )

    Y_hat            <- predict( fit_cv, x[test_idx, , drop = FALSE], type = "response" ) # predict test set
    error_cv[fold, ] <- calc_cv_error(Y_hat, y[test_idx, ])                              # evaluate test error
  }

  list("lambda1.se" = calc_lambda1.se(lambdas, error_cv),
       "features" = colnames(x) )
}

#' Train a sparse group lasso model for one target
#' @param y data.table - feature to predict
#' @param x data.table - input features with prior names attached to features
#' @param model string - which model to train. currently only sparse group lasso tested
#' @param intercept - fit an intercept
#' @param seed_cv - seed of the cross validation
#' @param ... - ignored
#' @return edge list for a given input y and x
#' @noRd
train_kimono_sgl  <- function(y, x, model = "sparse.grp.lasso", intercept = TRUE, seed_cv = 1234, ...){

  y <- data.table(scale(y))
  x <- data.table(scale(x))

  # estimate best lambda and identify underpowered features
  cv_result   <- calc_cv_sgl(y, x , model = model, intercept = intercept, seed_cv = seed_cv)

  if(length(cv_result)==0) return(NULL) #exit function here if all features got excluded

  # exclude underpowered features and convert input to matrix
  x <- as.matrix(x[, colnames(x) %in% cv_result$features, with = FALSE])
  y <- as.matrix(y)

  # get sgl input parameters
  group <- parse_prior_groups(colnames(x))

  # supressing warnings since oem warns for all "p > n -> it might be slow for small sample sizes".
  fit <- suppressWarnings(
    oem(x = x ,
        y = y ,
        penalty =  model,
        lambda = cv_result$lambda1.se,
        alpha = calc_alpha(x, group),
        tau = calc_tau(x),
        groups = group,
        intercept = intercept #oem performs better with intercept even though
        # we scaled the input data. Inferred intercepts
        # can be ignored since they are almost 0.
    )
  )

  y_hat <- predict(fit, x, type = "response")

  covariates  <- rownames(fit$beta[[model]])
  beta        <- as.vector(fit$beta[[model]])

  #return NULL if fit is an intercept only models
  if(!any(beta[covariates != "(Intercept)"] != 0)) return(NULL)

  prefix_covariates <- parsing_name(covariates)

  tibble("predictor" = prefix_covariates$id,
         "value" = beta,
         "r_squared" = calc_r_square(y, y_hat),
         "mse" = calc_mse(y, y_hat),
         "predictor_layer" = prefix_covariates$prefix
  )
}


#' Stability selection: repeat the sgl model with different cv seeds and summarise
#' @param y data.table - feature to predict
#' @param x data.table - input features with prior names attached to features
#' @param nseeds - specifies how many iterations to run
#' @return edge list for a given input y and x, and statistics on multiple runs
#' @noRd
stability_selection <- function(y, x, nseeds){

  seeds <- seq_len(nseeds)

  df_values  <- matrix(ncol = nseeds, nrow = ncol(x) + 1 , 0) #+1 accounting for intercept
  df_mse <- rep(NA_real_, nseeds)
  df_r_squared <- rep(NA_real_, nseeds)

  # sgl does not always return all features - therefore we need a vector with all the names
  tmp_names <- parsing_name(colnames(x))
  idx <- data.frame('merged' = c('(Intercept)___(Intercept)', colnames(x)),
                    'names' = c('(Intercept)', tmp_names$id),
                    'predictor_layer' = c('(Intercept)', tmp_names$prefix),
                    stringsAsFactors = FALSE
  )

  for (i in seq_len(nseeds)) {

    fit <- train_kimono_sgl(y, x, seed_cv = seeds[i])

    # For some seeds sgl does not return a model; these are skipped
    if (is.null(fit)) {
      df_values[, i] <- NA
      next
    }

    fit_names <- paste(fit$predictor_layer, fit$predictor, sep = '___')

    df_mse[i] <- fit$mse[1]
    df_r_squared[i] <- fit$r_squared[1]
    df_values[, i] <- fit$value[match(idx$merged, fit_names)]
  }

  #return NULL if all NA
  if (all(is.na(df_values))) return(NULL)

  #return NULL for intercept only model
  predictor_means <- rowMeans(df_values[idx$names != "(Intercept)", , drop = FALSE], na.rm = TRUE)
  if (!any(predictor_means != 0, na.rm = TRUE)) return(NULL)

  # mean_value: average effect size over all runs
  # sel_freq: frequency of a feature being selected in the different seed models
  # rsq / mse: mean and sd over the seed models
  tibble(
    'predictor' =  idx$names,
    'mean_value' = rowMeans(df_values, na.rm = TRUE),
    'sd_value' = apply(df_values, 1, stats::sd, na.rm = TRUE),
    'mean_rsq' = mean(df_r_squared, na.rm = TRUE),
    'sd_rsq' = stats::sd(df_r_squared, na.rm = TRUE),
    'mean_mse' = mean(df_mse, na.rm = TRUE),
    'sd_mse' = stats::sd(df_mse, na.rm = TRUE),
    'sel_freq' = rowSums(df_values != 0 & !is.na(df_values)) / nseeds,
    'predictor_layer' =  idx$predictor_layer
  )
}
