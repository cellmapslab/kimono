#' kNN imputation of each layer
#'
#' Imputes the missing values of every layer separately with \code{impute::impute.knn}.
#' The result can be passed to \code{\link{kimono}} instead of the original data.
#'
#' @param input_data named list of data.tables (samples x features) containing NAs
#' @param seed integer - random seed
#' @param ... further arguments for \code{impute::impute.knn}, e.g. \code{k}
#' @return input_data with the NAs imputed
#' @export
knn_imputation <- function(input_data, seed = 1234, ...){
  imputed_data <- input_data
  message("KNN imputation + KiMONo")
  for (layer in names(input_data)) {
    message(paste0("# of missing values by ", layer, ": ", sum(is.na(input_data[[layer]]))))
  }
  message("Starting KNN imputation ...")
  # impute missing values on each level (e.g. gene or cnv data.table) separately
  for (layer in names(input_data)) {
    layer_data <- input_data[[layer]]
    if (!anyNA(layer_data)) {
      message(paste0("No missing data. Skip ", layer))
      next
    }
    message(paste0("Imputing ", layer))
    # impute.knn expects features in rows and samples in columns.
    # by default rows (features) with more than rowmax (50%) missing values are imputed with the
    # overall mean per sample, and it stops if a sample has more than colmax (80%) missing values
    data_t <- t(as.matrix(layer_data))
    data_imputed <- impute::impute.knn(data_t, rng.seed = seed, ...)
    imputed_data[[layer]] <- as.data.table(t(data_imputed$data))
    message("Finished")
  }
  imputed_data
}

#' Network guided multiple imputation (ngMice)
#'
#' Imputes each layer \code{m} times with \code{mice}. For each feature, mice only uses
#' features of the same layer that are connected to it in the prior network; if there are more than
#' five, only the five with the highest absolute correlation (and above \code{corr_threshold}) are used.
#' Layers without missing values are copied \code{m} times. Features that are not part of the
#' prior network are dropped from the imputed layers.
#'
#' @param input_data named list of data.tables (samples x features) containing NAs
#' @param prior_network igraph object - network to be used as reference, see \code{\link{create_prior_network}}
#' @param corr_threshold numerical - minimal absolute correlation of a predictor (default 0.1)
#' @param m numerical - number of multiple imputations to be performed
#' @param ... further arguments for \code{mice::mice}, e.g. \code{method}, \code{seed}, \code{printFlag}
#' @return named list (one element per layer) of lists with \code{m} imputed data.frames
#' @export
ngMice <- function(input_data, prior_network, corr_threshold = 0.1, m = 5, ...){
  nodes <- unlist(lapply(names(input_data), function(k) paste0(k, '___', colnames(input_data[[k]]))))
  new_network <- induced_subgraph(prior_network, V(prior_network)$name[V(prior_network)$name %in% nodes])
  new_network <- delete_vertices(new_network, which(degree(new_network) == 0))

  imputed_data <- list()
  for (layer in names(input_data)) {
    layer_data <- as.data.frame(input_data[[layer]])

    if (!anyNA(layer_data)) {
      imputed_data[[layer]] <- rep(list(layer_data), m)
      next
    }

    prefix <- paste0(layer, "___")
    layer_nodes <- V(new_network)$name[V(new_network)$layer %in% layer]
    node_names <- substring(layer_nodes, nchar(prefix) + 1)
    conserve <- colnames(layer_data)[colnames(layer_data) %in% node_names]

    predictor_matrix <- NULL
    if (length(conserve) > 1) {
      predictor_matrix <- ng_predictor_matrix(new_network, as.matrix(layer_data[, conserve, drop = FALSE]),
                                              prefix, corr_threshold)
    }

    if (ncol(layer_data) == 1) {
      warning("layer '", layer, "' has only one feature; imputing it with random draws from its observed values")
      imputed_data[[layer]] <- lapply(seq_len(m), function(i) impute_by_sampling(layer_data))
      next
    }

    if (is.null(predictor_matrix)) {
      warning("layer '", layer, "' has no usable prior network; imputing it with the default mice predictors")
      mids <- mice::mice(data = layer_data, m = m, ...)
    } else {
      mids <- mice::mice(data = layer_data[, colnames(predictor_matrix), drop = FALSE],
                         predictorMatrix = predictor_matrix, m = m, ...)
    }
    imputed_data[[layer]] <- lapply(seq_len(m), function(i) mice::complete(mids, action = i))
  }

  imputed_data
}

#' Impute the missing values of each column with random draws from its observed values
#' @param data data.frame
#' @noRd
impute_by_sampling <- function(data){
  for (column in colnames(data)) {
    missing <- is.na(data[[column]])
    observed <- data[[column]][!missing]
    if (any(missing) && length(observed) > 0)
      data[[column]][missing] <- observed[sample.int(length(observed), sum(missing), replace = TRUE)]
  }
  data
}

#' mice predictor matrix (rows: features to impute, columns: their predictors) from the prior network
#' @param network prior network restricted to the data
#' @param data sample x feature matrix of one layer, features are nodes of the network
#' @param prefix layer prefix of the node names
#' @param corr_threshold minimal absolute correlation of a predictor
#' @return square 0/1 matrix, or NULL if no feature has a connection
#' @noRd
ng_predictor_matrix <- function(network, data, prefix, corr_threshold){
  d <- distances(network, paste0(prefix, colnames(data)), paste0(prefix, colnames(data)), mode = "all")
  connected <- ifelse(d == 0 | d == Inf, 0, 1)
  rownames(connected) <- colnames(connected) <- colnames(data)

  keep <- rowSums(connected) > 0
  if (sum(keep) < 2) return(NULL)
  connected <- connected[keep, keep, drop = FALSE]

  predictors <- t(vapply(rownames(connected), function(target){
    x <- connected[target, ]
    to_correlate <- names(x)[x == 1]
    if (length(to_correlate) <= 5) return(x)

    corr_result <- abs(as.vector(stats::cor(data[, to_correlate], data[, target], use = "pairwise.complete.obs")))
    names(corr_result) <- to_correlate
    corr_result <- sort(corr_result, decreasing = TRUE, na.last = TRUE)

    above <- !is.na(corr_result) & corr_result >= corr_threshold
    if (sum(above) >= 5) {
      # keep the five best correlated predictors
      x[names(corr_result)[-(1:5)]] <- 0
    } else {
      x[names(corr_result)[!above]] <- 0
    }
    x
  }, numeric(ncol(connected))))
  dimnames(predictors) <- dimnames(connected)
  predictors
}
