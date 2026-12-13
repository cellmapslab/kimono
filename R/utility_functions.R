#' Estimate R squared as ESS / TSS
#' @param y vector of double, observed values
#' @param y_hat vector of double, predicted values
#' @return R2 value - double
#' @noRd
calc_r_square <- function(y, y_hat){
  y <- as.vector(y)
  y_hat <- as.vector(y_hat)
  sum( (y_hat - mean(y))^2 )  / sum( (y - mean(y) )^2 )
}

#' Estimate the mean squared error
#' @param y vector of double, observed values
#' @param y_hat vector of double, predicted values
#' @return mse double
#' @noRd
calc_mse <- function(y, y_hat){
  mean((as.vector(y) - as.vector(y_hat))^2)
}

#' Normalised Frobenius norm of the off-diagonal correlation matrix
#' @param x sample x feature matrix
#' @return frobenius norm double (NaN if x has fewer than 2 columns)
#' @noRd
calc_frobenius_norm <- function(x){
  m    <- stats::cor(as.matrix(x))
  sqrt( sum( m[upper.tri(m)]^2) ) / sqrt( (nrow(m)^2 - nrow(m)) /2 )
}

#' Use the prior network to fetch the data for y and X of one node
#' @param node_name fetch this node from data
#' @param prior_network prior network with more node information
#' @param input_data input data, column names prefixed with "layer___"
#' @param prior_missing names of the layers without prior information
#' @return list with y (one column) and x (sample x feature), or NULL
#' @noRd
fetch_var <- function(node_name , prior_network, input_data, prior_missing){

  node <- V(prior_network)[node_name]

  layer_data <- input_data[[node$layer]]
  if (is.null(layer_data))
    return(NULL)

  y_idx <- colnames(layer_data) %in% node_name
  if (!any(y_idx))
    return(NULL)
  y <- layer_data[, y_idx, with = FALSE]

  #identify the needed features: direct neighbours ...
  features <- neighbors(prior_network, node$name, mode = "all")

  ## ... plus the cross-layer neighbours of the neighbours within the same layer
  neighbours_within_layer <- features[features$layer %in% node$layer]
  for (neighbour in seq_along(neighbours_within_layer)) {
    tmp_features <- neighbors(prior_network, neighbours_within_layer[neighbour], mode = "all")
    features <- c(features, tmp_features[!(tmp_features$layer %in% node$layer) ])
  }

  ## layers without a prior contribute all of their features
  features_prior_missing <- unlist(lapply(prior_missing, function(layer) colnames(input_data[[layer]])))

  features <- c(unique(features$name), features_prior_missing)

  x <- data.table()
  for (i in seq_along(input_data)) {
    #extract cross omic relations
    x_idx <- colnames(input_data[[i]]) %in% features
    if (any(x_idx))
      x <- cbind(x, input_data[[i]][, x_idx, with = FALSE])
  }

  #remove self loops
  if (any(colnames(x) %in% colnames(y))) {
    idx <- which(!colnames(x) %in% colnames(y))
    x <- x[, idx, with = FALSE]
  }

  list("y" = y,
       "x" = x)
}

#' Scale data and, for sgl, remove samples with missing y and features with missing values
#' @param y vector of doubles
#' @param x matrix features in columns and samples in rows
#' @param method inference method
#' @return list with x and y as data.tables
#' @noRd
preprocess_data <- function(y, x, method){

  y <- scale(y)
  x <- scale(x)

  if (method == 'sgl') {
    keep <- which(!is.na(y))
    x <- x[keep, , drop = FALSE]
    y <- y[keep, , drop = FALSE]

    x <- x[ , !is.na(colSums(x)), drop = FALSE]
  }

  list("y" = as.data.table(y),
       "x" = as.data.table(x))
}


#' Scale single cell data, remove samples with missing y, features with >= 30% missing values,
#' and then samples with remaining missing values
#' @param y vector of doubles
#' @param x matrix features in columns and samples in rows
#' @return list with x and y as data.tables
#' @noRd
preprocess_scdata <- function(y, x){

  y <- scale(y)
  x <- scale(x)

  keep <- which(!is.na(y))
  x <- x[keep, , drop = FALSE]
  y <- y[keep, , drop = FALSE]

  na_fraction <- colMeans(is.na(x))
  x <- x[, na_fraction < 0.3, drop = FALSE]

  complete <- which(!is.na(rowSums(x)))
  y <- y[complete, , drop = FALSE]
  x <- x[complete, , drop = FALSE]

  list("y" = as.data.table(y),
       "x" = as.data.table(x))
}


#' Check if there are enough usable features to train a model
#' @param x matrix features in columns and samples in rows
#' @param min_features minimal number of features
#' @param method inference method
#' @return TRUE / FALSE
#' @noRd
is_valid <- function( x, min_features, method ){

  if( ncol(x) < min_features )
    return(FALSE)

  if(method == 'sgl'){
    if( sum(is.na(colSums( as.matrix(x) ))) > ncol(x)-min_features)
      return(FALSE)
  }

  TRUE
}

#' Save intermediate results as tsv in the working directory
#' @param result network
#' @return file name, invisibly
#' @noRd
save_kimono <- function(result){
  layers <- unique(result$target_layer)
  file_name <- paste0(c('tmp_kimono', format(Sys.time(), "%Y-%m-%d_%H_%M_%S"), layers, '.tsv'), collapse = "_")
  utils::write.table(result, file = file.path(getwd(), file_name), quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
  cat('\n saving file', file_name, '\n')
  invisible(file_name)
}

#' igraph compatibility: as_undirected() replaced as.undirected() in igraph 2.1
#' @noRd
to_undirected <- function(graph, mode){
  if (exists("as_undirected", envir = asNamespace("igraph"), inherits = FALSE)) {
    igraph::as_undirected(graph, mode = mode)
  } else {
    igraph::as.undirected(graph, mode = mode)
  }
}
