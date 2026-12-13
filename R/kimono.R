kimono_methods <- c("sgl", "salasso", "galasso")

#' Infer a model for each node of the prior network
#'
#' @param input_data named list of data.tables (samples x features)
#' @param prior_network igraph with prior information
#' @param imputed_data multiply imputed data (galasso / salasso only), see ngMice
#' @param method inference method
#' @param ADW_calculation calculate adaptive weights (galasso / salasso)
#' @param min_features autoexclude models with less than min_features features
#' @param sel_iterations number of stability selection iterations; 0 = no stability selection
#' @param core number of cores
#' @param specific_layer run only on the nodes of these layers
#' @param prior_missing layers without prior
#' @param scdata if it is single cell data
#' @param saveintermediate save the result to a tsv file
#' @return a network in form of an edge table, NULL if no model could be inferred
#' @noRd
infer_network <- function(input_data, prior_network, imputed_data = NULL, method = "sgl", ADW_calculation = FALSE,
                          min_features = 2, sel_iterations = 0, core = 1, specific_layer = NULL,
                          prior_missing = character(0), scdata = FALSE, saveintermediate = FALSE) {

  #get all features within the prior network
  node_names <- V(prior_network)$name

  # preprocess data
  # filter out nodes where a prior is missing
  prior_filter <- rep(FALSE,length(node_names))
  for (i in names(input_data)) {
    colnames(input_data[[i]]) <- paste(i,colnames(input_data[[i]]),sep = '___')

    data_filter <- colnames(input_data[[i]]) %in% node_names
    if(any(data_filter))
    {
      input_data[[i]] <- input_data[[i]][, data_filter, with = FALSE]
    }

    prior_filter <- prior_filter | (node_names %in% colnames(input_data[[i]]))
  }
  node_names <- node_names[prior_filter]

  #check if we only infer a specific layer
  if(!is.null(specific_layer)){
    node_names <- node_names[V(prior_network)[node_names]$layer %in% specific_layer]
  }

  all_imputed <- NULL
  if (method %in% c("galasso", "salasso")) {
    all_imputed <- stack_imputed(imputed_data)
  }

  iterations <- length(node_names)
  if (iterations == 0)
    return(NULL)

  cat( as.character(Sys.time()), 'starting inference of ', iterations, ' models\n')
  pb <- utils::txtProgressBar(0, iterations, style = 3)
  on.exit(close(pb), add = TRUE)
  progress <- function(n) utils::setTxtProgressBar(pb, n)
  opts <- list(progress=progress)

  sequential <- core <= 1
  if (sequential) {
    foreach::registerDoSEQ()
    `%run%` <- foreach::`%do%`
  } else {
    cl <- snow::makeCluster(core, type = "SOCK")
    on.exit(snow::stopCluster(cl), add = TRUE)
    registerDoSNOW(cl)
    `%run%` <- foreach::`%dopar%`
  }

  worker_packages <- c('kimono', 'oem', 'data.table', 'dplyr', 'igraph')

  result <- foreach(node_name = node_names, iteration = seq_along(node_names), .combine = 'rbind',
                    .packages = worker_packages, .options.snow = opts) %run% {

    if (sequential) progress(iteration)

    subnet <- NULL

    # can't pass on an igraph node in foreach therefore we have to reselect it here
    #get y and x for a given node
    var_list <- fetch_var(node_name , prior_network, input_data, prior_missing)
    if (is.null(var_list) || ncol(var_list$x) == 0 || ncol(var_list$y) == 0)
      return(NULL)

    #remove na and scale data
    if(scdata){
      var_list <- preprocess_scdata(var_list$y,var_list$x)
    }else{
      var_list <- preprocess_data(var_list$y,var_list$x, method)
    }

    #if not enough features stop here
    if(!is_valid(var_list$x,min_features,method))
      return(NULL)

    #run model; models that fail or warn are skipped
    tryCatch(
      {
        if(sel_iterations != 0){
          subnet <- stability_selection(var_list$y, var_list$x, nseeds = sel_iterations)
        } else if(method == 'galasso'){
          subnet <- galasso(var_list$y, var_list$x, all_imputed, ADW_calculation)
        } else if(method == 'salasso'){
          subnet <- salasso(var_list$y, var_list$x, all_imputed, ADW_calculation)
        } else {
          subnet <- train_kimono_sgl(var_list$y, var_list$x)
        }
      },
      error = function(cond) NULL,
      warning = function(cond) NULL
    )

    if(is.null(subnet))
      return(NULL)

    target <- parsing_name(node_name)
    data.table('target' = target$id , subnet , 'target_layer' = target$prefix)
  }

  if(saveintermediate && !is.null(result)){
    save_kimono(result)
  }
  result
}

#' Convert an inferred network to a prior edge list (non-zero, non-intercept edges)
#' @noRd
edges_to_prior <- function(network){
  if (is.null(network) || nrow(network) == 0)
    return(NULL)
  keep <- network$predictor != '(Intercept)' & network[[3]] != 0 & !is.na(network[[3]])
  data.table('A' = network$target[keep],
             'B' = network$predictor[keep],
             'layer_A' = network$target_layer[keep],
             'layer_B' = network$predictor_layer[keep])
}

#' Validate the kimono input
#' @noRd
check_kimono_input <- function(input_data, prior_network, imputed_data, method){
  checkmate::assertList(input_data, min.len = 1, names = "unique")
  checkmate::assertClass(prior_network, "igraph")
  if (is.null(V(prior_network)$layer))
    stop("prior_network needs a vertex attribute 'layer'; create it with create_prior_network()")
  checkmate::assertChoice(method, kimono_methods)

  n_samples <- vapply(input_data, nrow, integer(1))
  if (length(unique(n_samples)) != 1)
    stop("all layers of input_data need the same samples (rows) in the same order; found ",
         paste(names(n_samples), n_samples, sep = ": ", collapse = ", "))

  if (method %in% c("galasso", "salasso")) {
    if (is.null(imputed_data))
      stop("method '", method, "' needs multiply imputed data in imputed_data, e.g. from ngMice()")
    checkmate::assertList(imputed_data, names = "unique")
    m <- vapply(imputed_data, function(layer) if (is.data.frame(layer)) NA_integer_ else length(layer), integer(1))
    if (anyNA(m) || length(unique(m)) != 1)
      stop("imputed_data must hold, for every layer, a list with the same number of imputed data sets (output of ngMice())")
    rows <- unlist(lapply(imputed_data, function(layer) vapply(layer, nrow, integer(1))))
    if (any(rows != n_samples[1]))
      stop("the imputed data sets need the same number of samples as input_data")
  }
  invisible(TRUE)
}

#' Run Kimono - Knowledge-guIded Multi-Omic Network inference
#'
#' Trains one regression model per feature (node) of the prior network, using the features
#' connected to it in the prior network as predictors, and combines all models into one network.
#'
#' @param input_data named list of data.tables (samples x features). All layers need the same samples in the same row order.
#' @param prior_network igraph with prior information, see \code{\link{create_prior_network}}
#' @param imputed_data multiply imputed data, only for \code{method = "galasso"} or \code{"salasso"}, see \code{\link{ngMice}}
#' @param method one of "sgl" (sparse group lasso, default), "salasso", "galasso"
#' @param ADW_calculation calculate adaptive weights (galasso / salasso)
#' @param min_features autoexclude models with less than min_features features (default 2)
#' @param sel_iterations if != 0, run stability selection (sgl) with this many iterations
#' @param core number of cores; if > 1 kimono runs in parallel
#' @param specific_layer infer only the models of these layers
#' @param scdata if single cell data
#' @param infer_missing_prior if kimono should infer the prior of layers without prior
#' @param saveintermediate save each intermediate result as tsv in the working directory
#' @return a network in form of an edge table, NULL if no association could be inferred
#' @export
kimono <- function(input_data, prior_network, imputed_data = NULL, method = 'sgl', ADW_calculation = FALSE,
                   min_features = 2, sel_iterations = 0 , core = 1, specific_layer = NULL, scdata = FALSE,
                   infer_missing_prior = FALSE, saveintermediate = FALSE){

  check_kimono_input(input_data, prior_network, imputed_data, method)
  input_data <- lapply(input_data, as.data.table)

  time <- Sys.time()
  prior_layers <- unique(V(prior_network)$layer)

  cat('1) input data:\nlayer - samples - features - prior features\n')
  for (layer in names(input_data)) {
    cat(layer, ' - ', nrow(input_data[[layer]]), ' - ', ncol(input_data[[layer]]), ' - ',
        sum(V(prior_network)$layer %in% layer), '\n')

    if(ncol(input_data[[layer]]) > 500 && !layer %in% prior_layers){
      warning('KiMONo is not recommended to process missing priors for layers with 500+ features')
      return(NULL)
    }
  }

  layer_prior_missing <- names(input_data)[!(names(input_data) %in% prior_layers)]
  layer_prior <- names(input_data)[(names(input_data) %in% prior_layers)]

  run_inference <- function(prior, specific_layer){
    infer_network(input_data, prior, imputed_data = imputed_data, method = method,
                  ADW_calculation = ADW_calculation, min_features = min_features,
                  sel_iterations = sel_iterations, core = core, specific_layer = specific_layer,
                  prior_missing = layer_prior_missing, scdata = scdata,
                  saveintermediate = saveintermediate)
  }

  cat('\n')
  cat('2) inference:\n for layers ',layer_prior,'\n')
  result <- run_inference(prior_network, specific_layer)

  cat('\n')
  if (is.null(result) || nrow(result) == 0) {
    warning('KiMONo was not able to infer any associations')
    return(NULL)
  }

  if (length(layer_prior_missing) != 0 && infer_missing_prior) {
    cat('\n3) missing prior \n')
    for (layer_of_interest in layer_prior_missing) {
      cat(layer_of_interest,'\n')

      intra_map <- NULL
      features <- colnames(input_data[[layer_of_interest]])
      if (length(features) > 1) {
        cat('within layer\n')
        pairs <- data.table(t(utils::combn(features, 2)))
        prior_fully_connected <- create_prior_network(load_mapping(pairs, c(layer_of_interest, layer_of_interest)))
        intra_map <- edges_to_prior(run_inference(prior_fully_connected, layer_of_interest))
        cat('\n')
      }

      cat('overall layer\n')
      inter_map <- edges_to_prior(result[result$predictor_layer %in% layer_of_interest, ])

      prior_map <- rbind(inter_map, intra_map)
      if (is.null(prior_map) || nrow(prior_map) == 0) {
        cat('no associations found for layer', layer_of_interest, '\n')
        next
      }

      tmp <- run_inference(create_prior_network(prior_map), layer_of_interest)
      cat('\n')
      result <- rbind(result, tmp)
    }
  }

  cat('\n')
  cat('Done', round(as.numeric(difftime(Sys.time(), time, units = "mins")), 2), 'min\n')

  result
}
