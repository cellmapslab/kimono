#' Load a mapping file
#'
#' Adds the layer names to a two column mapping, so that it can be passed to
#' \code{\link{create_prior_network}}.
#'
#' @param df data frame with two columns; each row is a pair of related features
#' @param layers the two layer names of the columns; if not given, the column names of df are used
#' @return data.table with columns 'A', 'B', 'layer_A', 'layer_B'
#' @export
load_mapping <- function(df, layers = NA){
  if (ncol(df) != 2)
    stop("load_mapping needs a mapping with exactly two columns")
  if (length(layers) != 2) {
    layers <- colnames(df)
  }
  map <- as.data.table(df)
  map <- cbind(map, layers[1], layers[2])
  colnames(map) <- c('A','B','layer_A','layer_B')
  map
}

#' Create a prior network from a mapping
#'
#' Nodes are named "layer___feature" and carry the vertex attribute \code{layer}.
#' Rows with empty or missing features and duplicated rows are removed.
#'
#' @param prior_map data frame - edge list with the columns 'A', 'B', 'layer_A', 'layer_B'
#' @return undirected igraph network
#' @export
create_prior_network <- function(prior_map) {

  missing_columns <- setdiff(c('A', 'B', 'layer_A', 'layer_B'), colnames(prior_map))
  if (length(missing_columns) > 0)
    stop("prior_map is missing the columns: ", paste(missing_columns, collapse = ", "))

  prior_map <- as.data.table(prior_map)[, c('A', 'B', 'layer_A', 'layer_B'), with = FALSE]
  prior_map[, names(prior_map) := lapply(.SD, as.character)]

  #cleaning
  idx_rm <- prior_map$A %in% c('',NA) | prior_map$B %in% c('',NA)
  prior_map <- prior_map[!idx_rm,]

  #rm duplicated mapings
  prior_map <- unique(prior_map)

  #nodes
  nodes <- unique(data.table(id_name = c(prior_map$A, prior_map$B),
                             layer = c(prior_map$layer_A, prior_map$layer_B)))
  nodes <- data.table('id' = paste(nodes$layer, nodes$id_name, sep = '___'),
                      'name' = paste(nodes$layer, nodes$id_name, sep = '___'),
                      nodes)

  #links
  links <- data.table( from = paste(prior_map$layer_A,prior_map$A,sep='___'),
                       to = paste(prior_map$layer_B,prior_map$B,sep='___'),
                       relation = paste(prior_map$layer_A,prior_map$layer_B,sep='___')
  )

  graph_from_data_frame(links, directed = FALSE, vertices = nodes)
}
