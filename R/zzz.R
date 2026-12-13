#' @import data.table
#' @importFrom igraph V neighbors degree delete_vertices distances graph_from_data_frame induced_subgraph
#' @importFrom foreach foreach %do% %dopar%
#' @importFrom doSNOW registerDoSNOW
#' @importFrom oem oem
#' @importFrom dplyr tibble
#' @importFrom stats predict
NULL

# kimono uses data.table syntax (`..var`, `with = FALSE`) inside its namespace
.datatable.aware <- TRUE

# iterators of foreach
utils::globalVariables(c("node_name", "iteration"))
