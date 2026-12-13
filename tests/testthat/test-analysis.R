example_network <- function(){
  data.frame(target = c("m", "m", "m", "gene_A", "gene_A"),
             predictor = c("(Intercept)", "gene_A", "gene_B", "(Intercept)", "m"),
             value = c(0.01, 0.8, 0, 0.02, 0.7),
             r_squared = c(0.9, 0.9, 0.9, 0.5, 0.5),
             mse = 0.1,
             predictor_layer = c("(Intercept)", "gene", "gene", "(Intercept)", "protein"),
             target_layer = c("protein", "protein", "protein", "gene", "gene"))
}

test_that("to_igraph removes intercepts and zero edges", {
  g <- to_igraph(example_network())

  expect_true(igraph::is_directed(g))
  expect_setequal(igraph::V(g)$name, c("gene__gene_A", "protein__m"))
  expect_equal(igraph::ecount(g), 2)
  expect_equal(igraph::V(g)["protein__m"]$r_squared, 0.9)
  expect_equal(igraph::V(g)["gene__gene_A"]$data_layer, "gene")
  expect_equal(igraph::V(g)["gene__gene_A"]$label, "gene_A")
})

test_that("to_igraph undirected keeps only mutual edges", {
  net <- rbind(example_network(),
               data.frame(target = "o", predictor = "gene_A", value = 0.4, r_squared = 0.2, mse = 0.1,
                          predictor_layer = "gene", target_layer = "protein"))
  g <- to_igraph(net, directed = FALSE)
  expect_false(igraph::is_directed(g))
  expect_equal(igraph::ecount(g), 1)
  expect_false("protein__o" %in% igraph::V(g)$name)
})

test_that("to_igraph supports stability selection output", {
  net <- example_network()
  colnames(net)[colnames(net) == "value"] <- "mean_value"
  colnames(net)[colnames(net) == "r_squared"] <- "mean_rsq"
  colnames(net)[colnames(net) == "mse"] <- "mean_mse"
  net$sd_value <- net$sd_rsq <- net$sd_mse <- 0
  net$sel_freq <- 1
  g <- to_igraph(net)
  expect_equal(igraph::ecount(g), 2)
})

test_that("to_igraph warns for unknown input", {
  expect_warning(res <- to_igraph(data.frame(a = 1)), "unknown")
  expect_null(res)
  expect_warning(to_igraph(NULL), "unknown")
})

test_that("plot_kimono plots without error", {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit(grDevices::dev.off())
  expect_null(plot_kimono(to_igraph(example_network()), title = "test"))
})
