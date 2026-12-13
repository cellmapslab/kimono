result_columns <- c("target", "predictor", "value", "r_squared", "mse", "predictor_layer", "target_layer")

edge_value <- function(network, target, predictor){
  network$value[network$target == target & network$predictor == predictor]
}

test_that("kimono infers the simulated associations", {
  ex <- make_example()
  network <- quietly(kimono(ex$input_data, ex$prior_network))

  expect_equal(colnames(network), result_columns)
  expect_setequal(unique(network$target_layer), c("gene", "protein"))
  expect_gt(edge_value(network, "m", "gene_A"), 0.5)
  expect_gt(edge_value(network, "n", "gene_B"), 0.3)
  expect_lt(edge_value(network, "n", "gene_C"), -0.3)
  # the layer without prior is used as predictor for every model
  expect_true("z" %in% network$predictor[network$target == "gene_A"])
})

test_that("kimono infers the models of layers without prior", {
  ex <- make_example()
  network <- quietly(kimono(ex$input_data, ex$prior_network, infer_missing_prior = TRUE))

  expect_true("phenotype" %in% network$target_layer)
  expect_gt(edge_value(network, "z", "gene_A"), 0.2)
})

test_that("kimono only infers the specific layer", {
  ex <- make_example()
  network <- quietly(kimono(ex$input_data, ex$prior_network, specific_layer = "protein"))
  expect_equal(unique(network$target_layer), "protein")
})

test_that("kimono runs stability selection", {
  ex <- make_example()
  network <- quietly(kimono(ex$input_data, ex$prior_network, sel_iterations = 2, specific_layer = "protein"))
  expect_true(all(c("mean_value", "sel_freq") %in% colnames(network)))
  m_gene_A <- network[network$target == "m" & network$predictor == "gene_A", ]
  expect_equal(m_gene_A$sel_freq, 1)
  expect_gt(m_gene_A$mean_value, 0.5)
  expect_s3_class(to_igraph(network), "igraph")
})

test_that("kimono returns NULL with a warning if no model can be inferred", {
  ex <- make_example()
  prior <- create_prior_network(data.frame(A = "x", B = "y", layer_A = "other", layer_B = "other"))
  expect_warning(res <- quietly(kimono(ex$input_data, prior)), "not able to infer")
  expect_null(res)
})

test_that("kimono validates its input", {
  ex <- make_example()
  expect_error(kimono(unname(ex$input_data), ex$prior_network), "names")
  expect_error(kimono(ex$input_data, ex$prior_network, method = "unknown"), "method")
  # the inverse covariance methods were removed
  for (removed in c("lasso_coco", "lasso_hm", "lasso_BDcoco")) {
    expect_error(kimono(ex$input_data, ex$prior_network, method = removed), "method")
  }
  expect_error(kimono(ex$input_data, ex$prior_map), "igraph")

  unmatched <- ex$input_data
  unmatched$gene <- unmatched$gene[1:50]
  expect_error(kimono(unmatched, ex$prior_network), "same samples")

  expect_error(kimono(ex$input_data, ex$prior_network, method = "galasso"), "imputed")
  expect_error(kimono(ex$input_data, ex$prior_network, imputed_data = ex$input_data, method = "galasso"),
               "imputed data sets")
})

test_that("kimono accepts data.frames as input", {
  ex <- make_example()
  input_data <- lapply(ex$input_data, as.data.frame)
  network <- quietly(kimono(input_data, ex$prior_network, specific_layer = "protein"))
  expect_gt(edge_value(network, "m", "gene_A"), 0.5)
})

test_that("kimono runs on knn imputed data", {
  ex <- make_example()
  input_data <- add_missingness(ex$input_data, c("gene", "protein"))
  network <- quietly(kimono(knn_imputation(input_data, seed = 1), ex$prior_network))
  expect_gt(edge_value(network, "m", "gene_A"), 0.5)
})

test_that("kimono runs galasso and salasso on ngMice imputed data", {
  ex <- make_example()
  input_data <- add_missingness(ex$input_data, c("gene", "protein"))
  imputed <- suppressWarnings(ngMice(input_data, ex$prior_network, m = 2, printFlag = FALSE, seed = 1))

  for (method in c("galasso", "salasso")) {
    network <- quietly(kimono(input_data, ex$prior_network, imputed_data = imputed, method = method,
                              ADW_calculation = TRUE, specific_layer = "protein"))
    expect_equal(colnames(network), result_columns)
    expect_gt(edge_value(network, "m", "gene_A"), 0.5)
  }
})

test_that("kimono saves intermediate results", {
  dir <- tempfile()
  dir.create(dir)
  old <- setwd(dir)
  on.exit(setwd(old))
  ex <- make_example()
  quietly(kimono(ex$input_data, ex$prior_network, specific_layer = "protein", saveintermediate = TRUE))
  expect_length(list.files(dir, pattern = "^tmp_kimono"), 1)
})

test_that("kimono runs in parallel", {
  skip_on_cran()
  # the workers load the installed kimono: under devtools::test() that may be an older version
  skip_if("pkgload" %in% loadedNamespaces() && !identical(Sys.getenv("KIMONO_TEST_PARALLEL"), "true"),
          "set KIMONO_TEST_PARALLEL=true after installing the current version")
  ex <- make_example()
  sequential <- quietly(kimono(ex$input_data, ex$prior_network))
  parallel <- quietly(kimono(ex$input_data, ex$prior_network, core = 2))
  expect_equal(parallel, sequential)
})
