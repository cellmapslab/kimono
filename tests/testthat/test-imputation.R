test_that("knn_imputation imputes all missing values", {
  ex <- make_example()
  input_data <- add_missingness(ex$input_data, c("gene", "protein"))
  imputed <- suppressMessages(knn_imputation(input_data, seed = 1))

  expect_named(imputed, names(input_data))
  for (layer in names(imputed)) {
    expect_false(anyNA(imputed[[layer]]))
    expect_equal(dim(imputed[[layer]]), dim(input_data[[layer]]))
    expect_equal(colnames(imputed[[layer]]), colnames(input_data[[layer]]))
  }
  observed <- !is.na(as.matrix(input_data$gene))
  expect_equal(as.matrix(imputed$gene)[observed], as.matrix(input_data$gene)[observed])
})

test_that("ngMice imputes every layer, also after a complete layer", {
  ex <- make_example()
  # complete layer first: it must not stop the imputation of the following layers
  input_data <- add_missingness(ex$input_data[c("phenotype", "gene", "protein")], c("gene", "protein"))
  imputed <- suppressWarnings(ngMice(input_data, ex$prior_network, m = 2, printFlag = FALSE, seed = 1))

  expect_named(imputed, c("phenotype", "gene", "protein"))
  for (layer in names(imputed)) {
    expect_length(imputed[[layer]], 2)
    for (dataset in imputed[[layer]]) {
      expect_false(anyNA(dataset))
      expect_equal(nrow(dataset), 100)
    }
  }
  expect_equal(colnames(imputed$gene[[1]]), paste0("gene_", LETTERS[1:5]))
})

test_that("ng_predictor_matrix has the imputed features in the rows", {
  set.seed(4)
  n <- 200
  g1 <- stats::rnorm(n)
  data <- cbind(gene_1 = g1,
                sapply(2:6, function(i) g1 + stats::rnorm(n, sd = 0.1)),
                gene_7 = g1 + stats::rnorm(n, sd = 1))
  colnames(data) <- paste0("gene_", 1:7)
  # every gene connected to gene_1: all genes are connected via the network
  map <- data.frame(A = "gene_1", B = paste0("gene_", 2:7), layer_A = "gene", layer_B = "gene")
  network <- create_prior_network(map)

  pm <- ng_predictor_matrix(network, data, "gene___", corr_threshold = 0.1)

  expect_equal(rownames(pm), colnames(data))
  expect_equal(colnames(pm), colnames(data))
  expect_equal(unname(diag(pm)), rep(0, 7))
  # gene_1 is imputed with its five best correlated genes, gene_7 (noisy) is not used
  expect_equal(pm["gene_1", "gene_7"], 0)
  expect_equal(sum(pm["gene_1", ]), 5)
  # gene_1 is among the best predictors for gene_7
  expect_equal(pm["gene_7", "gene_1"], 1)
})

test_that("ngMice falls back to default mice predictors for layers without prior", {
  ex <- make_example()
  input_data <- add_missingness(ex$input_data[c("gene", "phenotype")], c("gene", "phenotype"), fraction = 0.1)
  expect_warning(imputed <- ngMice(input_data, ex$prior_network, m = 2, printFlag = FALSE, seed = 1),
                 "phenotype")
  expect_false(anyNA(imputed$phenotype[[1]]))
})
