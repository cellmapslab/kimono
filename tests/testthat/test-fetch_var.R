prefixed <- function(input_data){
  for (layer in names(input_data)) {
    colnames(input_data[[layer]]) <- paste0(layer, "___", colnames(input_data[[layer]]))
  }
  input_data
}

test_that("fetch_var collects the cross layer features of all neighbours within the layer", {
  map <- data.frame(A = c("gene_A", "gene_A", "gene_B", "gene_C"),
                    B = c("gene_B", "gene_C", "m", "n"),
                    layer_A = "gene",
                    layer_B = c("gene", "gene", "protein", "protein"))
  prior <- create_prior_network(map)
  ex <- make_example()
  input_data <- prefixed(ex$input_data[c("gene", "protein")])

  vars <- fetch_var("gene___gene_A", prior, input_data, prior_missing = character(0))

  expect_equal(colnames(vars$y), "gene___gene_A")
  expect_setequal(colnames(vars$x), c("gene___gene_B", "gene___gene_C", "protein___m", "protein___n"))
})

test_that("fetch_var adds the features of layers without prior and removes self loops", {
  ex <- make_example()
  input_data <- prefixed(ex$input_data)
  vars <- fetch_var("protein___m", ex$prior_network, input_data, prior_missing = "phenotype")

  expect_true("phenotype___z" %in% colnames(vars$x))
  expect_true("gene___gene_A" %in% colnames(vars$x))
  expect_false("protein___m" %in% colnames(vars$x))
})

test_that("fetch_var returns NULL for nodes without data", {
  ex <- make_example()
  input_data <- prefixed(ex$input_data["gene"])
  expect_null(fetch_var("protein___m", ex$prior_network, input_data, prior_missing = character(0)))
})
