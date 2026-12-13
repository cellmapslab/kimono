test_that("load_mapping adds the layer names", {
  map <- load_mapping(data.frame(gene = c("a", "b"), protein = c("x", "y")))
  expect_equal(colnames(map), c("A", "B", "layer_A", "layer_B"))
  expect_equal(unique(map$layer_A), "gene")
  expect_equal(unique(map$layer_B), "protein")

  map <- load_mapping(data.frame(c("a", "b"), c("x", "y")), c("l1", "l2"))
  expect_equal(unique(map$layer_B), "l2")

  expect_error(load_mapping(data.frame(a = 1, b = 2, c = 3)), "two columns")
})

test_that("create_prior_network builds prefixed nodes with a layer attribute", {
  map <- data.frame(A = c("a", "a", "b", "", "c"),
                    B = c("x", "x", "y", "z", NA),
                    layer_A = "gene", layer_B = "protein")
  g <- create_prior_network(map)

  expect_s3_class(g, "igraph")
  expect_false(igraph::is_directed(g))
  expect_setequal(igraph::V(g)$name, c("gene___a", "gene___b", "protein___x", "protein___y"))
  expect_equal(igraph::V(g)["gene___a"]$layer, "gene")
  # duplicated and empty mappings are removed
  expect_equal(igraph::ecount(g), 2)
})

test_that("create_prior_network keeps the same feature name in different layers apart", {
  map <- data.frame(A = "TP53", B = "TP53", layer_A = "gene", layer_B = "protein")
  g <- create_prior_network(map)
  expect_setequal(igraph::V(g)$name, c("gene___TP53", "protein___TP53"))
})

test_that("create_prior_network checks its input", {
  expect_error(create_prior_network(data.frame(A = 1, B = 2)), "layer_A")
})
