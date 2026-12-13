simulate_xy <- function(n = 80, seed = 2){
  set.seed(seed)
  x <- data.table::data.table(matrix(stats::rnorm(n * 4), n))
  # names in non alphabetical order to catch misaligned results
  colnames(x) <- c("gene___b", "gene___a", "protein___d", "protein___c")
  y <- data.table::data.table(target = 3 * x$gene___b - 2 * x$protein___c + stats::rnorm(n, sd = 0.5))
  list(x = x, y = y)
}

test_that("train_kimono_sgl recovers the true predictors", {
  d <- simulate_xy()
  fit <- train_kimono_sgl(d$y, d$x)

  expect_equal(colnames(fit), c("predictor", "value", "r_squared", "mse", "predictor_layer"))
  value <- setNames(fit$value, fit$predictor)
  expect_gt(value[["b"]], 0.5)
  expect_lt(value[["c"]], -0.3)
  expect_gt(abs(value[["b"]]), abs(value[["a"]]))
  expect_gt(fit$r_squared[1], 0.8)
  expect_equal(fit$predictor_layer[fit$predictor == "c"], "protein")
})

test_that("train_kimono_sgl returns NULL without informative features", {
  d <- simulate_xy()
  x <- d$x[, 1, with = FALSE]
  expect_null(train_kimono_sgl(d$y, x))
})

test_that("calc_cv_sgl removes constant features", {
  d <- simulate_xy()
  d$x$gene___constant <- 1
  cv <- calc_cv_sgl(d$y, d$x)
  expect_false("gene___constant" %in% cv$features)
  expect_true(cv$lambda1.se > 0)
})

test_that("stability_selection assigns the values to the right predictors", {
  d <- simulate_xy()
  res <- stability_selection(d$y, data.table::as.data.table(scale(d$x)), nseeds = 3)

  expect_equal(res$predictor, c("(Intercept)", "b", "a", "d", "c"))
  value <- setNames(res$mean_value, res$predictor)
  expect_gt(value[["b"]], 0.5)
  expect_lt(value[["c"]], -0.3)
  expect_equal(res$sel_freq[res$predictor == "b"], 1)
  expect_equal(res$predictor_layer, c("(Intercept)", "gene", "gene", "protein", "protein"))
})

test_that("stability_selection returns NULL if no model can be fitted", {
  d <- simulate_xy()
  set.seed(5)
  noise <- data.table::data.table(target = stats::rnorm(80))
  expect_null(stability_selection(noise, d$x[, 1, with = FALSE], nseeds = 2))
})
