simulate_imputed <- function(n = 80, m = 3, seed = 3){
  set.seed(seed)
  base <- data.frame(a = stats::rnorm(n), b = stats::rnorm(n), c = stats::rnorm(n))
  base$t <- 2 * base$a + stats::rnorm(n, sd = 0.5)
  imputations <- lapply(seq_len(m), function(i) {
    d <- base
    d$b <- d$b + stats::rnorm(n, sd = 0.05) # imputations differ slightly
    d
  })
  imputed_data <- list(gene = lapply(imputations, function(d) d[, c("a", "b", "t")]),
                       protein = lapply(imputations, function(d) d[, "c", drop = FALSE]))
  # original data: predictors in a different order than the imputed data, with NAs
  var_x <- data.table::data.table(protein___c = base$c, gene___b = base$b, gene___a = base$a)
  var_x$gene___b[1:4] <- NA
  var_y <- data.table::data.table(gene___t = base$t)
  list(imputed_data = imputed_data, var_x = var_x, var_y = var_y)
}

test_that("stack_imputed combines the layers of each imputation", {
  d <- simulate_imputed()
  stacked <- stack_imputed(d$imputed_data)
  expect_length(stacked, 3)
  expect_equal(colnames(stacked[[1]]), c("gene___a", "gene___b", "gene___t", "protein___c"))
})

test_that("coef_to_matrix handles lists, vectors and matrices", {
  expect_equal(coef_to_matrix(list(c(1, 2), c(3, 4)), 2), matrix(1:4, 2))
  expect_equal(coef_to_matrix(c(1, 2), 3), matrix(rep(c(1, 2), 3), 2))
  expect_equal(coef_to_matrix(matrix(1:4, 2), 2), matrix(1:4, 2))
})

test_that("adaptive_weights uses gamma = ceiling(2v / (1 - v)) + 1", {
  expect_equal(adaptive_weights(1, v = 0.5, eps = 0), 1)
  expect_equal(adaptive_weights(2, v = 0.5, eps = 0), 2^-3)
  expect_equal(adaptive_weights(2, v = 0.2, eps = 0), 2^-2)
  # v >= 1 (more features than samples): gamma falls back to 1
  expect_equal(adaptive_weights(2, v = 1.2, eps = 0), 0.5)
})

for (method in c("galasso", "salasso")) {
  test_that(paste(method, "labels the coefficients with the right predictors"), {
    d <- simulate_imputed()
    fun <- get(method)
    for (adw in c(FALSE, TRUE)) {
      res <- fun(d$var_y, d$var_x, stack_imputed(d$imputed_data), ADW_calculation = adw)
      value <- setNames(res$value, res$predictor)
      expect_equal(res$predictor[1], "(Intercept)")
      expect_setequal(res$predictor[-1], c("a", "b", "c"))
      expect_gt(value[["a"]], 0.7)
      expect_lt(abs(value[["b"]]), 0.5)
      expect_lt(abs(value[["c"]]), 0.5)
      expect_equal(res$predictor_layer[res$predictor == "c"], "protein")
      expect_gt(res$r_squared[1], 0.7)
    }
  })
}

test_that("galasso returns NULL if the target is missing from the imputed data", {
  d <- simulate_imputed()
  var_y <- data.table::data.table(gene___unknown = 1:80)
  expect_null(galasso(var_y, d$var_x, stack_imputed(d$imputed_data), FALSE))
})
