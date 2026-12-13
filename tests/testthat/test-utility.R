test_that("calc_r_square and calc_mse", {
  y <- c(1, 2, 3, 4)
  expect_equal(calc_r_square(y, y), 1)
  expect_equal(calc_mse(y, y), 0)
  expect_equal(calc_mse(y, y + 2), 4)
  expect_equal(calc_r_square(y, rep(mean(y), 4)), 0)
  # works for one column matrices as well
  expect_equal(calc_mse(matrix(y), y + 1), 1)
})

test_that("calc_frobenius_norm is 1 for perfectly correlated and 0 for orthogonal features", {
  x <- cbind(1:10, 2 * (1:10), 3 * (1:10))
  expect_equal(calc_frobenius_norm(x), 1)
  orthogonal <- cbind(c(1, -1, 1, -1), c(1, 1, -1, -1))
  expect_equal(calc_frobenius_norm(orthogonal), 0)
})

test_that("calc_tau and calc_alpha handle groups of single features", {
  x <- cbind(a = c(1, -1, 1, -1), b = c(1, 1, -1, -1))
  expect_equal(calc_tau(x), 1)
  # every group has only one feature: no correlation information, falls back to 1
  expect_equal(calc_alpha(x, c(1, 2)), 1)
  expect_true(is.finite(calc_alpha(cbind(x, c = 1:4), c(1, 1, 2))))
})

test_that("parsing_name splits at the first separator", {
  res <- parsing_name(c("gene___A", "(Intercept)", "protein___x___y"))
  expect_equal(res$prefix, c("gene", "(Intercept)", "protein"))
  expect_equal(res$id, c("A", "(Intercept)", "x___y"))
})

test_that("parsing_name works without any prefixed name", {
  res <- parsing_name("(Intercept)")
  expect_equal(res$prefix, "(Intercept)")
  expect_equal(res$id, "(Intercept)")
})

test_that("parse_prior_groups numbers the layers", {
  expect_equal(parse_prior_groups(c("b___1", "a___2", "b___3")), c(2, 1, 2))
})

test_that("is_underpowered detects constant features", {
  x <- cbind(a = c(1, 1, 1), b = c(1, 2, 3))
  expect_equal(unname(is_underpowered(x)), c(TRUE, FALSE))
})

test_that("is_valid checks the number of usable features", {
  x <- data.frame(a = 1:3, b = c(1, NA, 3), c = 3:1)
  expect_false(is_valid(x, 4, "sgl"))
  expect_true(is_valid(x, 2, "sgl"))
  expect_false(is_valid(x, 3, "sgl"))   # one feature with NA
  expect_true(is_valid(x, 3, "galasso")) # NAs allowed
})

test_that("preprocess_data removes missing values for sgl only", {
  y <- data.table::data.table(target = c(1, NA, 3, 4, 5))
  x <- data.table::data.table(a = c(1, 2, 3, 4, 6), b = c(NA, 1, 2, 3, 3))
  sgl <- preprocess_data(y, x, "sgl")
  expect_equal(nrow(sgl$y), 4)
  expect_equal(colnames(sgl$x), "a")
  expect_equal(colnames(sgl$y), "target")
  expect_equal(mean(scale(c(1, 3, 4, 5))), mean(sgl$y$target))

  # imputation based methods keep all samples and features (NAs are handled by the imputed data)
  galasso_input <- preprocess_data(y, x, "galasso")
  expect_equal(nrow(galasso_input$y), 5)
  expect_equal(colnames(galasso_input$x), c("a", "b"))
  expect_true(anyNA(galasso_input$x))
})

test_that("preprocess_scdata drops features with >= 30% missing values", {
  y <- data.table::data.table(t = c(1, 2, 3, 4, 5, NA))
  x <- data.table::data.table(a = c(1, 2, 3, 4, 6, 1), b = c(NA, NA, 2, 3, 3, 1), c = c(1, NA, 1, 2, 2, 2))
  res <- preprocess_scdata(y, x)
  expect_equal(colnames(res$x), c("a", "c"))
  expect_equal(nrow(res$x), 4)
  expect_equal(nrow(res$y), 4)
  expect_false(anyNA(res$x))
})

test_that("calc_lambda1.se uses the standard error across folds", {
  lambdas <- c(1, 0.5, 0.25, 0.1)
  error_cv <- rbind(c(2.0, 1.1, 1.0, 1.2),
                    c(2.0, 1.3, 1.0, 1.2),
                    c(2.0, 1.2, 1.0, 1.2))
  # minimum at lambda 0.25 with se 0: only lambda 0.25 qualifies
  expect_equal(calc_lambda1.se(lambdas, error_cv), 0.25)

  error_cv[, 3] <- c(0.9, 1.1, 1.0)
  # se at the minimum is 0.2 / sqrt(3) ~ 0.115: lambda 0.5 (mean 1.2) is too far, 0.1 (1.2) as well
  expect_equal(calc_lambda1.se(lambdas, error_cv), 0.25)

  error_cv[, 3] <- c(0.5, 1.5, 1.0)
  # se ~ 0.29: lambda 0.5 (1.2) is within one se and is the largest such lambda
  expect_equal(calc_lambda1.se(lambdas, error_cv), 0.5)
})

test_that("save_kimono writes a tsv", {
  withr_dir <- tempfile()
  dir.create(withr_dir)
  old <- setwd(withr_dir)
  on.exit(setwd(old))
  res <- data.frame(target = "a", predictor = "b", target_layer = "gene")
  file <- NULL
  utils::capture.output(file <- save_kimono(res))
  expect_true(file.exists(file))
  expect_equal(utils::read.delim(file)$predictor, "b")
})
