# sglwqs(n_quantiles = NULL): exposure scores computed outside the package are
# used as given (ported from the 1.0.2.9001 Stage 1 research build).

.pre_data <- function(n = 300, seed = 3) {
  set.seed(seed)
  raw <- as.data.frame(matrix(rnorm(n * 4), n, dimnames = list(NULL, paste0("x", 1:4))))
  y <- 0.5 * raw$x1 + 0.3 * raw$x2 + rnorm(n)
  list(raw = raw, y = y, q = as.data.frame(quantile_transform(raw)$q))
}

test_that("precomputed quartile scores reproduce the internal quantile transform", {
  d <- .pre_data()
  f4 <- sglwqs(X = d$raw, y = d$y, seed = 1, nfolds = 5, verbose = FALSE)
  f0 <- sglwqs(X = d$q, y = d$y, n_quantiles = NULL, seed = 1, nfolds = 5, verbose = FALSE)
  expect_equal(f0$pos_coef, f4$pos_coef)
  expect_equal(f0$neg_coef, f4$neg_coef)
  expect_null(f0$n_quantiles)
  expect_null(f0$quantile_breaks)
  expect_identical(f0$quantile_weights_source, "not_applicable")
  expect_match(paste(capture.output(print(f0)), collapse = "\n"), "precomputed")
})

test_that("shifting a precomputed score leaves selection and predictions unchanged", {
  # A detection flag coded 0/1 or 1/2 must give the same fit once the backend
  # design is centered.
  d <- .pre_data()
  set.seed(4)
  flag <- rbinom(nrow(d$q), 1, 0.2)
  y <- d$y + 0.4 * flag
  x01 <- cbind(d$q, det = flag)
  x12 <- cbind(d$q, det = flag + 1)
  f01 <- sglwqs(X = x01, y = y, n_quantiles = NULL, seed = 1, nfolds = 5, verbose = FALSE)
  f12 <- sglwqs(X = x12, y = y, n_quantiles = NULL, seed = 1, nfolds = 5, verbose = FALSE)
  expect_equal(f01$pos_coef, f12$pos_coef, tolerance = 1e-6)
  expect_equal(f01$neg_coef, f12$neg_coef, tolerance = 1e-6)
  expect_gt(f01$pos_coef[["det"]], 0)
  expect_equal(predict(f01, newdata = x01), predict(f12, newdata = x12), tolerance = 1e-6)
})

test_that("the validation path uses the supplied scores as given", {
  d <- .pre_data()
  fv <- sglwqs(X = d$q, y = d$y, n_quantiles = NULL, validation = TRUE,
               seed = 1, nfolds = 5, verbose = FALSE)
  expect_equal(unname(fv$X_quantile), unname(as.matrix(d$q)))
  expect_equal(predict(fv, newdata = d$q), predict(fv))
})

test_that("n_quantiles = NULL rejects cutpoint weights and non-finite or unnamed scores", {
  d <- .pre_data(n = 120)
  expect_error(
    sglwqs(X = d$q, y = d$y, n_quantiles = NULL, quantile_weights = rep(1, 120),
           verbose = FALSE),
    "quantile_weights"
  )
  bad <- d$q
  bad$x1[3] <- Inf
  expect_error(sglwqs(X = bad, y = d$y, n_quantiles = NULL, verbose = FALSE), "finite")
  expect_error(.transform_sglwqs_exposures(bad, NULL), "finite numeric")
  expect_error(.transform_sglwqs_exposures(matrix(1:4, 2), NULL), "column names")
})
