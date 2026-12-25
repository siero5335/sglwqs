# sparsegl's standardize = TRUE scales each column by its uncentered norm, so
# sglwqs centers design columns before the backend. Shifting a column must
# then leave the penalized slopes unchanged and only move the intercept.

test_that("backend fit is invariant to shifting a design column", {
  set.seed(11)
  n <- 300
  d <- rbinom(n, 1, 0.2)
  q <- sample(0:3, n, TRUE)
  y <- 0.5 * d + 0.5 * q + rnorm(n)
  fit_coef <- function(x) {
    f <- sglwqs:::.sgl_backend_fit_cv(
      x = x, y = y, group = c(1L, 2L), nfolds = 5,
      foldid = rep_len(1:5, n), asparse = 1,
      lambda = c(0.1, 0.03, 0.01, 0.004)
    )
    as.matrix(stats::coef(f, s = 0.004))[, 1]
  }
  c01 <- fit_coef(cbind(d = d, q = q))
  c12 <- fit_coef(cbind(d = d + 1, q = q + 5))
  expect_equal(unname(c01[c("d", "q")]), unname(c12[c("d", "q")]), tolerance = 1e-6)
  expect_gt(abs(c12[["d"]]), 0)
  # Same linear predictor on the original scale.
  eta01 <- c01[[1]] + c01[["d"]] * d + c01[["q"]] * q
  eta12 <- c12[[1]] + c12[["d"]] * (d + 1) + c12[["q"]] * (q + 5)
  expect_equal(eta01, eta12, tolerance = 1e-6)
})

test_that("weighted backend fits center with the weighted mean", {
  set.seed(13)
  n <- 200
  x <- cbind(a = rbinom(n, 1, 0.3), b = sample(0:3, n, TRUE))
  y <- 0.4 * x[, 1] + 0.3 * x[, 2] + rnorm(n)
  w <- runif(n, 0.5, 2)
  f <- sglwqs:::.sgl_backend_fit(x = x, y = y, group = 1:2, family = stats::gaussian(),
                                 weights = w, lambda = c(0.1, 0.01))
  expect_equal(unname(f$sglwqs_x_center), unname(colSums(x * w) / sum(w)))
  f2 <- sglwqs:::.sgl_backend_fit(x = x + 3, y = y, group = 1:2, family = stats::gaussian(),
                                  weights = w, lambda = c(0.1, 0.01))
  expect_equal(as.matrix(f$beta), as.matrix(f2$beta), tolerance = 1e-6)
})

test_that("intercept shift restores the original scale", {
  center <- c(a = 2, b = -1)
  beta <- Matrix::Matrix(c(1, 3, 0, 1), nrow = 2, sparse = TRUE,
                         dimnames = list(c("a", "b"), c("s0", "s1")))
  single <- list(b0 = c(s0 = 0.5, s1 = 0.2), beta = beta)
  out <- sglwqs:::.sgl_shift_backend_intercept(single, center)
  expect_equal(unname(out$b0), c(0.5 - (1 * 2 + 3 * -1), 0.2 - (0 * 2 + 1 * -1)))
  expect_named(out$b0, c("s0", "s1"))
  cv_like <- list(sparsegl.fit = single)
  expect_equal(
    sglwqs:::.sgl_shift_backend_intercept(cv_like, center)$sparsegl.fit$b0,
    out$b0
  )
  expect_identical(sglwqs:::.sgl_shift_backend_intercept(single, NULL), single)
})

test_that("coef() and predict() on the stored backend object use the original scale", {
  set.seed(12)
  n <- 200
  x <- cbind(a = rbinom(n, 1, 0.3) + 1, b = sample(0:3, n, TRUE) + 2)
  y <- 0.4 * x[, 1] + 0.3 * x[, 2] + rnorm(n)
  f <- sglwqs:::.sgl_backend_fit_cv(x = x, y = y, group = 1:2, nfolds = 4,
                                    foldid = rep_len(1:4, n), lambda = c(0.1, 0.01))
  expect_equal(unname(f$sglwqs_x_center), unname(colMeans(x)))
  cf <- as.matrix(stats::coef(f, s = 0.01))[, 1]
  eta <- cf[1] + drop(x %*% cf[-1])
  expect_equal(as.numeric(predict(f, x, s = 0.01)), unname(eta), tolerance = 1e-8)
  expect_lt(abs(mean(y - eta)), 1e-6)
})

test_that("sglwqs() stores the design centers on its backend fit", {
  dat <- make_simple_data(n = 150, seed = 21)
  fit <- suppressWarnings(sglwqs(
    X = dat[, c("x1", "x2", "x3", "x4")], y = dat$y,
    validation = FALSE, bootstrap = FALSE, nfolds = 3, seed = 21, verbose = FALSE
  ))
  center <- fit$fit$sglwqs_x_center
  expect_length(center, 8)
  expect_equal(unname(center[1:4]), unname(colMeans(fit$X_quantile)))
  expect_equal(unname(center[5:8]), -unname(colMeans(fit$X_quantile)))
})
