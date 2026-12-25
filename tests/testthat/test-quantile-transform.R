# Replaying stored tie-fallback breaks on values that were not in the training
# data. Earlier replay tests only re-scored the training data itself (every
# value is in level_map) or used continuous data without ties (the fallback
# branch never runs), so the unseen-value path was never exercised.

fit_tie_fallback <- function(x, weights = NULL) {
  expect_warning(
    fit <- quantile_transform(cbind(x = x), weights = weights),
    "many tied values"
  )
  fit
}

replay_scores <- function(fit, x_new) {
  unname(quantile_transform(cbind(x = x_new), breaks_list = fit$breaks)$q[, 1])
}

# Training value at or just below each new value, used to check that an unseen
# value is scored like its nearest lower neighbour.
training_scores <- function(fit, x_train) {
  sapply(sort(unique(x_train)), function(v) fit$q[match(v, x_train), 1])
}

expect_monotone_replay <- function(fit, x_train, x_new) {
  q_new <- replay_scores(fit, x_new)
  ord <- order(x_new)
  expect_false(anyNA(q_new))
  expect_true(
    all(diff(q_new[ord]) >= 0),
    info = paste(
      "replayed scores must not decrease with concentration;",
      paste(sprintf("%g->%g", x_new[ord], q_new[ord]), collapse = " ")
    )
  )
  invisible(q_new)
}

lod_train <- c(rep(0, 80), 1:20)
lod_new <- c(-1, 0, 0.5, 1, 5, 10.5, 19.5, 20, 25)

test_that("rank tie fallback replays unseen values in concentration order", {
  fit <- fit_tie_fallback(lod_train)
  expect_identical(fit$breaks$x$fallback, "rank")
  expect_monotone_replay(fit, lod_train, lod_new)
})

test_that("rank tie fallback scores an unseen value between its training neighbours", {
  fit <- fit_tie_fallback(lod_train)
  lv <- sort(unique(lod_train))
  s <- training_scores(fit, lod_train)

  q_new <- replay_scores(fit, c(0.5, 10.5, 19.5))
  lower <- s[findInterval(c(0.5, 10.5, 19.5), lv)]
  upper <- s[findInterval(c(0.5, 10.5, 19.5), lv) + 1L]
  expect_true(all(q_new >= lower & q_new <= upper))
})

test_that("rank tie fallback clamps values outside the training range", {
  fit <- fit_tie_fallback(lod_train)
  s <- training_scores(fit, lod_train)

  # Same clamping as the non-fallback cut() path: below the training minimum
  # gets the lowest training score, above the maximum the highest.
  expect_equal(replay_scores(fit, -1), s[[1]])
  expect_equal(replay_scores(fit, 25), s[[length(s)]])
})

test_that("rank tie fallback keeps training scores and NA on replay", {
  fit <- fit_tie_fallback(lod_train)
  expect_equal(replay_scores(fit, lod_train), fit$q[, 1])
  expect_true(is.na(replay_scores(fit, c(NA, 5))[1]))
})

test_that("rank tie fallback is monotone for ties in the middle of the range", {
  # Rounding-type ties: a block of identical values between distinct ones.
  x_train <- c(1:20, rep(50, 60), 81:100)
  fit <- fit_tie_fallback(x_train)
  x_new <- c(0, 10.5, 20.5, 49, 50, 51, 80.5, 90.5, 101)
  expect_monotone_replay(fit, x_train, x_new)
})

test_that("tie fallback replay leaves an untied column unchanged", {
  train <- cbind(tied = lod_train, cont = seq(0.5, 50, by = 0.5))
  expect_warning(fit <- quantile_transform(train), "many tied values")
  new <- cbind(tied = lod_new, cont = seq(1, 45, length.out = length(lod_new)))
  replay <- quantile_transform(new, breaks_list = fit$breaks)$q
  direct <- quantile_transform(new[, "cont", drop = FALSE],
                               breaks_list = fit$breaks["cont"])$q
  expect_equal(unname(replay[, "cont"]), unname(direct[, 1]))
  expect_true(all(diff(replay[order(lod_new), "tied"]) >= 0))
})

test_that("weighted tie fallback replays unseen values in concentration order", {
  fit <- fit_tie_fallback(lod_train, weights = rep(1, length(lod_train)))
  expect_identical(fit$breaks$x$fallback, "weighted_rank")
  expect_monotone_replay(fit, lod_train, lod_new)
})

test_that("weighted tie fallback does not collapse detected and non-detected", {
  # With equal weights the training data have two distinguishable groups
  # (80 non-detects, 20 detects). Scoring both groups the same turns the
  # exposure into a constant, unlike the unweighted rank fallback.
  fit <- fit_tie_fallback(lod_train, weights = rep(1, length(lod_train)))
  expect_lt(max(fit$q[lod_train == 0, 1]), min(fit$q[lod_train > 0, 1]))
})

test_that("tie fallback scores a value between training levels by its ECDF position", {
  # 80 non-detects at 0 and 20 detects from 5 to 24. A new detect of 2 lies
  # above 80% of the training data, so it belongs in the top quartile, not
  # with the non-detects (its lower training neighbour).
  x_train <- c(rep(0, 80), 5:24)
  for (w in list(NULL, rep(1, length(x_train)))) {
    fit <- fit_tie_fallback(x_train, weights = w)
    q <- replay_scores(fit, c(0, 2, 5))
    expect_gt(q[2], q[1])
    expect_equal(q[2], 3)
    expect_lte(q[2], q[3])
  }
})

test_that("tie fallback specs without cumulative shares keep the lower-neighbour score", {
  x_train <- c(rep(0, 80), 5:24)
  fit <- fit_tie_fallback(x_train)
  old <- fit$breaks
  old$x[c("level_values", "level_cdf", "n_quantiles")] <- NULL
  q_old <- unname(quantile_transform(cbind(x = c(0, 2)), breaks_list = old)$q[, 1])
  expect_equal(q_old[2], q_old[1])
})
