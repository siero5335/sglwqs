test_that("tied training scores are reproducible without reranking new data", {
  x <- data.frame(x = c(rep(0, 8), 1:8, NA))
  for (w in list(NULL, seq_len(nrow(x))^0.1)) {
    expect_warning(a <- quantile_transform(x, weights = w), "many tied")
    score <- function(v) quantile_transform(data.frame(x = v), breaks_list = a$breaks)$q[, 1]
    expect_equal(score(x$x), a$q[, 1])
    expect_equal(score(c(20, 0, -1)), a$q[c(16, 1, 1), 1])
  }
})
