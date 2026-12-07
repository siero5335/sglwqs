# Run from the package root: Rscript audits/tied-scores/replay.R FINAL_RES_DIR
library(dplyr)
pkgload::load_all(".", quiet = TRUE)
root <- commandArgs(TRUE)[1]
stem <- "compare_mixture_methods_43vars_30seeds"
src <- readLines(file.path(root, paste0(stem, ".Rmd")))
for (chunk in c("variable-definitions", "true-effects", "data-generation-function")) {
  start <- match(paste0("```{r ", chunk, "}"), src)
  end <- which(seq_along(src) > start & src == "```")[1]
  eval(parse(text = src[(start + 1):(end - 1)]))
}
cache <- list.files(file.path(root, paste0(stem, "_cache/html")),
                    "^run-analysis.*\\.rdx$", full.names = TRUE)
stopifnot(length(cache) == 1)
lazyLoad(sub("\\.rdx$", "", cache))
stopifnot(length(all_results) == 120)
replay <- function(r) {
  d <- generate_highdim_simdata(r$n, r$seed)
  set.seed(r$seed)
  tr <- sample(r$n, floor(r$n * .6))
  va <- setdiff(seq_len(r$n), tr)
  x <- d[, all_exposures]
  train <- suppressWarnings(quantile_transform(x[tr, ]))
  stopifnot(identical(train$q, quantile_transform(x[tr, ], breaks_list = train$breaks)$q))
  old <- lapply(train$breaks, function(b) b[c("breaks", "fallback")])
  w <- r$sglwqs_weights
  wt <- function(dir) {
    v <- w[w$Direction == dir, ]
    setNames(v$Weight, v$Variable)[all_exposures]
  }
  refit <- function(b) {
    q <- quantile_transform(x[va, ], breaks_list = b)$q
    ex <- lapply(r$sglwqs_group_val, function(v) {
      if (isTRUE(v$pos_excluded)) "positive" else if (isTRUE(v$neg_excluded)) "negative"
    })
    validation_glm(q, d$Y[va], d[va, c("sex","age","bmi")], wt("Positive"),
                   wt("Negative"), "gaussian", groups, excluded_directions = ex)$group_results
  }
  a <- refit(old)
  b <- refit(train$breaks)
  do.call(rbind, lapply(names(groups), function(g) {
    do.call(rbind, lapply(c("pos","neg"), function(dir) {
      keys <- paste(dir, c("estimate","se","pvalue"), sep = "_")
      original <- unlist(r$sglwqs_group_val[[g]][keys], use.names = FALSE)
      check <- unlist(a[[g]][keys], use.names = FALSE)
      stopifnot(isTRUE(all.equal(original, check, tolerance = 1e-8)))
      updated <- unlist(b[[g]][keys], use.names = FALSE)
      data.frame(n = r$n, seed = r$seed, group = g, direction = dir,
                 old = original[1], new = updated[1], old_se = original[2],
                 new_se = updated[2], old_p = original[3], new_p = updated[3])
    }))
  }))
}
print(replay(all_results[[1]]))
rows <- bind_rows(lapply(all_results, replay))
out <- "audits/tied-scores"
write.csv(rows, file.path(out, "paired.csv"), row.names = FALSE)
tab <- rows |> group_by(n, group, direction) |> summarize(
  across(c(old, new), list(median = ~median(.x, na.rm = TRUE),
                           q1 = ~quantile(.x, .25, na.rm = TRUE),
                           q3 = ~quantile(.x, .75, na.rm = TRUE))),
  old_sig = sum(old_p < .05, na.rm = TRUE), new_sig = sum(new_p < .05, na.rm = TRUE),
  old_valid = sum(is.finite(old)), new_valid = sum(is.finite(new)), .groups = "drop")
write.csv(tab, file.path(out, "summary.csv"), row.names = FALSE)
