# Rscript audits/backend-centering/compare-voc.R
# Compares fit-voc-v1.0.3.csv (before backend centering) with
# fit-voc-v1.0.4.csv (after) and writes compare-voc.csv: the largest absolute
# difference per model and quantity over terms and seeds, and the largest
# value for scale.
a <- read.csv("audits/backend-centering/fit-voc-v1.0.3.csv")
b <- read.csv("audits/backend-centering/fit-voc-v1.0.4.csv")
key <- c("model", "seed", "type", "term")
m <- merge(a[, c(key, "value")], b[, c(key, "value")], by = key,
           all = TRUE, suffixes = c("_v103", "_v104"))
stopifnot(!anyNA(m$value_v103), !anyNA(m$value_v104))
m$abs_diff <- abs(m$value_v104 - m$value_v103)
out <- do.call(rbind, lapply(split(m, m[, c("model", "type")], drop = TRUE), function(d)
  data.frame(model = d$model[1], type = d$type[1], n = nrow(d),
             max_abs_value = max(abs(d$value_v103)),
             max_abs_diff = max(d$abs_diff),
             max_rel_diff = max((d$abs_diff / abs(d$value_v103))[d$value_v103 != 0], 0),
             zero_pattern_same = all((d$value_v103 == 0) == (d$value_v104 == 0)))))
rownames(out) <- NULL
write.csv(out, "audits/backend-centering/compare-voc.csv", row.names = FALSE)
print(out, digits = 3)
