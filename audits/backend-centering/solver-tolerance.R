# Rscript audits/backend-centering/solver-tolerance.R NHANES_PUVOC_TABLES_RDS
#
# Explains the differences in compare-voc.csv for the unweighted VOC fit.
# Its exposures are tie-free unweighted quartile scores, so every column has
# nearly the same uncentered/centered norm ratio r (about 1.67) and centering
# should only rescale lambda: a centered fit at r * L should match an
# uncentered fit at L. The check uses the selection-stage design without
# covariates (16 exposures, positive and negative copies, 4 groups x 2
# directions), on 12 lambdas from 1e-2 to 1e-5, at sparsegl's default
# tolerance and at eps = 1e-12. Writes solver-tolerance.csv: the largest
# absolute coefficient difference for each comparison.
args <- commandArgs(TRUE)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("audits/backend-centering/voc-data.R")
md <- voc_analysis_data(args[1])
groups <- attr(md, "voc_groups")
voc <- unname(unlist(groups))
qu <- suppressWarnings(quantile_transform(md[, voc])$q)
ratios <- apply(qu, 2, function(v) sqrt(sum(v^2)) / sqrt(sum((v - mean(v))^2)))
r <- ratios[[1]]
gid <- rep(seq_along(groups), lengths(groups))
G <- length(groups)
base <- list(x = cbind(qu, -qu), y = md$log_ggt, group = c(gid, gid + G),
             lower_bnd = rep(0, 2 * G))
L <- exp(seq(log(1e-2), log(1e-5), length.out = 12))
tight <- list(eps = 1e-12, maxit = 1e9)
uncentered <- function(lam, ...) do.call(sparsegl::sparsegl, c(base, list(lambda = lam), ...))
centered <- function(lam, ...) do.call(.sgl_backend_fit, c(base, list(lambda = lam), ...))
u0 <- uncentered(L); c0 <- centered(r * L)
u1 <- uncentered(L, tight); c1 <- centered(r * L, tight)
d <- function(a, b) max(abs(as.matrix(a$beta) - as.matrix(b$beta)))
out <- data.frame(
  comparison = c("uncentered: default eps vs eps = 1e-12",
                 "centered: default eps vs eps = 1e-12",
                 "default eps: uncentered(L) vs centered(r * L)",
                 "eps = 1e-12: uncentered(L) vs centered(r * L)",
                 "largest |coefficient| (uncentered, eps = 1e-12)"),
  value = c(d(u0, u1), d(c0, c1), d(u0, c0), d(u1, c1), max(abs(as.matrix(u1$beta))))
)
out <- rbind(out, data.frame(
  comparison = c("norm ratio r: min over exposures", "norm ratio r: max over exposures"),
  value = range(ratios)))
write.csv(out, "audits/backend-centering/solver-tolerance.csv", row.names = FALSE)
print(out, digits = 3)
