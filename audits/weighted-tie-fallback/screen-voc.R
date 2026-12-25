# Rscript audits/weighted-tie-fallback/screen-voc.R NHANES_PUVOC_TABLES_RDS
#
# Checks whether the NHANES 2017-2020 VOC demonstration in the published
# article (Env Int 2026, 110480; survey-weighted SGL-WQS) reaches the weighted
# tie fallback of quantile_transform(), which version 1.0.3 changes. The
# fallback runs only when the survey-weighted quartile cutpoints of a
# training sample are duplicated. Screened: the full analysis data and 500
# random 60% training splits drawn as sglwqs() draws them for a gaussian
# outcome (seeds 1-500), plus the 30 seeds used for the published held-out
# runs. Analysis data preparation follows the published demo
# (adults >= 20 y, WTSAPRP > 0, complete cases on log GGT, 16 VOCs and the
# dag_primary covariates; n = 2090).
args <- commandArgs(TRUE)
tabs <- readRDS(args[1])
source("R/quantile_transform.R")

voc <- c("URX2MH", "URX34M", "URXBMA", "URXMAD", "URXPHG",
         "URXDHB", "URXMB3", "URXIPM3", "URXHP2",
         "URXAAM", "URXAMC", "URXCEM", "URXCYM", "URXATC",
         "URXHPM", "URXPMM")
nh <- tabs$P_UVOC
for (tab in c("P_DEMO", "P_BIOPRO", "P_HSCRP", "P_BMX", "P_ALB_CR", "P_COT"))
  nh <- merge(nh, tabs[[tab]], by = "SEQN", all.x = TRUE, sort = FALSE)
nh$log_ggt <- log(nh$LBXSGTSI)
nh$log_ucr <- log(nh$URXUCR)
nh$log_cotinine <- log1p(nh$LBXCOT)
covs <- c("RIDAGEYR", "RIAGENDR", "RIDRETH3", "INDFMPIR", "log_cotinine",
          "BMXBMI", "log_ucr")
vars <- c("SEQN", "SDMVPSU", "SDMVSTRA", "WTSAPRP", "log_ggt", voc, covs)
ad <- nh[!is.na(nh$WTSAPRP) & nh$WTSAPRP > 0 & nh$RIDAGEYR >= 20, ]
ad <- ad[stats::complete.cases(ad[, vars]) & is.finite(ad$log_ggt), ]
stopifnot(nrow(ad) == 2090)
X <- ad[, voc]
w <- ad$WTSAPRP
n <- nrow(X)

ties <- data.frame(
  variable = voc,
  max_tie_share = sapply(X, function(v) max(table(v)) / length(v)),
  max_tie_weight_share = sapply(X, function(v) max(tapply(w, v, sum)) / sum(w))
)

# A column enters the weighted fallback exactly when its weighted cutpoints
# from .compute_weighted_breaks() contain duplicates.
screen <- function(id, seed, idx) {
  dup <- vapply(voc, function(v) {
    b <- .compute_weighted_breaks(X[idx, v], w[idx], n_quantiles = 4)$breaks
    anyDuplicated(b) > 0
  }, logical(1))
  data.frame(id, seed, n_train = length(idx), fallback = sum(dup),
             variables = paste(voc[dup], collapse = ";"))
}
published_seeds <- c(71, 42, 123, 256, 314, 500, 617, 789, 888, 999,
                     1001, 1123, 1234, 1357, 1500, 1618, 1729, 1847, 1963,
                     2048, 2222, 2345, 2500, 2718, 2801, 3001, 3141, 3333,
                     3500, 3777)
split <- function(s) { set.seed(s); sample(n, floor(n * 0.6)) }
out <- rbind(
  screen("full", NA, seq_len(n)),
  do.call(rbind, lapply(1:500, function(s) screen("split60", s, split(s)))),
  do.call(rbind, lapply(published_seeds,
                        function(s) screen("split60_published_seed", s, split(s))))
)
write.csv(ties, "audits/weighted-tie-fallback/voc-ties.csv", row.names = FALSE)
write.csv(out, "audits/weighted-tie-fallback/screen-voc.csv", row.names = FALSE)
cat(sprintf("max tie share %.3f (%s); screens with fallback: %d of %d\n",
            max(ties$max_tie_share), ties$variable[which.max(ties$max_tie_share)],
            sum(out$fallback > 0), nrow(out)))
