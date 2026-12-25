# Rscript audits/backend-centering/fit-voc.R NHANES_PUVOC_TABLES_RDS PACKAGE_SOURCE LABEL [SEEDS] [CORES]
#
# Fits the published NHANES 2017-2020 VOC demonstration (Env Int 2026,
# 110480; Table 3) on all 2090 rows as it was run: refit = "full", no
# bootstrap, lambda.min on the explicit 120-point path, survey-weighted
# (svyglm) and unweighted (glm), over the 30 published seeds or the
# comma-separated SEEDS. A survey-weighted fit can take 15 minutes.
# PACKAGE_SOURCE is a sglwqs source tree, so the same script can be run on
# the code before and after backend centering (sglwqs 1.0.4). Writes the
# selection weights, selection-stage coefficients and refit estimates to
# audits/backend-centering/fit-voc-LABEL.csv. Data preparation: voc-data.R.
args <- commandArgs(TRUE)
suppressPackageStartupMessages({
  pkgload::load_all(args[2], quiet = TRUE, export_all = FALSE)
  library(survey)
})
label <- args[3]
options(survey.lonely.psu = "adjust")

source("audits/backend-centering/voc-data.R")
md <- voc_analysis_data(args[1])
voc_groups <- attr(md, "voc_groups")
voc <- unname(unlist(voc_groups))
cov_terms <- attr(md, "cov_terms")
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTSAPRP,
                 nest = TRUE, data = md)
lambda_path <- exp(seq(log(0.1), log(1e-8), length.out = 120))
seeds <- c(71, 42, 123, 256, 314, 500, 617, 789, 888, 999,
           1001, 1123, 1234, 1357, 1500, 1618, 1729, 1847, 1963, 2048,
           2222, 2345, 2500, 2718, 2801, 3001, 3141, 3333, 3500, 3777)
if (length(args) >= 4 && args[4] != "all")
  seeds <- as.integer(strsplit(args[4], ",")[[1]])
cores <- if (length(args) >= 5) as.integer(args[5]) else 8L

fit_one <- function(model, seed) {
  a <- list(
    X = md[, voc], y = md$log_ggt, covariates = md[, cov_terms],
    groups = voc_groups, n_quantiles = 4, family = "gaussian",
    lambda = "lambda.min", lambda_path = lambda_path, nfolds = 10,
    bootstrap = FALSE, parallel = FALSE, validation = FALSE, refit = "full",
    seed = seed, verbose = FALSE
  )
  if (model == "survey") {
    a$refit_engine <- "svyglm"
    a$survey_design <- des
    a$analysis_id <- md$SEQN
  } else {
    a$refit_engine <- "glm"
  }
  fit <- suppressWarnings(suppressMessages(do.call(sglwqs, a)))
  ct <- fit$refit_info$coef_table
  keep <- grepl("(_pos|_neg)$", rownames(ct))
  rbind(
    data.frame(term = names(fit$pos_weights), type = "pos_weight",
               value = unname(fit$pos_weights)),
    data.frame(term = names(fit$neg_weights), type = "neg_weight",
               value = unname(fit$neg_weights)),
    data.frame(term = names(fit$pos_coef), type = "pos_coef",
               value = unname(fit$pos_coef)),
    data.frame(term = names(fit$neg_coef), type = "neg_coef",
               value = unname(fit$neg_coef)),
    data.frame(term = rownames(ct)[keep], type = "refit_estimate",
               value = unname(ct[keep, "Estimate"])),
    data.frame(term = "lambda", type = "selected_lambda",
               value = fit$selection_diagnostics$selected_lambda)
  ) |> transform(model = model, seed = seed, label = label)
}
jobs <- expand.grid(seed = seeds, model = c("survey", "unweighted"),
                    stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)),
                          function(i) fit_one(jobs$model[i], jobs$seed[i]),
                          mc.cores = cores)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop(res[[which(bad)[1]]])
write.csv(do.call(rbind, res),
          file.path("audits/backend-centering", paste0("fit-voc-", label, ".csv")),
          row.names = FALSE)
