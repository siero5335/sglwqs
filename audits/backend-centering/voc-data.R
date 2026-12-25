# Analysis data of the published NHANES 2017-2020 VOC demonstration
# (Env Int 2026, 110480): adults >= 20 y, WTSAPRP > 0, complete cases on
# log GGT, 16 VOCs and the dag_primary covariates (n = 2090). Sourced by the
# scripts in this folder.
voc_analysis_data <- function(path) {
  tabs <- readRDS(path)
  voc_groups <- list(
    Aromatic_hydrocarbons = c("URX2MH", "URX34M", "URXBMA", "URXMAD", "URXPHG"),
    Dienes_alkenes_epoxides = c("URXDHB", "URXMB3", "URXIPM3", "URXHP2"),
    Nitrile_amide_cyanide_related = c("URXAAM", "URXAMC", "URXCEM", "URXCYM", "URXATC"),
    Reactive_aldehydes = c("URXHPM", "URXPMM")
  )
  voc <- unname(unlist(voc_groups))
  nh <- tabs$P_UVOC
  for (tab in c("P_DEMO", "P_BIOPRO", "P_HSCRP", "P_BMX", "P_ALB_CR", "P_COT"))
    nh <- merge(nh, tabs[[tab]], by = "SEQN", all.x = TRUE, sort = FALSE)
  nh$log_ggt <- log(nh$LBXSGTSI)
  nh$log_ucr <- log(nh$URXUCR)
  nh$log_cotinine <- log1p(nh$LBXCOT)
  nh$age <- nh$RIDAGEYR
  nh$sex <- factor(nh$RIAGENDR, levels = c(1, 2), labels = c("Male", "Female"))
  nh$race <- factor(nh$RIDRETH3)
  nh$bmi <- nh$BMXBMI
  nh$pir <- nh$INDFMPIR
  covs <- c("age", "sex", "race", "pir", "log_cotinine", "bmi", "log_ucr")
  vars <- c("SEQN", "SDMVPSU", "SDMVSTRA", "WTSAPRP", "log_ggt", voc, covs)
  ad <- nh[!is.na(nh$WTSAPRP) & nh$WTSAPRP > 0 & nh$RIDAGEYR >= 20, ]
  ad <- ad[stats::complete.cases(ad[, vars]) & is.finite(ad$log_ggt), ]
  cm <- stats::model.matrix(~ ., data = ad[, covs])
  cm <- cm[, colnames(cm) != "(Intercept)", drop = FALSE]
  colnames(cm) <- make.names(colnames(cm), unique = TRUE)
  md <- cbind(ad[, c("SEQN", "SDMVPSU", "SDMVSTRA", "WTSAPRP", "log_ggt", voc)],
              as.data.frame(cm))
  rownames(md) <- as.character(md$SEQN)
  cov_terms <- colnames(cm)
  stopifnot(nrow(md) == 2090)
  attr(md, "voc_groups") <- voc_groups
  attr(md, "cov_terms") <- cov_terms
  md
}
