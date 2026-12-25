# sglwqs 1.0.4

## New features

* `sglwqs(n_quantiles = NULL)` accepts finite numeric exposure scores
  computed outside the package and uses them as given in selection,
  validation, refits and `predict()` (ported from the 1.0.2.9001 Stage 1
  research build). No cutpoints are learned, so `quantile_weights` cannot be
  used, and survey or observation weights are not taken as cutpoint weights
  (`quantile_weights_source = "not_applicable"`). `predict(newdata = ...)`
  needs new scores on the same scale. Selection weights are relative to the
  units of the supplied scores, so scores on different scales give weights
  that mix importance and scale.

## Bug fixes

* The selection-stage fit now centers each design column (with the weighted
  mean when observation weights are used) before calling `sparsegl`, and
  shifts the stored intercepts back so that `coef()` and `predict()` on the
  backend fit use the original scale. `sparsegl`'s `standardize = TRUE`
  divides each column by its uncentered norm, so the penalty previously
  depended on where a column started and on its mean/SD ratio: for example,
  a detection flag coded 1/2 was penalized more than the same flag coded
  0/1. The centers are stored in `fit$fit$sglwqs_x_center`.
  - Fits whose exposures are all tie-free, unweighted quartile scores are
    essentially unchanged: every column has the same mean/SD ratio, so the
    penalty changes by a common factor that the cross-validated `lambda`
    absorbs (on an explicit `lambda_path`, cross-validation may then pick a
    neighbouring grid point). With a fixed numeric `lambda`, the penalty
    strength that a given value corresponds to does change. With quantile
    weights, each score's unweighted share differs slightly across columns,
    so relative penalties can change slightly.
  - Fits that include tie-fallback scores or binary columns can select
    differently.
  - In the published NHANES VOC demonstration (all 2090 rows, `lambda.min`,
    three seeds), downstream estimates changed by at most 0.003 with survey
    weights (for example, -0.176 to -0.179 for the negative
    diene/alkene/epoxide index) and 0.006 without; selection weights
    changed by at most 0.03 and 0.08, and a small negative URXCYM weight
    (0.01-0.03) dropped to zero in two of three survey-weighted seeds. These
    differences are of the same order as `sparsegl`'s convergence error at
    its default tolerance on this design (`audits/backend-centering/`).
* When stored tie-fallback breaks are reapplied (validation, prediction),
  a value not seen in training that lies between two training values is now
  scored by its position in the training ECDF, `floor(n_quantiles * F)`
  where `F` is the (weighted) share of training data at or below it, kept
  between the scores of its two neighbouring training values. Previously it
  took the score of the nearest training value below it, so a detected value
  below the smallest detected training value received the non-detect score.
  Values outside the training range still get the lowest or
  highest training score. Breaks saved by sglwqs 1.0.3 or earlier lack the
  cumulative shares and keep the previous rule.

# sglwqs 1.0.3

## Bug fixes

* `quantile_transform()` with weights now scores tied values in the weighted
  tie fallback at the midpoint of the weighted ECDF interval each tied value
  occupies, the weighted counterpart of the average-rank rule used without
  weights. Previously each tied value was scored at the upper end of its
  interval, so a large block of tied values (for example, non-detects
  substituted at a detection limit) received the same top score as the
  detected values above it, and the exposure could become constant. For
  example, with 80 non-detects and 20 detected values and equal weights, all
  100 observations were scored 3; they are now scored 1 and 3, as without
  weights.
* Affected analyses use weights for quantile scoring (`quantile_weights`, or
  by default the `survey_design` sampling weights or `obs_weights`) and have
  at least one exposure whose weighted quantile cutpoints coincide because of
  ties. Unweighted analyses and exposures without such ties are unaffected.
  Rescoring of values not seen in training is unchanged from 1.0.2.
* The published NHANES VOC demonstration (survey weights) is unaffected: its
  largest tie share is 17.2% (URXCYM), and neither the full analysis data nor
  500 random 60% training splits reach the weighted tie fallback
  (`audits/weighted-tie-fallback/`).

# sglwqs 1.0.2

## Bug fixes

* When tied exposure values collapse quantile cutpoints (for example, after
  substitution at a detection limit), the training step now saves its fallback
  scoring rule for validation and prediction. Previously, training used rank
  scores but reapplication used the deduplicated cutpoints, so the same value
  could receive different scores. Training scores and selection weights are
  unchanged.
* With `validation = FALSE, refit = "full"`, the downstream GLM reuses the
  original full-data scores. Its coefficients, standard errors and p-values,
  and predictions from `predict(fit)` without new data, are unchanged by
  this fix. This also applies when bootstrap weights are used. By contrast,
  `predict(fit, newdata = ...)` scores raw exposures again, even when given
  the original rows. Refit previously saved models to use the new scoring
  rule for such predictions.
* No change attributable to this fix was identified in the published results
  checked. Two additional public notebooks showed differences: some validation
  GLM estimates and p-values changed in the 43-exposure simulation, and
  validation scores changed in the nutrient demo (downstream estimates were
  not compared for that demo).

# sglwqs 1.0.1

## Documentation

* Downstream GLM and multiple-imputation documentation now describes returned
  values as coefficient, uncertainty, or model summaries rather than using
  broad inferential wording. Function and object names remain unchanged for
  backward compatibility; numerical calculations are unchanged.

# sglwqs 1.0.0

## Publication

* The SGL-WQS methods article is now published in *Environment International*:
  Kawashima, Takaguchi, Suzuki, and Eguchi (2026), article 110480,
  doi:10.1016/j.envint.2026.110480. This release incorporates the accepted
  manuscript revision implementation previously maintained on
  `paper/envint-revision-docs`.
* This is the first stable public release of the package API associated with
  the published methods article.

## Bug fixes

* Bootstrap-only inference summaries now label WQS positive/negative rows as
  loading magnitudes and suppress p-values for these loading rows, avoiding
  confusion with signed downstream refit coefficients.
* Covariate bootstrap summaries and MI bootstrap inference summaries now respect
  the requested confidence level when intervals are displayed.
* Stratified binomial bootstrap resampling now handles singleton strata without
  falling into R's scalar `sample()` behavior.
* MI bootstrap pooling now preserves matrix dimensions when there is only one
  exposure variable.
* `tidy(what = "coefficients", conf.int = TRUE)` now merges bootstrap
  confidence intervals for WQS coefficient rows when intercept or covariate rows
  are present.
* `sglwqs()` and `sglwqs_mice()` now validate that `train_prop` is a single
  finite value strictly between 0 and 1.
* Parallel bootstrap batches now fall back to sequential retry when the future
  backend fails at the batch level, and representative bootstrap errors are
  retained for diagnostics.
* Bootstrap diagnostics now retain per-iteration error messages and
  batch-level future backend failures in returned objects; failed parallel
  backends degrade remaining batches to sequential execution. Multiple
  imputation fits also retain imputation-level error messages.
* Added `vcov.sglwqs()` for downstream refit and bootstrap-only covariance
  extraction.
* Complex-survey support for Gaussian and binomial refits now
  uses `survey_design` sampling weights for quantile cutpoints, mean-normalized
  design weights for sparse-group selection, and the original survey design for
  downstream `survey::svyglm()` inference. Survey mode validates row alignment
  via `analysis_id` or stable row names and supports full-data and
  validation-stage refits. The downstream survey refit is supported, while
  survey-weighted sparse-group selection remains limited by the current
  `sparsegl` weighted backend; fits now retain selection diagnostics and warn
  when weighted selection returns all-zero exposure coefficients or selects a
  lambda value at the edge of the backend path. These all-zero and boundary
  indicators are backend diagnostics, not fit failures. An experimental
  `lambda_path` argument allows sensitivity checks with an explicit backend
  lambda sequence while leaving `lambda` as the coefficient extraction point.
* Survey-aware bootstrap now supports `boot_method = "svrep"` for replicate
  weight resampling. With `survey_design`, `boot_method = "auto"` chooses
  survey replicate weights, normalizes each replicate column for sparse-group
  selection, and computes bootstrap standard errors with the survey design's
  `scale` and `rscales`. `svrep_type = "auto"` uses bootstrap replicate
  weights; jackknife replicates remain available by explicitly setting
  `svrep_type = "JK1"` or `"JKn"`. `boot_method = "naive"` remains available
  as an explicit row-resampling fallback and warns when it ignores survey
  cluster/strata structure.
* Revision follow-up: survey bootstrap summaries now use the stored
  full-sample replicate center and survey-scale standard errors even when
  bootstrap matrices are retained, avoiding ordinary percentile summaries for
  survey replicate matrices.
* Revision follow-up: validation-demo wording now avoids the phrase "valid
  inference", and survey-mode alignment checks now reject empty analysis IDs,
  compare stable analysis row names against `analysis_id`, and carry stable
  row-name IDs into downstream `svyglm` refits.

# sglwqs 0.8.13

## Improvements

* Bootstrap aggregation now retains covariate coefficients (`cov_coef`) across
  iterations and stores aggregated summaries in `fit$boot_info$mean_cov_coef`,
  `se_cov_coef`, and percentile intervals.
* Bootstrap aggregation now also stores overall and group-level WQS index-sum
  summaries, making bootstrap-only two-stage summaries available through
  `summary_inference()` and `plot_inference_results()`.
* Checkpointed bootstrap runs now persist and restore covariate coefficient
  matrices alongside exposure coefficient matrices.
* MI pooling helpers prefer bootstrap-aggregated covariate coefficients when
  available, while preserving the existing top-level `fit$cov_coef` contract
  for backward compatibility.
* `sglwqs_mice()` now Rubin-pools downstream GLM coefficients from
  `refit = "full"` as well as `validation = TRUE`, exposing pooled WQS-index
  inference via `fit$pooled$inference` and pooled covariate coefficients via
  `fit$pooled$covariates`.
* MI fits with `bootstrap = TRUE` and no downstream GLM now expose pooled
  bootstrap-derived inference via `fit$pooled$bootstrap_inference`.
* Added `compute_diagnostics()` plus unified `summary_inference()` and
  `plot_inference_results()` helpers so validation, refit, and bootstrap-only
  paths can be accessed through the same entry points.
* Diagnostic messages and bootstrap failure warnings now use fact-only wording
  consistent with the diagnostics API.
