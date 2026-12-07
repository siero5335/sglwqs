# Rscript audits/tied-scores/screen.R EXTRACTED_REPOSITORY MODE
args <- commandArgs(TRUE)
root <- normalizePath(args[1])
mode <- args[2]
source("R/quantile_transform.R")
out <- list()
screen <- function(id, dat, vars, family, ds, fs, tr = NULL, prop = .6) {
  n <- nrow(dat)
  if (is.null(tr)) {
    set.seed(fs)
    if (family == "binomial" && length(unique(dat$Y)) == 2) {
      tr <- unlist(lapply(sort(unique(dat$Y)), function(y) {
        idx <- which(dat$Y == y)
        k <- floor(length(idx)*prop)
        if (length(idx)>=2) k <- min(max(k,1L),length(idx)-1L)
        sample(idx,k)
      }))
    } else tr <- sample(n,floor(n*prop))
  }
  x <- dat[,vars,drop=FALSE]
  # A unique training column cannot have a duplicated type-7 quartile
  # boundary when at least five observations are present.
  stopifnot(length(tr)>=5, !anyNA(x), length(vars)>0)
  counts <- integer()
  for (v in vars) {
    a <- x[[v]][tr]
    if (!anyDuplicated(a) || !anyDuplicated(quantile(a,0:4/4))) next
    b <- suppressWarnings(quantile_transform(x[tr,v,drop=FALSE]))$breaks
    old <- lapply(b,function(z) z[c("breaks","fallback")])
    xv <- x[-tr,v,drop=FALSE]
    counts[v] <- sum(quantile_transform(xv,breaks_list=old)$q !=
                       quantile_transform(xv,breaks_list=b)$q)
  }
  out[[length(out)+1L]] <<- data.frame(id,n,ds,fs,changed=sum(counts),
      variables=paste(names(counts)[counts>0],collapse=";"))
}
p <- function(...) file.path(root,...)
src <- function(path) sys.source(path,envir=.GlobalEnv)
if (mode %in% c("calibration","calibration_lecuyer")) {
  if(mode=="calibration_lecuyer") RNGkind("L'Ecuyer-CMRG")
  base <- p("For_rev1/validation_calibration")
  src(file.path(base,"R/01_profiles.R"))
  src(file.path(base,"R/02_dgp.R"))
  cfg <- yaml::read_yaml(file.path(base,"config/simulation_profiles.yml"))
  prof <- recursive_modify(cfg$defaults,cfg$profiles$production)
  jobs <- rbind(make_replicate_jobs(prof),make_split_stability_jobs(prof))
  for (i in seq_len(nrow(jobs))) {
    j <- jobs[i,]
    d <- generate_validation_data(j$n,j$data_seed,j$effect,j$outcome_family,j$within_r,j$between_r)
    screen(j$scenario_id,d,validation_exposures(),j$outcome_family,j$data_seed,j$fit_seed,prop=prof$train_prop)
  }
}
if (mode %in% c("round2","paired")) {
  b <- p("For_rev2",if(mode=="paired") "final_C2_D/reviewer2_round2" else "reviewer2_round2")
  for (f in list.files(file.path(b,"R"),"[.]R$",full.names=TRUE)) src(f)
  manifests <- if(mode=="paired") c("scenario_manifest_C2_paired","scenario_manifest_D_target20") else
    c("scenario_manifest","gaussian_primary_benchmark_manifest","dense_group_signal_manifest")
  for (m in manifests) {
    jobs <- read.csv(file.path(b,"config",paste0(m,".csv")))
    jobs <- subset(jobs,method=="SGL-WQS")
    if (m=="scenario_manifest") jobs <- jobs[grepl("^[ABE]",jobs$battery),]
    for (i in seq_len(nrow(jobs))) {
      j <- jobs[i,]
      d <- switch(m,gaussian_primary_benchmark_manifest=generate_gaussian_primary_benchmark_job_data(j),
                  dense_group_signal_manifest=generate_dense_group_signal_job_data(j),generate_job_data(j))
      fs <- if(mode=="paired") j$split_seed else j$method_seed
      prop <- attr(d,"paired_train_prop")
      screen(j$scenario_id,d,unlist(attr(d,"groups")),j$family,j$data_seed,fs,
             prop=if(is.null(prop)) .6 else prop)
    }
  }
}
# Read only the named generator from its R Markdown code chunk.
rmd_fn <- function(path, name) {
  lines <- readLines(path, warn=FALSE)
  i <- grep(paste0("^",name," <- function"),lines)
  stopifnot(length(i)==1)
  end <- which(seq_along(lines)>i & lines=="}")[1]
  eval(parse(text=lines[i:end]),.GlobalEnv)
  get(name,.GlobalEnv)
}
if (mode=="original") {
  library(MASS)
  src(p("For_rev1/analysis/_sglwqs_review_helpers.R"))
  vars <- review_exposures()
  list2env(review_groups(),.GlobalEnv)
  base <- p("For_rev1/original_simulations")
  for (case in c("complete_data_100k","Active_component","alpha_sensitivity","by_samplesize","correlation_robustness","rare_event")) {
    f <- if(case=="rare_event") list.files(p("For_rev1"),"n100_rare_event_failure_sensitivity.Rmd",recursive=TRUE,full.names=TRUE) else list.files(base,case,full.names=TRUE)
    gen <- rmd_fn(f,switch(case,Active_component="generate_active_simdata",correlation_robustness="generate_correlation_simdata","generate_sglwqs_simdata"))
    sizes <- switch(case,complete_data_100k=100000,Active_component=10000,alpha_sensitivity=c(500,1000,5000,10000),
                    by_samplesize=c(100,500,1000,5000,10000,50000),correlation_robustness=10000,rare_event=100)
    for(n in sizes) for(s in if(case=="complete_data_100k") 71 else review_seeds(30)) {
      params <- if(case=="correlation_robustness") c(.2,.5,.8,.95) else if(case=="rare_event") c(-3,-1.3) else NA_real_
      for(k in params) {
        d <- if(is.na(k)) gen(n,s) else gen(n,s,k)
        screen(paste(case,k),d,vars,"binomial",s,s)
      }
    }
  }
}
if(mode=="demo") {
  src(p("For_rev1/analysis/_sglwqs_review_helpers.R"))
  lines <- readLines(p("For_rev1/original_simulations/Comparison_with_Other_Methods__30-Seed_Replication.Rmd"))
  for(i in 1:4) {
    start <- match(paste0("```{r comp",i,"-data}"),lines)
    end <- which(seq_along(lines)>start & lines=="```")[1]
    eval(parse(text=lines[(start+1):(end-1)]))
    dat <- get(c("wqs_data","metals","simdata","tiwqs_data")[i])
    vars <- get(c("PCBs","Xnm","all_vars_g","nutrients")[i])
    for(s in review_seeds(30)) screen(paste0("demo",i),dat,vars,if(i==3) "binomial" else "gaussian",0,s)
  }
}
if(mode=="highdim") {
  library(dplyr)
  src(p("For_rev1/analysis/_sglwqs_review_helpers.R"))
  N_GROUPS <- 10L
  N_SAMPLE <- 1000L
  for(type in c("p","group_truth","correlation")) {
    f <- p("For_rev1/highdimensional_simulations/scripts",paste0("compare_mixture_methods_highdim_",type,"_checkpointed.Rmd"))
    for(fn in c("make_group_definitions","make_truth","generate_highdim_p_data")) rmd_fn(f,fn)
    if(type=="p") grid <- data.frame(p=c(50,100,200),seed_count=30,n_groups=10) else {
      lines <- readLines(f)
      i <- grep("^SENS_SCENARIOS <- data.frame",lines)[1]
      eval(parse(text=lines[i:which(seq_along(lines)>i & lines==")")[1]]))
      grid <- SENS_SCENARIOS
    }
    for(i in seq_len(nrow(grid))) for(s in review_seeds(grid$seed_count[i])) {
      j <- grid[i,]
      d <- do.call(generate_highdim_p_data,c(as.list(j[intersect(names(j),names(formals(generate_highdim_p_data)))]),list(seed=s)))
      screen(paste(type,j$p,i),d,unlist(attr(d,"groups")),"gaussian",s,s)
    }
  }
}
if(mode %in% c("additional","additional_lecuyer")) {
  if(mode=="additional_lecuyer") RNGkind("L'Ecuyer-CMRG")
  src(p("For_rev1/analysis/_sglwqs_review_helpers.R"))
  for(s in review_seeds(30)) {
    for(n in c(100,200)) screen("small_failure",simulate_review_mixture(n,s,.5,"binomial","active"),review_exposures(),"binomial",s,s+3000)
    screen("asparse",simulate_review_mixture(1000,s,.95,"binomial","active"),review_exposures(),"binomial",s,s+100000)
    screen("bias_coverage",simulate_quantile_estimand_data(1000,s,.5,2.5),review_exposures(),"gaussian",s,s+3000)
    for(r in c(.05,.10,.15,.25,.40)) for(t in c(0,.10,.25,.40)) screen(paste("minor",r,t),simulate_minor_ratio_data(900,s,r),paste0("mix_",1:8),"gaussian",s,s+500000+round(t*1000))
  }
}
stopifnot(length(out)>0)
write.csv(do.call(rbind,out),file.path("audits/tied-scores",paste0("screen-",mode,".csv")),row.names=FALSE)
