if (!nzchar(Sys.getenv("HCC_REBUILD_WORK"))) stop("Set HCC_REBUILD_WORK to an external protected directory.")
# Reconstruct the 48-hour missing-data sensitivity experiment.
# Run with Rscript --vanilla run_imputation.R. No restricted record is printed.
# Author verification is optional and happens only after the new object is saved.
options(stringsAsFactors = FALSE, contrasts = c("contr.treatment", "contr.poly"))
work <- Sys.getenv("HCC_REBUILD_WORK")
private <- file.path(work,"imputation","private")
output <- file.path(work,"results","imputation")
for (path in c(private,output)) dir.create(path,recursive=TRUE,showWarnings=FALSE)
local_lib <- Sys.getenv("HCC_R_LIB",file.path(work,"release5","Rlib"))
if (dir.exists(local_lib)) .libPaths(c(local_lib,.libPaths()))
if (!requireNamespace("mice",quietly=TRUE) || packageVersion("mice") != "3.15.0") {
  stop("Install mice 3.15.0 and its imports for the historical PMM algorithm. See README.md.")
}
suppressPackageStartupMessages(library(mice))
audit <- identical(Sys.getenv("HCC_AUDIT","0"),"1")
targets <- c("current_meld_na","previous_meld_na","current_wbc","previous_wbc")
risk_factors <- c("cirrhosis","viral_hepatitis","alcohol_liver","diabetes",
                  "chronic_kidney","metastatic_cancer")
write_report <- function(x,name) write.csv(x, file.path(output,paste0(name,".csv")),row.names=FALSE,na="")
get_input <- function() {
  f <- gzfile(file.path(work,"lab","analytic_strict_hcc_dynamic_features.csv.gz"),"rt")
  on.exit(close(f))
  cohort <- read.csv(f,na.strings=c("","NA","NaN","NULL"),stringsAsFactors=FALSE)
  stopifnot(nrow(cohort)==997L,!anyNA(cohort$subject_id),!anyDuplicated(cohort$subject_id))
  stamp <- function(x) as.numeric(as.POSIXct(x,format="%Y-%m-%d %H:%M:%S",tz="UTC"))
  index <- stamp(cohort$admittime)
  disch <- stamp(cohort$dischtime)
  death <- stamp(cohort$deathtime)
  stopifnot(!anyNA(index),!anyNA(disch),all(is.na(death)==is.na(cohort$deathtime)))
  lm <- index+48*3600
  a <- cohort[disch>lm & (is.na(death) | death>lm),]
  d <- data.frame(outcome=as.integer(a$death_90d),
                  current_meld_na=as.numeric(a$meld_na_w24_48),
                  previous_meld_na=as.numeric(a$meld_na_w0_24),
                  current_wbc=as.numeric(a$wbc_w24_48_median),
                  previous_wbc=as.numeric(a$wbc_w0_24_median),
                  age=as.integer(a$age), gender=factor(a$gender,levels=c("F","M")))
  for (k in risk_factors) {
    v <- toupper(as.character(a[[k]]))
    stopifnot(all(v %in% c("0","1","FALSE","TRUE")))
    d[[k]] <- factor(v %in% c("1","TRUE"),levels=c(FALSE,TRUE))
  }
  rownames(d) <- NULL
  source_fields <- c("meld_na_w24_48","meld_na_w0_24","wbc_w24_48_median","wbc_w0_24_median")
  missing <- is.na(d[targets])
  stopifnot(nrow(d)==nrow(a),ncol(d)==13L,setequal(d$outcome,0:1),
            !anyNA(d[setdiff(names(d),targets)]),all(missing==is.na(a[source_fields])),
            all(colSums(missing)>0L),all(colSums(!missing)>0L),
            all(complete.cases(d)==complete.cases(a[source_fields])))
  d
}
# Use only the re-extracted table. No archived data are used for fitting.
fit <- function(mi_data) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  methods <- setNames(rep("",ncol(mi_data)),names(mi_data))
  methods[targets] <- "pmm"
  predictors <- matrix(1L,ncol(mi_data),ncol(mi_data),dimnames=list(names(mi_data),names(mi_data)))
  diag(predictors) <- 0L
  predictors["outcome",] <- 0L
  mice(data=mi_data,m=20,method=methods,predictorMatrix=predictors,
       maxit=20,printFlag=FALSE,seed=20260819)
}
read_trusted_reference <- function() {
  stopifnot(audit)
  path <- Sys.getenv("HCC_ZIP")
  file <- "data/derived/mice_landmark48_m20.rds"
  index <- unzip(path,list=TRUE)
  size <- index$Length[index$Name==file]
  stopifnot(length(size)==1L, size>0, size<1e7)
  z <- unz(path,file,open="rb")
  on.exit(close(z))
  b <- readBin(z,"raw",n=size)
  stopifnot(length(b)==size)
  if (identical(b[1:2],as.raw(c(31,139)))) b <- memDecompress(b,"gzip")
  conn <- rawConnection(b)
  on.exit(close(conn),add=TRUE)
  readRDS(conn)
}
check_fitted <- function(obj,d) {
  stopifnot(inherits(obj,"mids"),obj$m==20,obj$iteration==20,identical(obj$data,d),
            all(obj$method[targets]=="pmm"),all(obj$predictorMatrix[targets,"outcome"]==1L),
            all(obj$predictorMatrix["outcome",]==0L),!any(obj$ignore),is.null(obj$loggedEvents))
  reports <- list()
  for (k in targets) {
    miss <- is.na(d[[k]])
    observed <- d[[k]][!miss]
    mat <- as.matrix(obj$imp[[k]])
    stopifnot(nrow(mat)==sum(miss),ncol(mat)==20L,all(is.finite(mat)),
              identical(rownames(d)[miss],rownames(mat)),all(mat %in% observed))
    reports[[k]] <- data.frame(variable=k, n=nrow(d), observed=sum(!miss), missing=sum(miss),
        imputations=ncol(mat), iterations=obj$iteration,
        imputed_cells=length(mat),donor_violations=sum(!mat %in% observed))
  }
  for(j in 1:obj$m) {
    full <- mice::complete(obj,action=j)
    stopifnot(!anyNA(full),nrow(full)==nrow(d))
    for(k in names(d)){
      keep <- !is.na(d[[k]])
      stopifnot(all(d[[k]][keep]==full[[k]][keep]))
    }
  }
  write_report(do.call(rbind,reports),"target_counts")
}
verify <- function(obj) {
  original <- read_trusted_reference()
  stopifnot(inherits(original,"mids"),identical(names(original$data),names(obj$data)),
            nrow(obj$data)==nrow(original$data),identical(rownames(original$data),rownames(obj$data)),
            all(original$method==obj$method),all(original$predictorMatrix==obj$predictorMatrix),
            identical(original$visitSequence,obj$visitSequence),original$seed==obj$seed,
            all(obj$where==original$where),original$m==obj$m,original$iteration==obj$iteration)
  tol <- 1e-8
  reps <- lapply(names(obj$data),function(k) {
    v <- obj$data[[k]]
    w <- original$data[[k]]
    stopifnot(identical(class(v),class(w)),identical(levels(v),levels(w)),
              identical(is.na(v),is.na(w)))
    gap <- if(is.factor(v)) as.numeric(v!=w) else abs(v-w)
    data.frame(variable=k,n_observed=sum(!is.na(w)),
       observations_outside_tolerance=sum(gap>tol,na.rm=TRUE),
       max_abs_error=max(gap,na.rm=TRUE))
  })
  input <- do.call(rbind,reps)
  write_report(input,"input_comparison")
  stopifnot(sum(input$observations_outside_tolerance)==0L)
  checks <- do.call(rbind,lapply(targets,function(k){
    new <- as.matrix(obj$imp[[k]])
    old <- as.matrix(original$imp[[k]])
    stopifnot(identical(dimnames(new),dimnames(old)), !anyNA(old))
    g <- abs(new-old)
    data.frame(variable=k,imputation=seq_len(obj$m),n_missing=nrow(old),
               outside_tolerance=colSums(g>tol),exact_equal=colSums(g==0),
               largest_abs_error=apply(g,2,max))
  }))
  write_report(checks,"imputation_comparison")
  cm <- abs(obj$chainMean[targets,,]-original$chainMean[targets,,])
  cv <- abs(obj$chainVar[targets,,]-original$chainVar[targets,,])
  stopifnot(all(is.finite(cm)),all(is.finite(cv)))
  overview <- data.frame(imputed_cells=sum(checks$n_missing),tolerance=tol,
       outside_tolerance=sum(checks$outside_tolerance),exact_equal=sum(checks$exact_equal),
       largest_abs_error=max(checks$largest_abs_error),
       chain_mean_max_error=max(cm),chain_variance_max_error=max(cv),
       last_seed_identical=identical(obj$lastSeedValue,original$lastSeedValue))
  write_report(overview,"audit_summary")
  print(overview,row.names=FALSE)
  stopifnot(overview$outside_tolerance==0, max(cm)<tol, max(cv)<tol)
}
main <- function() {
  d <- get_input()
  timer <- system.time(obj <- fit(d))
  check_fitted(obj,d)
  saveRDS(obj,file.path(private,"mice_landmark48_m20.rds"),compress="gzip")
  write_report(data.frame(landmark_h=48,n=nrow(d),deaths=sum(d$outcome),
      complete_before=sum(complete.cases(d)),m=obj$m,iterations=obj$iteration,
      seed=obj$seed,logged_events=NROW(obj$loggedEvents),fitting_seconds=unname(timer["elapsed"]),
      R=as.character(getRversion()),mice=as.character(packageVersion("mice")),
      audit_requested=audit),"run_settings")
  message("Generated 20 complete data sets after 20 iterations from the re-extracted 48-hour sample.")
  if(audit)verify(obj)
}
tryCatch(main(),error=function(e) {
  message("Imputation or comparison stopped. Check inputs, software, and aggregate diagnostics.")
  if (inherits(e,"simpleError") && grepl("is not TRUE",conditionMessage(e),fixed=TRUE))
    message("Failed check: ",conditionMessage(e))
  quit(status=1)
})
