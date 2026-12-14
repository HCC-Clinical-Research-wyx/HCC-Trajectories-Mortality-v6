# All files are derived from the two authorized source databases in this run.
stopifnot(nzchar(Sys.getenv("HCC_REBUILD_WORK")))
work <- normalizePath(Sys.getenv("HCC_REBUILD_WORK"), winslash="/", mustWork=TRUE)
code_root <- normalizePath(file.path(here,".."),winslash="/",mustWork=TRUE)
stopifnot(!startsWith(paste0(tolower(work),"/"),paste0(tolower(code_root),"/")))
cohort_audit <- function(){
  a <- read.csv(file.path(work,"audit","cohort","cohort_counts.csv"))
  s <- subset(a,definition=="strict")
  stopifnot(nrow(s)==1L)
  s
}
output <- function(name) {
  wd <- file.path(work,"results",name)
  dir.create(wd,recursive=TRUE,showWarnings=FALSE)
  setwd(wd)
}
plots <- file.path(work,"figures")
dir.create(plots,recursive=TRUE,showWarnings=FALSE)
extra_files <- file.path(work,"extra","private")
read_data <- function(name) {
  part <- switch(name,analytic_strict_hcc_dynamic_features="lab",
                 trajectory_class_assignments_accepted="lcmm/private",
                 cohort_hcc_dynamic="cohort",stop("Unknown analysis table"))
  f <- file.path(work,part,paste0(name,".csv.gz"))
  con <- gzfile(f,"rt")
  on.exit(close(con))
  a <- read.csv(con,stringsAsFactors=FALSE,na.strings=c("","NA","NaN","NULL"),check.names=FALSE)
  stopifnot(nrow(a)>0)
  for (v in intersect(names(a),c("cirrhosis","viral_hepatitis","alcohol_liver",
      "diabetes","chronic_kidney","metastatic_cancer"))) {
    stopifnot(all(tolower(a[[v]]) %in% c("0","1","true","false")))
    a[[v]] <- ifelse(tolower(a[[v]]) %in% c("1","true"),"True","False")
  }
  a
}
fit_table <- function(n) read.csv(file.path(work,"lcmm","results",paste0("independent_",n,".csv")))
candidates_table <- function(){
  d <- fit_table("quality")
  d$classes <- d$k
  d$n_patients <- d$n
  # Include the one-class null in diagnostics but never choose it as a trajectory.
  d$valid_solution <- with(d, convergence==1 & smallest_class_pct>=5 & mean_assigned_probability>=.65)
  stopifnot(all(d$eligible == (d$valid_solution & d$classes>1)))
  d
}
get_fit <- function(marker,k){
  readRDS(file.path(work,"lcmm","private",sprintf("rebuilt_independent_%s_k%d.rds",marker,k)))
}
read_mi <- function() readRDS(file.path(work,"imputation","private","mice_landmark48_m20.rds"))
