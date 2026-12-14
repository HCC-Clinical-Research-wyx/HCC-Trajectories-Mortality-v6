if (!nzchar(Sys.getenv("HCC_REBUILD_WORK"))) stop("Set HCC_REBUILD_WORK to an external protected directory.")
# Reconstructed MIMIC-IV HCC trajectory fitting. This file exports no patient data.
archive <- Sys.getenv("HCC_ZIP")
if (nzchar(Sys.getenv("LCMM_R_LIB"))) .libPaths(c(Sys.getenv("LCMM_R_LIB"), .libPaths()))
if (!requireNamespace("lcmm", quietly = TRUE)) stop("Install the lcmm package first.")
markers <- c("meld_na","bilirubin_total","inr","creatinine","sodium","wbc","platelet")
set_rng <- function(seed) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(seed)
}
read_member <- function(name, rds = FALSE) {
  con <- unz(archive, name, open = "rb")
  on.exit(close(con))
  raw <- readBin(con, "raw", n = 2^24)
  stopifnot(length(raw) > 0L, length(raw) < 2^24)
  b <- rawConnection(raw)
  if (identical(raw[1:2],as.raw(c(31,139)))) b <- gzcon(b)
  on.exit(close(b), add = TRUE)
  if (rds) return(readRDS(b))
  read.csv(text = gsub("\r","",readLines(b, warn = FALSE),fixed = TRUE),
           na.strings = c("", "NA", "NaN", "NULL"), stringsAsFactors = FALSE)
}
selected_model <- function(marker) {
  read_member(paste0("data/models/trajectory_",marker,"_selected.rds"),rds=TRUE)
}
clinical_path <- "data/derived/analytic_strict_hcc_dynamic_features.csv.gz"
get_cohort <- function() {
  source_mode <- match.arg(Sys.getenv("LCMM_INPUT","auto"),c("auto","rebuilt","archive"))
  local_file <- file.path(Sys.getenv("HCC_REBUILD_WORK"),"lab",
                          "analytic_strict_hcc_dynamic_features.csv.gz")
  use_rebuilt <- source_mode=="rebuilt" || (source_mode=="auto" && file.exists(local_file))
  if (use_rebuilt) {
    stopifnot(file.exists(local_file))
    conn <- gzfile(local_file,"rt")
    on.exit(close(conn))
    data <- read.csv(conn, na.strings=c("","NA","NaN","NULL"), stringsAsFactors=FALSE)
    attr(data,"input_type") <- "rebuilt"
  } else {
    data <- read_member(clinical_path)
    attr(data,"input_type") <- "archive"
  }
  data
}
make_risk_set <- function(cohort) {
  hour <- function(x) as.numeric(as.POSIXct(x,format="%Y-%m-%d %H:%M:%S",tz="UTC"))/3600
  stopifnot(!anyDuplicated(cohort$subject_id), !anyDuplicated(cohort$hadm_id))
  a <- hour(cohort$admittime)
  b <- hour(cohort$dischtime)
  tx <- hour(cohort$deathtime)
  stopifnot(!anyNA(a),!anyNA(b),all(is.na(tx)==is.na(cohort$deathtime)))
  risk <- cohort[b>a+72 & (is.na(tx) | tx>a+72),]
  risk$hadm_num <- as.integer(rank(risk$hadm_id, ties.method="first"))
  risk
}
long_data <- function(risk, marker) {
  fields <- paste0(marker,c("_w0_24","_w24_48","_w48_72"),
                   if (marker=="meld_na") "" else "_median")
  wide <- as.matrix(risk[,fields])
  use <- rowSums(is.finite(wide))>=2L
  data <- data.frame(hadm_num=rep(risk$hadm_num[use],3L), time=rep(0:2,each=sum(use)),
                     value=as.numeric(wide[use,,drop=FALSE]))
  data <- data[is.finite(data$value),]
  data <- data[order(data$hadm_num,data$time),]
  data$time2 <- data$time^2
  data$z <- as.numeric(scale(data$value))
  rownames(data) <- NULL
  stopifnot(all(table(data$hadm_num) %in% 2:3),all(is.finite(data$z)))
  data
}

# Nothing in these fitting functions evaluates stored expressions from the archive.
fit_one <- function(d) {
  lcmm::hlme(fixed=z ~ time + time2, random=~1, subject="hadm_num", ng=1L,
             data=d, maxiter=200, verbose=FALSE)
}
fit_vector <- function(d, k, initial, iterations=200L) {
  lcmm::hlme(fixed=z ~ time + time2, mixture=~time + time2, random=~1,
             subject="hadm_num", ng=k, nwg=TRUE, data=d,
             B=initial, maxiter=iterations, verbose=FALSE)
}
fit_random <- function(d,k,one,iterations) {
  # lcmm 2.2.2 resolves the name in random(one) in the function's enclosing
  # environment. Bind a local copy there without modifying the namespace.
  run <- lcmm::hlme
  scope <- new.env(parent=environment(run))
  scope$one <- one
  environment(run) <- scope
  run(fixed=z ~ time + time2, mixture=~time + time2, random=~1,
             subject="hadm_num", ng=k, nwg=TRUE, data=d,
             B=random(one), maxiter=iterations, verbose=FALSE)
}
fit_search <- function(d,k,one,seed,nstarts=10L,short_iter=25L) {
  stopifnot(one$ng==1,one$conv==1,k %in% 2:4,nstarts>=1,short_iter>=1)
  set_rng(seed)
  candidates <- vector("list",nstarts)
  history <- data.frame(start=seq_len(nstarts), conv=NA_integer_,loglik=NA_real_,
                        chosen=FALSE)
  for(j in seq_len(nstarts)) {
    preliminary <- tryCatch(fit_random(d,k,one,short_iter),error=function(e) NULL)
    if (is.null(preliminary)) next
    history$conv[j] <- preliminary$conv
    history$loglik[j] <- preliminary$loglik
    if (preliminary$conv %in% 1:2 && is.finite(preliminary$loglik) &&
        all(is.finite(preliminary$best))) {
      candidates[[j]] <- unname(preliminary$best)
    }
  }
  ok <- which(lengths(candidates)>0L)
  if (!length(ok)) stop("No finite start for this class count")
  best <- ok[which.max(history$loglik[ok])]
  history$chosen[best] <- TRUE
  final <- fit_vector(d,k,candidates[[best]],200L)
  attr(final,"start_diagnostics") <- history
  final
}
fit_saved_start <- function(d,stored) {
  b <- stored[["call"]][["B"]]
  k <- stored[["ng"]]
  stopifnot(inherits(stored,"hlme"), is.numeric(b),length(b)==5*k,
            all(is.finite(b)),isTRUE(stored$call$nwg),stored$call$maxiter==200,
            all(stored$pred$hadm_num==d$hadm_num),max(abs(stored$pred$obs-d$z))<1e-8)
  fit_vector(d,k,unname(b))
}
posterior_summary <- function(fit,d) {
  k <- fit$ng
  p <- fit$pprob
  stopifnot(!anyDuplicated(p$hadm_num),setequal(p$hadm_num,d$hadm_num))
  p <- p[order(p$hadm_num),]
  P <- as.matrix(p[,paste0("prob",seq_len(k)),drop=FALSE])
  stopifnot(all(is.finite(P)),min(P)>=0,max(P)<=1,max(abs(rowSums(P)-1))<1e-6)
  class <- p$class
  stopifnot(all(P[cbind(seq_along(class),class)] >= apply(P,1,max)-1e-8))
  # Order classes by the observed mean over patient-window values, with no outcome use.
  label <- class[match(d$hadm_num,p$hadm_num)]
  levels <- seq_len(k)
  mean_z <- as.numeric(tapply(d$z,factor(label,levels=levels),mean))
  map <- order(mean_z,na.last=TRUE)
  z <- match(class,map)
  P <- unname(P[,map,drop=FALSE])
  prob <- P[cbind(seq_along(z),z)]
  n <- tabulate(z,nbins=k)
  cp <- as.numeric(tapply(prob,factor(z,levels=levels),mean))
  nz <- P[P>0]
  H <- 1+sum(nz*log(nz))/(nrow(P)*log(k))
  by_class <- data.frame(ordered_class=levels, fitted_class=map,
                         n=n,percent=100*n/nrow(P),mean_z=mean_z[map],
                         mean_assigned_probability=cp)
  list(p=P,labels=z,id=p$hadm_num,summary=by_class,overall=mean(prob),entropy=H,
       min_size=min(100*n/nrow(P)))
}
