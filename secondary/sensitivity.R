if (!nzchar(Sys.getenv("HCC_REBUILD_WORK"))) stop("Set HCC_REBUILD_WORK to an external protected directory.")
# Reconstruct the 18 single-marker sensitivity LCMM fits reported in Table 07.
# Run via Rscript --vanilla sensitivity.R [scenario]. This script can run without
# an archive when rebuilt inputs are available and audit is disabled.
args <- commandArgs(trailingOnly=TRUE)
base <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(Sys.getenv("LCMM_DIR",file.path(base,"..","lcmm")),"lcmm_model.R"))
work <- Sys.getenv("HCC_REBUILD_WORK")
out <- file.path(work,"sensitivity")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
mode_in <- match.arg(Sys.getenv("LCMM_INPUT","rebuilt"),c("rebuilt","archive"))
audit <- Sys.getenv("HCC_AUDIT","0")=="1"
pull <- function(n) {
  f <- paste0(n,".csv.gz")
  if (mode_in=="archive") return(read_member(paste0("data/derived/",f)))
  file <- gzfile(file.path(work,"lab",f),"rt")
  on.exit(close(file))
  read.csv(file,stringsAsFactors=FALSE,na.strings=c("", "NA", "NULL","NaN"))
}
D <- pull("analytic_hcc_dynamic_features")
W <- pull("hcc_biomarker_window_summaries")
yes <- function(x) tolower(as.character(x)) %in% c("true","1")
scenarios <- c("broad_median","strict_last","icd10_c220_median")
if(length(args))stopifnot(all(args %in% scenarios))
sizes <- c(bilirubin_total=3L,creatinine=2L,inr=2L,platelet=4L,sodium=2L,wbc=3L)
if(audit){
  tab <- read_member("data/tables/Table_07_trajectory_sensitivity_quality.csv")
  assign0 <- read_member("data/derived/trajectory_sensitivity_assignments.csv.gz")
}
# Optional diagnostic only. Initial values estimated from archived modal membership.
# No classes are fixed during optimization. No mortality or treatment data are used.
from_labels <- function(d,k,labels){
  stopifnot(length(labels)==nrow(d),!anyNA(labels))
  tabs <- table(factor(labels[!duplicated(d$hadm_num)],levels=seq_len(k)))
  stopifnot(all(tabs>0))
  beta <- matrix(0,k,3)
  resid <- numeric(nrow(d))
  for(j in seq_len(k)) {
    use <- which(labels==j)
    x <- d[use,]
    # Each class has a quadratic mean curve over three windows.
    mu <- sapply(0:2,function(t) mean(x$z[x$time==t]))
    mu[!is.finite(mu)] <- mean(x$z)
    beta[j,] <- solve(cbind(1,0:2,(0:2)^2),mu)
    resid[use] <- x$z-mu[x$time+1L]
  }
  counts <- table(d$hadm_num)
  by_id <- split(resid,d$hadm_num)
  sig2 <- sum(vapply(by_id,function(z)sum((z-mean(z))^2),0.0))/(nrow(d)-length(counts))
  grp <- labels[match(as.numeric(names(counts)),d$hadm_num)]
  ran <- vapply(by_id,mean,0.0)
  vars <- sapply(seq_len(k),function(g){
    ix <- which(grp==g)
    max(mean(ran[ix]^2-sig2/as.numeric(counts[ix])),.001)
  })
  init <- as.numeric(c(log(tabs[-k]/tabs[k]),beta,vars[k],sqrt(vars[-k]/vars[k]),sqrt(sig2)))
  stopifnot(length(init)==5*k,all(is.finite(init)))
  fit_vector(d,k,init,200L)
}


anchored <- Sys.getenv("HCC_ANCHORED","0")=="1"
if(anchored) stopifnot(audit)
nstarts <- as.integer(Sys.getenv("HCC_SENS_STARTS","8"))
stopifnot(is.finite(nstarts),nstarts>0)
for(sc in if(length(args)) args else scenarios) {
  u <- D[if (sc=="broad_median") yes(D$primary_liver_cancer) else yes(D$strict_hcc),]
  if (sc=="icd10_c220_median") u <- u[u$icd_version==10 & gsub("[.]","",u$icd_code)=="C220",]
  risk <- make_risk_set(u)
  if (sc=="strict_last") {
    # Substitute the final observation for the median in each of the six window sets.
    for (m in names(sizes)) for (w in c("w0_24","w24_48","w48_72")) {
      rr <- W[W$window==w & W$biomarker==m,]
      stopifnot(!anyDuplicated(rr$hadm_id))
      risk[[paste0(m,"_",w,"_median")]] <- rr$last[match(risk$hadm_id,rr$hadm_id)]
    }
  }
  collection <- list()
  for (m in names(sizes)) {
    k <- sizes[[m]]
    d <- long_data(risk,m)
    n <- length(unique(d$hadm_num))
    seed <- 910000L + 100L*match(sc,scenarios) + match(m,names(sizes))
    cat(sc,m,"subjects",n,"K",k,"\n")
    res <- tryCatch({
      if (anchored) {
        arch <- assign0[assign0$scenario==sc & assign0$marker==m,]
        ids0 <- risk$hadm_id[match(d$hadm_num,risk$hadm_num)]
        fit <- from_labels(d,k,arch$trajectory_class[match(ids0,arch$hadm_id)])
      } else {
        one <- fit_one(d)
        fit <- fit_search(d,k,one,seed,nstarts,25L)
      }
      pp <- posterior_summary(fit,d)
      pass <- fit$conv==1 && pp$min_size>=5 && pp$overall>=0.65
      row <- data.frame(scenario=sc,marker=m,classes=k,n=n,input=mode_in,
                        start=if(anchored) "archived_modal" else "independent",
                        seed=if(anchored) NA else seed,nstarts=if(anchored) 1 else nstarts,
                        convergence=fit$conv,BIC=fit$BIC,min_share_pct=pp$min_size,
                        mean_PP=pp$overall,entropy=pp$entropy,passes_quality=pass)
      ids <- risk$hadm_id[match(pp$id,risk$hadm_num)]
      if (audit) {
        ref <- tab[tab$scenario==sc & tab$marker==m,]
        ref2 <- assign0[assign0$scenario==sc & assign0$marker==m,]
        stopifnot(nrow(ref)==1L,!anyDuplicated(ref2$hadm_id))
        ix <- match(ids,ref2$hadm_id)
        row$archive_n <- ref$n
        row$archive_passes <- ref$passes_quality
        row$archive_BIC <- ref$BIC
        row$BIC_minus_archive <- fit$BIC-ref$BIC
        row$same_subjects <- setequal(ids,ref2$hadm_id)
        row$matching_labels <- sum(pp$labels==ref2$trajectory_class[ix],na.rm=TRUE)
        row$reproduced <- row$same_subjects && row$matching_labels==n &&
          abs(row$BIC_minus_archive)<0.001 && pass==ref$passes_quality
      }
      if(Sys.getenv("HCC_KEEP_PRIVATE","0")=="1"){
        saveRDS(list(model=fit,labels=data.frame(hadm_id=ids,trajectory_class=pp$labels)),
                file.path(out,paste0(if(anchored) "anchored_" else "",sc,"_",m,"_PRIVATE.rds")))
      }
      row
    },error=function(e) {message(sc," ",m," model failed; review input and convergence.");NULL})
    if(!is.null(res)) collection[[m]] <- res
  }
  stopifnot(length(collection)==length(sizes))
  write.csv(do.call(rbind,collection),file.path(out,paste0(if(anchored) "anchored_" else "",sc,".csv")),row.names=FALSE)
}
