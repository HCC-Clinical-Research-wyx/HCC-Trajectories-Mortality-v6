# Optional post-run check against Table 04 and Table 08, after all models and figures are final.
# No patient-level archive input or stored model object is used.
verify_prediction <- function(result,zip,out){
 stopifnot(Sys.getenv("HCC_AUDIT","0")=="1",file.exists(zip))
 read_ref <- function(key){
  z <- unz(zip,paste0("data/tables/Table_",key,".csv"),open="rb")
  on.exit(close(z))
  b <- readBin(z,"raw",n=1000000L)
  stopifnot(length(b)>0L,length(b)<1000000L)
  read.csv(text=gsub("\r","",rawToChar(b),fixed=TRUE),stringsAsFactors=FALSE)
 }
 summaries <- list()
 detailed <- list()
 align <- function(r,x,columns) {
  k <- function(a) do.call(paste,c(a[columns],sep="|"))
  stopifnot(!anyDuplicated(k(r)),!anyDuplicated(k(x)),setequal(k(x),k(r)))
  idx <- match(k(x),k(r))
  stopifnot(!anyNA(idx))
  r[idx,,drop=FALSE]
 }
 compare <- function(nm,x,r,columns,fields,tol,stochastic=character()){
  r <- align(r,x,columns)
  for(field in fields){
   stopifnot(all(is.finite(x[[field]])),all(is.finite(r[[field]])))
   err <- x[[field]]-r[[field]]
   epsilon <- if(field %in% stochastic) NA_real_ else if(field%in%names(tol))tol[[field]] else 1e-7
   check <- if(!is.finite(epsilon))"new_random_draws" else if(max(abs(err))<=epsilon)"within_tolerance" else "inspect"
   summaries[[length(summaries)+1L]] <<- data.frame(table=nm,field=field,rows=nrow(x),
          max_absolute_error=max(abs(err)),tolerance=epsilon,status=check)
   if(field %in% stochastic || max(abs(err))>1e-7) {
    sc <- if("scenario"%in%names(x)) x$scenario else rep("strict_median",nrow(x))
    detailed[[length(detailed)+1L]] <<- data.frame(table=nm,scenario=sc,landmark_h=x$landmark_h,
       model=if("model"%in%names(x))x$model else x$full_model,field=field,
       archived=r[[field]],reconstructed=x[[field]],reconstructed_minus_archive=err)
   }
  }
 }
 tol <- c(auc_apparent=2e-5,auc_ci_low=2e-5,auc_ci_high=2e-5,delta_auc=2e-5)
 a <- result$performance
 b <- result$coefficients
 c0 <- result$comparisons
 for(prim in c(TRUE,FALSE)){
   take <- function(x)x[(x$scenario=="strict_median")==prim,,drop=FALSE]
   nm <- if(prim)"04_landmark_model_" else "08_landmark_sensitivity_"
   keys <- c(if(!prim)"scenario","landmark_h")
   ident <- c(keys,"model")
   p <- read_ref(paste0(nm,"performance"))
   pp <- take(a)
   if(!prim) {
    p$auc_apparent <- p$auc;p$auc_optimism_corrected <- p$auc_corrected
   }
   st <- c("auc_optimism_corrected",if(prim)c("brier_optimism_corrected",
          "calibration_intercept_optimism_corrected","calibration_slope_optimism_corrected"))
   compare(paste0(nm,"performance"),pp,p,ident,
     c("n","events","auc_apparent","auc_ci_low","auc_ci_high","bootstrap_success",st,
       if(prim)c("AIC","brier_apparent","calibration_intercept_apparent","calibration_slope_apparent")),tol,st)
   compare(paste0(nm,"coefficients"),take(b),read_ref(paste0(nm,"coefficients")),
           c(ident,"term"),c("estimate","se","z","p","OR","CI_low","CI_high"),tol)
   compare(paste0(nm,"comparisons"),take(c0),read_ref(paste0(nm,"comparisons")),
           c(keys,if(prim)c("reduced_model","full_model")),c("delta_auc","likelihood_ratio_p"),tol)
 }
 cal <- subset(result$calibration,scenario=="strict_median")
 ca <- read_ref("04_landmark_calibration")
 # Only the ordering of risk groups is comparable across interval-label formats.
 ordergroup <- function(t)ave(t$predicted_risk,t$landmark_h,t$model,FUN=rank)
 cal$id <- ordergroup(cal);ca$id <- ordergroup(ca)
 compare("04_landmark_calibration",cal,ca,c("landmark_h","model","id"),
         c("observed_risk","predicted_risk","n"),tol)
 dc <- subset(result$dca,scenario=="strict_median")
 old <- read_ref("04_landmark_dca")
 dc$id <- round(dc$threshold*100);old$id <- round(old$threshold*100)
 compare("04_landmark_dca",dc,old,c("landmark_h","model","id"),
         c("threshold","net_benefit"),tol)
 checks <- do.call(rbind,summaries)
 write.csv(checks,file.path(out,"audit_agreement.csv"),row.names=FALSE,na="")
 write.csv(do.call(rbind,detailed),file.path(out,"audit_differences.csv"),row.names=FALSE,na="")
 stopifnot(!any(checks$status=="inspect"))
 message("Complete-case post-run audit passed deterministic thresholds. See separate bootstrap differences.")
}

