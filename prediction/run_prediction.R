if (!nzchar(Sys.getenv("HCC_REBUILD_WORK"))) stop("Set HCC_REBUILD_WORK to an external protected directory.")
# Complete-case landmark prediction for the MIMIC-IV HCC reconstruction.
# Rscript --vanilla run_prediction.R. Base R only. No protected data are exported.
options(stringsAsFactors=FALSE, warn=1)
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",args,value=TRUE)[1])))
work <- Sys.getenv("HCC_REBUILD_WORK")
out <- file.path(work,"results","prediction")
fig <- file.path(work,"figures")
private <- file.path(work,"prediction","private")
dir.create(private,showWarnings=FALSE,recursive=TRUE,mode="0700")
stopifnot(!startsWith(tolower(normalizePath(private)),tolower(normalizePath(here))))
dir.create(out,showWarnings=FALSE,recursive=TRUE)
dir.create(fig,showWarnings=FALSE,recursive=TRUE)
audit <- Sys.getenv("HCC_AUDIT","0")=="1"
tabout <- function(name,data)write.csv(data,file.path(out,paste0(name,".csv")),na="",row.names=FALSE)
loadlab <- function(key){
 z <- gzfile(file.path(work,"lab",paste0(key,".csv.gz")),"rt")
 on.exit(close(z))
 read.csv(z,na.strings=c("","NA","NaN","NULL"))
}
windows <- c("w0_24","w24_48","w48_72")
strict <- loadlab("analytic_strict_hcc_dynamic_features")
broad <- loadlab("analytic_broad_hcc_dynamic_features")
last <- loadlab("last_meld_scores")
summaries <- loadlab("hcc_biomarker_window_summaries")
stopifnot(nrow(strict)==997L,nrow(broad)==1050L,!anyDuplicated(strict$subject_id),
          !anyDuplicated(broad$subject_id),!anyDuplicated(last$hadm_id))
strict_last <- strict
for(w in windows) {
 g <- summaries[summaries$window==w & summaries$biomarker=="wbc",]
 stopifnot(!anyDuplicated(g$hadm_id))
 strict_last[[paste0("wbc_",w,"_median")]] <- g$last[match(strict$hadm_id,g$hadm_id)]
 strict_last[[paste0("meld_na_",w)]] <- last[[paste0("meld_na_",w)]][match(strict$hadm_id,last$hadm_id)]
}
comorbid <- c("cirrhosis","viral_hepatitis","alcohol_liver","diabetes","chronic_kidney","metastatic_cancer")
stamp <- function(x)as.numeric(as.POSIXct(x,format="%Y-%m-%d %H:%M:%S",tz="UTC"))/3600
datasets <- list(strict_median=strict,broad_median=broad,strict_last=strict_last)
timing <- function(d,h) {
 a <- stamp(d$admittime)
 b <- stamp(d$dischtime)
 tx <- stamp(d$deathtime)
 risk <- (b>a+h)&(is.na(tx)|tx>a+h)
 stopifnot(!anyNA(risk))
 i <- h%/%24L
 value <- function(m,j) d[[paste0(m,"_",windows[j],if(m=="wbc")"_median" else "")]]
 raw <- data.frame(meld_na_current=value("meld_na",i),wbc_current=value("wbc",i))
 if(h>24){
   raw$meld_na_delta <- raw$meld_na_current-value("meld_na",i-1L)
   raw$wbc_delta <- raw$wbc_current-value("wbc",i-1L)
 }
 raw$age <- d$age
 keep <- risk & complete.cases(raw)
 stopifnot(all(complete.cases(d[keep,c("gender",comorbid,"death_90d")])))
 raw <- raw[keep,,drop=FALSE]
 scaled <- scale(raw)
 scale_ref <- data.frame(raw_term=names(raw),mean=attr(scaled,"scaled:center"),sd=attr(scaled,"scaled:scale"))
 colnames(scaled) <- paste0("z_",names(raw))
 sex <- factor(d$gender[keep],levels=c("F","M"))
 xt <- cbind(data.frame(scaled,genderM=as.numeric(sex=="M")))
 for(nm in comorbid){
   z <- toupper(d[[nm]][keep])
   stopifnot(all(z%in%c("TRUE","1","FALSE","0")))
   xt[[paste0(nm,"TRUE")]] <- as.numeric(z%in%c("TRUE","1"))
 }
 y <- as.numeric(d$death_90d[keep])
 x <- cbind("(Intercept)"=1,as.matrix(xt))
 stopifnot(all(is.finite(x)),all(y %in% c(0,1)),!anyDuplicated(d$subject_id[keep]))
 list(x=x,y=y,n=length(y),events=sum(y),scale=scale_ref,raw=raw,at_risk=sum(risk))
}
# Midrank AUC, with a placement-based variance for each single-model apparent AUC.
auc <- function(y,s) {
 n1 <- sum(y)
 (sum(rank(s,ties.method="average")[y==1])-n1*(n1+1)/2)/(n1*(length(y)-n1))
}
auc_ci <- function(y,s){
 a <- s[y==1]; b <- s[y==0]
 v <- outer(a,b,"-")
 g <- (v>0)+.5*(v==0)
 theta <- mean(g)
 se <- sqrt(var(rowMeans(g))/length(a)+var(colMeans(g))/length(b))
 ci <- pmin(1,pmax(0,theta+c(-1,1)*qnorm(.975)*se))
 stopifnot(abs(theta-auc(y,s))<1e-10)
 c(theta,ci)
}
# Tie-block empirical ROC. Report a threshold-free aggregate curve only.
roc <- function(y,p){
 j <- order(p,decreasing=TRUE); a <- y[j]
 end <- cumsum(rle(p[j])$lengths)
 data.frame(fpr=c(0,cumsum(1-a)[end]/sum(1-a)),tpr=c(0,cumsum(a)[end]/sum(a)))
}
groups <- function(y,p) {
 cuts <- unique(quantile(p,probs=seq(0,1,.1),type=7,names=FALSE))
 g <- cut(p,breaks=cuts,include.lowest=TRUE)
 j <- split(seq_along(y),g,drop=TRUE)
 data.frame(decile=names(j),observed_risk=vapply(j,function(ix)mean(y[ix]),0),
            predicted_risk=vapply(j,function(ix)mean(p[ix]),0),n=lengths(j))
}
net_benefit <- function(y,p){
 t <- seq(.05,.8,.01)
 nb <- vapply(t,function(pt){
  pos <- p>=pt
  (sum(y[pos])-sum(1-y[pos])*pt/(1-pt))/length(y)
 },0)
 data.frame(threshold=t,net_benefit=nb)
}
# The intercept is calibration-in-the-large with coefficient fixed at one.
# Estimate the slope in a separate calibration model with an unrestricted intercept.
calibration_fast <- function(y,z) {
 v <- c(0,1,0)
 for(j in 1:30){
  u <- plogis(v[1]+v[2]*z)
  w <- u*(1-u)
  a <- sum(w); b <- sum(w*z); cc <- sum(w*z*z)
  G <- sum(y-u); H <- sum((y-u)*z)
  q <- plogis(v[3]+z)
  step <- c((G*cc-H*b)/(a*cc-b*b),(H*a-G*b)/(a*cc-b*b),sum(y-q)/sum(q*(1-q)))
  if(any(!is.finite(step)))stop("Invalid calibration model")
  v <- v+step
  if(max(abs(step))<1e-10)return(v[c(3,2)])
 }
 stop("Calibration solver did not converge")
}
# Revert to bracketed calibration-in-the-large and the base IRLS fit when an
# extreme test-set logit causes a full Newton step to overshoot.
calibration <- function(y,z) {
 tryCatch(calibration_fast(y,z),error=function(e){
   ci <- uniroot(function(v)sum(y-plogis(v+z)),c(-100,100),tol=1e-11)$root
   sl <- glm.fit(cbind(1,z),y,family=binomial(),control=glm.control(epsilon=1e-11,maxit=100))
   if(!sl$converged || sl$rank!=2L) stop("Failed calibration")
   unname(c(ci,sl$coefficients[2]))
 })
}
# All bootstrap fits use direct unpenalized logistic regression on resampled rows.
# The original mean and SD are reused for efficiency: with an intercept and no
# penalty, refitting after any nonsingular affine scaling yields the same logits.
one_boot <- function(j,x,y){
   flagged <- FALSE
   fit <- withCallingHandlers(glm.fit(x[j,,drop=FALSE],y[j],family=binomial(),
                                        control=glm.control(maxit=50L)),warning=function(w){
     flagged <<- TRUE
     invokeRestart("muffleWarning")
   })
   if(!fit$converged || fit$rank!=ncol(x) || !all(is.finite(fit$coefficients)))
     stop("Singular or nonconvergent resample")
   flagged <- flagged || max(abs(fit$coefficients))>12
   z <- drop(x%*%fit$coefficients); p <- plogis(z)
   err <- (p-y)^2
   tr <- c(auc(y[j],p[j]),mean(err[j]),calibration(y[j],z[j]))
   te <- c(auc(y,p),mean(err),calibration(y,z))
   c(tr-te,as.numeric(flagged))
}
bootstrap <- function(idx,x,y,apparent) {
 nr <- ncol(idx)
 raw <- vapply(seq_len(nr),function(j)tryCatch(one_boot(idx[,j],x,y),
                 error=function(e)rep(NA_real_,5L)),numeric(5))
 delta <- raw[1:4,,drop=FALSE]
 good <- colSums(!is.finite(delta))==0
 flag <- raw[5,]>0 & good
 stopifnot(mean(good)>=.98,mean(good & !flag)>.95)
 ok <- delta[,good,drop=FALSE]
 list(diff=delta,success=sum(good),corrected=apparent-rowMeans(ok),bias=rowMeans(ok),
      mcse=apply(ok,1,sd)/sqrt(ncol(ok)),flagged=sum(flag),
      unflagged=apparent-rowMeans(delta[,good & !flag,drop=FALSE]))
}
jlink <- function(obj,nm,h,sc) {
 obj$landmark_h <- h
 obj$model <- nm
 obj$scenario <- sc
 obj
}
result <- list()
add <- function(kind,obj){
 result[[kind]][[length(result[[kind]])+1L]] <<- obj
}
# Each model gets a design with a fixed column order and common complete cases.
RNGkind("Mersenne-Twister","Inversion","Rejection")
run_start <- proc.time()[[3]]
for(sc in names(datasets)) for(h in c(24L,48L,72L)){
 primary <- sc=="strict_median"
 d <- timing(datasets[[sc]],h)
 x <- d$x;y <- d$y
 scale_rec <- d$scale
 scale_rec$landmark_h <- h;scale_rec$scenario <- sc
 add("predictor_scaling",scale_rec)
 is_history <- h>24L
 if(!primary){
   colnames(x)[2:3] <- c("z_current_meld_na","z_current_wbc")
   if(is_history)colnames(x)[4:5] <- c("z_delta_meld_na","z_delta_wbc")
 }
 specs <- if(primary)list(benchmark_meld_na=1:2,current_meld_na_wbc=1:3) else list(current=1:3)
 if(is_history)specs[[if(primary)"dynamic_change" else "dynamic"]] <- 1:5
 if(primary)specs$clinical_dynamic <- seq_len(ncol(x))
 prev <- prev_name <- prev_auc <- prev_boot <- NULL
 nboot <- if(primary)1000L else 500L
 seed <- as.integer(520000+match(sc,names(datasets))*1000+h)
 set.seed(seed);idx <- matrix(sample.int(d$n,size=nboot*d$n,replace=TRUE),nrow=d$n)
 for(nm in names(specs)){
   a <- x[,specs[[nm]],drop=FALSE]
   design <- data.frame(outcome=y,a[,-1,drop=FALSE],check.names=FALSE)
   model_formula <- reformulate(names(design)[-1],response="outcome",env=asNamespace("stats"))
   f <- glm(model_formula,data=design,family=binomial(),x=TRUE,y=TRUE,model=TRUE)
   stopifnot(identical(colnames(model.matrix(f)),colnames(a)),max(abs(f$x-a))<1e-10)
   # Outcome and fitted probabilities are restricted. Never include model files in a code package.
   model_file <- if(primary)sprintf("landmark_%dh_%s.rds",h,nm) else sprintf("%s_%dh_%s.rds",sc,h,nm)
   saveRDS(f,file.path(private,model_file))
   stopifnot(f$converged,f$rank==ncol(a),all(is.finite(f$coefficients)),
             nobs(f)==d$n,sum(f$y)==d$events)
   # Independent calibration check on the first two replications of each fit.
   for(j in 1:2){
     ii <- idx[,j]
     alt <- glm.fit(a[ii,,drop=FALSE],y[ii],family=binomial(),control=glm.control(maxit=50))$coefficients
     z <- drop(a%*%alt)
     ck <- calibration(y,z)
     ci2 <- uniroot(function(v)sum(y-plogis(v+z)),c(-100,100),tol=1e-11)$root
     sl2 <- unname(glm.fit(cbind(1,z),y,family=binomial(),control=glm.control(epsilon=1e-12))$coefficients[2])
     stopifnot(max(abs(ck-c(ci2,sl2)))<1e-6)
   }
   est <- f$coefficients
   se <- sqrt(diag(chol2inv(f$qr$qr[seq_along(est),seq_along(est),drop=FALSE])))
   stopifnot(identical(f$qr$pivot,seq_along(est)))
   co <- data.frame(term=colnames(a),estimate=unname(est),se=unname(se),z=unname(est/se),
                  p=2*pnorm(-abs(est/se)),OR=exp(est),CI_low=exp(est-1.96*se),CI_high=exp(est+1.96*se))
   add("coefficients",jlink(co,nm,h,sc))
   p <- f$fitted.values
   au <- auc_ci(y,p)
   app <- c(au[1],mean((y-p)^2),calibration(y,f$linear.predictors))
   verify_roc <- roc(y,p)
   stopifnot(abs(sum(diff(verify_roc$fpr)*(head(verify_roc$tpr,-1)+tail(verify_roc$tpr,-1))/2)-au[1])<1e-10)
   add("roc_internal",jlink(verify_roc,nm,h,sc))
   add("calibration",jlink(groups(y,p),nm,h,sc))
   add("dca",jlink(net_benefit(y,p),nm,h,sc))
   boot <- bootstrap(idx,a,y,app)
   bc <- boot$corrected
   perf <- data.frame(n=d$n,events=d$events,event_rate=d$events/d$n,auc_apparent=app[1],
           auc_ci_low=au[2],auc_ci_high=au[3],auc_optimism_corrected=bc[1],
           brier_apparent=app[2],brier_optimism_corrected=bc[2],
           calibration_intercept_apparent=app[3],calibration_slope_apparent=app[4],
           calibration_intercept_optimism_corrected=bc[3],calibration_slope_optimism_corrected=bc[4],
           bootstrap_success=boot$success,AIC=f$aic,bootstrap_attempts=nboot,seed=seed,
           auc_mcse=boot$mcse[1],brier_mcse=boot$mcse[2],calibration_intercept_mcse=boot$mcse[3],
           calibration_slope_mcse=boot$mcse[4],parameters=f$rank-1L,inpatient_n=d$at_risk)
   add("performance",jlink(perf,nm,h,sc))
   stability <- data.frame(measure=c("auc","brier","calibration_intercept","calibration_slope"),
     attempted=nboot,successful=boot$success,flagged=boot$flagged,
     retained_after_screen=boot$success-boot$flagged,optimism=boot$bias,mcse=boot$mcse,
     corrected=bc,corrected_excluding_flagged=boot$unflagged,
     change_after_exclusion=boot$unflagged-bc)
   add("bootstrap_stability",jlink(stability,nm,h,sc))
   if(!is.null(prev)){
     lr <- prev$deviance-f$deviance;df <- f$rank-prev$rank
     dif <- boot$diff[1,]-prev_boot$diff[1,]
     dif <- dif[is.finite(dif)]
     comp <- data.frame(scenario=sc,landmark_h=h,reduced_model=prev_name,full_model=nm,n=d$n,
        events=d$events,delta_auc=au[1]-prev_auc,likelihood_ratio_p=pchisq(lr,df,lower.tail=FALSE),
        LR_chisq=lr,df=df,paired_draws=length(dif),paired_corrected_delta_auc=au[1]-prev_auc-mean(dif),
        paired_correction_mcse=sd(dif)/sqrt(length(dif)))
     add("comparisons",comp)
   }
   if(nm %in% c("dynamic_change","dynamic")){
      r <- d$raw
      hist <- cbind(1,r$meld_na_current,r$wbc_current,r$meld_na_current-r$meld_na_delta,r$wbc_current-r$wbc_delta)
      alt <- glm.fit(hist,y,family=binomial())
      err <- max(abs(alt$fitted.values-p))
      stopifnot(alt$converged,err<1e-8)
      add("equivalence",data.frame(scenario=sc,landmark_h=h,n=d$n,max_probability_gap=err,
                                   loglikelihood_gap=abs(alt$deviance-f$deviance)/2))
   }
   prev <- f;prev_name <- nm;prev_auc <- au[1];prev_boot <- boot
 }
 for(strategy in c("treat_all","treat_none"))add("dca",
   jlink(net_benefit(y,rep(as.numeric(strategy=="treat_all"),length(y))),strategy,h,sc))
 message(sc," ",h," h completed in ",round(proc.time()[[3]]-run_start,1)," s (cumulative).")
}
result <- lapply(result,function(z){u <- do.call(rbind,z);rownames(u) <- NULL;u})
stopifnot(nrow(result$performance)==21L,nrow(result$coefficients)==100L,
          nrow(result$comparisons)==12L,nrow(result$equivalence)==6L,
          sum(result$performance$bootstrap_attempts)==16000L)
samples <- unique(result$performance[c("scenario","landmark_h","inpatient_n","n","events")])
stopifnot(nrow(samples)==length(datasets)*length(windows),
          !anyDuplicated(samples[c("scenario","landmark_h")]),
          all(samples$n<=samples$inpatient_n),all(samples$events>0 & samples$events<samples$n))
for(k in setdiff(names(result),"roc_internal"))tabout(paste0("landmark_",k),result[[k]])
message("Completed ",sum(result$performance$bootstrap_success)," / 16000 bootstrap refits in ",round(proc.time()[[3]]-run_start,1)," s.")

source(file.path(here,"prediction_figures.R"))
render_prediction_figures(result,fig)
if(audit) {
 source(file.path(here,"prediction_audit.R"))
 verify_prediction(result,Sys.getenv("HCC_ZIP"),out)
}
