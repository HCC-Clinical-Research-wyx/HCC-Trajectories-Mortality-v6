here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("revision")
# No individual records, identifiers or subject-level predictions are exported.
dir.create("pred",showWarnings=FALSE)
options(stringsAsFactors=FALSE)
RNGkind("Mersenne-Twister","Inversion","Rejection")
save_result <- function(x,name) write.csv(x,file.path("pred",paste0(name,".csv")),
                                         row.names=FALSE,na="")
auc <- function(y,s){
  ne <- sum(y)
  (sum(rank(s,ties.method="average")[y==1])-ne*(ne+1)/2)/(ne*(length(y)-ne))
}
fit_binary <- function(x,y) {
  f <- glm.fit(x,y,family=binomial(),control=glm.control(maxit=50))
  if (!f$converged || f$rank!=ncol(x) || any(!is.finite(f$coefficients))) stop("fit failure")
  f
}
read_time <- function(x) as.POSIXct(x,tz="UTC",format="%Y-%m-%d %H:%M:%S")
cohort <- read_data("analytic_strict_hcc_dynamic_features")
stopifnot(nrow(cohort)==997L,!anyNA(cohort$subject_id),!anyDuplicated(cohort$subject_id))
elapsed <- function(x) as.numeric(difftime(read_time(x),read_time(cohort$admittime),units="hours"))
los <- elapsed(cohort$dischtime)
td <- elapsed(cohort$deathtime)
eligible <- function(h) {
  a <- cohort[which(los>h & (is.na(td) | td>h)),]
  a$outcome <- a$death_90d
  a$current_meld_na <- a[[sprintf("meld_na_w%d_%d",h-24,h)]]
  a$current_wbc <- a[[sprintf("wbc_w%d_%d_median",h-24,h)]]
  if(h>24){
    a$previous_meld_na <- a[[sprintf("meld_na_w%d_%d",h-48,h-24)]]
    a$previous_wbc <- a[[sprintf("wbc_w%d_%d_median",h-48,h-24)]]
    a$delta_meld_na <- a$current_meld_na-a$previous_meld_na
    a$delta_wbc <- a$current_wbc-a$previous_wbc
  }
  a
}

# Imputation includes the outcome. Use for sensitivity, not prospective scoring.
mi <- read_mi()
m <- mi$m
ml <- c("current_meld_na","current_wbc","previous_meld_na","previous_wbc")
a48 <- eligible(48)
stopifnot(m==20L,mi$iteration==20L,all(mi$method[ml]=="pmm"),
          all(mi$predictorMatrix[ml,"outcome"]==1),nrow(mi$data)==nrow(a48),
          all(vapply(c(ml,"outcome"),function(k)
            isTRUE(all.equal(mi$data[[k]],a48[[k]],tolerance=1e-10)),logical(1))))
complete_mi <- function(k) {
  d <- mi$data
  for(nm in ml) {
    miss <- is.na(d[[nm]])
    stopifnot(identical(rownames(d)[miss],rownames(mi$imp[[nm]])))
    d[[nm]][miss] <- mi$imp[[nm]][[k]]
  }
  stopifnot(!anyNA(d))
  d
}

# Within each completed sample draw patients with replacement and fit both
# models to the SAME resample. The sampling variance concerns apparent delta
# AUC. Training-minus-test optimism is separately descriptive only.
mi_b <- 1000L
mi_one <- function(k){
  set.seed(38100L+k)
  d <- complete_mi(k)
  y <- d$outcome
  x <- cbind(1,as.matrix(d[ml]))
  n <- nrow(x)
  g <- glm(outcome~current_meld_na+current_wbc+previous_meld_na+previous_wbc,
           family=binomial(),data=d)
  g0 <- glm(outcome~current_meld_na+current_wbc,family=binomial(),data=d)
  gd <- glm(outcome~current_meld_na+current_wbc+I(current_meld_na-previous_meld_na)+
            I(current_wbc-previous_wbc),family=binomial(),data=d)
  eq <- max(abs(fitted(g)-fitted(gd)))
  a0 <- auc(y,fitted(g0))
  a1 <- auc(y,fitted(g))
  stopifnot(eq<1e-8)
  boot <- replicate(mi_b,tryCatch({
    idx <- sample.int(n,n,replace=TRUE)
    xx <- x[idx,]
    yy <- y[idx]
    b0 <- fit_binary(xx[,1:3],yy)$coefficients
    b1 <- fit_binary(xx,yy)$coefficients
    lp0 <- drop(x[,1:3]%*%b0)
    lp1 <- drop(x%*%b1)
    train <- auc(yy,lp1[idx])-auc(yy,lp0[idx])
    test <- auc(y,lp1)-auc(y,lp0)
    c(train,train-test)
  },error=function(e) c(NA_real_,NA_real_)))
  good <- colSums(!is.finite(boot))==0
  stopifnot(mean(good)>=0.99)
  list(row=data.frame(imputation=k,n=n,events=sum(y),auc_current=a0,auc_history=a1,
                      delta_auc=a1-a0,bootstrap_attempts=mi_b,successful=sum(good),
                      within_variance=var(boot[1,good]),
                      mean_delta_optimism=mean(boot[2,good]),max_probability_gap=eq),
       beta=coef(g)[4:5],V=vcov(g)[4:5,4:5])
}
mi_results <- lapply(seq_len(m),mi_one)
imps <- do.call(rbind,lapply(mi_results,`[[`,"row"))
save_result(imps,"mi48_by_imputation")

# Rubin's scalar pooling and conventional large complete-sample MI t df.
q <- mean(imps$delta_auc)
u <- mean(imps$within_variance)
between <- var(imps$delta_auc)
total <- u+(1+1/m)*between
r <- (1+1/m)*between/u
nu <- (m-1)*(1+1/r)^2
ci <- q+qt(c(.025,.975),nu)*sqrt(total)
mi_summary <- data.frame(landmark_h=48,n=nrow(mi$data),events=sum(mi$data$outcome),
               imputations=m,bootstrap_replicates_per_imputation=mi_b,
               successful=sum(imps$successful),mean_auc_current=mean(imps$auc_current),
               mean_auc_history=mean(imps$auc_history),pooled_apparent_delta_auc=q,
               within_variance=u,between_variance=between,total_variance=total,
               pooled_se=sqrt(total),rubin_df=nu,ci_low=ci[1],ci_high=ci[2],
               descriptive_mean_optimism_corrected_delta=q-mean(imps$mean_delta_optimism))
save_result(mi_summary,"mi48_rubin_delta_auc")

# D1 pooled multivariate Wald test of both previous-value terms in native
# units, conditional on both current values. Li et al. large-sample df.
# See mitml/R/internal-pool.R (.D1, df.com=NULL). This is not an AUC test.
beta <- vapply(mi_results,`[[`,numeric(2),"beta")
ubar <- Reduce("+",lapply(mi_results,`[[`,"V"))/m
qbar <- rowMeans(beta)
k <- nrow(beta)
r1 <- (1+1/m)*sum(diag(solve(ubar,cov(t(beta)))))/k
f1 <- drop(crossprod(qbar,solve(ubar,qbar)))/((1+r1)*k)
df0 <- k*(m-1)
df2 <- 4+(df0-4)*(1+(1-2/df0)/r1)^2
d1 <- data.frame(landmark_h=48,imputations=m,
                 tested_terms="Previous MELD-Na and WBC given current values",
                 D1_F=f1,df1=k,df2=df2,riv=r1,p_value=pf(f1,k,df2,lower.tail=FALSE))
save_result(d1,"mi48_pooled_D1")
print(mi_summary)
print(d1)

# The complete-case primary model and its LRTs are in prediction/.
read_model <- function(h,nm) {
 f <- readRDS(file.path(work,"prediction","private",sprintf("landmark_%dh_%s.rds",h,nm)))
 stopifnot(f$converged)
 f
}
equivalent <- list()
for(h in c(24,48,72)){
  a <- eligible(h)
  a <- a[complete.cases(a[if(h==24) ml[1:2] else ml]),]
  y <- a$outcome
  if(h>24){
    hist <- glm(outcome~current_meld_na+current_wbc+previous_meld_na+previous_wbc,
                data=a,family=binomial())
    change <- glm(outcome~current_meld_na+current_wbc+delta_meld_na+delta_wbc,
                  data=a,family=binomial())
    gap <- max(abs(fitted(hist)-fitted(change)))
    stopifnot(gap<1e-8)
    equivalent[[as.character(h)]] <- data.frame(landmark_h=h,n=nrow(a),
       max_abs_probability_difference=gap,
       absolute_loglikelihood_gap=as.numeric(abs(logLik(hist)-logLik(change))))
  }
}
save_result(do.call(rbind,equivalent),"signed_change_equivalence")

# Sensitivity to the expected adjusted Cox-Snell R-squared (scenarios, not
# derived from apparent performance). Riley et al., doi:10.1002/sim.7992.
# Three original criteria for binary prediction. Observed event fractions
# proxy the unknown target prevalence; this is not a pre-study calculation.
sample_size <- function(p,n,e,r2){
  pi <- e/n
  rmax <- 1-exp(2*(pi*log(pi)+(1-pi)*log1p(-pi)))
  n_for <- function(s) ceiling(p/((s-1)*log1p(-r2/s)))
  n1 <- n_for(.90)
  n2 <- n_for(r2/(r2+.05*rmax))
  n3 <- ceiling((1.96/.05)^2*pi*(1-pi))
  data.frame(n=n,events=e,parameters=p,events_per_parameter=e/p,prevalence=pi,
             assumed_Cox_Snell_R2=r2,n_shrinkage_090=n1,n_Nagelkerke_optimism_005=n2,
             n_risk_precision_005=n3,minimum_n=pmax(n1,n2,n3))
}

# van Houwelingen and le Cessie heuristic. Intercept re-estimated to match
# development risk. No variable selection. Recalculate S and intercept in
# every bootstrap replicate. A positive affine change leaves the AUC fixed.
shrink <- function(x,y) {
  f <- fit_binary(x,y)
  lr <- f$null.deviance-f$deviance
  s <- 1-(ncol(x)-1)/lr
  stopifnot(s>0)
  b <- f$coefficients*s
  b[1] <- 0
  offset <- drop(x%*%b)
  b[1] <- uniroot(function(z) mean(plogis(offset+z))-mean(y),
                  c(-50,50),tol=1e-10)$root
  list(S=s,MLE=f$coefficients,shrunk=b,lr=lr)
}
# Calibration-in-the-large is the intercept-only logistic MLE with the
# complete logit as an offset, i.e. solve sum(y - expit(alpha + z)) = 0.
# The calibration slope is a separate fit with a freely estimated intercept.
calibration_in_the_large <- function(z,y){
  uniroot(function(alpha) mean(plogis(alpha+z))-mean(y),
          c(-50,50),tol=1e-10)$root
}
metrics <- function(b,x,y){
  z <- drop(x%*%b$MLE)
  zs <- drop(x%*%b$shrunk)
  sl <- unname(fit_binary(cbind(1,z),y)$coefficients[2])
  c(AUC=auc(y,z),MLE_brier=mean((y-plogis(z))^2),shrunk_brier=mean((y-plogis(zs))^2),
    MLE_slope=sl,shrunk_slope=sl/b$S,
    MLE_calibration_in_the_large=calibration_in_the_large(z,y),
    shrunk_calibration_in_the_large=calibration_in_the_large(zs,y))
}
sizes <- validation <- estimates <- list()
for(h in c(24,48,72)){
  f <- read_model(h,"clinical_dynamic")
  x <- model.matrix(f)
  y <- as.numeric(f$y)
  n <- length(y)
  p <- ncol(x)-1
  sizes[[as.character(h)]] <- data.frame(landmark_h=h,
        sample_size(p,n,sum(y),c(.10,.15,.20,.25,.30)))
  b <- shrink(x,y)
  stopifnot(abs(mean(plogis(x%*%b$shrunk))-mean(y))<1e-8)
  estimates[[as.character(h)]] <- data.frame(landmark_h=h,term=colnames(x),
                            MLE=b$MLE,shrunken=b$shrunk)
  app <- metrics(b,x,y)
  stopifnot(max(abs(app[grepl("calibration_in_the_large",names(app))]))<1e-6)
  set.seed(67100+h)
  boot <- replicate(1000L,tryCatch({
    j <- sample.int(n,n,replace=TRUE)
    fit <- shrink(x[j,],y[j])
    metrics(fit,x[j,],y[j])-metrics(fit,x,y)
  },error=function(e) rep(NA_real_,length(app))))
  ok <- colSums(!is.finite(boot))==0
  stopifnot(mean(ok)>.99)
  optimism <- rowMeans(boot[,ok,drop=FALSE])
  validation[[as.character(h)]] <- data.frame(landmark_h=h,n=n,events=sum(y),
    parameters=p,overall_LR=b$lr,shrinkage=b$S,bootstrap_attempts=length(ok),
    successful=sum(ok),metric=names(app),apparent=app,optimism=optimism,
    corrected=app-optimism)
}
save_result(do.call(rbind,sizes),"extended_sample_size")
save_result(do.call(rbind,estimates),"extended_shrinkage_coefficients")
save_result(do.call(rbind,validation),"extended_bootstrap_validation")
print(do.call(rbind,validation))
