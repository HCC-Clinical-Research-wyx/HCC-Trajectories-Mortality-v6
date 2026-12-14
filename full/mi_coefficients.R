# Rebuild the standardized terms in the historical secondary coefficient table.
# The primary pooled change in AUC and pooled joint test are calculated in pool_shrink.R.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("revision")
dir.create("pred",showWarnings=FALSE)
mi <- read_mi()
stopifnot(mi$m==20, mi$iteration==20)
V <- c("current_meld_na","current_wbc","delta_meld_na","delta_wbc")
out <- lapply(seq_len(mi$m),function(j){
 d <- mi$data
 for(nm in names(mi$imp)){
   if(!anyNA(d[[nm]])) next
   missing <- is.na(d[[nm]])
   stopifnot(identical(rownames(d)[missing],rownames(mi$imp[[nm]])))
   d[[nm]][missing] <- mi$imp[[nm]][[j]]
 }
 d$delta_meld_na <- d$current_meld_na-d$previous_meld_na
 d$delta_wbc <- d$current_wbc-d$previous_wbc
 d[paste0("z_",V)] <- lapply(d[V],function(x) as.numeric(scale(x)))
 m0 <- glm(outcome~z_current_meld_na+z_current_wbc,data=d,family=binomial())
 m1 <- glm(outcome~z_current_meld_na+z_current_wbc+z_delta_meld_na+z_delta_wbc,data=d,family=binomial())
 stopifnot(m0$converged,m1$converged,nobs(m0)==nrow(mi$data),nobs(m1)==nrow(mi$data))
 list(current=m0,dynamic=m1)
})
pool <- function(nm){
 q <- sapply(out,function(g) coef(g[[nm]]))
 u <- sapply(out,function(g) diag(vcov(g[[nm]])))
 est <- rowMeans(q)
 se <- sqrt(rowMeans(u)+(1+1/mi$m)*apply(q,1,var))
 data.frame(model=nm,term=names(est),m=mi$m,estimate=est,se=se,OR=exp(est),
     CI_low=exp(est-1.96*se),CI_high=exp(est+1.96*se),p=2*pnorm(-abs(est/se)))
}
write.csv(rbind(pool("current"),pool("dynamic")),"pred/Table_09_mi_landmark48_pooled_coefficients.csv",row.names=FALSE)
# Descriptive checks only. No vote-counting of significance.
a <- function(g) {
 y <- g$y
 e <- sum(y)
 (sum(rank(fitted(g))[y==1])-e*(e+1)/2)/(e*(length(y)-e))
}
per <- do.call(rbind,lapply(seq_len(mi$m),function(j){
 x <- out[[j]]$current
 y <- out[[j]]$dynamic
 data.frame(imputation=j,n=nobs(x),events=sum(x$y),auc_current=a(x),auc_dynamic=a(y),
            delta_auc=a(y)-a(x),likelihood_ratio_p=pchisq(deviance(x)-deviance(y),2,lower.tail=FALSE))
}))
write.csv(per,"pred/Table_09_mi_landmark48_per_imputation.csv",row.names=FALSE)

