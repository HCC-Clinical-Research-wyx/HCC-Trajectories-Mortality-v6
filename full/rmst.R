here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("revision")
dir.create("time",showWarnings=FALSE)
co <- read_data("analytic_strict_hcc_dynamic_features")
tr <- read_data("trajectory_class_assignments_accepted")
stopifnot(nrow(co)==997, nrow(tr)==3509, !anyDuplicated(co$subject_id), !anyNA(co$death_90d))
day <- function(x) as.numeric(as.POSIXct(x,tz="UTC"))/86400
adm <- day(co$admittime)
dd <- day(co$dod)
td <- day(co$deathtime)
co$date_only <- is.na(td) & co$death_90d==1
# Times for date-only deaths shifted to noon as a sensitivity.
time_y <- function(shift) {
 tt <- ifelse(is.na(td),dd+shift,td)-adm
 if(shift==0) stopifnot(all((!is.na(tt) & tt<=90)==(co$death_90d==1)))
 ifelse(co$death_90d==1, pmin(tt-3,87), 87)
}
co$days <- time_y(0)
co$days_noon <- time_y(0.5)
co$days_end <- time_y(1-1/86400)
stopifnot(all(diff(range(co$days[match(tr$hadm_id,co$hadm_id)]))<=87))
specs <- c("clinical","first_linear","first_spline3","date_noon","date_end")
out <- list()
# Linear model of restricted survival time with HC3 covariance. With complete outcome flags
# and no earlier censoring coded, the marginal Kaplan-Meier integral equals the mean of Y.
analyze <- function(s,mark,d) {
 y <- switch(s, date_noon=d$days_noon,date_end=d$days_end,d$days)
 base <- model.matrix(~age + gender + cirrhosis + viral_hepatitis + alcohol_liver +
                         diabetes + chronic_kidney + metastatic_cancer,d)
 if(s=="first_linear") base <- cbind(base,d$first)
 if(s=="first_spline3") base <- cbind(base,splines::ns(d$first,df=3))
 levels <- seq(2,max(d$trajectory_class))
 x <- cbind(base,outer(d$trajectory_class,levels,"==")*1)
 j <- ncol(base)+seq_along(levels)
 fit <- lm.fit(x,y)
 stopifnot(fit$rank==ncol(x),nrow(x)==nrow(d),min(y)>0,max(y)<=87)
 q <- qr.Q(fit$qr);h <- rowSums(q^2)
 bread <- solve(crossprod(x))
 v <- bread %*% crossprod(x*(fit$residuals/(1-h))) %*% bread
 se <- sqrt(diag(v))[j]
 b <- fit$coefficients[j]
 n <- nrow(x); ndf <- n-ncol(x); crit <- qt(.975,ndf)
 group <- factor(d$trajectory_class)
 av <- as.numeric(tapply(y, group, mean))
 ref <- as.numeric(colMeans(base)%*%fit$coefficients[seq_len(ncol(base))])
 # Confirm point estimates against unweighted class means after adjustment for the same X.
 stopifnot(abs(mean(y)-(ref+sum(b*as.numeric(table(group)[-1])/n)))<1e-7)
 data.frame(marker=mark, specification=s, n=n, events=sum(d$death_90d),
    deaths_date_only=sum(d$date_only),tau_days=87,class=levels,reference=1,
    n_class=as.numeric(table(group))[-1],n_ref=as.numeric(table(group))[1],
    unadjusted_days=av[-1]-av[1],adjusted_ref_days=ref,adjusted_class_days=ref+b,
    difference_days=b,hc3_se=se,df=ndf,ci_low=b-crit*se,ci_high=b+crit*se,
    p_raw=2*pt(-abs(b/se),ndf),row.names=NULL)
}
for(m in unique(tr$marker)){
 a <- subset(tr,marker==m)
 d <- co[match(a$hadm_id,co$hadm_id),]
 stopifnot(nrow(d)==length(unique(d$subject_id)),!anyNA(d$hadm_id))
 d$trajectory_class <- a$trajectory_class
 d$first <- d[[paste0(m,"_w0_24",if(m=="meld_na")"" else "_median")]]
 for(s in specs) {
  keep <- if(startsWith(s,"first_")) !is.na(d$first) else rep(TRUE,nrow(d))
  out[[paste(s,m)]] <- analyze(s,m,d[keep,])
 }
}
out <- do.call(rbind,out)
out$q_BH_12 <- ave(out$p_raw,out$specification,FUN=function(v) p.adjust(v,"BH"))
write.csv(out,"time/adjusted_rmst.csv",row.names=FALSE)
prim <- subset(out,specification=="clinical")
noon <- subset(out,specification=="date_noon");end <- subset(out,specification=="date_end")
print(prim[c("marker","class","adjusted_ref_days","adjusted_class_days","difference_days","ci_low","ci_high","q_BH_12")],digits=4)
cat("Max date sensitivity (noon; end)",max(abs(prim$difference_days-noon$difference_days)),max(abs(prim$difference_days-end$difference_days)),"\n")
cat("Range model standardizations",range(out[,c("adjusted_ref_days","adjusted_class_days")]),"\n")

