if (!nzchar(Sys.getenv("HCC_REBUILD_WORK"))) stop("Set HCC_REBUILD_WORK to an external protected directory.")
# Reconstruction from locally derived measurements and independently fitted classes.
# Run with Rscript --vanilla run_survival.R from any working directory.
# Only aggregate statistics, Kaplan-Meier curve coordinates and plots are written.
suppressPackageStartupMessages(library(survival))
root <- Sys.getenv("HCC_REBUILD_WORK")
out <- file.path(root,"results","survival")
figures <- file.path(root,"figures")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
read_local <- function(name) {
  f <- gzfile(file.path(root,name),"rt")
  on.exit(close(f))
  read.csv(f,stringsAsFactors=FALSE,na.strings=c("","NA","NULL","NaN"))
}
dat <- read_local("lab/analytic_strict_hcc_dynamic_features.csv.gz")
ass <- read_local("lcmm/private/trajectory_class_assignments_accepted.csv.gz")
stopifnot(nrow(dat)==997L,!anyDuplicated(dat$subject_id),!anyDuplicated(dat$hadm_id),
          nrow(ass)==3509L,!anyDuplicated(ass[c("marker","hadm_id")]),
          all(ass$hadm_id %in% dat$hadm_id),all(dat$death_90d %in% 0:1))
clinical <- c("age","gender","cirrhosis","viral_hepatitis","alcohol_liver",
              "diabetes","chronic_kidney","metastatic_cancer")
markers <- c("meld_na","bilirubin_total","inr","creatinine","sodium","wbc","platelet")
labs <- sort(c(setdiff(markers,"meld_na"),"albumin","lactate"))
marker_name <- c(meld_na="MELD-Na",bilirubin_total="Total bilirubin",inr="INR",
                 creatinine="Creatinine",sodium="Sodium",wbc="White blood cells",platelet="Platelet count")
stamp <- function(x) as.numeric(as.POSIXct(x,tz="UTC"))
admit <- stamp(dat$admittime)
leave <- stamp(dat$dischtime)
death <- stamp(dat$deathtime)
death_day <- stamp(dat$dod)
time_from_admission <- (ifelse(is.na(death),death_day,death)-admit)/86400
dat$days <- ifelse(dat$death_90d==1,pmin(87,time_from_admission-3),87)
dat$inpatient <- leave>admit+72*3600 & (is.na(death)|death>admit+72*3600)
dat$age65 <- as.integer(dat$age>=65)
dat$female <- as.integer(dat$gender=="F")
stopifnot(!anyNA(admit),!anyNA(leave),all(is.na(death)==is.na(dat$deathtime)),
          !anyNA(dat$inpatient),all(ass$hadm_id %in% dat$hadm_id[dat$inpatient]),
          setequal(ass$marker,markers),
          all(complete.cases(dat[c("death_90d",clinical)])),all(dat$gender %in% c("M","F")),
          all(dat$days[dat$inpatient]>0),all(dat$days[dat$inpatient]<=87))
risk <- dat[dat$inpatient,]
data_by_marker <- function(m) {
  a <- ass[ass$marker==m,]
  d <- risk[match(a$hadm_id,risk$hadm_id),]
  stopifnot(!anyNA(d$hadm_id),identical(as.numeric(d$hadm_id),as.numeric(a$hadm_id)))
  d$trajectory_class <- factor(a$trajectory_class)
  d$ordinal <- as.numeric(as.character(d$trajectory_class))
  d
}


# Numeric binary fields are used for 0/1 subgroup coding; all models are additive
# except for the one interaction under consideration.
for (v in clinical[3:8]) {
  stopifnot(all(tolower(dat[[v]]) %in% c("0","1","false","true")))
  dat[[v]] <- as.integer(tolower(dat[[v]]) %in% c("true","1"))
}
risk <- dat[dat$inpatient,]
markers_fit <- setNames(lapply(markers,data_by_marker),markers)
windows <- c("w0_24","w24_48","w48_72")
window_count <- function(x,m) {
  cols <- paste0(m,"_",windows,if(m=="meld_na") "" else "_median")
  rowSums(!is.na(x[cols]))
}
stack_rows <- function(x) { y<-do.call(rbind,x);rownames(y)<-NULL;y }
fdr <- function(x) { x$p_fdr<-p.adjust(x$p,"BH");x }
append_rows <- function(lst,x) c(lst,list(x))
cox_out <- km_out <- ph_out <- rmst_out <- ipw_out <- risks <- weight_checks <- list()
for(m in markers) {
  d <- markers_fit[[m]]
  n <- nrow(d)
  events <- sum(d$death_90d)
  k <- nlevels(d$trajectory_class)
  term <- paste0("trajectory_class",2:k)
  cox_model <- coxph(reformulate(c("trajectory_class",clinical),"Surv(days,death_90d)"),
                     data=d,ties="efron",x=TRUE,y=TRUE)
  stopifnot(cox_model$n==n,cox_model$nevent==events,all(is.finite(coef(cox_model))))
  ct <- summary(cox_model)$coefficients[term,,drop=FALSE]
  b <- ct[,"coef"];se <- ct[,"se(coef)"]
  cox_out[[m]] <- data.frame(term=term,ct,marker=m,n=n,events=events,HR=exp(b),
                      CI_low=exp(b-1.96*se),CI_high=exp(b+1.96*se),p=ct[,"Pr(>|z|)"],
                      check.names=FALSE,row.names=NULL)
  z <- cox.zph(cox_model,transform="km",terms=TRUE,global=TRUE)$table
  ph_out[[m]] <- data.frame(term=rownames(z),chisq=z[,"chisq"],df=z[,"df"],p=z[,"p"],marker=m,row.names=NULL)
  sf <- survfit(Surv(days,death_90d)~trajectory_class,data=d,conf.type="log")
  km <- summary(sf)
  km_out[[m]] <- data.frame(marker=m,time=km$time,survival=km$surv,
                             lower=km$lower,upper=km$upper,trajectory_class=as.integer(km$strata))
  for (j in seq_len(k)) {
    sub <- d[d$ordinal==j,]
    t <- c(0,29,58,87)
    risks <- append_rows(risks,data.frame(marker=m,trajectory_class=j,time=t,
           at_risk=vapply(t,function(v)sum(sub$days>=v),integer(1))))
  }
  # No censoring before the administrative horizon. The unadjusted KM integral
  # equals the empirical mean of truncated follow-up. For its Greenwood variance,
  # the empirical second central moment uses n, not n-1, as its denominator.
  stopifnot(all(d$days[d$death_90d==0]==87))
  for (j in 2:k) {
    at <- d$ordinal %in% c(1,j)
    v0 <- d$days[d$ordinal==1L]
    v1 <- d$days[d$ordinal==j]
    diff <- mean(v1)-mean(v0)
    varmean <- function(x)mean((x-mean(x))^2)/length(x)
    sd_diff <- sqrt(varmean(v1)+varmean(v0))
    margin <- qnorm(.975)*sd_diff
    rmst_out <- append_rows(rmst_out,data.frame(marker=m,reference_class=1,comparison_class=j,
            n=sum(at),events=sum(d$death_90d[at]),landmark_h=72,tau_days=87,
            rmst_difference_days=diff,CI_low=diff-margin,CI_high=diff+margin,
            p=2*pnorm(-abs(diff/sd_diff))))
  }
  # Model the probability of inclusion among all patients who were alive and
  # still hospitalized at 72 h. The clinical predictors here precede class assignment.
  sel <- risk
  sel$included <- window_count(sel,m)>=2L
  stopifnot(setequal(sel$hadm_id[sel$included],d$hadm_id))
  pr <- glm(reformulate(clinical,"included"),data=sel,family=binomial())
  original <- fitted(pr)
  stopifnot(pr$converged,all(is.finite(original)))
  bounded <- pmax(.02,pmin(.98,original))
  ipw <- 1/bounded[match(d$hadm_id,sel$hadm_id)]
  d$unit_weights <- ipw/mean(ipw)
  f <- glm(reformulate(c("trajectory_class",clinical),"death_90d"),data=d,
          family=quasibinomial(),weights=unit_weights)
  X <- model.matrix(f)
  stopifnot(f$converged,nobs(f)==n,f$rank==ncol(X))
  # Independent patient clusters with unit finite-sample correction.
  inv <- solve(crossprod(X,X*as.numeric(f$weights)))
  score <- X*as.numeric(f$weights*residuals(f,type="working"))
  V <- inv %*% crossprod(score) %*% inv*n/(n-1L)
  b <- coef(f)[term]
  se <- sqrt(diag(V))[term]
  p <- 2*pt(-abs(b/se),df=f$df.residual)
  ipw_out[[m]] <- data.frame(term=term,Estimate=b,"Std. Error"=se,"t value"=b/se,
          "Pr(>|t|)"=p,marker=m,n=n,events=events,mean_weight=mean(ipw),
          max_weight=max(ipw),OR=exp(b),CI_low=exp(b-1.96*se),CI_high=exp(b+1.96*se),
          p=p,check.names=FALSE,row.names=NULL)
  weight_checks[[m]] <- data.frame(marker=m,risk_set=nrow(sel),included=n,events=events,
          minimum_unclipped_probability=min(original),maximum_unclipped_probability=max(original),
          below_002=sum(original<.02),above_098=sum(original>.98),included_above_098=sum(sel$included & original>.98),
          mean_weight=mean(ipw),maximum_weight=max(ipw),effective_n=sum(ipw)^2/sum(ipw^2))
}

# Historical informative-measurement analysis includes all 997 index admissions.
# Its variable "trajectory_eligible" is a measure of laboratory frequency only.
patterns <- frequency_models <- list()
levels_n <- c("none","one_window","two_windows","three_windows")
for(m in labs){
  z <- dat
  count <- z[[paste0(m,"_n_0_72")]]
  count[is.na(count)] <- 0
  nw <- window_count(z,m)
  stopifnot(all(count>=nw),all((count==0)==(nw==0)))
  for(w in unique(nw[order(z$hadm_id)])){
    use <- nw==w
    patterns <- append_rows(patterns,data.frame(measurement_pattern=levels_n[w+1],n=sum(use),
       death_90d_events=sum(z$death_90d[use]),death_90d_rate=mean(z$death_90d[use]),
       median_test_count=median(count[use]),marker=m))
  }
  z$tested_any <- as.integer(count>0)
  z$trajectory_eligible <- as.integer(nw>=2)
  z$log_tests_z <- as.numeric(scale(log1p(count)))
  for(label in c("tested_any","trajectory_eligible","log_tests_z")){
    mod <- glm(reformulate(c(label,clinical),"death_90d"),data=z,family=binomial())
    stopifnot(mod$converged,nobs(mod)==nrow(z))
    cr <- coef(summary(mod))[label,]
    b <- unname(cr[1]); se <- unname(cr[2])
    frequency_models <- append_rows(frequency_models,data.frame(marker=m,exposure=label,
      cohort_n=nobs(mod),exposed_n=if(label=="log_tests_z") nobs(mod) else sum(z[[label]]),
      OR=exp(b),CI_low=exp(b-1.96*se),CI_high=exp(b+1.96*se),p=unname(cr[4])))
  }
}
# Subgroup analyses with ordered class index and binary modifier.
label_list <- list(age65=c("Age <65","Age >=65"),female=c("Male","Female"),
  cirrhosis=c("No cirrhosis","Cirrhosis"),viral_hepatitis=c("No viral hepatitis","Viral hepatitis"),
  alcohol_liver=c("No alcohol liver disease","Alcohol liver disease"),diabetes=c("No diabetes","Diabetes"),
  chronic_kidney=c("No CKD","CKD"),metastatic_cancer=c("No metastatic cancer","Metastatic cancer"))
sub_markers <- c("bilirubin_total","inr","creatinine")
sub_effects <- interactions <- list()
for(m in sub_markers){
  d <- markers_fit[[m]]
  for(g in names(label_list)){
    cov <- setdiff(clinical,switch(g,age65="age",female="gender",g))
    iterm <- paste("ordinal",g,sep=":")
    im <- glm(reformulate(c("ordinal",g,cov,iterm),"death_90d"),data=d,family=binomial())
    stopifnot(im$converged,nobs(im)==nrow(d))
    p <- coef(summary(im))[iterm,4]
    interactions <- append_rows(interactions,data.frame(marker=m,subgroup=g,interaction_p=p,n=nobs(im),events=sum(d$death_90d)))
    for(l in 0:1){
      dd <- d[d[[g]]==l,]
      mod <- glm(reformulate(c("ordinal",cov),"death_90d"),data=dd,family=binomial())
      stopifnot(mod$converged,nobs(mod)==nrow(dd))
      cr <- coef(summary(mod))["ordinal",]
      b <- unname(cr[1]); se <- unname(cr[2])
      sub_effects <- append_rows(sub_effects,data.frame(marker=m,subgroup=g,level=l,level_label=label_list[[g]][l+1L],
         n=nobs(mod),events=sum(dd$death_90d),OR_per_class=exp(b),CI_low=exp(b-1.96*se),
         CI_high=exp(b+1.96*se),p=unname(cr[4]),interaction_p=p))
    }
  }
}
it <- stack_rows(interactions)
it$interaction_fdr <- p.adjust(it$interaction_p,"BH")
sub <- stack_rows(sub_effects)
sub$interaction_fdr <- it$interaction_fdr[match(paste(sub$marker,sub$subgroup),paste(it$marker,it$subgroup))]
sub <- sub[order(match(sub$marker,sort(sub_markers)),match(sub$subgroup,sort(names(label_list))),sub$level),]
km <- stack_rows(km_out)
at_risk <- stack_rows(risks)
deriv <- list(Table_05_trajectory_cox_models=fdr(stack_rows(cox_out)),
              Table_05_trajectory_km_curves=km,
              Table_05_trajectory_ph_tests=stack_rows(ph_out),
              Table_05_trajectory_rmst90=fdr(stack_rows(rmst_out)),
              Table_09_informative_measurement_associations=fdr(stack_rows(frequency_models)),
              Table_09_measurement_patterns=stack_rows(patterns),
              Table_09_trajectory_ipw_sensitivity=fdr(stack_rows(ipw_out)),
              Table_12_trajectory_interaction_tests=it,
              Table_12_trajectory_subgroup_effects=sub)
write_summary <- function(x,nm)write.csv(x,file.path(out,paste0(nm,".csv")),row.names=FALSE,na="")
for(nm in names(deriv))write_summary(deriv[[nm]],nm)
write_summary(at_risk,"KM_numbers_at_risk")
write_summary(stack_rows(weight_checks),"IPW_overlap")
message("Tables 05, 09 and 12 computed independently.")


# A compact overview of seven separate landmark risk sets and the number at risk.
palette4 <- c("#12688E","#BB5423","#137661","#74438C")
ink <- "#132F42"
tone <- "#40586A"
grid <- "#DCE5E9"
canvas <- function(width,height,nm,render) {
  for(ext in c("pdf","png")) {
    path <- file.path(figures,paste0(nm,".",ext))
    if(ext=="png") {
      png(path,width=width,height=height,units="in",res=300,pointsize=10,bg="white",
          type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
    } else {
      if(capabilities("cairo")) cairo_pdf(path,width=width,height=height,pointsize=10,family="sans",bg="white")
      else pdf(path,width=width,height=height,pointsize=10,family="Helvetica",useDingbats=FALSE)
    }
    tryCatch({
      par(mar=c(0,0,0,0),xaxs="i",yaxs="i",family="sans",lend="butt",fg=ink,col=ink)
      plot.new()
      plot.window(xlim=c(0,72*width),ylim=c(72*height,0))
      render()
    }, finally=dev.off())
  }
}
txt <- function(x,y,label,size=9,color=ink,bold=FALSE,align=0) {
  text(x,y,label,cex=size/10,col=color,font=if(bold) 2 else 1,adj=c(align,.5))
}
draw_km <- function(){
  line_types <- c("solid","62","32","7232")
  order_m <- c("bilirubin_total","creatinine","inr","meld_na","platelet","sodium","wbc")
  for(i in seq_along(order_m)) {
    m <- order_m[i];x <- 12+((i-1)%%2)*346;y <- 9+((i-1)%/%2)*198
    d <- km[km$marker==m,]
    raw <- markers_fit[[m]]
    k <- nlevels(raw$trajectory_class)
    txt(x,y+6,LETTERS[i],12,ink,TRUE)
    txt(x+17,y+6,marker_name[[m]],11,ink,TRUE)
    txt(x+323,y+6,paste0("n = ",nrow(raw)),9,tone,FALSE,1)
    left <- x+42;right <- x+309;top <- y+20;bot <- y+112
    X <- function(v) left+(right-left)*v/87
    Y <- function(z) bot-(bot-top)*z
    ticks <- seq(0,1,.25)
    segments(left,Y(ticks),right,Y(ticks),col=grid,lwd=.8)
    txt(left-6,Y(ticks),paste0(100*ticks,"%"),8.3,tone,FALSE,1)
    segments(left,top,left,bot,col=tone,lwd=.8)
    segments(left,bot,right,bot,col=tone,lwd=.8)
    cuts <- c(0,29,58,87)
    segments(X(cuts),bot,X(cuts),bot+3,lwd=.8,col=tone)
    txt(X(cuts),bot+10,cuts,8.4,tone,FALSE,.5)
    txt(x,y+134,"At risk",8.0,tone,TRUE)
    segments(left-2,y+134,right+7,y+134,lwd=.7,col=grid)
    for(j in seq_len(k)) {
      g <- d[d$trajectory_class==j,]
      denom <- sum(raw$ordinal==j)
      sx <- c(0,g$time)
      sy <- c(1,g$survival)
      if(any(raw$ordinal==j & raw$days==87)) {
        sx <- c(sx,87)
        sy <- c(sy,tail(sy,1))
      }
      lines(X(sx),Y(sy),type="s",col=palette4[j],lty=line_types[j],lwd=1.8)
      n <- at_risk$at_risk[at_risk$marker==m & at_risk$trajectory_class==j]
      stopifnot(length(n)==4L,n[1]==denom)
      yy <- y+134+11*j
      segments(x+1,yy,x+18,yy,col=palette4[j],lwd=1.9,lty=line_types[j])
      txt(x+24,yy,j,8.3,palette4[j],TRUE)
      txt(X(cuts),yy,n,8.3,ink,FALSE,.5)
    }
  }
  x <- 363;y <- 612
  txt(x,y,"Survival after hour 72",12.8,ink,TRUE)
  txt(x,y+20,"Time is in days since the landmark.",10,tone)
  txt(x,y+35,"Day 87 corresponds to day 90 from admission.",10,tone)
  txt(x,y+59,"Trajectory classes",10.5,ink,TRUE)
  for (j in seq_len(4)){
    xx <- x+((j-1)%%2)*141; yy <- y+78+floor((j-1)/2)*17
    segments(xx,yy,xx+29,yy,col=palette4[j],lwd=2.1,lty=line_types[j])
    txt(xx+36,yy,paste("Class",j),9.6,ink)
  }
  txt(x,y+117,"Class 1 has the lowest mean marker level.",9.8,tone)
  txt(x,y+132,"Counts below each panel are numbers at risk.",9.8,tone)
  txt(x,y+147,"Samples overlap across markers.",9.8,tone)
  txt(x,y+162,"Curves are unadjusted Kaplan-Meier estimates.",9.8,tone)
}
canvas(9.6,11,"Figure_3_KM",draw_km)

draw_subgroup <- function(){
  # Three parallel forest panels; rows report the class trend within each stratum.
  order_m <- c("bilirubin_total","creatinine","inr")
  panels <- c(125,370,615)
  labels <- c(age65="Age",female="Sex",cirrhosis="Cirrhosis",viral_hepatitis="Viral hepatitis",
              alcohol_liver="Alcohol-related liver disease",diabetes="Diabetes",
              chronic_kidney="Chronic kidney disease",metastatic_cancer="Metastatic cancer")
  heading <- 14
  txt(10,heading,"Subgroup",11.5,ink,TRUE)
  start_y <- 53;spacing <- 57
  for(i in seq_along(labels)){
    label <- names(labels)[i]
    y <- start_y+(i-1)*spacing
    rect(6,y-7,854,y+7,col=if(label=="diabetes")"#E6F1F0" else "#F0F5F7",border=NA)
    txt(10,y,labels[[label]],9.7,ink,TRUE)
    levs <- switch(label, age65=c("<65 years",">=65 years"),female=c("Male","Female"),c("No","Yes"))
    txt(19,y+c(19,36),levs,9.9,tone)
  }
  for (p in 1:3){
    m <- order_m[p]
    x <- panels[p]
    left <- x+43;right <- x+131
    X <- function(v) left+(right-left)*(log10(v)+1)/(log10(200)+1)
    stopifnot(min(sub$CI_low)>=.1,max(sub$CI_high)<=200)
    txt(x+120,heading,marker_name[[m]],11.5,ink,TRUE,.5)
    txt(x+18,33,"d / N",8.8,tone,TRUE,.5)
    txt((left+right)/2,33,"Odds ratio",8.8,tone,TRUE,.5)
    txt(x+191,33,"OR (95% CI)",8.8,tone,TRUE,.5)
    for(i in seq_along(labels)){
      label <- names(labels)[i];y <- start_y+(i-1)*spacing
      z <- sub[sub$marker==m & sub$subgroup==label,]
      stopifnot(nrow(z)==2L,identical(z$level,0:1))
      q <- z$interaction_fdr[1]
      txt(x+191,y,sprintf("Interaction q = %.3f",q),8.7,if(q<.05) "#00625A" else tone,q<.05,.5)
      segments(X(1),y+7,X(1),y+spacing-7,col="#8397A3",lwd=.8,lty="33")
      yy <- y+c(19,36)
      txt(x+18,yy,paste0(z$events,"/",z$n),9.0,tone,FALSE,.5)
      segments(X(z$CI_low),yy,X(z$CI_high),yy,col=palette4[p],lwd=1.3)
      for(b in c("CI_low","CI_high"))segments(X(z[[b]]),yy-2.1,X(z[[b]]),yy+2.1,col=palette4[p],lwd=.9)
      points(X(z$OR_per_class),yy,pch=c(16,15,17)[p],cex=.86,col=palette4[p])
      vals <- sprintf("%.2f (%.2f-%.2f)",z$OR_per_class,z$CI_low,z$CI_high)
      txt(x+191,yy,vals,9.3,ink,FALSE,.5)
    }
    by <- start_y+8*spacing-6
    segments(left,by,right,by,col=tone,lwd=.8)
    ticks <- c(.1,1,10,100)
    segments(X(ticks),by,X(ticks),by+3,col=tone,lwd=.8)
    txt(X(ticks),by+10,c("0.1","1","10","100"),8.5,tone,FALSE,.5)
    if(p>1)segments(x-3,4,x-3,by+18,col=grid,lwd=.75)
  }
  txt(10,533,"Odds ratios per one-class increase in mean marker level. Horizontal lines show pointwise 95% confidence intervals on a logarithmic scale.",9.7,tone)
  txt(10,549,"d / N gives day-90 deaths and patients. Interaction q values use Benjamini-Hochberg adjustment across 24 tests.",9.7,tone)
}
canvas(12,7.8,"Figure_S4_subgroups",draw_subgroup)


# Only the following optional verification actually opens the archive.
if (identical(Sys.getenv("HCC_AUDIT","0"),"1")) {
  zpath <- Sys.getenv("HCC_ZIP")
  stopifnot(file.exists(zpath))
  ref_table <- function(nm) {
    f <- unz(zpath,paste0("data/tables/",nm,".csv"),open="rb")
    on.exit(close(f))
    buf <- readBin(f,"raw",n=2^23)
    stopifnot(length(buf)>0,length(buf)<2^23)
    read.csv(text=gsub("\r","",rawToChar(buf),fixed=TRUE),
             na.strings=c("","NA","NaN","NULL"),stringsAsFactors=FALSE,check.names=FALSE)
  }
  compare <- function(nm) {
    orig <- ref_table(nm)
    actual <- read.csv(file.path(out,paste0(nm,".csv")),stringsAsFactors=FALSE,
                       check.names=FALSE,na.strings=c("","NA","NaN","NULL"))
    stopifnot(identical(dim(actual),dim(orig)),identical(names(actual),names(orig)))
    stack_rows(lapply(names(orig),function(field){
      a <- actual[[field]]; b <- orig[[field]]
      ok <- !is.na(a)&!is.na(b)
      missing_diff <- sum(is.na(a)!=is.na(b))
      continuous <- is.numeric(b)&&is.numeric(a)&&!is.integer(b)
      delta <- if(continuous) abs(a[ok]-b[ok]) else as.numeric(a[ok]!=b[ok])
      tol <- if(continuous)1e-8 else 0
      data.frame(table=nm,field=field,rows=length(a),compared=sum(ok),
                 missingness_errors=missing_diff,disagreements=sum(delta>tol),
                 absolute_tolerance=tol,max_abs_error=if(length(delta))max(delta) else 0)
    }))
  }
  cmp <- stack_rows(lapply(names(deriv),compare))
  report <- stack_rows(lapply(names(deriv),function(nm){
    x <- cmp[cmp$table==nm,]
    data.frame(table=nm,rows=x$rows[1],columns=nrow(x),cells=sum(x$rows),
      missingness_errors=sum(x$missingness_errors),disagreements=sum(x$disagreements),
      max_abs_error=max(x$max_abs_error))
  }))
  write_summary(cmp,"survival_field_audit")
  write_summary(report,"survival_table_audit")
  stopifnot(all(report$missingness_errors+report$disagreements==0))
  message("Optional comparison passed for ",nrow(report)," tables, ",sum(report$cells)," cells.")
}
