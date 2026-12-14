here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("revision")
dir.create("flow",showWarnings=FALSE)
D <- read_data("analytic_strict_hcc_dynamic_features")
A <- read_data("trajectory_class_assignments_accepted")
y <- D$death_90d
stopifnot(nrow(D)==cohort_audit()$index_admissions,sum(y)==cohort_audit()$death_90d,!anyDuplicated(D$subject_id),
          !anyDuplicated(D$hadm_id),all(A$hadm_id %in% D$hadm_id),!anyDuplicated(A[c("hadm_id","marker")]))
stamp <- function(x) as.numeric(as.POSIXct(x,format="%Y-%m-%d %H:%M:%S",tz="UTC"))/3600
a <- stamp(D$admittime)
tdeath <- stamp(D$deathtime)-a
exit <- stamp(D$dischtime)-a
d0 <- stamp(paste(D$dod,"00:00:00"))-a
stopifnot(!anyNA(exit),all(!is.na(tdeath)==(D$in_hospital_death==1)),all(!is.na(d0[y==1])))
windows <- c("w0_24","w24_48","w48_72")
markers <- c("meld_na","bilirubin_total","inr","creatinine","sodium","wbc","platelet")
labs <- setNames(lapply(markers,function(m) sapply(windows,function(w)
 D[[paste0(m,"_",w,if(m=="meld_na")"" else "_median")]])),markers)
observed <- lapply(labs,function(x)!is.na(x))
stopifnot(all(observed$meld_na == Reduce("&",observed[2:5])))
current <- observed$meld_na & observed$wbc
base <- data.frame(age=D$age,female=as.integer(D$gender=="F"),D[c("cirrhosis","viral_hepatitis",
 "alcohol_liver","diabetes","chronic_kidney","metastatic_cancer")])
stopifnot(!anyNA(base))
for(k in 3:8) {
 stopifnot(all(base[[k]] %in% c("True","False")))
 base[[k]] <- as.integer(base[[k]]=="True")
}
for(m in markers) base[[paste0(m,"_0_24h")]] <- labs[[m]][,1]
base$death_90d <- y
bin <- c(names(base)[2:8],"death_90d")
# Continuous SMD uses average of group variances. Binary SMD uses p(1-p).
# Death is a descriptive outcome, not a baseline covariate. Denominators vary by field.
pair_table <- function(label,comparison,x,z) {
 stopifnot(!any(x&z),any(x),any(z),!anyNA(x),!anyNA(z))
 do.call(rbind,lapply(names(base),function(v){
   binary <- v %in% bin
   stat <- function(keep) {
     w <- na.omit(base[[v]][keep])
     n <- length(w)
     if(!n) return(list(n=0,mu=NA_real_,vv=NA_real_,text=NA_character_))
     mu <- mean(w)
     list(n=n,mu=mu,vv=if(binary)mu*(1-mu) else var(w),
        text=if(binary)sprintf("%d/%d (%.1f%%)",sum(w),n,100*mu) else
           do.call(sprintf,c(list("%.2f [%.2f, %.2f]"),as.list(unname(quantile(w,c(.5,.25,.75)))))))
   }
   u <- stat(x); b <- stat(z)
   den <- sqrt((u$vv+b$vv)/2)
   smd <- if(is.finite(den)&&den>0)(u$mu-b$mu)/den else NA_real_
   data.frame(analysis=label,comparison=comparison,variable=v,format=if(binary)"n/N (%)" else "median [Q1, Q3]",
              index_n=sum(x),index_observed=u$n,index_summary=u$text,reference_n=sum(z),
              reference_observed=b$n,reference_summary=b$text,SMD=round(smd,4),abs_SMD=round(abs(smd),4))
 }))
}
tab <- list()
add <- function(file,row) tab[[file]] <<- rbind(tab[[file]],row)
pct <- function(n,total) if(total>0)round(100*n/total,3) else NA_real_
count <- function(ix) data.frame(n=sum(ix),death_90d=sum(y[ix]),death_90d_pct=pct(sum(y[ix]),sum(ix)))
compare <- function(label,ix,risk,alive) {
 for(k in c("all_excluded","survivors_excluded","inpatient_lab_excluded")) {
   oth <- switch(k, all_excluded=!ix,survivors_excluded=alive & !ix,inpatient_lab_excluded=risk & !ix)
   add("baseline_smd",pair_table(label,k,ix,oth))
 }
}
flow <- function(label,parts) {
 stopifnot(all(Reduce("+",parts)==1))
 rem <- rep(TRUE,nrow(D))
 for(k in seq_along(parts)){
  g <- parts[[k]]; last <- k==length(parts)
  if(!last) rem <- rem & !g
  add("exclusion_flow",data.frame(analysis=label,step=k,category=names(parts)[k],
     status=if(last)"included" else "excluded",count(g),retained_n=sum(rem),retained_deaths=sum(y[rem])))
 }
}
# Use actual death timestamps when available. Only date-only post-discharge deaths
# can be ambiguous. Split these instead of treating midnight as a known death time.
for(i in 1:3) {
 h <- 24*i; j <- max(1,i-1); lab <- paste0("prediction_",h,"h")
 dead <- !is.na(tdeath)&tdeath<=h
 post <- is.na(tdeath)&!is.na(d0)
 certain <- post & d0+24<=h
 unsure <- post & d0<=h & d0+24>h
 out <- exit<=h & !dead & !certain & !unsure
 risk <- exit>h & !dead
 alive <- risk | out
 stopifnot(all(exit[certain|unsure]<=h),all(y[dead|certain|unsure]==1))
 stages <- list(inpatient_death_timestamp=dead,postdischarge_death_by_landmark=certain,
                postdischarge_death_time_ambiguous=unsure,discharged_alive_at_landmark=out)
 ix <- risk & current[,i] & current[,j]
 included <- list()
 for(scn in c("ambiguous_as_early","ambiguous_as_late")){
  u <- if(scn=="ambiguous_as_late") unsure else rep(FALSE,length(y))
  g <- list(deaths_by_landmark=dead|certain|(unsure&!u),
            discharged_alive_at_landmark=out|u,all_landmark_survivors=alive|u,
            inpatient_survivors=risk,inpatient_current_complete=risk & current[,i],
            inpatient_model_complete=ix,expanded_lab_complete=(alive|u)&current[,i]&current[,j])
  for(k in names(g))add("discharge_sensitivity",data.frame(landmark_h=h,scenario=scn,group=k,count(g[[k]])))
 }
 add("baseline_smd",pair_table(lab,"still_inpatient_vs_discharged_alive",risk,out))
 missing <- list()
 for(w in unique(c(i,j))){
  window_group <- if(w==i)"current" else "previous"
  at <- if(w==i)risk else risk & current[,i]
  for(k in c("MELDNa_only","WBC_only","both")){
    mm <- !observed$meld_na[,w]; mw <- !observed$wbc[,w]
    missing[[paste0(window_group,"_missing_",k)]] <- at &
       switch(k,MELDNa_only=mm & !mw,WBC_only=!mm & mw,both=mm & mw)
  }
  for(m in markers) add("component_coverage",data.frame(analysis=lab,window=windows[w],marker=m,
        denominator=sum(risk),observed=sum(risk & observed[[m]][,w]),missing=sum(risk & !observed[[m]][,w])))
 }
 flow(lab,c(stages,missing,list(complete_case=ix)))
 compare(lab,ix,risk,alive)
 if(i==2){
  mi <- read_mi()$data
  stopifnot(nrow(mi)==sum(risk),all(mi$outcome==y[risk]),
            isTRUE(all.equal(mi$current_meld_na,labs$meld_na[risk,i])),
            isTRUE(all.equal(mi$previous_meld_na,labs$meld_na[risk,j])))
 }
 add("landmark_counts",data.frame(landmark_h=h,admissions=length(y),inpatient_death=sum(dead),
     postdischarge_known_death=sum(certain),postdischarge_ambiguous=sum(unsure),
     discharged_alive=sum(out),inpatient_alive=sum(risk),inpatient_events=sum(y[risk]),
     missing_current=sum(risk&!current[,i]),current_complete=sum(risk&current[,i]),
     missing_previous=sum(risk&current[,i]&!current[,j]),count(ix)))
}
# risk, alive and stages are the 72-hour sets from the last iteration.
for(m in markers) {
 lab <- paste0("trajectory_",m)
 nw <- rowSums(observed[[m]])
 ix <- risk & nw>=2
 stopifnot(all(ix==(D$hadm_id %in% A$hadm_id[A$marker==m])))
 flow(lab,c(stages,list(no_window=risk&nw==0,one_window=risk&nw==1,at_least_two=ix)))
 compare(lab,ix,risk,alive)
 for(w in 1:3) add("component_coverage",data.frame(analysis=lab,window=windows[w],marker=m,
    denominator=sum(risk),observed=sum(risk&observed[[m]][,w]),missing=sum(risk&!observed[[m]][,w])))
 add("trajectory_counts",data.frame(marker=m,inpatient_n=sum(risk),none=sum(risk&nw==0),
    one=sum(risk&nw==1),two=sum(risk&nw==2),three=sum(risk&nw==3),count(ix),
    baseline_available=sum(ix&observed[[m]][,1]),baseline_available_events=sum(y[ix&observed[[m]][,1]])))
}
for(w in 1:3) {
 pat <- apply(!sapply(observed[2:5],function(x)x[,w]),1,function(v)
    if(!any(v)) "all_present" else paste(names(v)[v],collapse="+"))
 for(p in sort(unique(pat[risk]))) add("meld_component_patterns",data.frame(
     cohort="72h inpatient survivors",window=windows[w],missing_components=p,count(risk&pat==p)))
}
for(f in names(tab)) write.csv(tab[[f]],paste0("flow/",f,".csv"),row.names=FALSE,na="")
message("Landmark and laboratory eligibility tables written to the protected work directory.")

