# eICU exploratory transfer, from independently generated MIMIC and eICU inputs.
# Descriptive feasibility and endpoint audit only. No eICU outcome enters training.
# Run with Rscript --vanilla eicu_transfer.R after extracting the complete source files.
work <- normalizePath(Sys.getenv("HCC_REBUILD_WORK"), mustWork=TRUE)
private <- file.path(work,"eicu_v2","from_source","private")
out <- file.path(work,"results","eicu")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(private))
read_gz <- function(folder,name,as_text=FALSE){
  z <- gzfile(file.path(folder,paste0(name,".csv.gz")),"rt")
  on.exit(close(z))
  read.csv(z,stringsAsFactors=FALSE,na.strings=c("", "NA", "NULL", "NaN"),
           colClasses=if(as_text)"character" else NA)
}
D <- read_gz(file.path(work,"lab"),"analytic_strict_hcc_dynamic_features")
E <- read_gz(private,"eicu_strict_hcc_cohort",TRUE)
W <- read_gz(private,"eicu_hcc_window_summaries",TRUE)
W$median <- as.numeric(W$median)
flow <- read.csv(file.path(dirname(private),"run_status.csv"))
fe <- read.csv(file.path(dirname(private),"feasibility.csv"))
stopifnot(nrow(D)>0L,!anyNA(D$subject_id),!anyDuplicated(D$subject_id),
          nrow(flow)==1L,nrow(E)==flow$selected_hospital_stays,!anyDuplicated(E$patientunitstayid),
          !anyDuplicated(E$patienthealthsystemstayid),length(unique(E$uniquepid))==flow$unique_patients,
          !anyDuplicated(W[c("patientunitstayid","biomarker","window")]),nrow(W)==flow$window_records,
          sum(as.numeric(W$count))==flow$lab_records,all(W$patientunitstayid %in% E$patientunitstayid))
anchors <- c("w0_24","w24_48","w48_72")
marker <- function(name)sapply(anchors,function(w){
    s <- W[W$biomarker==name & W$window==w,]
    s$median[match(E$patientunitstayid,s$patientunitstayid)]
})
M <- function(name)sapply(anchors,function(w)
    D[[paste0(name,"_",w,if(name=="meld_na")"" else "_median")]])
score <- function(get_m){
 b <- get_m("bilirubin_total"); i <- get_m("inr"); c <- get_m("creatinine"); s <- get_m("sodium")
 raw <- 3.78*log(pmax(1,b))+11.2*log(pmax(1,i))+9.57*log(pmax(1,pmin(c,4)))+6.43
 meld <- pmin(40,pmax(6,raw))
 gap <- 137-pmax(125,pmin(s,137))
 matrix(pmax(6,pmin(40,meld+1.32*gap-.033*meld*gap)),ncol=3)
}
time_h <- function(x)as.numeric(as.POSIXct(x,format="%Y-%m-%d %H:%M:%S",tz="UTC"))/3600
elapsed <- time_h(D$dischtime)-time_h(D$admittime)
death_time <- time_h(D$deathtime)-time_h(D$admittime)
m0 <- M("meld_na");w0 <- M("wbc")
m1 <- score(marker);w1 <- marker("wbc")
stopifnot(isTRUE(all.equal(as.numeric(score(M)),as.numeric(m0),tolerance=1e-9)))
status <- tolower(trimws(E$hospitaldischargestatus))
observed <- status %in% c("alive","expired")
mort <- ifelse(observed,as.integer(status=="expired"),NA_integer_)
# Preserve unknown status in all reconstructed records. The historical zero coding
# is considered only to explain discrepancies during the optional post-fit comparison.
stopifnot(all(is.na(mort)==!observed),
          all(mort[observed]==as.integer(E$hospital_mortality[observed])))
pred <- coefficients <- info <- list()
for(spec in c("24_current","48_current","48_dynamic")){
 h <- as.integer(substr(spec,1,2)); w <- h/24L; model <- substring(spec,4)
 variables <- function(s,b){
   v <- data.frame(current_meld_na=s[,w],current_wbc=b[,w])
   if(model=="dynamic"){
    v$previous_meld_na <- s[,w-1]
    v$previous_wbc <- b[,w-1]
   }
   v
 }
 a <- variables(m0,w0); b <- variables(m1,w1)
 tr <- elapsed>h & (is.na(death_time)|death_time>h) & complete.cases(a)
 te <- as.numeric(E$unitdischargeoffset)>60*h & complete.cases(b)
 train <- scale(as.matrix(a[tr,,drop=FALSE]))
 center <- attr(train,"scaled:center");sd0 <- attr(train,"scaled:scale")
 test <- scale(as.matrix(b[te,,drop=FALSE]),center=center,scale=sd0)
 # The current-only model at 48 h requires only the current laboratory window.
 # The development sample is therefore different from the paired day-90 comparison.
 y <- D$in_hospital_death[tr]
 fit <- glm(outcome~.,family=binomial(),data=data.frame(outcome=y,train))
 stopifnot(fit$converged,fit$rank==ncol(train)+1,all(is.finite(fit$coefficients)),
           nobs(fit)==sum(tr),all(y %in% 0:1),sum(fit$y)==sum(y))
 probs <- predict(fit,newdata=as.data.frame(test),type="response")
 stopifnot(max(abs(probs-plogis(drop(cbind(1,test)%*%coef(fit)))))<1e-10)
 saveRDS(list(model=fit,center=center,sd=sd0,endpoint="in_hospital_death",landmark=h),
      file.path(private,paste0("transfer_model_",spec,"_PRIVATE.rds")))
 pred[[spec]] <- data.frame(patientunitstayid=E$patientunitstayid[te],outcome=mort[te],
                    pred=as.numeric(probs),landmark_h=h,model=model,outcome_known=observed[te])
 coefficients[[spec]] <- data.frame(landmark_h=h,model=model,term=names(coef(fit)),
       estimate=unname(coef(fit)),training_mean=c(NA,center),training_sd=c(NA,sd0))
 info[[spec]] <- data.frame(landmark_h=h,model=model,training_n=sum(tr),
      training_hospital_deaths=sum(y),stays=sum(te),patients=length(unique(E$uniquepid[te])),
      outcomes_known=sum(observed[te]),outcomes_unknown=sum(!observed[te]),
      deaths_observed=sum(mort[te],na.rm=TRUE))
}
p <- do.call(rbind,pred)
counts <- do.call(rbind,info)
idx <- match(paste(counts$landmark_h,ifelse(counts$model=="dynamic","history",counts$model)),
             paste(fe$hour,fe$model))
stopifnot(!anyNA(idx),!anyDuplicated(idx),nrow(p)==sum(counts$stays),
          !anyDuplicated(p[c("patientunitstayid","landmark_h","model")]),
          all(counts$stays==fe$stays[idx]),all(counts$patients==fe$people[idx]),
          all(counts$outcomes_known==fe$known_status_n[idx]),all(counts$outcomes_unknown==fe$unknown_status[idx]),
          all(counts$deaths_observed==fe$observed_deaths[idx]),
          all(is.finite(p$pred) & p$pred>=0 & p$pred<=1))
write_preds <- function(){
 z <- gzfile(file.path(private,"eicu_exploratory_fixed_predictions.csv.gz"),"wt")
 on.exit(close(z))
 write.csv(p,z,row.names=FALSE,na="")
}
write_preds()
write.csv(counts,file.path(out,"transfer_counts.csv"),row.names=FALSE)
write.csv(do.call(rbind,coefficients),file.path(out,"transfer_coefficients.csv"),row.names=FALSE,na="")
if(Sys.getenv("HCC_AUDIT","0")=="1"){
 # Reading the archived probabilities is optional and occurs only after new predictions
 # have been generated. No archived coefficients or records enter estimation.
 read_check <- function(){
   z <- unz(Sys.getenv("HCC_ZIP"),"data/derived/eicu_exploratory_fixed_predictions.csv.gz","rb")
   bb <- readBin(z,"raw",n=1e6);close(z)
   stopifnot(length(bb)>0,length(bb)<1e6)
   f <- tempfile("transfer_check",tmpdir=private,fileext=".csv.gz")
   on.exit(unlink(f))
   writeBin(bb,f)
   read_gz(dirname(f),sub("[.]csv[.]gz$","",basename(f)),TRUE)
 }
 ref <- read_check()
 key <- function(x)paste(x$patientunitstayid,x$landmark_h,x$model,sep="/")
 stopifnot(!anyDuplicated(key(ref)),setequal(key(ref),key(p)))
 ref <- ref[match(key(p),key(ref)),]
 err <- abs(p$pred-as.numeric(ref$pred))
 cmp <- data.frame(landmark_h=p$landmark_h,model=p$model,error=err,
                   mismatch_on_observed=p$outcome!=as.integer(ref$outcome),
                   archived_zero_but_missing=!p$outcome_known & as.integer(ref$outcome)==0)
 rates <- do.call(rbind,lapply(split(cmp,list(cmp$landmark_h,cmp$model),drop=TRUE),function(z)
    data.frame(landmark_h=z$landmark_h[1],model=z$model[1],pairs=nrow(z),
          predictions_abs_error_lt_1e_8=sum(z$error<1e-8),max_abs_error=max(z$error),
          mismatch_on_observed=sum(z$mismatch_on_observed,na.rm=TRUE),
          archived_zero_but_missing=sum(z$archived_zero_but_missing))))
 write.csv(rates,file.path(out,"transfer_archive_agreement.csv"),row.names=FALSE)
 stopifnot(all(err<1e-8),all(as.integer(ref$outcome) %in% 0:1),
           sum(rates$mismatch_on_observed)==0L,sum(rates$archived_zero_but_missing)==sum(!p$outcome_known))
}
message("Hospital mortality transfer complete. See the restricted summaries for outcome availability.")

