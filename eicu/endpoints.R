# Feasibility and timing for an authorized local extract. No patient-level export.
# Use after restore_eicu.py in the requested mode, not on a demo database.
mode <- commandArgs(TRUE)
if(length(mode)==0L)mode <- "archived"
stopifnot(length(mode)==1L,mode%in%c("archived","from_source","prefiltered"))
work <- Sys.getenv("HCC_REBUILD_WORK"); stopifnot(nzchar(work))
src <- file.path(work,"eicu_v2",mode)
pr <- file.path(src,"private")
output <- file.path(src,"outcomes")
dir.create(output,recursive=TRUE,showWarnings=FALSE)
readgz <- function(filename,chars=FALSE){
 f <- gzfile(filename,"rt")
 on.exit(close(f))
 read.csv(f,colClasses=if(chars)"character" else NA,stringsAsFactors=FALSE,
          na.strings=c("","NA","NaN","NULL"))
}
E <- readgz(file.path(pr,"eicu_strict_hcc_cohort.csv.gz"),TRUE)
W <- readgz(file.path(pr,"eicu_hcc_window_summaries.csv.gz"),TRUE)
L <- readgz(file.path(pr,"eicu_hcc_core_labs_0_72h.csv.gz"),TRUE)
W$median <- as.numeric(W$median)
E$offset <- as.numeric(E$unitdischargeoffset)
E$hosp_offset <- as.numeric(E$hospitaldischargeoffset)
E$uid <- E$patientunitstayid
stopifnot(!anyNA(E$uid),!anyNA(E$uniquepid),!anyDuplicated(E$uid),!anyDuplicated(E$patienthealthsystemstayid),
          !anyNA(E$offset),all(E$offset<=E$hosp_offset),!anyDuplicated(W[c("patientunitstayid","biomarker","window")]))
status <- tolower(trimws(E$hospitaldischargestatus))
known <- status %in% c("alive","expired")
death <- status %in% "expired"
stopifnot(all(as.integer(E$hospital_mortality)==as.integer(death)))
g <- split(seq_len(nrow(E)),E$uniquepid)
singles <- unlist(g[lengths(g)==1],use.names=FALSE)
multi <- unname(g[lengths(g)>1L])
stopifnot(prod(lengths(multi))<100000L)
cmb <- if(length(multi)) as.matrix(expand.grid(multi)) else matrix(integer(),nrow=1,ncol=0)
# All allowable one-stay-per-person subsets are selected before checking laboratory eligibility.
total <- function(x) sum(x[singles])+rowSums(matrix(as.numeric(x)[cmb],nrow=nrow(cmb)))
wl <- c("w0_24","w24_48","w48_72")
ww <- function(m,win=W) sapply(wl,function(w){
 keep <- win[win$window==w & win$biomarker==m,]
 keep$median[match(E$uid,keep$patientunitstayid)]
})
core <- c("bilirubin_total","inr","creatinine","sodium","wbc")
ratio <- function(x,y)ifelse(y>0,x/y,NA_real_)
counts <- choices <- list()
summarize <- function(h,type,use) {
 n <- sum(use); k <- sum(use & known); a <- sum(use & death)
 groups <- total(use); ks <- total(use & known); deaths <- total(use & death)
 missing <- groups-ks
 counts[[length(counts)+1L]] <<- data.frame(landmark=h,model=type,stays=n,patients=length(unique(E$uniquepid[use])),
  known=k,unknown=n-k,observed_deaths=a,observed_survivors=k-a,
  known_only_fraction=ratio(a,k),lower_event_fraction=ratio(a,n),upper_event_fraction=ratio(a+n-k,n),
  single_stay_known=sum((use&known)[singles]),single_stay_deaths=sum((use&death)[singles]))
 choices[[length(choices)+1L]] <<- data.frame(landmark=h,model=type,combinations=nrow(cmb),
  min_stays=min(groups),max_stays=max(groups),min_known=min(ks),max_known=max(ks),min_unknown=min(missing),
  max_unknown=max(missing),min_deaths=min(deaths),max_deaths=max(deaths),
  known_death_fraction_min=min(ratio(deaths,ks),na.rm=TRUE),known_death_fraction_max=max(ratio(deaths,ks),na.rm=TRUE),
  lower_bound=min(ratio(deaths,groups),na.rm=TRUE),upper_bound=max(ratio(deaths+missing,groups),na.rm=TRUE))
}
summarize(0,"source",rep(TRUE,nrow(E)))
can <- Reduce("&",lapply(core,function(m)is.finite(ww(m))))
# Repeat the window calculation with both discharge restrictions applied.
link <- match(L$patientunitstayid,E$uid)
stopifnot(!anyNA(link))
mins <- as.numeric(L$labresultoffset)
L$window <- wl[1L+as.integer(mins>=1440)+as.integer(mins>=2880)]
S <- L[mins>=0 & mins<=4320 & mins<=E$offset[link] & mins<=E$hosp_offset[link],]
clip <- aggregate(as.numeric(S$labresult),S[c("patientunitstayid","biomarker","window")],median)
names(clip)[4] <- "median"
okclip <- Reduce("&",lapply(core,function(m)is.finite(ww(m,clip))))
sets <- list()
for(i in 1:3){
 h <- i*24
 risk <- E$offset>h*60
 summarize(h,"in_ICU",risk)
 for(type in c("current",if(i>1)"history")){
   block <- if(type=="current") i else c(i-1,i)
   ok <- risk & rowSums(can[,block,drop=FALSE])==length(block)
   scheck <- risk & rowSums(okclip[,block,drop=FALSE])==length(block)
   stopifnot(identical(as.logical(ok),as.logical(scheck)))
   for(m in core)stopifnot(isTRUE(all.equal(ww(m)[ok,block,drop=FALSE],ww(m,clip)[ok,block,drop=FALSE])))
   summarize(h,type,ok)
   sets[[paste(h,type)]] <- ok
 }
}
summary <- do.call(rbind,counts)
one <- do.call(rbind,choices)
write.csv(summary,file.path(output,"status_counts.csv"),row.names=FALSE)
write.csv(one,file.path(output,"one_per_person.csv"),row.names=FALSE)
nms <- c("24 current","48 current","48 history","72 current","72 history")
repeats <- read.csv(file.path(src,"repeated_stays_and_outcomes.csv"))
fe <- read.csv(file.path(src,"feasibility.csv"))
keys <- paste(fe$hour,fe$model)
stopifnot(nrow(repeats)==1L,nrow(E)==repeats$stays,length(g)==repeats$unique_people,
          sum(death)==repeats$observed_deaths,sum(!known)==repeats$unknown_outcome,
          nrow(cmb)==repeats$one_per_person_choices,
          !anyDuplicated(keys),setequal(keys,nms),setequal(names(sets),nms))
idx <- match(keys,paste(summary$landmark,summary$model))
stopifnot(!anyNA(idx),all(summary$stays[idx]==fe$stays),all(summary$patients[idx]==fe$people),
          all(summary$known[idx]==fe$known_status_n),all(summary$unknown[idx]==fe$unknown_status),
          all(summary$observed_deaths[idx]==fe$observed_deaths),
          all(one$min_stays[idx]==fe$one_stay_per_person_min),all(one$max_stays[idx]==fe$one_stay_per_person_max))
if(Sys.getenv("HCC_AUDIT","0")=="1"){
 # Read only archived prediction rows as a reference. No archive RDS object is needed.
 zip <- Sys.getenv("HCC_ZIP");stopifnot(file.exists(zip))
 z <- unz(zip,"data/derived/eicu_exploratory_fixed_predictions.csv.gz","rb")
 bytes <- readBin(z,"raw",n=10^6);close(z)
 read_predictions <- function(b) {
   filename <- tempfile(fileext=".csv.gz")
   on.exit(unlink(filename))
   writeBin(b,filename)
   readgz(filename,TRUE)
 }
 p0 <- read_predictions(bytes)
 stopifnot(nrow(p0)==sum(vapply(sets[nms[1:3]],sum,0L)))
 mim <- Sys.getenv("HCC_MIMIC_TABLE","")
 if(!nzchar(mim))mim <- file.path(work,"lab","analytic_strict_hcc_dynamic_features.csv.gz")
 D <- readgz(mim)
 stamp <- function(x) as.numeric(as.POSIXct(x,format="%Y-%m-%d %H:%M:%S",tz="UTC"))/3600
 exit <- stamp(D$dischtime)-stamp(D$admittime)
 dt <- stamp(D$deathtime)-stamp(D$admittime)
 mm <- function(m)sapply(wl,function(w) D[[paste0(m,"_",w,if(m=="meld_na")"" else "_median")]])
 score <- function(bilirubin_total,inr,creatinine,sodium) {
  raw <- 3.78*log(pmax(1,bilirubin_total))+11.2*log(pmax(1,inr))+9.57*log(pmax(1,pmin(4,creatinine)))+6.43
  v <- pmin(40,pmax(6,raw)); gap <- 137-pmax(125,pmin(137,sodium))
  matrix(pmax(6,pmin(40,v+gap*(1.32-.033*v))),ncol=3)
 }
 train <- mm("meld_na");wl_train <- mm("wbc")
 stopifnot(isTRUE(all.equal(as.numeric(train),as.numeric(do.call(score,lapply(core[1:4],mm))),tolerance=1e-9)))
 test <- do.call(score,lapply(core[1:4],ww));wl_test <- ww("wbc")
 audit <- list()
 for(nm in nms[1:3]){
   h <- as.integer(substr(nm,1,2)); i <- h/24
   model <- if(grepl("history",nm)) "dynamic" else "current"
   features <- function(ml,wb){
     x <- data.frame(meld_na=ml[,i],wbc=wb[,i])
     if(model=="dynamic"){
       x$prev_ml <- ml[,i-1];x$prev_wbc <- wb[,i-1]
     }
     x
   }
   a <- features(train,wl_train);b <- features(test,wl_test)
   p <- p0[as.integer(p0$landmark_h)==h & p0$model==model,]
   j <- match(p$patientunitstayid,E$uid)
   stopifnot(!anyNA(j),!anyDuplicated(j),setequal(j,which(sets[[nm]])),all(as.integer(p$outcome)==death[j]))
   tr <- exit>h & (is.na(dt)|dt>h) & complete.cases(a)
   X <- scale(as.matrix(a[tr,]))
   T <- scale(as.matrix(b[j,]),center=attr(X,"scaled:center"),scale=attr(X,"scaled:scale"))
   for(endp in c("in_hospital_death","death_90d")){
     y <- D[[endp]][tr]
     f <- glm(y~.,data=data.frame(X),family=binomial())
     stopifnot(f$converged)
     pred <- predict(f,newdata=data.frame(T),type="response")
     gap <- abs(pred-as.numeric(p$pred))
     audit[[length(audit)+1L]] <- data.frame(landmark=h,model=model,endpoint=endp,
              training_n=sum(tr),training_events=sum(y),rows=nrow(p),
              missing_outcomes=sum(!known[j]),matched_below_1e_8=sum(gap<1e-8),max_abs_error=max(gap))
   }
 }
 x <- do.call(rbind,audit)
 write.csv(x,file.path(output,"model_origin.csv"),row.names=FALSE)
 hospital <- x[x$endpoint=="in_hospital_death",]
 alternative <- x[x$endpoint=="death_90d",]
 stopifnot(sum(hospital$rows)==nrow(p0),all(hospital$rows==alternative$rows),
           all(hospital$matched_below_1e_8==hospital$rows),
           all(alternative$matched_below_1e_8<hospital$matched_below_1e_8))
}
message("Outcome checks complete. No discrimination estimates reported for eICU.")

