# Descriptive trajectories computed from independent class membership.
# Observed class-specific summaries are not estimated latent mean curves.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("revision")
dir.create("traj",showWarnings=FALSE)
D <- read_data("analytic_strict_hcc_dynamic_features")
A <- read_data("trajectory_class_assignments_accepted")
markers <- c("meld_na","bilirubin_total","inr","creatinine","sodium","wbc","platelet")
windows <- c("w0_24","w24_48","w48_72")
labels <- c("0-24 h","24-48 h","48-72 h")
stopifnot(nrow(D)==997L,!anyDuplicated(D$subject_id),!anyDuplicated(D$hadm_id),
          nrow(A)==3509L,!anyDuplicated(A[c("marker","hadm_id")]),
          all(A$hadm_id %in% D$hadm_id),all(A$assigned_probability>=0&A$assigned_probability<=1),
          all(D$death_90d %in% 0:1),setequal(markers,A$marker))
stamp <- function(x) as.numeric(as.POSIXct(x,format="%Y-%m-%d %H:%M:%S",tz="UTC"))
entry <- stamp(D$admittime)
leave <- (stamp(D$dischtime)-entry)/3600
exact <- (stamp(D$deathtime)-entry)/3600
lower <- (stamp(paste(D$dod,"00:00:00"))-entry)/3600
# A death date only implies a 24 h interval. The archived early count uses
# midnight of the calendar date. This is not an observed hour of death.
early <- !is.na(exact)&exact<=24
early_day <- is.na(exact)&!is.na(lower)&lower<=24
ambiguous <- early_day & lower+24>24
D$early <- early|early_day
risk <- leave>72 & (is.na(exact)|exact>72)
# Reconcile timing without encoding the number of deaths at a particular time.
stopifnot(!anyNA(D$early), !anyNA(risk), !any(early & early_day),
          all(ambiguous <= early_day), !any(D$early & risk),
          all(D$death_90d[D$early]==1), all(leave[early_day]<=24),
          sum(D$early)==sum(early)+sum(early_day & !ambiguous)+sum(ambiguous))
previous <- read.csv(file.path(work,"audit","cohort","landmark_counts.csv"))
hour24 <- subset(previous,cohort=="strict" & landmark_h==24)
hour72 <- subset(previous,cohort=="strict" & landmark_h==72)
stopifnot(nrow(hour24)==1L,nrow(hour72)==1L,
          sum(early)==hour24$inpatient_death,
          sum(early_day & !ambiguous)==hour24$postdischarge_known_death,
          sum(ambiguous)==hour24$postdischarge_ambiguous,
          sum(risk)==hour72$inpatient_alive)
population <- function(label,x) data.frame(population=label,n=nrow(x),
        death_90d_events=sum(x$death_90d),deaths_within_24h=sum(x$early))
pops <- list(population("strict_hcc_full",D))
by_class <- means <- extra <- list()
for (m in markers) {
  a <- A[A$marker==m,]
  a <- a[order(a$hadm_id),]
  index <- match(a$hadm_id,D$hadm_id)
  d <- D[index,]
  values <- as.matrix(D[paste0(m,"_",windows,if(m=="meld_na") "" else "_median")])
  eligible <- risk & rowSums(is.finite(values))>=2L
  stopifnot(setequal(a$hadm_id,D$hadm_id[eligible]))
  pops[[length(pops)+1L]] <- population(paste0("trajectory_",m),d)
  for(g in unique(a$trajectory_class)){
    assigned <- a$trajectory_class==g
    z <- d[assigned,]
    by_class[[length(by_class)+1L]] <- data.frame(marker=m,trajectory_class=g,
        n=sum(assigned),death_90d_events=sum(z$death_90d),death_90d_rate=mean(z$death_90d),
        mean_assigned_probability=mean(a$assigned_probability[assigned]))
    for (j in seq_along(windows)) {
      x <- values[index[assigned],j]
      x <- x[is.finite(x)]
      n <- length(x)
      stopifnot(n>1L)
      means[[length(means)+1L]] <- data.frame(trajectory_class=g,time=j-1L,mean_value=mean(x),
                         se_value=sd(x)/sqrt(n),n=n,window_label=labels[j],marker=m)
      q <- unname(quantile(x,c(.25,.50,.75),type=7))
      extra[[length(extra)+1L]] <- data.frame(marker=m,trajectory_class=g,time=j-1L,
            window_label=labels[j],assigned=sum(assigned),observed=n,missing=sum(assigned)-n,
            mean=mean(x),sd=sd(x),se=sd(x)/sqrt(n),q1=q[1],median=q[2],q3=q[3])
    }
  }
}
tables <- list(Table_03_trajectory_observed_means=do.call(rbind,means),
               Table_03_trajectory_class_characteristics=do.call(rbind,by_class),
               Table_13_early_death_audit=do.call(rbind,pops))
stopifnot(nrow(tables[[1]])==57L,sum(tables[[1]]$n)==9900L,
          nrow(tables[[2]])==19L,sum(tables[[2]]$n)==3509L,nrow(tables[[3]])==8L)
save <- function(x,nm)write.csv(x,file.path("traj",paste0(nm,".csv")),row.names=FALSE,na="")
for(nm in names(tables))save(tables[[nm]],nm)
save(do.call(rbind,extra),"observed_distributions")
save(data.frame(index_n=nrow(D),timestamp_deaths=sum(early),date_only_certain=sum(early_day&!ambiguous),
                date_only_uncertain=sum(ambiguous),midnight_convention=sum(D$early)),
     "early_death_precision")
if(identical(Sys.getenv("HCC_AUDIT","0"),"1")){
  path <- Sys.getenv("HCC_ZIP","trusted_study_archive.zip")
  compare <- function(nm) {
    f <- unz(path,paste0("data/tables/",nm,".csv"),open="rb")
    on.exit(close(f))
    b <- readBin(f,"raw",n=2^20)
    stopifnot(length(b)>0,length(b)<2^20)
    ref <- read.csv(text=gsub("\r","",rawToChar(b),fixed=TRUE),stringsAsFactors=FALSE,check.names=FALSE)
    x <- read.csv(file.path("traj",paste0(nm,".csv")),stringsAsFactors=FALSE,check.names=FALSE)
    stopifnot(identical(names(x),names(ref)),identical(dim(x),dim(ref)))
    do.call(rbind,lapply(names(ref),function(k){
      a <- ref[[k]];v <- x[[k]]
      stopifnot(!anyNA(a),!anyNA(v))
      isnum <- is.numeric(a)&&is.numeric(v)&&!is.integer(a)
      gaps <- if(isnum) abs(a-v) else as.numeric(a!=v)
      tol <- if(k=="mean_assigned_probability") 1e-5 else if(isnum) 1e-8 else 0
      data.frame(table=nm,field=k,cells=length(gaps),max_abs_error=max(gaps),
                 absolute_tolerance=tol,disagreements=sum(gaps>tol))
    }))
  }
  audit <- do.call(rbind,lapply(names(tables),compare))
  save(audit,"descriptive_agreement")
  stopifnot(sum(audit$disagreements)==0)
  message("All ",sum(audit$cells)," descriptive cells passed. Maximum absolute difference ",
          format(max(audit$max_abs_error),digits=4),".")
}
message("Generated class-window summaries, class profiles and an early mortality timing audit.")
