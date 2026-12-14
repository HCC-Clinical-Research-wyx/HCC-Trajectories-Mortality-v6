here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("clinical")
options(contrasts=c("contr.treatment","contr.poly"))
cohort<-read_data("analytic_strict_hcc_dynamic_features")
records<-read_data("cohort_hcc_dynamic")
tr<-read_data("trajectory_class_assignments_accepted")
old<-fit_table("class_contrasts")
pkey<-function(d)paste(d$subject_id,d$hadm_id,sep=":")
stopifnot(nrow(cohort)==997,!anyDuplicated(cohort$subject_id),!anyDuplicated(cohort$hadm_id),
          setequal(cohort$death_90d,0:1),!anyDuplicated(records$hadm_id),
          !anyDuplicated(tr[c("hadm_id","marker")]),all(tr$hadm_id%in%cohort$hadm_id))
rec<-records[match(pkey(cohort),pkey(records)),]
stopifnot(identical(pkey(rec),pkey(cohort)),!anyNA(rec$admission_type))
cohort$ssda<-as.integer(rec$admission_type=="SURGICAL SAME DAY ADMISSION")
cohort$ckd<-as.integer(cohort$chronic_kidney=="True")
stopifnot(setequal(cohort$ssda,0:1),setequal(cohort$ckd,0:1))
clock<-function(a)as.numeric(as.POSIXct(a,tz="UTC",format="%Y-%m-%d %H:%M:%S"))/3600
cohort$los<-clock(cohort$dischtime)-clock(cohort$admittime)
hdeath<-clock(cohort$deathtime)-clock(cohort$admittime)
cohort$risk72<-cohort$los>72 & (is.na(hdeath)|hdeath>72)
markers<-c("meld_na","bilirubin_total","inr","creatinine","sodium","wbc","platelet")
stopifnot(!anyNA(cohort$risk72),setequal(tr$marker,markers))
# Independently reconstruct the eligible admissions for each marker from its windows.
for(m in markers){
 fields<-paste0(m,"_",c("w0_24","w24_48","w48_72"),if(m=="meld_na")"" else "_median")
 eligible<-cohort$risk72 & rowSums(is.finite(as.matrix(cohort[fields])))>=2L
 stopifnot(setequal(cohort$hadm_id[eligible],tr$hadm_id[tr$marker==m]))
}
adjusters<-c("age","gender","cirrhosis","viral_hepatitis","alcohol_liver","diabetes","chronic_kidney","metastatic_cancer")
group_data<-function(d,m){
 a<-tr[tr$marker==m,]
 tmp<-d[match(a$hadm_id,d$hadm_id),];stopifnot(all(tmp$risk72))
 tmp$cls<-factor(a$trajectory_class)
 tmp
}
exp_table<-function(d,keys){
 masks<-list(all_admissions=rep(TRUE,nrow(d)),inpatient_72h=d$risk72)
 for(k in markers)masks[[k]]<-d$hadm_id %in% tr$hadm_id[tr$marker==k]
 do.call(rbind,lapply(names(masks),function(pop)do.call(rbind,lapply(keys,function(k){
  z<-d[[k]][masks[[pop]]];stopifnot(!anyNA(z))
  data.frame(population=pop,indicator=k,count=sum(z),denominator=length(z),percent=100*mean(z))
 }))))
}
# Fixed original modal labels. Sparse, missing-class or separated fits are not reported.
fit_one<-function(d,m,scenario,omit=NULL,add=NULL){
 a<-group_data(d,m)
 before<-nrow(a); kk<-nlevels(a$cls)
 if(!is.null(omit))a<-a[a[[omit]]==0,]
 covs<-adjusters
 covs<-c(covs,add)
 input<-a[c("death_90d","cls",covs)]
 stopifnot(!anyNA(input))
 shell<-data.frame(scenario=scenario,marker=m,N_before=before,excluded=before-nrow(a),
  n=nrow(a),events=sum(a$death_90d),class=seq(2,kk),ref=1L,OR=NA_real_,low95=NA_real_,
  high95=NA_real_,p_wald=NA_real_,p_global_lr=NA_real_,status="ok")
 skip<-function(txt){shell$status<-txt;shell}
 if(!is.null(omit)&&nrow(a)==before)return(skip("no_flagged_rows"))
 if(nrow(a)==0 || any(table(input$cls,factor(input$death_90d,levels=0:1))==0))return(skip("empty_class_or_outcome_cell"))
 for(cv in covs){
  if(length(unique(input[[cv]]))<2L)return(skip(paste0("constant_",cv)))
  if(length(unique(input[[cv]]))==2L && any(table(input[[cv]],input$death_90d)==0))return(skip(paste0("sparse_",cv)))
 }
 if(length(add)&&any(vapply(add,function(nm){z<-input[[nm]];length(unique(z))==2L && min(table(z))<5},logical(1))))return(skip("fewer_than_5_in_proxy_group"))
 fits<-tryCatch({
  fit0<-glm(reformulate(covs,"death_90d"),data=input,family=binomial())
  fit1<-glm(reformulate(c(covs,"cls"),"death_90d"),data=input,family=binomial())
  list(fit0,fit1)
 },error=function(e) NULL,warning=function(w) NULL)
 if(is.null(fits)||any(vapply(fits,function(f)!f$converged||f$boundary||anyNA(coef(f))||f$rank!=length(coef(f)),logical(1))))return(skip("unstable_or_failed"))
 tab<-summary(fits[[2]])$coefficients
 if(any(!is.finite(tab))||any(tab[,2]>10))return(skip("large_SE_or_unstable"))
 b<-tab[paste0("cls",seq(2,kk)),,drop=FALSE]
 shell$OR<-exp(b[,1]);shell$low95<-exp(b[,1]-1.96*b[,2]);shell$high95<-exp(b[,1]+1.96*b[,2]);shell$p_wald<-b[,4]
 shell$p_global_lr<-pchisq(deviance(fits[[1]])-deviance(fits[[2]]),kk-1,lower.tail=FALSE)
 shell
}
run_set<-function(d,scenario,ms=markers,omit=NULL,add=NULL){
 o<-do.call(rbind,lapply(ms,function(m)fit_one(d,m,scenario,omit,add)))
 s<-o[!duplicated(o$marker),]
 s$q<-p.adjust(s$p_global_lr,method="BH",n=length(ms))
 o$q_global_BH<-s$q[match(o$marker,s$marker)]
 o
}
original<-run_set(cohort,"original_clinical")
idx<-match(paste(original$marker,original$class),paste(old$marker,sub("trajectory_class","",old$term)))
stopifnot(all(original$status=="ok"),!anyNA(idx),!anyDuplicated(idx),length(idx)==nrow(old),
          all(original$n==old$n[idx]),all(original$events==old$events[idx]),
          max(abs(original$OR-old$OR[idx]))<1e-7)
export_table<-function(d,path){write.csv(d,path,row.names=FALSE,na="")}
dir.create("summary",showWarnings=FALSE)
d<-cohort
for(nm in c("afp","liver","rrt","med")){
 f<-read.csv(file.path(extra_files,paste0(nm,".csv")),stringsAsFactors=FALSE)
 stopifnot(nrow(f)==nrow(d),!anyDuplicated(f$hadm_id),!anyDuplicated(f$subject_id),setequal(pkey(f),pkey(d)))
 f<-f[match(pkey(d),pkey(f)),]
 stopifnot(identical(pkey(f),pkey(d)))
 for(k in setdiff(names(f),c("subject_id","hadm_id"))){
  stopifnot(!(k%in%names(d)),!anyNA(f[[k]]),all(f[[k]]%in%0:1))
  d[[k]]<-f[[k]]
 }
}
d$afp_num<-as.integer(rowSums(d[c("afp0","afp1","afp2")])>=1)
d$afp_rep<-as.integer(rowSums(d[c("afp0","afp1","afp2")])>=2)
stopifnot(all(d$rrt72<=d$rrt72_possible),all(d$rrt72_possible<=d$rrt_any),
          all(d$rrt72<=d$rrt72_extended),all(d$rrt72_extended<=d$rrt_any_extended),
          all(d$rrt_any<=d$rrt_any_extended),all(d$afp_num<=d$afp_any),
          all(d$liver72==pmax(d$resection72,d$ablation72)),all(d$liver72<=d$liver72_possible),
          all(d$liver72_possible<=d$liver_any),all(d$drug_admin72<=d$drug_admin))
d$local_or_transplant<-pmax(d$liver72,d$transplant72)
d$broad_exclude<-pmax(d$local_or_transplant,d$arterial_chemo72,d$drug_admin72)
d$restricted<-pmax(d$rrt72,d$liver72)
d$rrt_broad<-pmax(d$rrt72_possible,d$rrt72_extended)
total<-exp_table(d,c("afp_num","afp_rep","rrt_any","rrt72","rrt72_possible","rrt72_extended","rrt_broad","liver72","liver72_possible","liver_any","local_or_transplant","broad_exclude"))
export_table(total,"summary/exposure_denominators.csv")
renal<-c("creatinine","meld_na")
checks<-list()
for(k in markers){
 a<-group_data(d,k)
 for(cls in levels(a$cls)){
  t<-a[a$cls==cls,]
  checks[[length(checks)+1L]]<-data.frame(marker=k,class=cls,N=nrow(t),rrt72=sum(t$rrt72),rrt_index_admission=sum(t$rrt_any),liver72=sum(t$liver72))
 }
}
check<-do.call(rbind,checks)
for(k in 4:6){check[[k]]<-ifelse(check[[k]]>0&check[[k]]<10,"<10",as.character(check[[k]]))}
export_table(check,"summary/class_coverage_masked.csv")
# Each definition is compared to the same original clinical model. A class is NOT refit.
renal_fit<-rbind(subset(original,marker%in%renal),
 run_set(d,"exclude_early_rrt",renal,omit="rrt72"),
 run_set(d,"exclude_boundary_rrt",renal,omit="rrt72_possible"),
 run_set(d,"exclude_extended_rrt",renal,omit="rrt72_extended"),
 run_set(d,"exclude_union_rrt",renal,omit="rrt_broad"),
 run_set(d,"exclude_early_rrt_adjust_liver",renal,omit="rrt72",add="liver72"),
 run_set(d,"exclude_early_rrt_and_liver",renal,omit="restricted"))
export_table(renal_fit,"summary/renal_sensitivity.csv")
liver_fit<-rbind(original,run_set(d,"adjust_liver",add="liver72"),
 run_set(d,"exclude_liver",omit="liver72"),
 run_set(d,"adjust_boundary_liver",add="liver72_possible"),
 run_set(d,"exclude_boundary_liver",omit="liver72_possible"),
 run_set(d,"exclude_liver_or_transplant",omit="local_or_transplant"),
 run_set(d,"exclude_broader_screen",omit="broad_exclude"))
export_table(liver_fit,"summary/liver_sensitivity.csv")
# Same-patient comparison after adjustment for first-window marker levels.
# Clinical plus liver flag vs clinical only, each with linear and nonlinear first value.
first_fit<-function(marker,form,adjust,exclude_rrt){
 a<-group_data(d,marker)
 a$initial<-a[[paste0(marker,"_w0_24",if(marker=="meld_na")"" else "_median")]]
 a<-a[is.finite(a$initial)&(!exclude_rrt|a$rrt72==0),]
 covs<-c(adjusters, if(adjust) "liver72", if(form=="linear") "initial" else "splines::ns(initial,df=3)")
 f0<-glm(reformulate(covs,"death_90d"),data=a,family=binomial())
 f1<-glm(reformulate(c(covs,"cls"),"death_90d"),data=a,family=binomial())
 stopifnot(f0$converged,f1$converged,!anyNA(coef(f1)),!f1$boundary,nobs(f1)==nrow(a),nobs(f0)==nrow(a),
           all(table(a$cls,a$death_90d)>0),all(table(a$liver72,a$death_90d)>0))
 b<-summary(f1)$coefficients[grep("^cls",names(coef(f1))),,drop=FALSE]
 stopifnot(all(b[,2]<10))
 lr<-deviance(f0)-deviance(f1)
 data.frame(marker=marker,first_value=form,adjusted_liver=adjust,excluded_early_rrt=exclude_rrt,n=nrow(a),
   events=sum(a$death_90d),class=seq(2,nlevels(a$cls)),ref=1L,OR=exp(b[,1]),
   low95=exp(b[,1]-1.96*b[,2]),high95=exp(b[,1]+1.96*b[,2]),p_wald=b[,4],
   LR_chi2=lr,df=nrow(b),p_global_lr=pchisq(lr,nrow(b),lower.tail=FALSE),row.names=NULL)
}
out<-list()
for(form in c("linear","spline3"))for(j in 1:3){
 ms<-if(j==3)renal else markers
 a<-do.call(rbind,lapply(ms,first_fit,form=form,adjust=(j>1),exclude_rrt=(j==3)))
 g<-a[!duplicated(a$marker),]
 a$q_global_BH<-p.adjust(g$p_global_lr,"BH")[match(a$marker,g$marker)]
 out[[length(out)+1L]]<-a
}
first<-do.call(rbind,out)
export_table(first,"summary/first_value_treatment.csv")
# A paired risk-set analysis to test whether dialysis drives the landmark prediction findings.
a<-d[d$risk72,]
a$x1<-a$meld_na_w48_72;a$x2<-a$wbc_w48_72_median;a$x3<-a$meld_na_w24_48;a$x4<-a$wbc_w24_48_median
a<-a[complete.cases(a[c("x1","x2","x3","x4")]),]
auc<-function(f){
 y<-f$y; e<-sum(y);(sum(rank(fitted(f))[y==1])-e*(e+1)/2)/(e*(length(y)-e))
}
lmout<-list()
for(tag in c("reference","rrt72","rrt72_possible","rrt72_extended","liver72","restricted")){
 b<-if(tag=="reference")a else a[a[[tag]]==0,]
 stopifnot(setequal(b$death_90d,0:1))
 mod0<-glm(death_90d~x1+x2,b,family=binomial())
 mod1<-glm(death_90d~x1+x2+x3+x4,b,family=binomial())
 stopifnot(mod0$converged,mod1$converged,!anyNA(coef(mod1)),
           nobs(mod0)==nrow(b),nobs(mod1)==nrow(b))
 LR<-deviance(mod0)-deviance(mod1)
 lmout[[tag]]<-data.frame(exclusion=tag,n=nrow(b),events=sum(b$death_90d),auc_current=auc(mod0),
    auc_history=auc(mod1),delta=auc(mod1)-auc(mod0),lr_chisq=LR,df=2,p=pchisq(LR,2,lower.tail=FALSE))
}
export_table(do.call(rbind,lmout),"summary/prediction72.csv")
same <- read.csv(file.path(work,"results","prediction","landmark_comparisons.csv"))
matched <- subset(same, scenario=="strict_median" & landmark_h==72 & full_model=="dynamic_change")
stopifnot(nrow(matched)==1,lmout$reference$n==matched$n,lmout$reference$events==matched$events,
          abs(lmout$reference$p-matched$likelihood_ratio_p)<1e-7)
stopifnot(all(renal_fit$status=="ok"),all(liver_fit$status=="ok"))
message("Verified patient and admission keys and model fits. No raw records exported.")
