if (!nzchar(Sys.getenv("HCC_REBUILD_WORK"))) stop("Set HCC_REBUILD_WORK to an external protected directory.")
# Patient-level labels are reconstructed locally from fitted LCMM objects, never the outcomes.
# Use --stage models in the top-level runner first. Never load another user's RDS.
args <- commandArgs(FALSE)
src <- dirname(normalizePath(sub("^--file=","",grep("^--file=",args,value=TRUE)[1])))
source(file.path(src,"lcmm_model.R"))
work <- Sys.getenv("HCC_REBUILD_WORK")
out <- Sys.getenv("LCMM_OUT",file.path(work,"lcmm","results"))
priv <- file.path(work,"lcmm","private")
quality <- read.csv(file.path(out,"independent_quality.csv"),stringsAsFactors=FALSE)
sel <- quality[quality$selected,]
stopifnot(nrow(sel)==7, setequal(sel$marker,markers),all(sel$eligible),all(sel$convergence==1))
clinical <- get_cohort()
co <- make_risk_set(clinical)
spec <- death_90d ~ age+gender+cirrhosis+viral_hepatitis+alcohol_liver+diabetes+chronic_kidney+metastatic_cancer
contrasts_out <- tests <- assign_out <- list()
for (i in seq_len(nrow(sel))){
  m <- sel$marker[i];k <- sel$k[i]
  key <- sprintf("%s_independent_%s_k%d.rds",attr(clinical,"input_type"),m,k)
  f <- readRDS(file.path(priv,key))
  d <- long_data(co,m)
  stopifnot(f$ng==k, f$conv==1, abs(f$BIC-sel$BIC[i])<1e-5,
            nrow(d)==nrow(f$pred), all(d$hadm_num==f$pred$hadm_num),
            max(abs(d$z-f$pred$obs))<1e-7)
  pp <- posterior_summary(f,d)
  cl <- pp$labels
  s <- co[match(pp$id,co$hadm_num),]
  stopifnot(!anyNA(s$hadm_id),!anyDuplicated(s$hadm_id),all(complete.cases(s[all.vars(spec)])))
  s$trajectory_class <- factor(cl,levels=seq_len(k))
  orig_class <- pp$summary$fitted_class[cl]
  assign_out[[i]] <- data.frame(hadm_num=pp$id,original_class=orig_class,mean_z=pp$summary$mean_z[cl],
    trajectory_class=cl,marker=m,assigned_probability=apply(pp$p,1,max),hadm_id=s$hadm_id)
  reduced <- glm(spec,family=binomial(),data=s)
  model <- glm(update(spec,. ~ .+trajectory_class),family=binomial(),data=s)
  stopifnot(reduced$converged,model$converged,nobs(reduced)==nobs(model))
  coefs <- coef(summary(model))
  sel_coef <- coefs[paste0("trajectory_class",2:k),,drop=FALSE]
  b <- sel_coef[,1];err <- sel_coef[,2]
  contrasts_out[[i]] <- data.frame(marker=m,term=rownames(sel_coef),n=nrow(s),events=sum(s$death_90d),
      logOR=b,se=err,OR=exp(b),CI_low=exp(b-1.96*err),CI_high=exp(b+1.96*err),raw_p=sel_coef[,4])
  lr <- reduced$deviance-model$deviance
  tests[[i]] <- data.frame(marker=m,n=nrow(s),events=sum(s$death_90d),classes=k,
      LRT=lr,df=k-1,global_p=pchisq(lr,k-1,lower.tail=FALSE))
}
labels <- do.call(rbind,assign_out)
global <- do.call(rbind,tests);global$q_BH <- p.adjust(global$global_p,"BH")
est <- do.call(rbind,contrasts_out)
stopifnot(nrow(labels)==3509L,!anyDuplicated(labels[c("hadm_id","marker")]))
# These files contain patient keys. Never copy to a repository.
gz <- gzfile(file.path(priv,"trajectory_class_assignments_accepted.csv.gz"),"wt")
write.csv(labels,gz,row.names=FALSE);close(gz)
if(Sys.getenv("HCC_AUDIT","0")=="1"){
  ref <- read_member("data/tables/Table_03_trajectory_mortality_associations.csv")
  at <- match(paste(est$marker,est$term),paste(ref$marker,ref$term))
  stopifnot(!anyNA(at),!anyDuplicated(at),length(at)==nrow(ref))
  est$OR_difference <- est$OR-ref$OR[at]
  est$logOR_difference <- est$logOR-ref$estimate[at]
  est$raw_p_difference <- est$raw_p-ref$p[at]
  old <- read_member("data/tables/Table_03_trajectory_global_tests.csv")
  j <- match(global$marker,old$marker)
  global$LRT_difference <- global$LRT-old$likelihood_ratio_chisq[j]
  global$q_difference <- global$q_BH-old$global_p_fdr[j]
  lab <- read_member("data/derived/trajectory_class_assignments_accepted.csv.gz")
  j <- match(paste(labels$hadm_id,labels$marker),paste(lab$hadm_id,lab$marker))
  stopifnot(!anyNA(j),!anyDuplicated(j),length(j)==nrow(lab))
  global$assignment_agreement <- vapply(global$marker,function(m)
    sum(labels$marker==m & labels$trajectory_class==lab$trajectory_class[j]),integer(1))
  global$max_abs_posterior_delta <- vapply(global$marker,function(m) {
    keep <- labels$marker==m
    max(abs(labels$assigned_probability[keep]-lab$assigned_probability[j[keep]]))
  },0.0)
}
write.csv(global,file.path(out,"independent_global_tests.csv"),row.names=FALSE)
write.csv(est,file.path(out,"independent_class_contrasts.csv"),row.names=FALSE)
if(Sys.getenv("HCC_AUDIT","0")=="1"){
  stopifnot(all(global$n==global$assignment_agreement),max(abs(global$LRT_difference))<1e-5,
            max(abs(global$q_difference))<1e-5,max(abs(est$OR_difference))<1e-5)
}
message("Completed ",nrow(est)," class contrasts and ",nrow(global)," global tests.")
