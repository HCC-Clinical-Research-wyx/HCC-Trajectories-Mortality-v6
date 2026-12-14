# Compare all historical solutions, the original independent reconstruction, and
# the three prespecified quality-ranked solutions. No outcome is used for fitting
# or choosing latent classes. Re-estimate all eligible logistic contrasts.
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",args,value=TRUE)[1])))
source(file.path(Sys.getenv("LCMM_DIR",file.path(here,"..","lcmm")),"lcmm_model.R"))
work <- Sys.getenv("HCC_REBUILD_WORK")
stopifnot(nzchar(work))
search <- Sys.getenv("SEARCH_WORK",file.path(work,"locked_search"))
out <- file.path(work,"evaluation")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
run_audit <- Sys.getenv("HCC_AUDIT","0")=="1"
load_table <- function(n) {
 g <- gzfile(file.path(work,"lab",paste0(n,".csv.gz")),"rt")
 on.exit(close(g))
 read.csv(g,stringsAsFactors=FALSE,na.strings=c("","NA","NaN","NULL"))
}
dall <- load_table("analytic_hcc_dynamic_features")
wt <- load_table("hcc_biomarker_window_summaries")
read_summary <- function(n) read.csv(file.path(search,"summary",n),stringsAsFactors=FALSE)
lock <- read_summary("frozen_checksums.csv")
stopifnot(nrow(lock)==6L,all(unname(tools::md5sum(file.path(search,lock$file)))==lock$md5))
choice <- read_summary("selection.csv")
seeds <- read_summary("starts.csv")
if(run_audit){
  hits <- read_summary("audit_report.csv")
  labelref <- read_member("data/derived/trajectory_sensitivity_assignments.csv.gz")
  tref <- read_member("data/tables/Table_07_trajectory_sensitivity_quality.csv")
  cref <- read_member("data/tables/Table_07_trajectory_sensitivity_associations.csv")
}
rules <- c("baseline_screen","locked_update",if(run_audit)"historical_match" else "posthoc_replay")
scenarios <- c("broad_median","strict_last","icd10_c220_median")
markers <- c("bilirubin_total","creatinine","inr","platelet","sodium","wbc")
yes <- function(x) tolower(x) %in% c("true","1")
# Reference comparison is by admission key, never by implicit row order.
formula0 <- death_90d ~ age+gender+cirrhosis+viral_hepatitis+alcohol_liver+diabetes+chronic_kidney+metastatic_cancer
res <- effects <- classcheck <- list()
for(sc in scenarios) {
  cohort <- dall[if(sc=="broad_median") yes(dall$primary_liver_cancer) else yes(dall$strict_hcc),]
  if(sc=="icd10_c220_median") cohort <- cohort[cohort$icd_version==10 & gsub("[.]","",cohort$icd_code)=="C220",]
  risk <- make_risk_set(cohort)
  if(sc=="strict_last")for(m in markers)for(w in c("w0_24","w24_48","w48_72")){
    ws <- wt[wt$biomarker==m & wt$window==w,]
    stopifnot(!anyDuplicated(ws$hadm_id))
    risk[[paste0(m,"_",w,"_median")]] <- ws$last[match(risk$hadm_id,ws$hadm_id)]
  }
  for(m in markers){
    d <- long_data(risk,m)
    initial <- readRDS(file.path(work,"sensitivity",paste0(sc,"_",m,"_PRIVATE.rds")))
    targeted <- sc=="icd10_c220_median" && m %in% choice$marker
    if (run_audit) {
      old <- labelref[labelref$scenario==sc & labelref$marker==m,]
      r <- tref[tref$marker==m & tref$scenario==sc,]
      stopifnot(nrow(r)==1L,!anyDuplicated(old$hadm_id),nrow(old)==r$n)
    }
    for(rule in rules) {
      use <- initial
      start_no <- NA_integer_
      n_rep <- NA_integer_
      note <- "original eight-start reconstruction"
      if (targeted && rule!="baseline_screen") {
        if(rule=="locked_update") {
          start_no <- choice$best_eligible_start[choice$marker==m]
          note <- "locked selection after screening"
        } else if(!run_audit) {
          # Fixed AFTER the original comparison. No private historical archive needed.
          # These starts reconstruct historical results. They do not define the locked ranking.
          start_no <- c(inr=1L,platelet=1L,wbc=3L)[[m]]
          note <- "post hoc seed replay, not independently reverified here"
        } else {
          start_no <- hits$first_matching_start[hits$marker==m]
          note <- "first post hoc archive match (diagnostic)"
        }
        # If no historical solution is found, report the miss rather than force agreement.
        if(!is.na(start_no)){
          use <- readRDS(file.path(search,"private",sprintf("%s_%02d.rds",m,start_no)))
          sol <- seeds$solution[seeds$marker==m & seeds$start==start_no]
          n_rep <- sum(seeds$marker==m & seeds$solution==sol & seeds$converged,na.rm=TRUE)
        } else note <- "no eligible or matching solution; baseline shown"
      }
      fit <- use$model
      stopifnot(nrow(fit$pred)==nrow(d),all(fit$pred$hadm_num==d$hadm_num),
                max(abs(fit$pred$obs-d$z))<1e-7)
      p <- posterior_summary(fit,d)
      ids <- risk$hadm_id[match(p$id,risk$hadm_num)]
      stopifnot(identical(as.numeric(ids),as.numeric(use$labels$hadm_id)),
                all(p$labels==use$labels$trajectory_class))
      k <- fit$ng
      eligible <- fit$conv==1 && p$min_size>=5 && p$overall>=0.65
      obj <- data.frame(rule=rule,scenario=sc,marker=m,n=length(ids),K=k,
           start=start_no,converged_repeats=n_rep,conv=fit$conv,
           BIC=fit$BIC,min_class_pct=p$min_size,mean_pp=p$overall,entropy=p$entropy,
           eligible=eligible,source=note,events=NA_integer_,LR=NA_real_,LR_p=NA_real_,glm_warning=FALSE)
      if(run_audit) {
        jj <- match(ids,old$hadm_id)
        obj$same_population <- setequal(ids,old$hadm_id)
        obj$archive_BIC <- r$BIC
        obj$delta_BIC <- fit$BIC-r$BIC
        obj$max_assigned_pp_error <- max(abs(apply(p$p,1,max)-old$assigned_probability[jj]))
        obj$archive_eligible <- yes(r$passes_quality)
        obj$matched_labels <- sum(p$labels==old$trajectory_class[jj],na.rm=TRUE)
        obj$old_solution_found <- obj$same_population && obj$matched_labels==obj$n &&
           abs(obj$delta_BIC)<.001 && fit$conv==r$convergence && eligible==obj$archive_eligible
      }
      classcheck[[length(classcheck)+1L]] <- cbind(obj[rep(1,nrow(p$summary)),c("rule","scenario","marker","eligible")],p$summary)
      if(eligible){
        dx <- risk[match(ids,risk$hadm_id),]
        dx$trajectory_class <- factor(p$labels,levels=seq_len(k))
        stopifnot(all(complete.cases(dx[all.vars(formula0)])))
        warn <- FALSE
        mod <- function(f)withCallingHandlers(glm(f,data=dx,family=binomial()),
                       warning=function(e){warn<<-TRUE;invokeRestart("muffleWarning")})
        base_model <- mod(formula0)
        full <- mod(update(formula0,. ~ .+trajectory_class))
        obj$events <- sum(dx$death_90d)
        obj$glm_warning <- warn || !base_model$converged || !full$converged ||
                          full$rank<length(coef(full)) || any(abs(coef(full))>15)
        obj$LR <- base_model$deviance-full$deviance
        obj$LR_p <- pchisq(obj$LR,k-1,lower.tail=FALSE)
        tab <- coef(summary(full))[paste0("trajectory_class",2:k),,drop=FALSE]
        effects[[length(effects)+1]] <- data.frame(rule=rule,scenario=sc,marker=m,
          term=rownames(tab),n=nrow(dx),events=sum(dx$death_90d),estimate=tab[,1],se=tab[,2],
          OR=exp(tab[,1]),CI_low=exp(tab[,1]-1.96*tab[,2]),CI_high=exp(tab[,1]+1.96*tab[,2]),
          p=tab[,4],unstable_solution=(!is.na(n_rep)&&n_rep==1),glm_warning=obj$glm_warning)
      }
      res[[length(res)+1L]] <- obj
    }
  }
}
results <- do.call(rbind,res)
e <- do.call(rbind,effects)
# Archived supplementary contrasts are adjusted as a single family of 24 tests.
# Keep each new rule separate to avoid mixing families or interpreting alternatives as independent replications.
e$q_within_rule <- ave(e$p,e$rule,FUN=function(v)p.adjust(v,method="BH"))
if(run_audit){
 oldkey <- paste(cref$scenario,cref$marker,cref$term)
 ix <- match(paste(e$scenario,e$marker,e$term),oldkey)
 e$original_OR <- cref$OR[ix]
 e$delta_OR <- e$OR-e$original_OR
 e$delta_p <- e$p-cref$p[ix]
 e$delta_q <- e$q_within_rule-cref$p_fdr[ix]
 e$delta_low <- e$CI_low-cref$CI_low[ix]
 e$delta_high <- e$CI_high-cref$CI_high[ix]
 h <- e$rule=="historical_match"
 matches <- results$old_solution_found[results$rule=="historical_match"]
 if(all(matches))stopifnot(sum(h)==24L, !anyNA(ix[h]),!anyDuplicated(ix[h]),
    max(abs(e$delta_OR[h]))<1e-6, max(abs(e$delta_p[h]))<1e-6, max(abs(e$delta_q[h]))<1e-6,
    max(abs(e$delta_low[h]))<1e-6,max(abs(e$delta_high[h]))<1e-6)
 message("All solutions evaluated. Post hoc historical recovery ",sum(matches),"/18.")
}
write.csv(results,file.path(out,"sensitivity_fits.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,classcheck),file.path(out,"sensitivity_class_quality.csv"),row.names=FALSE,na="")
write.csv(e,file.path(out,"sensitivity_effects.csv"),row.names=FALSE,na="")

