if (!nzchar(Sys.getenv("HCC_REBUILD_WORK"))) stop("Set HCC_REBUILD_WORK to an external protected directory.")
# Rscript --vanilla run_lcmm.R. All output files contain aggregate diagnostics only.
args <- commandArgs(FALSE)
file_arg <- grep("^--file=",args,value=TRUE)
src <- if(length(file_arg)) dirname(normalizePath(sub("^--file=","",file_arg[1]))) else getwd()
lib_script <- file.path(src,"lcmm_model.R")
source(lib_script)
mode <- match.arg(Sys.getenv("LCMM_MODE","both"),c("replay","independent","both"))
out <- Sys.getenv("LCMM_OUT",file.path(Sys.getenv("HCC_REBUILD_WORK"),
                                      "lcmm","results"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cfg <- list(nstarts=as.integer(Sys.getenv("LCMM_STARTS","10")),
            short_iter=as.integer(Sys.getenv("LCMM_SHORT_ITER","25")),
            seed=as.integer(Sys.getenv("LCMM_SEED","2604936")),
            cores=as.integer(Sys.getenv("LCMM_CORES","1")))
stopifnot(all(is.finite(unlist(cfg))),all(unlist(cfg)>0))
write_table <- function(x,name) {
  write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
}
co <- get_cohort()
cfg$input <- attr(co,"input_type")
cfg$save_private <- identical(Sys.getenv("LCMM_SAVE_PRIVATE","0"),"1")
cfg$private <- file.path(Sys.getenv("HCC_REBUILD_WORK"),"lcmm","private")
if (cfg$save_private) {
  # Never distribute this folder. Fitted objects contain individual posterior vectors.
  dir.create(cfg$private, recursive=TRUE, showWarnings=FALSE)
  stopifnot(!startsWith(tolower(normalizePath(cfg$private)),tolower(normalizePath(out))))
}
persist_fit <- function(fit,marker,label) {
  if (cfg$save_private) {
    nm <- sprintf("%s_%s_%s_k%d.rds",cfg$input,label,marker,fit$ng)
    saveRDS(fit,file.path(cfg$private,nm))
  }
  invisible(NULL)
}
risk <- make_risk_set(co)
stopifnot(nrow(co)==997L,nrow(risk)>0L,!anyNA(risk$hadm_id),!anyNA(risk$subject_id),
          all(risk$hadm_id %in% co$hadm_id),!anyDuplicated(risk$hadm_num))
inputs <- setNames(lapply(markers,function(m) long_data(risk,m)),markers)
stopifnot(sum(vapply(inputs,nrow,integer(1)))==9900L,
          sum(vapply(inputs,function(d)length(unique(d$hadm_num)),integer(1)))==3509L)
has_archive <- file.exists(archive) &&
  (mode!="independent" || identical(Sys.getenv("LCMM_COMPARE_ARCHIVE","0"),"1"))
if(mode!="independent" && !has_archive) stop("Replay requires HCC_ZIP")
if(has_archive) {
  original <- read_member("data/tables/Table_03_trajectory_model_comparison.csv")
  selected <- read_member("data/tables/Table_03_selected_trajectory_classes.csv")
  if(cfg$input=="rebuilt") {
    ref_risk <- make_risk_set(read_member(clinical_path))
    ix <- match(risk$hadm_num,ref_risk$hadm_num)
    stopifnot(nrow(risk)==nrow(ref_risk),!anyNA(ix),
              all(risk$hadm_id==ref_risk$hadm_id[ix]),
              all(risk$subject_id==ref_risk$subject_id[ix]))
    cmp <- do.call(rbind,lapply(markers,function(m) {
      a <- inputs[[m]]
      b <- long_data(ref_risk,m)
      stopifnot(nrow(a)==nrow(b),all(a$hadm_num==b$hadm_num),all(a$time==b$time))
      data.frame(marker=m,n=length(unique(a$hadm_num)),windows=nrow(a),
                 max_err_raw=max(abs(a$value-b$value)),max_err_z=max(abs(a$z-b$z)),
                 identical_input=all(a$z==b$z))
    }))
    write_table(cmp,"input_check")
  }
} else {
  original <- selected <- NULL
}
write_table(data.frame(input=cfg$input,mode=mode,cohort_n=nrow(co),at_72h=nrow(risk),
              R=as.character(getRversion()),lcmm=as.character(packageVersion("lcmm")),
              marqLevAlg=as.character(packageVersion("marqLevAlg")),seed=cfg$seed,
              random_starts=cfg$nstarts,short_iterations=cfg$short_iter,
              final_max_iterations=200L,cores=cfg$cores),"run_settings")

# Compare across modal classes ordered by observed mean z, never by raw class index.
compare_posterior <- function(marker, fit, d, ref, result) {
  old <- posterior_summary(ref,d)
  stopifnot(identical(old$id,result$id))
  data.frame(marker=marker,classes=fit$ng,n=length(result$id),
             loglik_delta=fit$loglik-ref$loglik,BIC_delta=fit$BIC-ref$BIC,
             maximum_absolute_probability_difference=max(abs(old$p-result$p)),
             modal_agreement=sum(old$labels==result$labels),
             discordant_labels=sum(old$labels!=result$labels),
             archived_entropy=old$entropy,new_entropy=result$entropy)
}
quality_row <- function(marker,fit,d,ps) {
  ok <- fit$conv==1 && ps$min_size>=5 && ps$overall>=.65
  data.frame(marker=marker,k=fit$ng,n=fit$ns,n_obs=nrow(d),convergence=fit$conv,
          final_iterations=fit$niter,loglik=fit$loglik,AIC=fit$AIC,BIC=fit$BIC,
          smallest_class_pct=ps$min_size,mean_assigned_probability=ps$overall,
          normalized_entropy=ps$entropy,eligible=ok)
}
bind_rows <- function(xs,key) {
  z <- do.call(rbind,lapply(xs,function(x) x[[key]]))
  rownames(z) <- NULL
  z
}
if(mode!="independent") {
  assignment <- read_member("data/derived/trajectory_class_assignments_accepted.csv.gz")
  replay <- lapply(markers,function(m) {
    d <- inputs[[m]]
    ref <- selected_model(m)
    fit <- fit_saved_start(d,ref)
    pp <- posterior_summary(fit,d)
    dx <- compare_posterior(m,fit,d,ref,pp)
    old <- assignment[assignment$marker==m,]
    j <- match(pp$id,old$hadm_num)
    ix <- match(pp$id,risk$hadm_num)
    stopifnot(!anyNA(j), !anyNA(ix), !anyDuplicated(j), length(j)==nrow(old),
              all(old$hadm_id[j]==risk$hadm_id[ix]))
    dx$published_labels_agree <- sum(pp$labels==old$trajectory_class[j])
    dx$max_published_probability_difference <- max(abs(apply(pp$p,1,max)-old$assigned_probability[j]))
    dx$verified <- with(dx,fit$conv==1 && abs(BIC_delta)<1e-5 &&
        maximum_absolute_probability_difference<1e-4 && discordant_labels==0 &&
        published_labels_agree==n && max_published_probability_difference<1e-4)
    persist_fit(fit,m,"replay")
    message("Replay: ",m," verified = ",dx$verified)
    list(compare=dx,quality=quality_row(m,fit,d,pp),
         classes=cbind(marker=m,k=fit$ng,pp$summary))
  })
  for (key in c("compare","quality","classes")) {
    write_table(bind_rows(replay,key),paste0("replay_",key))
  }
  stopifnot(all(bind_rows(replay,"compare")$verified))
}

independent_fit <- function(task) {
  marker <- markers[task[1]]
  d <- inputs[[marker]]
  k <- task[2]
  seed <- cfg$seed+100L*task[1]+k
  set_rng(seed)
  one <- fit_one(d)
  if (k==1L) {
    summary <- quality_row(marker,one,d,list(min_size=100,overall=1,entropy=NA_real_))
    summary$eligible <- FALSE
    persist_fit(one,marker,"independent")
    return(list(quality=summary))
  }
  fit <- fit_search(d,k,one,seed,cfg$nstarts,cfg$short_iter)
  persist_fit(fit,marker,"independent")
  pp <- posterior_summary(fit,d)
  diag <- cbind(marker=marker,k=k,seed=seed,attr(fit,"start_diagnostics"))
  compare <- NULL
  if (!is.null(selected) && k==selected$selected_classes[match(marker,selected$marker)]) {
    compare <- compare_posterior(marker,fit,d,selected_model(marker),pp)
  }
  list(quality=quality_row(marker,fit,d,pp),
       classes=cbind(marker=marker,k=k,pp$summary),starts=diag,compare=compare)
}
run_search <- function() {
  tasks <- lapply(4:1,function(k) lapply(seq_along(markers),function(i) c(i,k)))
  tasks <- unlist(tasks,recursive=FALSE)
  if (cfg$cores==1L) return(lapply(tasks,independent_fit))
  # Workers and coordinator are on the same computer. Workers return summaries only.
  cl <- parallel::makePSOCKcluster(min(length(tasks),cfg$cores))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl,c("lib_script","cfg","inputs","quality_row","independent_fit",
                              "persist_fit","selected","compare_posterior"),
                          envir=.GlobalEnv)
  invisible(parallel::clusterEvalQ(cl,{source(lib_script); NULL}))
  parallel::parLapplyLB(cl,tasks,independent_fit)
}
if(mode!="replay") {
  message("Fitting independent candidate models")
  results <- run_search()
  quality <- bind_rows(results,"quality")
  quality <- quality[order(match(quality$marker,markers),quality$k),]
  quality$selected <- FALSE
  for (m in markers) {
    idx <- which(quality$marker==m & quality$eligible)
    if (length(idx)) quality$selected[idx[which.min(quality$BIC[idx])]] <- TRUE
  }
  if(has_archive) {
    key <- function(m,k) paste(m,k,sep="/")
    idx <- match(key(quality$marker,quality$k),key(original$marker,original$classes))
    stopifnot(!anyNA(idx))
    quality$archived_BIC <- original$BIC[idx]
    quality$archived_convergence <- original$convergence[idx]
    quality$archived_mean_probability <- original$mean_assigned_probability[idx]
    quality$archived_smallest_pct <- original$smallest_class_pct[idx]
    quality$archived_selected <- quality$k==selected$selected_classes[match(quality$marker,selected$marker)]
    quality$BIC_delta <- quality$BIC-quality$archived_BIC
    quality$probability_delta <- quality$mean_assigned_probability-quality$archived_mean_probability
    quality$minimum_pct_delta <- quality$smallest_class_pct-quality$archived_smallest_pct
  }
  write_table(quality,"independent_quality")
  write_table(bind_rows(results,"classes"),"independent_classes")
  write_table(bind_rows(results,"starts"),"independent_starts")
  if(has_archive) write_table(bind_rows(results,"compare"),"independent_compare")
  message("Independent selection complete for ",sum(quality$selected)," markers")
}
