# Post-selection audit. The historical cohort cannot affect the frozen rankings.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
setwd(here)
lock <- read.csv("summary/frozen_checksums.csv",stringsAsFactors=FALSE)
stopifnot(nrow(lock)==6L,all(unname(tools::md5sum(lock$file))==lock$md5))
source(file.path(Sys.getenv("LCMM_DIR",file.path(here,"..","lcmm")),"lcmm_model.R"))
starts <- read.csv("summary/starts.csv",stringsAsFactors=FALSE)
choice <- read.csv("summary/selection.csv",stringsAsFactors=FALSE)
quality <- read_member("data/tables/Table_07_trajectory_sensitivity_quality.csv")
assignments <- read_member("data/derived/trajectory_sensitivity_assignments.csv.gz")
report <- checks <- solutions <- list()
for (m in choice$marker) {
  ref <- subset(quality,scenario=="icd10_c220_median" & marker==m)
  a <- subset(assignments,scenario=="icd10_c220_median" & marker==m)
  oldpass <- tolower(as.character(ref$passes_quality)) %in% c("1","true")
  z <- subset(starts,marker==m)
  stopifnot(nrow(ref)==1L,!anyDuplicated(a$hadm_id),nrow(a)==ref$n,all(z$n==ref$n))
  z$archive_BIC <- ref$BIC
  z$archive_eligible <- oldpass
  z$BIC_minus_archive <- z$BIC-ref$BIC
  z$same_population <- FALSE
  z$labels_matched <- NA_integer_
  z$max_assigned_probability_error <- NA_real_
  for(i in which(z$posterior_valid)) {
    local <- readRDS(sprintf("private/%s_%02d.rds",m,z$start[i]))
    pp <- local$labels
    stopifnot(local$run$seed==z$seed[i],abs(local$model$BIC-z$BIC[i])<1e-6,
              nrow(pp)==ref$n,!anyDuplicated(pp$hadm_id))
    z$same_population[i] <- setequal(pp$hadm_id,a$hadm_id)
    idx <- match(pp$hadm_id,a$hadm_id)
    z$labels_matched[i] <- sum(pp$trajectory_class==a$trajectory_class[idx],na.rm=TRUE)
    if(z$same_population[i]) z$max_assigned_probability_error[i] <-
      max(abs(pp$assigned_probability-a$assigned_probability[idx]))
  }
  z$hit <- z$same_population & z$labels_matched==ref$n &
      abs(z$BIC_minus_archive)<.001 & z$passes_quality==oldpass
  z$hit_converged <- z$hit & z$converged
  if ("convergence" %in% names(ref)) {
    z$archive_convergence <- ref$convergence
    z$hit_same_convergence <- z$hit & z$final_conv==ref$convergence
  }
  h <- which(z$hit)
  b <- which(z$min_eligible)
  r <- which(z$min_converged)
  best_hit <- if(length(h)) h[1L] else NA_integer_
  if(!length(b)) b <- NA_integer_
  if(!length(r)) r <- NA_integer_
  report[[m]] <- data.frame(marker=m,n=ref$n,k=z$k[1],archive_BIC=ref$BIC,
              archive_eligible=oldpass,all_starts=nrow(z),hits=sum(z$hit),
              converged_hits=sum(z$hit_converged),
              random_hits=sum(z$hit & z$initialization=="random_one"),
              systematic_hits=sum(z$hit & z$initialization!="random_one"),
              first_matching_start=z$start[best_hit],first_matching_solution=z$solution[best_hit],
              first_matching_abs_pp_error=z$max_assigned_probability_error[best_hit],
              best_converged_hit=z$hit[r],best_converged_start=z$start[r],
              best_converged_BIC=z$BIC[r],best_converged_matched=z$labels_matched[r],
              best_eligible_hit=z$hit[b],best_eligible_start=z$start[b],best_eligible_BIC=z$BIC[b],
              best_eligible_BIC_delta=z$BIC_minus_archive[b],
              best_eligible_labels_matched=z$labels_matched[b])
  checks[[m]] <- z
  solutions[[m]] <- do.call(rbind,lapply(split(z,z$solution),function(s)
    data.frame(marker=m,solution=s$solution[1],starts=nrow(s),converged=sum(s$converged),
                  eligible=sum(s$passes_quality),hits=sum(s$hit),min_BIC_delta=min(s$BIC_minus_archive),
                  max_BIC_delta=max(s$BIC_minus_archive),matched=min(s$labels_matched),
                  n=ref$n,best_converged=any(s$min_converged),best_eligible=any(s$min_eligible))))
}
for (name in c("report","checks","solutions")) {
  dat <- do.call(rbind,get(name))
  write.csv(dat,file.path("summary",paste0("audit_",name,".csv")),row.names=FALSE,na="")
}
message("All 180 starts compared after freezing the independent rankings.")
