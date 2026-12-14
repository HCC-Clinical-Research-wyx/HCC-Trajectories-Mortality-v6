# Lock rankings before any comparison with the archived solutions.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
setwd(here)
tab <- do.call(rbind,lapply(1:3,function(i) read.csv(sprintf("summary/worker_%d.csv",i))))
markers <- c("inr","platelet","wbc")
stopifnot(nrow(tab)==180L, setequal(unique(tab$marker),markers),
          !anyDuplicated(tab[c("marker","start")]),all(table(tab$marker)==60L),
          all(tab$start %in% 1:60),
          all(tab$seed==820000+1000*match(tab$marker,markers)+tab$start))
tab <- tab[order(match(tab$marker,markers),tab$start),]
select_min <- function(bic,mask) {
  keep <- which(mask & is.finite(bic))
  if(!length(keep)) return(NA_integer_)
  keep[which(bic[keep] <= min(bic[keep])+1e-5)[1]]
}
basename_for <- function(m,j) sprintf("private/%s_%02d.rds",m,j)
summary_rows <- modes <- full <- list()
for (m in markers) {
  x <- tab[tab$marker==m,]
  x$solution <- NA_integer_
  labels <- list()
  representatives <- integer()
  for(i in which(x$posterior_valid)) {
    obj <- readRDS(basename_for(m,x$start[i]))
    stopifnot(nrow(obj$labels)==x$n[i],!anyDuplicated(obj$labels$hadm_id),
              obj$run$seed==x$seed[i],abs(obj$model$BIC-x$BIC[i])<1e-6)
    ordered <- obj$labels$trajectory_class[order(obj$labels$hadm_id)]
    same <- which(vapply(labels,identical,logical(1),y=ordered) &
                  abs(x$BIC[i]-x$BIC[representatives])<.001)
    if(length(same)==0L) {
      representatives <- c(representatives,i)
      labels[[length(labels)+1L]] <- ordered
      same <- length(representatives)
    }
    x$solution[i] <- same[1]
  }
  raw <- select_min(x$BIC,x$converged)
  eligible <- select_min(x$BIC,x$passes_quality)
  x$min_converged <- seq_len(nrow(x)) %in% raw
  x$min_eligible <- seq_len(nrow(x)) %in% eligible
  x$selected_solution <- !is.na(eligible) & !is.na(x$solution) & x$solution==x$solution[eligible]
  for (g in seq_along(representatives)) {
    sel <- x[which(x$solution==g),]
    ix <- select_min(sel$BIC,sel$converged)
    if (is.na(ix)) ix <- which.min(sel$BIC)
    modes[[length(modes)+1L]] <- data.frame(marker=m,solution=g,k=sel$k[1],n=sel$n[1],
                  starts=nrow(sel),converged=sum(sel$converged),eligible=sum(sel$passes_quality),
                  random_starts=sum(sel$initialization=="random_one"),
                  kmeans_starts=sum(sel$initialization!="random_one"),
                  representative_start=sel$start[ix],min_BIC=min(sel$BIC),max_BIC=max(sel$BIC),
                  smallest_class_pct=sel$smallest_class_pct[ix],mean_pp=sel$mean_pp[ix],
                  entropy=sel$entropy[ix],min_converged=any(sel$min_converged),min_eligible=any(sel$min_eligible))
  }
  summary_rows[[m]] <- data.frame(marker=m,n=x$n[1],k=x$k[1],starts=nrow(x),converged=sum(x$converged),
             eligible=sum(x$passes_quality),distinct_solutions=length(unique(na.omit(x$solution))),
             distinct_converged=length(unique(x$solution[x$converged])),
             distinct_eligible=length(unique(x$solution[x$passes_quality])),
             best_converged_start=x$start[raw],best_converged_BIC=x$BIC[raw],
             best_converged_passes=x$passes_quality[raw],
             best_eligible_start=x$start[eligible],best_eligible_BIC=x$BIC[eligible],
             best_eligible_min_pct=x$smallest_class_pct[eligible],best_eligible_pp=x$mean_pp[eligible],
             best_eligible_entropy=x$entropy[eligible],
             best_eligible_repeated=sum(x$selected_solution & x$passes_quality),
             best_eligible_random=sum(x$selected_solution & x$passes_quality & x$initialization=="random_one"),
             best_eligible_kmeans=sum(x$selected_solution & x$passes_quality & x$initialization!="random_one"))
  full[[m]] <- x
}
files <- c("summary/selection.csv","summary/solutions.csv","summary/starts.csv")
for(i in 1:3) {
  items <- list(summary_rows,modes,full)[[i]]
  write.csv(do.call(rbind,items),files[i],row.names=FALSE,na="")
}
md <- tools::md5sum(c("protocol.md","search.R","rank.R",files))
write.csv(data.frame(file=names(md),md5=as.character(md)),"summary/frozen_checksums.csv",row.names=FALSE)
message("Independent rankings frozen for ",nrow(tab)," starts.")
