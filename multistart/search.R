# Run this file with argument 1, 2 or 3. Only the rebuilt analysis table is used.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
setwd(here)
dir.create("summary",showWarnings=FALSE)
dir.create("private",showWarnings=FALSE)
work <- Sys.getenv("HCC_REBUILD_WORK","D:/HCC_rebuild_work")
source(file.path(Sys.getenv("LCMM_DIR",file.path(here,"..","lcmm")),"lcmm_model.R"))
job <- as.integer(commandArgs(TRUE)[1])
stopifnot(job %in% 1:3)
k_by_marker <- c(inr=2L,platelet=4L,wbc=3L)
read_input <- function() {
  f <- file.path(work,"lab","analytic_hcc_dynamic_features.csv.gz")
  file_fields <- function(x) {
    g <- gzfile(x,"rt")
    on.exit(close(g))
    names(read.csv(g,nrows=0))
  }
  cols <- file_fields(f)
  need <- c("subject_id","hadm_id","admittime","dischtime","deathtime","icd_code",
            "icd_version","strict_hcc",
            unlist(lapply(names(k_by_marker),function(m) paste0(m,c("_w0_24","_w24_48","_w48_72"),"_median"))))
  stopifnot(all(need %in% cols))
  con <- gzfile(f,"rt")
  on.exit(close(con))
  z <- read.csv(con,colClasses=ifelse(cols %in% need,NA_character_,"NULL"),
                stringsAsFactors=FALSE,na.strings=c("", "NA", "NULL","NaN"))
  eligible <- tolower(z$strict_hcc) %in% c("true","1") & z$icd_version==10 & gsub("[.]","",z$icd_code)=="C220"
  risk <- make_risk_set(z[eligible,])
  risk[,setdiff(names(risk),c("deathtime","admittime","dischtime","icd_code","icd_version","strict_hcc"))]
}
systematic <- function(d,k,weight) {
  by_id <- split(seq_len(nrow(d)),d$hadm_num)
  stats <- t(vapply(by_id,function(ix) {
    y <- d$z[ix]; t <- d$time[ix]
    c(mean(y),cov(t,y)/var(t),sd(y))
  },numeric(3)))
  x <- sweep(scale(stats),2,weight,"*")
  x <- x[,weight>0,drop=FALSE]
  km <- kmeans(x,k,iter.max=100,nstart=1)
  counts <- tabulate(km$cluster,nbins=k)
  indices <- match(as.character(d$hadm_num),names(by_id))
  grp <- km$cluster[indices]
  means <- matrix(0,k,3L)
  residual <- numeric(nrow(d))
  for (g in seq_len(k)) {
    ix <- which(grp==g)
    y <- d$z[ix]; tt <- d$time[ix]
    mu <- vapply(0:2,function(t) mean(y[tt==t]),numeric(1))
    mu[!is.finite(mu)] <- mean(y)
    means[g,] <- solve(cbind(1,0:2,(0:2)^2),mu)
    residual[ix] <- y-mu[tt+1L]
  }
  avg <- vapply(by_id,function(ix) mean(residual[ix]),numeric(1))
  s2 <- max(sum((residual-avg[indices])^2)/(nrow(d)-nrow(x)),1e-5)
  v <- vapply(seq_len(k),function(g) {
    ix <- which(km$cluster==g)
    max(mean(avg[ix]^2-s2/lengths(by_id)[ix]),.001)
  },numeric(1))
  start <- as.numeric(c(log(counts[-k]/counts[k]),means,v[k],sqrt(v[-k]/v[k]),sqrt(s2)))
  stopifnot(all(is.finite(start)),length(start)==5*k)
  start
}
weights <- rbind(c(1,0,0),c(1,.5,.5),c(1,1,1),c(1,2,1))
execute <- function(m,i,j,k,d,one,risk) {
  seed <- 820000L + 1000L*i + j
  set_rng(seed)
  method <- if(j<=48L) "random_one" else paste0("kmeans_",1L+(j-49L)%/%3L)
  ans <- data.frame(marker=m,k=k,n=one$ns,start=j,seed=seed,initialization=method,
                    initial_conv=NA_integer_,initial_iter=NA_integer_,initial_loglik=NA_real_,
                    final_conv=NA_integer_,final_iter=NA_integer_,loglik=NA_real_,BIC=NA_real_,
                    smallest_class_pct=NA_real_,mean_pp=NA_real_,entropy=NA_real_,
                    posterior_valid=FALSE,converged=FALSE,passes_quality=FALSE,status="start_error")
  first <- tryCatch(if(j<=48L) fit_random(d,k,one,25L) else {
    start <- systematic(d,k,weights[1L+(j-49L)%/%3L,])
    fit_vector(d,k,start,25L)
  },error=function(e) NULL)
  if (is.null(first)) return(ans)
  ans$initial_conv <- first$conv
  ans$initial_iter <- first$niter
  ans$initial_loglik <- first$loglik
  ans$status <- "invalid_preliminary"
  if (!all(is.finite(first$best)) || length(first$best)!=5*k) return(ans)
  ans$status <- "optimization_error"
  fit <- tryCatch(fit_vector(d,k,unname(first$best),200L),error=function(e) NULL)
  if (is.null(fit)) return(ans)
  ans$final_conv <- fit$conv
  ans$final_iter <- fit$niter
  ans$loglik <- fit$loglik
  ans$BIC <- fit$BIC
  ans$status <- "invalid_posterior"
  pp <- tryCatch(posterior_summary(fit,d), error=function(e) NULL)
  if (is.null(pp) || !is.finite(fit$BIC)) return(ans)
  ans$posterior_valid <- TRUE
  ans$smallest_class_pct <- pp$min_size
  ans$mean_pp <- pp$overall
  ans$entropy <- pp$entropy
  ans$converged <- fit$conv==1L
  ans$passes_quality <- ans$converged && pp$min_size>=5 && pp$overall>=.65
  ans$status <- if (!ans$converged) "nonconverged" else if (!ans$passes_quality) "quality_failure" else "eligible"
  local <- list(model=fit,labels=data.frame(hadm_id=risk$hadm_id[match(pp$id,risk$hadm_num)],
                trajectory_class=pp$labels,assigned_probability=apply(pp$p,1,max)),
                class_summary=pp$summary,run=ans)
  saveRDS(local,file.path("private",sprintf("%s_%02d.rds",m,j)))
  ans
}
risk <- read_input()
results <- list()
for (i in seq_along(k_by_marker)) {
  m <- names(k_by_marker)[i]
  d <- long_data(risk,m)
  one <- fit_one(d)
  stopifnot(one$conv==1)
  for (j in seq(job,60L,by=3L)) {
    row <- suppressWarnings(execute(m,i,j,k_by_marker[i],d,one,risk))
    results[[length(results)+1L]] <- row
    write.csv(do.call(rbind,results),file.path("summary",sprintf("worker_%d.csv",job)),
              row.names=FALSE,na="")
    if(length(results)%%10L==0L) message("Worker ",job,": ",length(results)," of 60 fits")
  }
}
