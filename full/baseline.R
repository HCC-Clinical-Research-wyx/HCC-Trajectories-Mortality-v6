# Table 1 and Supplementary Figure S1. All baseline inputs come from the new extract.
# To compare the final aggregates with the historical export, set HCC_AUDIT=1.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
check_archive <- identical(Sys.getenv("HCC_AUDIT","0"),"1")
if (check_archive) archive <- normalizePath(Sys.getenv("HCC_ZIP","trusted_study_archive.zip"),mustWork=TRUE)
output("baseline")
patients <- read_data("analytic_strict_hcc_dynamic_features")
day90 <- patients$death_90d
stopifnot(nrow(patients)==cohort_audit()$index_admissions, sum(day90)==cohort_audit()$death_90d, all(day90 %in% c(0,1)),
          !anyNA(patients$subject_id), !anyDuplicated(patients$subject_id),
          all(patients$gender %in% c("F","M")))
lab_names <- c("meld_na_w0_24",paste0(c("bilirubin_total","inr","creatinine","sodium","wbc","platelet"),"_w0_24_median"))
factors <- c("cirrhosis","viral_hepatitis","alcohol_liver","diabetes","chronic_kidney","metastatic_cancer")
patients$female <- as.integer(patients$gender=="F")
for(k in factors) patients[[k]] <- as.integer(patients[[k]]=="True")
predictors <- c("age",lab_names,"female",factors)
display <- c("Age",paste0(c("MELD-Na","Total bilirubin","INR","Creatinine","Sodium","WBC","Platelet"),", 0-24 h"),
             "Female","Cirrhosis","Viral hepatitis","Alcohol liver disease","Diabetes","Chronic kidney disease",
             "Metastatic cancer")
summarize <- function(x,binary) {
  if (binary) return(sprintf("%d (%.1f%%)",sum(x),100*mean(x)))
  q <- quantile(x,c(.5,.25,.75),type=7,names=FALSE)
  sprintf("%.2f [%.2f, %.2f]",q[1],q[2],q[3])
}
# Two-sided Mann-Whitney normal approximation with tie and continuity
# corrections. Direct survival-tail evaluation avoids cancellation for tiny p.
rank_p <- function(a,b) {
  n <- length(a); m <- length(b); N <- n+m
  z <- rank(c(a,b),ties.method="average")
  u <- sum(z[seq_len(n)]) - n*(n+1)/2
  t <- as.double(table(z))
  sd_rank <- sqrt(n*m/12*(N+1-sum(t^3-t)/(N*(N-1))))
  statistic <- (abs(u-n*m/2)-0.5)/sd_rank
  result <- 2*pnorm(max(0,statistic),lower.tail=FALSE)
  # Independent check against the R two-sample test at absolute precision.
  reference <- wilcox.test(a,b,exact=FALSE,correct=TRUE)$p.value
  stopifnot(is.finite(result),abs(result-reference)<1e-12)
  result
}
baseline <- function(i) {
  x <- patients[[predictors[i]]]
  use <- is.finite(x)
  a <- x[use & day90==0L]
  b <- x[use & day90==1L]
  bin <- i>8L
  if (bin) {
    # Reproduce the original standardization for binary features: use the
    # arithmetic mean of the two prevalences, without weighting by group size.
    stopifnot(all(x[use] %in% c(0,1)))
    avg <- (mean(a)+mean(b))/2
    den <- sqrt(avg*(1-avg))
    p <- chisq.test(x[use],day90[use],correct=FALSE)$p.value
  } else {
    den <- sqrt((var(a)+var(b))/2)
    p <- rank_p(a,b)
  }
  stopifnot(length(a)>1,length(b)>1,den>0,is.finite(p))
  data.frame(variable=display[i],type=if(bin)"binary" else "continuous",
             overall=summarize(x[use],bin),survived_90d=summarize(a,bin),
             died_90d=summarize(b,bin),p=p,
             standardized_difference=(mean(b)-mean(a))/den,
             nonmissing_n=sum(use))
}
tab <- do.call(rbind,lapply(seq_along(predictors),baseline))
save_table <- function(x,file)write.csv(x,paste0(file,".csv"),row.names=FALSE,na="")
base_name <- "Table_13_baseline_by_90d_mortality"
matrix_name <- "Table_13_baseline_spearman_correlations"
save_table(tab,base_name)
denoms <- data.frame(variable=display,overall=tab$nonmissing_n,
                     survived_90d=colSums(!is.na(patients[day90==0,predictors])),
                     died_90d=colSums(!is.na(patients[day90==1,predictors])))
stopifnot(all(denoms$overall==denoms$survived_90d+denoms$died_90d))
save_table(denoms,"Table_1_observed_denominators")
values <- as.matrix(patients[,lab_names])
rho <- cor(values,use="pairwise.complete.obs",method="spearman")
counts <- crossprod(!is.na(values))
stopifnot(all(is.finite(rho)),isSymmetric(rho),isSymmetric(counts),
          max(abs(diag(rho)-1))<1e-12,all(diag(counts)==tab$nonmissing_n[2:8]))
pair <- expand.grid(variable_x=lab_names,variable_y=lab_names,stringsAsFactors=FALSE)
pair$spearman_rho <- as.numeric(rho)
save_table(pair,matrix_name)
pair$pairwise_n <- as.integer(counts)
save_table(pair,"Figure_S1_spearman_and_pairwise_n")

# A square matrix with printed coefficients and observed pair counts.
draw_s1 <- function(fmt) {
  W <- 548; H <- 552
  file <- file.path(plots,paste0("Figure_S1_baseline_spearman.",fmt))
  if (fmt=="pdf") {
    if(capabilities("cairo")) cairo_pdf(file,width=W/72,height=H/72,pointsize=10,bg="white")
    else pdf(file,width=W/72,height=H/72,pointsize=10,bg="white")
  } else {
    png(file,width=W/72,height=H/72,units="in",res=400,pointsize=10,bg="white",
        type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
  }
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend="butt",family="sans")
  plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
  ink <- "#162F42"; muted <- "#405B6A"
  labels <- c("MELD-Na","Bilirubin","INR","Creatinine","Sodium","WBC","Platelets")
  col_map <- colorRampPalette(c("#BB5423","#F8FAFB","#12688E"),space="Lab")(401L)
  map <- function(x)col_map[pmin(401L,pmax(1L,1L+round(200*(1+x))))]
  txt <- function(x,y,t,font=1,size=9.8,col=ink,left=.5) {
    text(x,y,t,adj=c(left,.5),cex=size/10,col=col,font=font)
  }
  txt(6,14,"First-day biomarker correlations",2,14,ink,0)
  txt(W-7,14,"0-24 h after admission",2,9.4,"#137661",1)
  segments(6,30,W-7,30,col="#B1C7CF",lwd=1)
  L <- 79; top <- 59; cell <- 65.8
  for(i in seq_along(labels)){
    txt(L+(i-.5)*cell,46,labels[i],2,9.5)
    txt(L-8,top+(i-.5)*cell,labels[i],2,9.5,ink,1)
    for(j in seq_along(labels)){
      x <- L+(j-1)*cell
      y <- top+(i-1)*cell
      v <- rho[i,j]
      rect(x+1,y+1,x+cell-1,y+cell-1,col=map(v),border=NA)
      txt(x+.5*cell,y+cell*.40,sprintf("%.2f",v),2,12.4,
          if(abs(v)>.63)"white" else ink)
      txt(x+.5*cell,y+cell*.65,paste("n =",counts[i,j]),1,8.0,
          if(abs(v)>.63)"white" else ink)
    }
  }
  txt(6,535,"Spearman correlation",2,9.5,ink,0)
  x <- seq(150,W-17,length.out=402L)
  rect(x[-402],529,x[-1]+.1,537,col=col_map,border=NA)
  txt(seq(150,W-17,length.out=5),545,c("-1.0","-0.5","0","0.5","1.0"),1,8.2,muted)
}
for(fmt in c("png","pdf")) draw_s1(fmt)

if (check_archive) {
  read_ref <- function(name) {
    file <- paste0("data/tables/",name,".csv")
    listing <- unzip(archive,list=TRUE)
    n <- listing$Length[listing$Name==file]
    stopifnot(length(n)==1L,n>0,n<1e6)
    f <- unz(archive,file,open="rb")
    on.exit(close(f))
    txt <- rawToChar(readBin(f,"raw",n=n))
    read.csv(text=gsub("\r","",txt,fixed=TRUE),stringsAsFactors=FALSE)
  }
  ref <- read_ref(base_name); sref <- read_ref(matrix_name)
  stopifnot(nrow(tab)==nrow(ref),nrow(pair)==nrow(sref),all(tab$variable==ref$variable),
            all(pair$variable_x==sref$variable_x),all(pair$variable_y==sref$variable_y))
  checks <- data.frame(variable=tab$variable,
     type_same=tab$type==ref$type,overall_same=tab$overall==ref$overall,
     survivors_same=tab$survived_90d==ref$survived_90d,deaths_same=tab$died_90d==ref$died_90d,
     denominator_same=tab$nonmissing_n==ref$nonmissing_n,abs_p_error=abs(tab$p-ref$p),
     relative_p_error=abs(tab$p/ref$p-1),
     abs_smd_error=abs(tab$standardized_difference-ref$standardized_difference))
  save_table(checks,"Table_1_verification")
  delta <- abs(pair$spearman_rho-sref$spearman_rho)
  save_table(data.frame(n_rows=nrow(pair),unique_pairs=sum(lower.tri(rho)),max_abs_error=max(delta),
                      errors_over_1e_10=sum(delta>1e-10)),"Figure_S1_verification")
  stopifnot(all(as.matrix(checks[,2:6])),max(checks$abs_smd_error)<1e-10,
            max(checks$relative_p_error)<1e-8,max(delta)<1e-10)
  message("Archive verification passed for Table 1 and Figure S1.")
}
message("Completed 15 baseline variables and 21 unique pairwise correlations.")


