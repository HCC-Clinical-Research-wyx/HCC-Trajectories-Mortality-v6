here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("clinical")
liver <- read.csv("summary/liver_sensitivity.csv", stringsAsFactors = FALSE)
renal <- read.csv("summary/renal_sensitivity.csv", stringsAsFactors = FALSE)
markers <- c(bilirubin_total = "Total bilirubin", inr = "INR", creatinine = "Creatinine",
             sodium = "Sodium", meld_na = "MELD-Na")
scenarios <- c(original_clinical = "Clinical model",
               adjust_liver = "Adjust for liver procedure",
               exclude_liver = "No liver procedure code",
               exclude_early_rrt = "No recorded RRT")
select_rows <- function(x, name, which_scenarios, level) {
  z <- x[x$marker == name & x$scenario %in% which_scenarios & x$class == level, ]
  stopifnot(nrow(z)==length(which_scenarios),setequal(which_scenarios,z$scenario),
            all(z$status=="ok"),all(z$ref==1))
  z[match(which_scenarios,z$scenario), ]
}
series <- lapply(names(markers), function(m) {
  highest <- max(liver$class[liver$marker==m & liver$scenario=="original_clinical"])
  s <- select_rows(liver, m, names(scenarios)[1:3], highest)
  if (m %in% c("creatinine", "meld_na")) {
    r <- select_rows(renal, m, names(scenarios)[c(1,4)], highest)
    checks <- c("n","events","OR","low95","high95")
    stopifnot(max(abs(as.numeric(r[1,checks])-as.numeric(s[1,checks])))<1e-8)
    s <- rbind(s,r[2,])
  }
  s
})
d <- do.call(rbind, series)
stopifnot(nrow(d)==17, all(d$N_before-d$excluded==d$n), all(d$events<=d$n),
          all(d$low95<d$OR), all(d$OR<d$high95), all(d$low95>.15), all(d$high95<25),
          all(abs(log(d$low95)+log(d$high95)-2*log(d$OR))<1e-6))
W <- 540
H <- 481
ink <- "#162F42"
muted <- "#415A69"
blue <- "#005F68"
hair <- "#B8C9CE"
grey <- "#F1F5F7"

# Coordinates are typographic points with the origin at the upper left.
label <- function(x,y,s,size=9.5,col=ink,bold=FALSE,align=0,maxw=Inf) {
  face <- if (bold) 2 else 1
  width <- strwidth(as.character(s),cex=size/10,font=face)
  if (any(width>maxw) || any(x-align*width<0) || any(x+(1-align)*width>W))
    stop("A clinical plot label exceeds its allocated space.")
  text(x,y,labels=s,cex=size/10,col=col,font=face,adj=c(align,.5))
}
rule <- function(x,y,u,v=y,col=hair,lwd=.85,lty=1)
  segments(x,y,u,v,col=col,lwd=lwd,lty=lty)

plot_sensitivity <- function(fmt) {
  file <- file.path(plots,paste0("Additional_treatment.",fmt))
  if (fmt=="pdf") {
    if (capabilities("cairo")) {
      cairo_pdf(file,width=W/72,height=H/72,pointsize=10,family="sans")
    } else {
      pdf(file,width=W/72,height=H/72,pointsize=10,family="Helvetica",useDingbats=FALSE)
    }
  } else {
    png(file,width=W/72,height=H/72,units="in",res=432,pointsize=10,bg="white",
        type=if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  }
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend="butt",family="sans")
  plot.new()
  plot.window(xlim=c(0,W),ylim=c(H,0))
  label(13,18,"Sensitivity analyses of 90-day mortality by trajectory class",14.3,ink,TRUE)
  label(13,37,"Among inpatients alive at 72 hours, each contrast compares the highest mean level with the lowest (class 1).",9.6,muted)
  rect(12,50,528,71,col=grey,border=NA)
  left <- 258
  right <- 424
  scale_x <- function(x) left+(right-left)*log(x/.15)/log(25/.15)
  label(15,60.5,"Trajectory",9.3,ink,TRUE)
  label(91,60.5,"Analysis",9.3,ink,TRUE)
  label(224,60.5,"Deaths / N",9.3,ink,TRUE,.5)
  label((left+right)/2,60.5,"Odds ratio (log scale)",9.3,ink,TRUE,.5)
  label(525,60.5,"Adjusted OR (95% CI)",9.3,ink,TRUE,1)
  rule(12,71,528,col=blue,lwd=1.25)
  y <- 84+16.5*(seq_len(nrow(d))-1)+6*(match(d$marker,names(markers))-1)
  end <- tail(y,1)+12
  break_id <- which(diff(match(d$marker,names(markers)))!=0L)
  cuts <- (y[break_id]+y[break_id+1])/2
  rule(12,cuts,528)
  ticks <- c(.2,.5,1,2,5,10,20)
  rule(scale_x(ticks),72,scale_x(ticks),end,"#D5E0E2",.62)
  rule(scale_x(1),72,scale_x(1),end,muted,1.25,2)
  for (m in names(markers)) {
    k <- d$marker==m
    loc <- mean(y[k])
    label(15,loc-6,markers[m],9.7,ink,TRUE,maxw=71)
    label(15,loc+7,sprintf("Class %d vs 1",unique(d$class[k])),9.0,muted)
  }
  label(224,y,sprintf("%d / %d",d$events,d$n),9.2,muted,FALSE,.5,52)
  for (i in seq_along(scenarios)) {
    idx <- d$scenario==names(scenarios)[i]
    z <- d[idx,]
    ys <- y[idx]
    main <- i==1
    col <- if (main) ink else blue
    label(91,ys,scenarios[i],9.1,col,main,0,110)
    rule(scale_x(z$low95),ys,scale_x(z$high95),ys,col,if (main) 1.9 else 1.35)
    for (bound in list(z$low95,z$high95)) rule(scale_x(bound),ys-2.5,scale_x(bound),ys+2.5,col,1)
    points(scale_x(z$OR),ys,pch=c(22,21,24,23)[i],cex=.99,lwd=1.25,col=col,
           bg=if(main || i==4) col else "white")
    label(525,ys,sprintf("%.2f (%.2f to %.2f)",z$OR,z$low95,z$high95),9.2,ink,main,1,94)
  }
  rule(left,end,right,col=muted,lwd=1)
  rule(scale_x(ticks),end,scale_x(ticks),end+3,muted,1)
  label(scale_x(ticks),end+11,ticks,8.8,muted,FALSE,.5)
  label(left,end+25,"Lower odds",9.1,blue,TRUE)
  label(right,end+25,"Higher odds",9.1,blue,TRUE,1)
  rule(12,end+36,528,col=blue,lwd=1.1)
  label(13,end+49,"All models adjust for age, sex, cirrhosis, viral hepatitis, alcohol-related liver disease, diabetes, chronic kidney disease",9,muted)
  label(13,end+62,"and metastatic cancer. The 72-hour window applies to liver resection or destruction codes and recorded renal",9,muted)
  label(13,end+75,"replacement therapy (RRT). Deaths and sample sizes include all trajectory classes in each model.",9,muted)
}
for (fmt in c("pdf","png")) plot_sensitivity(fmt)
