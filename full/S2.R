here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("revision")
d <- read.csv("traj/Table_03_trajectory_observed_means.csv")
order_markers <- c("bilirubin_total","inr","creatinine","meld_na","platelet","sodium","wbc")
titles <- c("Total bilirubin (mg/dL)","INR (unitless)","Creatinine (mg/dL)","MELD-Na (points)",
            "Platelets (10\u2079/L)","Sodium (mmol/L)","White blood cells (10\u2079/L)")
K <- c(3,2,2,3,4,2,3)
ticks <- list(c(0,5,10,15),seq(1.2,2.8,.4),seq(1,3.5,.5),seq(12,27,3),
              seq(100,400,100),seq(128,138,2),seq(5,25,5))
limits <- list(c(0,18),c(1.2,2.8),c(.65,3.55),c(10.8,27),c(40,400),c(128,138.6),c(5,25))
stopifnot(nrow(d)==57, setequal(unique(d$marker),order_markers),
          all(is.finite(d$mean_value)), all(is.finite(d$se_value)),
          all(d$se_value>=0), all(d$n>1), sum(d$n)==9900,
          all(d$window_label==c("0-24 h","24-48 h","48-72 h")[d$time+1L]))
ink <- "#162F42"
axis_col <- "#374F60"
grid_col <- "#D9E2E5"
colors <- c("#00699B","#BD4A00","#007A5C","#75459D")
shapes <- c(21,22,24,23)
W <- 504
H <- 565

label <- function(x,y,txt,size=8.7,col=ink,bold=FALSE,align=0) {
  text(x,y,txt,cex=size/10,col=col,font=if(bold) 2 else 1,adj=c(align,.5))
}
glyph <- function(x,y,k) {
  points(x,y,pch=shapes[k],cex=c(.91,.88,1.06,1.03)[k],
         bg=colors[k],col=colors[k],lwd=.75)
}
panel <- function(i) {
  z <- d[d$marker==order_markers[i],]
  stopifnot(nrow(z)==3*K[i],setequal(z$trajectory_class,seq_len(K[i])),
            all(table(z$trajectory_class,z$time)==1L),all(z$time %in% 0:2))
  x0 <- if(i%%2L==1L) 8 else 260
  x1 <- if(i==7L || i%%2L==0L) 496 else 244
  y0 <- 2+((i-1L)%/%2L)*135
  left <- x0+23
  right <- x1-3
  top <- y0+24
  base <- y0+111
  lim <- limits[[i]]
  stopifnot(min(z$mean_value-z$se_value)>lim[1],max(z$mean_value+z$se_value)<lim[2])
  y <- function(v) base-(base-top)*(v-lim[1])/diff(lim)
  x <- seq(left+21,right-21,length.out=3)

  # Class numbers use color and shape. The x offsets separate coincident error bars.
  label(x0,y0+11,LETTERS[i],11.3,ink,TRUE)
  label(x0+14,y0+11,titles[i],9.4,ink,TRUE)
  legend_left <- x1-19*K[i]-2
  stopifnot(x0+14+strwidth(titles[i],font=2,cex=.94)<legend_left-25)
  label(legend_left-3,y0+11,"Class",8.0,axis_col,FALSE,1)
  for(k in seq_len(K[i])) {
    xx <- legend_left+19*(k-1)+4
    glyph(xx,y0+11,k)
    label(xx+6,y0+11,k,8.3,axis_col)
  }
  yt <- ticks[[i]]
  segments(left,y(yt),right,y(yt),col=grid_col,lwd=.75)
  segments(left,top,left,base,col=axis_col,lwd=.9)
  segments(left,base,right,base,col=axis_col,lwd=.9)
  segments(left-2.5,y(yt),left,y(yt),col=axis_col,lwd=.9)
  label(left-5,y(yt),if(i %in% c(2L,3L)) sprintf("%.1f",yt) else yt,8.3,axis_col,FALSE,1)
  segments(x,base,x,base+2.5,col=axis_col,lwd=.85)
  label(x,base+10,c("0\u201324 h","24\u201348 h","48\u201372 h"),8.6,axis_col,FALSE,.5)
  for(k in seq_len(K[i])) {
    r <- z[z$trajectory_class==k,]
    r <- r[order(r$time),]
    xx <- x+(k-(K[i]+1)/2)*5
    yy <- y(r$mean_value)
    hi <- y(r$mean_value+r$se_value)
    lo <- y(r$mean_value-r$se_value)
    lines(xx,yy,col=colors[k],lwd=1.4)
    segments(xx,hi,xx,lo,col=colors[k],lwd=1.05)
    segments(xx-2,hi,xx+2,hi,col=colors[k],lwd=1.05)
    segments(xx-2,lo,xx+2,lo,col=colors[k],lwd=1.05)
    glyph(xx,yy,k)
  }
}
draw <- function(fmt) {
  file <- file.path(plots,paste0("Figure_S2_all_trajectories",".",fmt))
  if(fmt=="pdf") {
    if(capabilities("cairo")) cairo_pdf(file,width=W/72,height=H/72,pointsize=10,bg="white")
    else pdf(file,width=W/72,height=H/72,pointsize=10,bg="white")
  } else
  png(file,width=W/72,height=H/72,units="in",res=300,pointsize=10,bg="white",
      type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend="butt",family="sans")
  plot.new()
  plot.window(xlim=c(0,W),ylim=c(H,0))
  for (i in seq_along(order_markers)) panel(i)
  segments(8,541,496,541,col="#AFC6CF",lwd=1)
  label(8,552,"Observed means \u00b1 1 SE by time since admission. Horizontal offsets separate classes within each window.",
        8.7,axis_col)
}
for(fmt in c("png","pdf")) draw(fmt)
