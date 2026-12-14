# Composite figures using only complete-case refits, no archived curves.
# ROC vertices remain in memory. All published curves exclude thresholds with individual scores.
render_prediction_figures <- function(result,fig) {
  linecols <- c(benchmark_meld_na="#12688E",current_meld_na_wbc="#BB5423",
                dynamic_change="#137661",clinical_dynamic="#74438C",
                treat_all="#627486",treat_none="#1A2835")
  captions <- c("MELD-Na alone","Current","Two-window","Extended","Treat all","Treat none")
  marker <- c(21,22,24,23,NA,NA)
  dashes <- c(1,2,5,1,4,3)
  names(captions)<-names(marker)<-names(dashes)<-names(linecols)
  ink <- "#172D3A";muted <- "#425B6A";grid <- "#DFE7EB"
  W <- 624;H <- 297
  draw <- function(kind){
    par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend="butt",ljoin="round",xpd=NA)
    plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
    lab <- function(x,y,t,col=ink,sz=9.1,bold=FALSE,adj=.5,srt=0)
        text(x,y,t,col=col,cex=sz/10,font=if(bold)2 else 1,adj=c(adj,.5),srt=srt)
    panel <- function(h,j){
      lo <- 38+(j-1)*200;hi <- lo+174
      top <- 42;bottom <- 216
      range <- if(kind=="dca")list(x=c(.05,.80),y=c(-.10,.4)) else list(x=c(0,1),y=c(0,1))
      x <- function(q)lo+diff(c(lo,hi))*(q-range$x[1])/diff(range$x)
      y <- function(q)bottom-(bottom-top)*(q-range$y[1])/diff(range$y)
      ticksx <- if(kind=="dca")c(.05,seq(.2,.8,.2)) else seq(0,1,.2)
      ticksy <- if(kind=="dca")seq(-.1,.4,.1) else seq(0,1,.2)
      X <- function(q)formatC(q,digits=1,format="f")
      ticks <- if(kind=="dca")paste0(round(100*ticksx),"%") else X(ticksx)
      lab(lo,12,LETTERS[j],ink,12,TRUE,adj=0)
      lab(lo+16,12,paste0(h," hours"),ink,11.5,TRUE,adj=0)
      group <- function(tb)tb[tb$landmark_h==h & tb$scenario=="strict_median",,drop=FALSE]
      perf <- group(result$performance)
      lab(lo+16,27,paste0("N = ",perf$n[1],"    /    ",perf$events[1]," deaths"),muted,9,FALSE,0)
      segments(lo,y(ticksy),hi,y(ticksy),col=grid,lwd=.7)
      segments(x(ticksx),top,x(ticksx),bottom,col=grid,lwd=.7)
      if(kind!="dca") segments(lo,bottom,hi,top,col="#8494A0",lwd=1.1,lty=3)
      df <- group(result[[kind]])
      models <- names(linecols)[names(linecols)%in%df$model]
      # Render the reference policies behind the fitted curves.
      if(kind=="dca")models <- c("treat_all","treat_none",setdiff(models,c("treat_all","treat_none")))
      clip(lo,hi,bottom,top)
      for(nm in models){
        r <- df[df$model==nm,,drop=FALSE]
        clr <- linecols[[nm]]
        lt <- dashes[[nm]]
        if(kind=="roc_internal"){
          lines(x(r$fpr),y(r$tpr),col=clr,lty=1,lwd=1.25)
        }else if(kind=="calibration"){
          lines(x(r$predicted_risk),y(r$observed_risk),col=clr,lty=lt,lwd=1.3)
          points(x(r$predicted_risk),y(r$observed_risk),col=clr,bg="white",pch=marker[[nm]],lwd=1.2,cex=.82)
        }else{
          lines(x(r$threshold),y(r$net_benefit),col=clr,lty=lt,
                lwd=if(nm%in%c("treat_all","treat_none"))1.25 else 1.65)
        }
      }
      clip(0,W,H,0)
      segments(lo,bottom,hi,bottom,col=muted,lwd=.9)
      segments(lo,top,lo,bottom,col=muted,lwd=.9)
      segments(x(ticksx),bottom,x(ticksx),bottom+3,col=muted,lwd=.8)
      lab(x(ticksx),bottom+10,ticks,muted,8.8)
      if(j==1L){
        segments(lo-3,y(ticksy),lo,y(ticksy),col=muted,lwd=.8)
        lab(lo-5,y(ticksy),X(ticksy),muted,8.6,adj=1)
      }
    }
    for(j in 1:3)panel(24*j,j)
    lab(8,129,switch(kind,roc_internal="Sensitivity",calibration="Observed mortality",dca="Net benefit"),ink,9.7,srt=90)
    lab(W/2,243,switch(kind,roc_internal="1 - specificity",calibration="Predicted probability of death",dca="Risk threshold"),ink,9.7)
    k <- if(kind=="dca")6 else 4
    weights <- if(k==6) c(117,78,97,85,79,80) else c(115,80,100,85)
    start <- (W-sum(weights))/2+c(0,cumsum(head(weights,-1)))
    for(i in seq_len(k)){
      xx <- start[i];yy <- 263
      segments(xx,yy,xx+20,yy,col=linecols[i],lwd=1.55,lty=if(kind=="roc_internal")1 else dashes[i])
      if(kind=="calibration") points(xx+10,yy,pch=marker[i],col=linecols[i],bg="white",cex=.82,lwd=1.1)
      lab(xx+24,yy,captions[i],ink,9.2,FALSE,0)
    }
    lab(W/2,285,switch(kind,
      roc_internal="Apparent discrimination through day 90. The diagonal indicates chance discrimination.",
      calibration="Points show observed and mean predicted risks in tenths of model-specific risk. The diagonal indicates ideal calibration.",
      dca="The vertical scale is limited to -0.10 to 0.40. The treat-all curve continues below the displayed range."),muted,8.6)
  }
  render <- function(name,kind,format){
    f <- file.path(fig,paste0(name,".",format))
    if (format=="pdf"){
      if(capabilities("cairo"))cairo_pdf(f,width=W/72,height=H/72,pointsize=10,family="sans")
      else pdf(f,width=W/72,height=H/72,pointsize=10,useDingbats=FALSE)
    } else {
      png(f,width=W/72,height=H/72,units="in",res=300,pointsize=10,bg="white",
          type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
    }
    on.exit(dev.off())
    draw(kind)
  }
  stems <- c(roc_internal="Figure_4_ROC",calibration="Figure_5_calibration",dca="Figure_S3_DCA")
  for(k in names(stems))for(format in c("pdf","png"))render(stems[k],k,format)
}

