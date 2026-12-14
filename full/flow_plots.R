here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("revision")
# The only inputs to this script are summary tables. No packages beyond base R are needed.

land <- read.csv("flow/landmark_counts.csv")
traj <- read.csv("flow/trajectory_counts.csv")
rmst <- subset(read.csv("time/adjusted_rmst.csv"), specification == "clinical")
markers <- c(bilirubin_total = "Total bilirubin", inr = "INR", creatinine = "Creatinine",
             sodium = "Sodium", wbc = "WBC", platelet = "Platelets", meld_na = "MELD-Na")
land <- land[order(land$landmark_h), ]
traj <- traj[match(names(markers), traj$marker), ]
rmst <- rmst[order(match(rmst$marker, names(markers)), rmst$class), ]
stopifnot(all(land$landmark_h == c(24,48,72)), length(unique(land$admissions)) == 1L,
          with(land, all(admissions == inpatient_death + postdischarge_known_death +
                         postdischarge_ambiguous + discharged_alive + inpatient_alive)),
          with(land, all(inpatient_alive == missing_current + current_complete)),
          with(land, all(current_complete == missing_previous + n)),
          with(traj, all(n + none + one == inpatient_n & n == two + three)),
          all(traj$inpatient_n == land$inpatient_alive[3]), nrow(rmst) == 12L,
          all(rmst$n == traj$n[match(rmst$marker, traj$marker)]),
          all(rmst$reference == 1), all(rmst$tau_days == 87),
          min(rmst$ci_low) > -50, max(rmst$ci_high) < 30)

# All measurements are in typographic points, with the origin at the top left.
ink <- "#162F42"
muted <- "#415A69"
blue <- "#005F68"
light <- "#E2F2F1"
hair <- "#B8C9CE"
grey <- "#F1F5F7"
W <- 540
draw_file <- function(stem, height, draw, format) {
  out <- file.path(plots, paste0(stem, ".", format))
  if (format == "pdf") {
    if (capabilities("cairo")) {
      cairo_pdf(out, width = W/72, height = height/72, family = "sans", pointsize = 10)
    } else {
      pdf(out, width = W/72, height = height/72, family = "Helvetica",
          pointsize = 10, useDingbats = FALSE)
    }
  } else {
    png(out, width = W/72, height = height/72, units = "in", res = 432,
        type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"),
        pointsize = 10, bg = "white")
  }
  on.exit(dev.off())
  par(mar = rep(0,4), xaxs = "i", yaxs = "i", lend = "butt", xpd = FALSE, family = "sans")
  plot.new()
  plot.window(xlim = c(0,W), ylim = c(height,0))
  draw()
}
label <- function(x, y, lab, size = 10, col = ink, bold = FALSE, align = 0, maxw = Inf) {
  face <- if (bold) 2 else 1
  width <- strwidth(as.character(lab), cex = size/10, font = face)
  if (any(width > maxw) || any(x - align*width < 0) || any(x + (1-align)*width > W))
    stop("Text exceeds allocation: ", paste(lab, collapse = " / "), " width ", max(width))
  text(x, y, labels = lab, adj = c(align,.5), col = col, cex = size/10, font = face)
}
rule <- function(x0, y0, x1, y1 = y0, col = hair, lwd = .85, lty = 1)
  segments(x0, y0, x1, y1, col = col, lwd = lwd, lty = lty)
band <- function(x0,y0,x1,y1,col) rect(x0,y0,x1,y1,col = col,border = NA)
down <- function(x,y,col) polygon(x+c(-3,3,0),y+c(-5,-5,0),col = col,border = NA)
n_pct <- function(n, denom) sprintf("%d (%.1f%%)", n, 100*n/denom)

draw_flow <- function() {
  l <- land
  # The three columns are independent risk sets, all starting with the full cohort.
  orig <- l$admissions[1L]
  cohort <- read.csv(file.path(work,"audit","cohort","cohort_counts.csv"))
  matched <- subset(cohort,definition=="strict")
  stopifnot(nrow(matched)==1L, matched$index_admissions==orig)
  cx <- c(262,362,462)
  band(12,10,528,50,ink)
  label(270,23,sprintf("%d patients with hepatocellular carcinoma",orig),14.2,"white",TRUE,.5)
  label(270,39,sprintf("First admission per patient from %s qualifying MIMIC-IV hospitalizations", format(matched$qualifying_admissions,big.mark=",")),9.6,"white",FALSE,.5)
  rule(cx[2],50,cx[2],59,blue,1.4)
  rule(cx[1],59,cx[3],59,blue,1.4)
  rule(cx,59,cx,66,blue,1.4)
  for (x in cx) down(x,69,blue)
  label(20,78,"Landmark after admission",10.4,ink,TRUE)
  label(cx,78,paste(l$landmark_h,"h"),11.4,blue,TRUE,.5)
  rule(12,88,512,88,blue,1.3)
  row <- function(y, name, nums, tint = NULL, col = ink, strong = FALSE, sz = 10.0) {
    if (!is.null(tint)) band(12,y-10,512,y+10,tint)
    label(20,y,name,sz,col,strong,0,193)
    label(cx,y,nums,sz,col,strong,.5,96)
  }
  row(100,"In-hospital deaths",l$inpatient_death)
  row(118,"Post-discharge deaths by landmark",l$postdischarge_known_death)
  row(136,"Uncertain death timing after discharge*",l$postdischarge_ambiguous)
  row(154,"Discharged and alive at landmark",l$discharged_alive)
  row(174,"Alive and still hospitalized",l$inpatient_alive,light,blue,TRUE,10.5)
  row(195,"Missing current MELD-Na or WBC",l$missing_current)
  row(213,"Both current values available",l$current_complete,grey,ink,TRUE)
  row(232,"Missing previous MELD-Na or WBC",c("Not required",l$missing_previous[-1L]))
  row(253,"Included in prediction models",l$n,ink,"white",TRUE,10.4)
  row(275,"Deaths by day 90, n (%)",n_pct(l$death_90d,l$n),col = muted,sz = 9.8)
  # A separate branch comes from the 72-hour inpatient risk set before lab exclusions.
  rule(481,174,521,174,blue,1.4)
  rule(521,174,521,294,blue,1.4)
  down(521,298,blue)
  band(12,299,528,324,blue)
  label(20,311.5,sprintf("Trajectory analyses among the %d inpatients at 72 h",l$inpatient_alive[3]),11.7,
        "white",TRUE)
  label(20,338,"Biomarker",9.8,ink,TRUE)
  tx <- c(163,248,342,467)
  label(tx,338,c("No windows","One window","Included (2 or 3)","Deaths by day 90"),9.8,ink,TRUE,.5)
  rule(12,349,528,349,blue,1.2)
  band(290,350,395,476,light)
  for (i in seq_len(nrow(traj))) {
    y <- 359 + 18*(i-1L)
    label(20,y,markers[i],9.9)
    label(tx[1:2],y,c(traj$none[i],traj$one[i]),9.9,muted,FALSE,.5)
    label(tx[3],y,traj$n[i],10.1,blue,TRUE,.5)
    label(tx[4],y,n_pct(traj$death_90d[i],traj$n[i]),9.9,ink,FALSE,.5)
  }
  rule(12,476,528,476,blue,1.1)
  label(13,490,"Each landmark starts with the full cohort. Exclusions are sequential within each column.",9.1,muted)
  label(13,503,"* The death date was known, but its timing relative to the landmark was uncertain.",9.1,muted)
  label(13,516,"Trajectories require a value in at least two of three 24-hour windows. Marker-specific samples overlap.",9.1,muted)
}

draw_rmst <- function() {
  d <- rmst
  label(13,19,"Adjusted differences in restricted mean survival time",14.4,ink,TRUE)
  label(13,38,"Follow-up spans 87 days from the 72-hour landmark to day 90 after admission. Class 1 is the reference.",9.6,muted)
  y <- 83 + 18.5*(seq_len(nrow(d))-1L) + 5*(match(d$marker,names(markers))-1L)
  end <- tail(y,1) + 12
  left <- 170
  right <- 361
  cx <- function(z) left+(z+50)/80*(right-left)
  band(12,51,528,71,grey)
  label(15,61,"Marker",9.4,ink,TRUE)
  label(95,61,"Class",9.4,ink,TRUE,.5)
  label(137,61,"n / ref.",9.4,ink,TRUE,.5)
  label((left+right)/2,61,"RMST difference (days)",9.4,ink,TRUE,.5)
  label(424,61,"Days (95% CI)",9.4,ink,TRUE,.5)
  label(526,61,"q",9.4,ink,TRUE,1)
  rule(12,71,528,71,blue,1.25)
  change <- which(diff(match(d$marker,names(markers))) != 0)
  cuts <- (y[change]+y[change+1L])/2
  rule(12,cuts,528,cuts,hair,.75)
  breaks <- seq(-50,30,10)
  rule(cx(breaks),72,cx(breaks),end,"#D5E0E2",.62)
  rule(cx(0),72,cx(0),end,muted,1.25,2)
  for (m in names(markers)) {
    w <- d$marker == m
    label(15,mean(y[w]),markers[m],9.6,ink,TRUE,maxw = 66)
  }
  label(95,y,d$class,9.6,ink,FALSE,.5)
  label(137,y,sprintf("%d / %d",d$n_class,d$n_ref),9.0,muted,FALSE,.5,47)
  rule(cx(d$ci_low),y,cx(d$ci_high),y,blue,1.75)
  for (a in list(d$ci_low,d$ci_high)) rule(cx(a),y-2.8,cx(a),y+2.8,blue,1.1)
  x <- cx(d$difference_days)
  band(x-2.7,y-2.7,x+2.7,y+2.7,blue)
  label(480,y,sprintf("%.2f (%.2f to %.2f)",d$difference_days,d$ci_low,d$ci_high),9.1,ink,FALSE,1,116)
  label(526,y,ifelse(d$q_BH_12<.001,"<0.001",sprintf("%.3f",d$q_BH_12)),9.1,ink,FALSE,1,37)
  rule(left,end,right,end,muted,1)
  rule(cx(breaks),end,cx(breaks),end+3,muted,1)
  label(cx(breaks),end+11,breaks,8.8,muted,FALSE,.5)
  label(left,end+25,"Shorter survival",9.1,blue,TRUE)
  label(right,end+25,"Longer survival",9.1,blue,TRUE,1)
  rule(12,end+36,528,end+36,blue,1.1)
  label(13,end+49,"Models adjust for age, sex, cirrhosis, viral hepatitis, alcohol-related liver disease, diabetes, chronic kidney disease",9,muted)
  label(13,end+62,"and metastatic cancer. Counts show patients in each class and its reference group. CIs use HC3 robust standard errors.",9,muted)
  label(13,end+75,"The q values use Benjamini-Hochberg adjustment across 12 class comparisons.",9,muted)
}
for (fmt in c("pdf", "png")) {
  draw_file("Figure_1_flow",532,draw_flow,fmt)
  draw_file("Additional_adjusted_RMST",417,draw_rmst,fmt)
}

