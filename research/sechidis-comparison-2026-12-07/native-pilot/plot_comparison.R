# Paired changes on the identical reporting set. Run from the project root.
folder <- file.path("research","sechidis-comparison-2026-12-07","native-pilot","results")
x <- read.csv(file.path(folder,"comparison.csv"),stringsAsFactors=FALSE)
methods <- c("tolerance","free","signed")
scenarios <- c("aligned06","aligned10","weak005","weak022","rarebenefit","rareharm","zero")
labels <- c("Smooth 0.6","Smooth 1.0","Weak 0.05","Weak 0.22","Rare benefit","Rare harm","Exact zero")
cols <- c("#54768A","#A34A32","#29725B"); offsets <- c(.2,0,-.2)
png(file.path(folder,"paired-comparison.png"),width=1600,height=920,res=150,bg="white")
layout(matrix(c(1,2),nrow=1),widths=c(1.1,1))
par(oma=c(3.7,.2,3.7,1),family="sans",las=1,cex=.93)
for (panel in 1:2) {
  par(mar=c(4,if(panel==1) 7 else 1.5,1,1))
  values <- subset(x,method %in% methods)
  if(panel==1) {
    v <- values$delta_fcr*100; lo <- values$delta_fcr_lo*100; hi <- values$delta_fcr_hi*100
    axis_label <- "Change in FCR (percentage points)"
  } else {
    v <- (values$width_ratio-1)*100; lo <- (values$width_ratio_lo-1)*100
    hi <- (values$width_ratio_hi-1)*100; axis_label <- "Change in mean interval width (%)"
  }
  plot(range(c(0,lo,hi)),c(.55,7.48),type="n",bty="n",xlab="",ylab="",yaxt="n",axes=FALSE)
  axis(1,col="#B6C3C8",col.axis="#293D44",cex.axis=.85)
  mtext(axis_label,side=1,line=2.4,cex=.91)
  if(panel==1) axis(2,at=7:1,labels=labels,tick=FALSE,line=.1,cex.axis=.96)
  abline(h=seq(1.5,6.5,1),col="#E2E9EB",lwd=.8)
  abline(v=0,col="#65767C",lty=2)
  for(k in seq_along(methods)) {
    idx <- which(values$method==methods[k]); y <- 8-match(values$scenario[idx],scenarios)+offsets[k]
    segments(lo[idx],y,hi[idx],y,col=cols[k],lwd=1.6)
    points(v[idx],y,pch=16,col=cols[k],cex=.85)
  }
}
mtext("Selected-profile intervals compared with ordinary B-SLIM",side=3,outer=TRUE,at=.03,adj=0,line=2.0,cex=1.17,font=2)
mtext("50 native trials per setting. Bars show paired 95% Monte Carlo intervals.",side=3,outer=TRUE,at=.03,adj=0,line=.65,cex=.89,col="#3C515B")
par(fig=c(0,1,0,1),oma=c(0,0,0,0),mar=c(0,0,0,0),new=TRUE)
plot.new();legend("bottom",inset=.015,legend=c("Historical tolerance band","Learn spike weight and slab SD","Learn signed-mixture weights"),col=cols,pch=16,lty=1,bty="n",horiz=TRUE,cex=.85)
dev.off()
