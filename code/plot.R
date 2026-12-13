png("results/responses.png",width=1800,height=1650,res=180,pointsize=12,bg="#FFFCF6")
par(mfrow=c(3,2),mar=c(2.6,3.8,2.4,1),oma=c(2,0,3.6,0),mgp=c(2,0.5,0),tcl=-.25,
    col.axis="#425364",fg="#647480",family="sans")
for(j in c(4,5,6,3,1,2)){
  a <- irf[irf$series==colnames(y)[j],]
  x <- a$month
  plot(x,a$median,type="n",ylim=range(0,a$low,a$high),axes=FALSE,xlab="",ylab="")
  abline(h=axTicks(2),col="#E9E5DE")
  polygon(c(x,rev(x)),c(a$low,rev(a$high)),col="#C6E4E2",border=NA)
  abline(h=0,lty=2,col="#786C60")
  lines(x,a$median,lwd=2.6,col="#006962")
  points(0,a$median[1],pch=16,col="#B4542E",cex=1.1)
  axis(1,seq(0,H,6),cex.axis=.83)
  axis(2,las=1,cex.axis=.8)
  title(labels[j],adj=0,cex.main=1.03,col.main="#22394B")
}
mtext("After a 25 basis point policy shock",outer=TRUE,side=3,line=1.85,font=2,cex=1.42,col="#22394B")
mtext("Median and 90% credible interval  /  Percentage points  /  Each panel has its own scale",outer=TRUE,side=3,line=.25,cex=.91)
mtext("Months after the shock",outer=TRUE,side=1,line=.45)
dev.off()
