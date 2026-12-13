# Run from the repository root with Rscript code/run.R
dir.create("results", showWarnings=FALSE)
save_csv <- function(x, name) write.csv(x, file.path("results",name), row.names=FALSE)
d <- read.csv("data/monthly.csv")
stopifnot(identical(d$month, format(seq(as.Date("1983-12-01"),as.Date("2007-12-01"),by="month"),"%Y-%m")), !anyNA(d))
y <- with(d,cbind(Production=100*diff(log(INDPRO)), Inflation=100*diff(log(CPIAUCSL)),
  Unemployment=UNRATE[-1], Funds=FEDFUNDS[-1], Treasury=GS10[-1], Nasdaq=100*diff(log(NASDAQCOM))))
save_csv(data.frame(month=d$month[-1],y),"model_data.csv")
p <- 6
m <- ncol(y)
X <- cbind(1,embed(y,p+1)[,-(1:m)])
Y <- y[-(1:p),]
k <- ncol(X)
# Empirical scales from univariate AR(1) residuals
s <- apply(y,2,function(z) sd(residuals(lm(z[-1]~z[-length(z)]))))
B0 <- matrix(0,k,m)
for(j in 3:5) B0[1+j,j] <- 0.95
P <- diag(c(0.01,(rep(1:p,each=m)*s[rep(1:m,p)]/0.2)^2))
V <- solve(crossprod(X)+P)
A <- t(chol(V))
M <- V %*% (crossprod(X,Y)+P%*%B0)
# Completed square for the conditional inverse-Wishart scale
S <- diag(2*s^2)+crossprod(Y-X%*%M)+crossprod(M-B0,P%*%(M-B0))
nu <- m+3+nrow(Y)+k
H <- 36
warm <- 500
keep <- 2000
chain <- function(i){
  set.seed(4120+i)
  Sigma <- diag(s^2*c(.4,.8,1.5,3)[i])
  out <- array(0,c(keep,m,H+1))
  params <- matrix(0,keep,k*m+m*(m+1)/2)
  for(t in seq_len(warm+keep)){
    B <- M+A%*%matrix(rnorm(k*m),k)%*%chol(Sigma)
    D <- B-M
    Sigma <- solve(rWishart(1,nu,solve(S+crossprod(D,solve(V,D))))[,,1])
    if(t<=warm) next
    u <- t-warm
    params[u,] <- c(B,Sigma[lower.tri(Sigma,diag=TRUE)])
    L <- t(chol(Sigma))
    # Lag stack, newest response first
    path <- matrix(0,m,H+p)
    path[,p] <- .25*L[,4]/L[4,4]
    for(h in 1:H) path[,p+h] <- crossprod(B[-1,],as.vector(path[,p+h-(1:p)]))
    out[u,,] <- path[,p:(p+H)]
  }
  list(irf=out,params=params)
}
chains <- lapply(1:4,chain)
draw <- do.call(rbind,lapply(chains,function(a) matrix(a$irf,keep)))
stopifnot(all(draw[,1:3]==0),max(abs(draw[,4]-.25))<1e-10)
labels <- c("Industrial production growth","Monthly CPI inflation","Unemployment rate","Federal funds rate","10-year Treasury yield","Nasdaq price return")
irf <- data.frame(month=rep(0:H,each=m),series=rep(colnames(y),H+1),
                  t(apply(draw,2,quantile,c(.05,.5,.95))),positive=colMeans(draw>0))
names(irf)[3:5] <- c("low","median","high")
save_csv(irf,"responses.csv")
# Classical split R-hat across eight half-chains
z <- do.call(rbind,lapply(chains,function(a)cbind(a$params,matrix(a$irf,keep))))
id <- c(paste0("B",seq_len(k*m)),paste0("Sigma",seq_len(m*(m+1)/2)),paste(irf$series,irf$month))
rhat <- apply(z,2,function(v){
  x <- matrix(v,keep/2)
  w <- mean(apply(x,2,var))
  if(w<1e-24) return(NA_real_)
  sqrt(1-1/nrow(x)+var(colMeans(x))/w)
})
diag_table <- na.omit(data.frame(quantity=id,split_Rhat=rhat))
save_csv(diag_table,"diagnostics.csv")
print(c(n=nrow(diag_table),max=max(diag_table$split_Rhat)))
print(round(as.matrix(irf[irf$month%in%c(0,6,12,24,36),c(3:5)]),4))
source("code/plot.R")
# Timing check: allow policy to respond to current Treasury news.
# Project the policy error on the first three errors and the yield error.
alt <- t(apply(z[,k*m+seq_len(m*(m+1)/2)],1,function(v){
  Q <- matrix(0,m,m)
  Q[lower.tri(Q,diag=TRUE)] <- v
  Q[upper.tri(Q)] <- t(Q)[upper.tri(Q)]
  f <- c(1:3,5)
  w <- Q[,4]-Q[,f]%*%solve(Q[f,f],Q[f,4])
  .25*w/w[4]
}))
check <- rbind(Nasdaq_baseline=quantile(draw[,6],c(.05,.5,.95)),
               Nasdaq_yield_first=quantile(alt[,6],c(.05,.5,.95)),
               Production_log_level_month24=quantile(rowSums(draw[,1+m*(0:24)]),c(.05,.5,.95)))
print(check)
save_csv(data.frame(measure=rownames(check),check),"checks.csv")
