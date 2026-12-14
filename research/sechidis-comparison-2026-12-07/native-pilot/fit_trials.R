# Run from stochtree root: Rscript fit_trials.R <first_id> <last_id> [stride].
# IDs 1:350 cycle through six primary scenarios and a separate exact-zero control.
args <- as.integer(commandArgs(trailingOnly=TRUE))
stopifnot(length(args) %in% 2:3, all(!is.na(args)), args[1]>=0,
          args[2]>=args[1], length(args)==2 || args[3]>0)
override <- Sys.getenv("BSLIM_PILOT_WORK")
participants <- Sys.getenv("BSLIM_PILOT_PARTICIPANTS")=="1"
stopifnot((args[2]<=350 && !participants) || nzchar(override))
out <- if(nzchar(override)) override else file.path("tmp","sechidis-native-pilot-20261207")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(Sys.getenv("BSLIM_PILOT_ENGINE", file.path("..","bcf-linear","research-proposals","issue-4",
       "boundary-precision","q-audit","high-dimensional","cate-projection","hillclimb","native","engine.R")))
source(Sys.getenv("BSLIM_PILOT_BANDS", file.path("..","bcf-linear","R","subgroup","bands.R")))
paths <- .joint_paths()
src <- Filter(function(x) is.call(x) && identical(x[[1]],as.name("<-")) &&
                identical(x[[2]],as.name("bcf_linear_probit")),as.list(parse(paths$src,keep.source=FALSE)))
stopifnot(length(src)==1L,identical(deparse(body(bslim::bcf_linear_probit)),deparse(src[[1]][[3]][[3]])))
scenarios <- c("aligned06","aligned10","weak005","weak022","rarebenefit","rareharm","zero")
gen <- function(id) {
  set.seed(20612000L+id)
  sc <- if(id==0) "rarebenefit" else scenarios[1+(id-1)%%7]
  n <- 400L
  x1 <- runif(n,-1,1); near <- runif(n)<.8
  x2 <- ifelse(near,pmax(-1,pmin(1,x1+rnorm(n,0,.1))),runif(n,-1,1))
  X <- cbind(x1,x2); grid <- as.matrix(expand.grid(x1=seq(-1,1,length.out=10),x2=seq(-1,1,length.out=10)))
  weights <- rep(.01,100)
  if(sc %in% c("rarebenefit","rareharm")) {
    X <- cbind(X,C=rbinom(n,1,.05)); grid <- rbind(cbind(grid,C=0),cbind(grid,C=1))
    weights <- c(weights*.95,weights*.05)
  }
  truth <- function(v) switch(sc,aligned06=.6+.45*v[,1]+.35*v[,2],aligned10=1+.45*v[,1]+.35*v[,2],
    weak005=rep(.05,nrow(v)),weak022=rep(.22,nrow(v)),rarebenefit=1.8*v[,3],
    rareharm=1+.45*v[,1]+.35*v[,2]-2*v[,3],zero=rep(0,nrow(v)))
  A <- rbinom(n,1,.5); y <- .4*x1-.3*x2+(A-.5)*truth(X)+rnorm(n)
  list(sc=sc,X=X,A=A,y=y,H=cbind(1,grid),truth=truth(grid),weights=weights)
}
# Rank-normalized split Rhat, bulk ESS and 5%/95% indicator ESS (Geyer paired monotone sequence).
chain_stats <- function(x) {
  half <- nrow(x)%/%2
  u <- cbind(x[seq_len(half),],x[nrow(x)-half+seq_len(half),])
  norm <- function(v) matrix(qnorm((rank(v)-.375)/(length(v)+.25)),nrow(v))
  rh <- function(v) {W <- mean(apply(v,2,var)); if(W==0) return(Inf)
    sqrt((half-1)/half+var(colMeans(v))/W)}
  ess <- function(v) {
    W <- mean(apply(v,2,var)); V <- (half-1)/half*W+var(colMeans(v))
    if(V<=0) return(0)
    ac <- rowMeans(apply(v,2,function(z) as.numeric(acf(z,type="covariance",plot=FALSE,lag.max=half-1)$acf)))
    rho <- 1-(W-ac)/V; rho[1]<-1
    n <- 2*(length(rho)%/%2); pairs <- rowSums(matrix(rho[seq_len(n)],ncol=2,byrow=TRUE))
    first <- which(pairs<=0)[1]; if(!is.na(first)) pairs <- head(pairs,first-1)
    length(v)/max(1,-1+2*sum(cummin(pairs)))
  }
  v <- norm(u); q <- quantile(u,c(.05,.95),names=FALSE)
  c(rhat=max(rh(v),rh(norm(abs(u-median(u))))),bulk=ess(v),tail=min(ess(1*(u<=q[1])),ess(1*(u>=q[2]))))
}
one <- function(id) {
  target <- file.path(out,sprintf("fit-%03d.json",id))
  repair <- Sys.getenv("BSLIM_PILOT_RECHECK")=="1"
  if(file.exists(target) && !repair) return(invisible(NULL))
  d <- gen(id); z <- d$A-.5
  H_train <- cbind(1,d$X)
  design <- z*H_train
  diagnostic_profiles <- if(participants) rbind(d$H,H_train) else d$H
  report_check <- d$H[c(1,nrow(d$H)),,drop=FALSE]
  train_check <- if(id==0) H_train else H_train[unique(c(1L,nrow(H_train),
    which.min(H_train[,ncol(H_train)]),which.max(H_train[,ncol(H_train)]))),,drop=FALSE]
  prediction_check <- if(participants) rbind(report_check,train_check) else report_check
  train_error <- 0
  minimum <- if(repair && file.exists(target)) min(8000L,2L*jsonlite::read_json(target,simplifyVector=TRUE)$keep) else 1000L
  for(keep in c(1000L,2000L,4000L,8000L)[c(1000L,2000L,4000L,8000L)>=minimum]) {
    samples <- lapply(1:4,function(cn) {
      seed <- 31100000L+id*10L+cn
      f <- fit_joint(d$X,d$A,d$y,rep(0,nrow(d$X)),mode="full",seed=seed,burn=500L,keep=keep,trees=10L)
      stopifnot(f$native$model_params$variance_prior_shape==1, f$native$model_params$variance_prior_scale==.001)
      # For this coding, tau_hat_train stores only the final coefficient state.
      # The public predictor returns the full bank of CATE contrasts.
      pred <- bslim::predict_linear_bcf(f$native,X=prediction_check[,-1,drop=FALSE],
                                       Z=rep(-.5,nrow(prediction_check)))
      discrepancy <- max(abs(pred$tau_hat-prediction_check%*%t(f$beta)))
      stopifnot(is.finite(discrepancy), discrepancy<1e-8)
      train_error <<- max(train_error,discrepancy)
      rhs <- t(crossprod(design,(d$y-f$center)-f$native$mu_hat_train))
      local_scale <- matrix(f$native$Tau,nrow=keep)
      stopifnot(ncol(local_scale)==ncol(d$X),all(local_scale>0))
      cbind(f$beta,rhs,local_scale,f$sigma2)
    })
    k <- ncol(d$H)
    # Check all coefficients and the contrasts used to report or learn the prior.
    targets <- lapply(samples,function(m) {
      beta <- m[,1:k,drop=FALSE]
      cbind(beta,beta%*%t(diagnostic_profiles))
    })
    diag <- vapply(seq_len(ncol(targets[[1]])),function(j) chain_stats(sapply(targets,function(t) t[,j])),numeric(3))
    ok <- max(diag[1,])<1.01 && min(diag[2:3,])>400
    if(ok || keep==8000L) break
  }
  m <- do.call(rbind,samples); draws <- d$H%*%t(m[,1:k,drop=FALSE])
  band <- band_tolerance(draws,tol=.10,conf=.95,method="exact")
  ordinary <- t(apply(draws,1,quantile,c(.025,.975),type=7,names=FALSE))
  sel <- head(order(-rowMeans(draws),seq_len(nrow(draws))),20)
  stopifnot(length(unique(sel))==20,all(is.finite(ordinary)))
  value <- list(id=id,scenario=d$sc,H=d$H,w=d$weights,truth=d$truth,selected=sel,ncols=ncol(m),
    counts_by_arm=as.integer(table(d$A)),cross=unname(crossprod(design)),
    keep=keep,diagnostics=c(max_rhat=max(diag[1,]),min_bulk=min(diag[2,]),min_tail=min(diag[3,])),
    valid=ok,ordinary=ordinary,band=cbind(band$lower,band$upper),version=paths$pin)
  if(participants) {
    value$H_train <- H_train
    value$native_train_max_error <- train_error
  }
  rawfile <- sub("json$","bin",target)
  rawtemp <- paste0(rawfile,".tmp")
  writeBin(as.double(m),rawtemp,size=8L,endian="little")
  stopifnot(file.rename(rawtemp,rawfile))
  temp <- paste0(target,".tmp")
  jsonlite::write_json(value,temp,auto_unbox=TRUE,digits=16,matrix="rowmajor")
  stopifnot(file.rename(temp,target))
  cat(sprintf("trial %03d %s keep %d Rhat %.4f ESS %.0f/%.0f\n",id,d$sc,keep,value$diagnostics[1],value$diagnostics[2],value$diagnostics[3]));flush.console()
}
if(Sys.getenv("BSLIM_PILOT_LOAD_ONLY")!="1")
  for(id in seq(args[1],args[2],by=if(length(args)==3) args[3] else 1)) one(id)
