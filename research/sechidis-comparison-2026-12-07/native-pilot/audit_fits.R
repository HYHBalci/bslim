# Recheck every retained bank, independently of its production worker.
Sys.setenv(BSLIM_PILOT_LOAD_ONLY="1",BSLIM_PILOT_RECHECK="1")
source(file.path("research","sechidis-comparison-2026-12-07","native-pilot","fit_trials.R"))
ids <- seq(args[1],args[2],by=if(length(args)==3) args[3] else 1)
audit <- function(id) {
  name <- file.path(out,sprintf("fit-%03d.json",id))
  marker <- file.path(out,sprintf("audit-%03d.json",id))
  if(file.exists(marker)) return(TRUE)
  if(!file.exists(name)) return(FALSE)
  meta <- jsonlite::read_json(name,simplifyVector=TRUE)
  k <- ncol(meta$H); keep <- meta$keep
  raw <- matrix(readBin(sub("json$","bin",name),double(),4*keep*meta$ncols,endian="little"),nrow=4*keep)
  coef <- raw[,seq_len(k),drop=FALSE]
  targets <- cbind(coef,coef%*%t(meta$H))
  diag <- apply(targets,2,function(x) chain_stats(matrix(x,nrow=keep)))
  stats <- c(max(diag[1,]),min(diag[2,]),min(diag[3,]))
  ok <- stats[1]<1.01 && all(stats[-1]>400)
  if(!ok && keep<8000L) {
    cat("extending trial",id,"from",keep,"draws per chain\n"); flush.console()
    one(id)
    return(audit(id))
  }
  temp <- paste0(marker,".tmp")
  jsonlite::write_json(list(keep=keep,valid=ok,diagnostics=stats),temp,auto_unbox=TRUE,digits=16)
  stopifnot(file.rename(temp,marker))
  TRUE
}
repeat {
  done <- vapply(ids,audit,logical(1))
  if(all(done)) break
  Sys.sleep(3)
}
