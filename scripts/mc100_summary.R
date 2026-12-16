paths<-commandArgs(TRUE)
out<-do.call(rbind,lapply(paths,read.csv))
stopifnot(length(unique(out$replicate))==100L, !anyDuplicated(out[c("replicate","parameter")]))
sm<-function(w){
  x<-w[w$valid & is.finite(w$estimate),]
  y<-w[w$conv==0 & !is.na(w$conv) & is.finite(w$estimate),]
  data.frame(parameter=w$parameter[1],truth=w$truth[1],replications=nrow(w),
    converged=nrow(y),valid=nrow(x),failure_rate=1-nrow(x)/nrow(w),
    bias=mean(y$estimate-y$truth),RMSE=sqrt(mean((y$estimate-y$truth)^2)),
    empirical_sd=sd(x$estimate),mean_robust_se=mean(x$se),
    coverage=mean(x$coverage,na.rm=TRUE),
    type_I=if(w$truth[1]==0) mean(x$reject_zero,na.rm=TRUE) else NA_real_)
}
summary<-do.call(rbind,lapply(split(out,out$parameter),sm))
write.csv(out,"mc100_results.csv",row.names=FALSE)
write.csv(summary,"mc100_summary.csv",row.names=FALSE)
print(summary,row.names=FALSE)
print(table(unique(out[c("replicate","status")])$status))
