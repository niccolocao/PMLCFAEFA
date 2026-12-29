files <- list.files("collected",recursive=TRUE,full.names=TRUE)
combine <- function(pattern) {
  f <- files[grepl(pattern,basename(files))]
  if (!length(f)) stop("No files for ",pattern)
  do.call(rbind,lapply(f,read.csv,stringsAsFactors=FALSE))
}
ex <- combine("^exit_.*[.]csv$")
re <- combine("^result_.*[.]csv$")
key <- c("scenario","replication","method")
out <- merge(ex,re,by=key,all.x=TRUE)
out$completed <- !is.na(out$status)&out$status=="converged"&out$exit_code==0
out$practical <- !is.na(out$score_scaled)&out$score_scaled<=1e-5&out$exit_code==0
out$hard_timeout <- out$exit_code %in% c(124,137)
out$status[is.na(out$status)] <- "no_checkpoint"
out$final_status <- ifelse(out$hard_timeout,"hard_timeout",
  ifelse(out$exit_code!=0,"process_error",out$status))
median_ok <- function(x) if (length(x[is.finite(x)])) median(x[is.finite(x)]) else NA_real_
group <- split(out,list(out$scenario,out$method),drop=TRUE)
summary <- do.call(rbind,lapply(group,function(z) data.frame(
  scenario=z$scenario[1],method=z$method[1],attempted=nrow(z),
  converged=sum(z$completed),practical=sum(z$practical),
  timeouts=sum(z$hard_timeout),process_errors=sum(z$exit_code!=0&!z$hard_timeout),
  median_seconds_converged=median_ok(z$elapsed[z$completed]),
  median_score=median_ok(z$score_scaled),median_logCL=median_ok(z$logCL),
  median_prob_rmse=median_ok(z$prob_rmse),median_beta_rmse=median_ok(z$beta_rmse),
  max_objective_delta=max(c(0,z$objective_delta),na.rm=TRUE))))
pairs <- merge(out[out$method=="em",],out[out$method=="direct",],
  by=c("scenario","replication"),suffixes=c("_em","_direct"))
pairs$joint_convergence <- pairs$completed_em&pairs$completed_direct
pairs$logCL_diff <- pairs$logCL_direct-pairs$logCL_em
pairs$speedup_to_common_score <- ifelse(pairs$joint_convergence,
  pairs$elapsed_em/pmax(pairs$elapsed_direct,1e-9),NA_real_)
paired <- do.call(rbind,lapply(split(pairs,pairs$scenario),function(z) data.frame(
  scenario=z$scenario[1],paired=nrow(z),joint_convergence=sum(z$joint_convergence),
  speedup_median=median_ok(z$speedup_to_common_score),
  median_logCL_diff_joint=median_ok(z$logCL_diff[z$joint_convergence]),
  median_abs_logCL_diff_joint=median_ok(abs(z$logCL_diff[z$joint_convergence])),
  direct_converged_only=sum(z$completed_direct&!z$completed_em),
  em_converged_only=sum(z$completed_em&!z$completed_direct))))
dir.create("benchmark-summary",showWarnings=FALSE)
write.csv(out,"benchmark-summary/all_fits.csv",row.names=FALSE)
write.csv(summary,"benchmark-summary/scenario_summary.csv",row.names=FALSE)
write.csv(pairs,"benchmark-summary/paired_fits.csv",row.names=FALSE)
write.csv(paired,"benchmark-summary/paired_summary.csv",row.names=FALSE)
print(summary,row.names=FALSE); print(paired,row.names=FALSE)
cat("Expected 160 fit attempts, recorded:",nrow(out),"\n")
