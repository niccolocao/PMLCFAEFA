# Exercise the exact R request and Julia response before expensive native compilation.
env<-new.env(parent=globalenv())
for(f in list.files("Rpkg/R",pattern="\\.R$",full.names=TRUE)) sys.source(f,envir=env)
env$.pmlr_initialize<-function() invisible(TRUE)
env$.Call<-function(symbol,request){
  input<-tempfile();output<-tempfile()
  on.exit(unlink(c(input,output)))
  writeBin(request,input,size=8L,endian="little")
  # Launch Julia without R's injected shared-library search path.
  status<-system2("env",c("-u","LD_LIBRARY_PATH","-u","LD_PRELOAD",
                          "OPENBLAS_NUM_THREADS=1","julia","--startup-file=no",
                          "--project=julia/PMLRBridge","scripts/check_source_transport.jl",
                          shQuote(input),shQuote(output)))
  if(status!=0L||!file.exists(output))stop("Source Julia transport failed")
  readBin(output,"double",n=file.info(output)$size/8L,size=8L,endian="little")
}
run_source<-function(path,skip=0L){
  src<-readLines(path,warn=FALSE)
  if(skip)src<-src[-seq_len(skip)]
  eval(parse(text=gsub("PMLCFAEFA::","",src,fixed=TRUE)),envir=env)
}
run_source("scripts/simulation_latent_covariates.R")
run_source("scripts/check_latent_covariates.R",2L)
# Test the no-covariate default in the same R and Julia transport.
evalq({
  n<-40L;set.seed(102)
  X<-matrix(sample.int(4L,n*4L,TRUE),n,4L)
  L<-matrix(c(.9,.7,.8,.6),4L,1L)
  T<-matrix(rep(c(-1,0,1),each=4L),4L,3L)
  model<-pml_model(list(CFA=pml_class(L,matrix(1,1,1),diag(4),T),
                       EFA=pml_class(-L,matrix(1,1,1),diag(4),T)))
  fit<-pml_fit(X,model,categories=rep(4L,4L),maxit=0L,inference=FALSE)
  stopifnot(is.finite(fit$loglik),fit$dims$nfactor_cov==0L,
            all(fit$decode$CFA$conditional_mu==0))
},envir=env)
cat("R-to-Julia source transport validated before native build.\n")
