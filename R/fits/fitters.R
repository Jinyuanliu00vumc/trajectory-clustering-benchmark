# Frozen fitted specifications; called only with an explicit --run argument.
fit_fast <- function(root,row,method,g) {
  prof<-profile(method);input<-load_input(root,row)
  old<-cached(root,row,method,g,prof,input);if(!is.null(old))return(old)
  path<-result_path(root,row,method,g,prof)
  with_case_lock(path,{
    old<-cached(root,row,method,g,prof,input);if(!is.null(old))return(old)
    dat<-input$dat;vars<-input$vars;ids<-input$ids
    fitting_seed<-94000L+100L*row$seed+g;set.seed(fitting_seed)
    warnings<-character();start<-proc.time()[["elapsed"]]
    body<-tryCatch(withCallingHandlers({
      if(method=="GBMT") {
        dat$subj_num<-factor(dat$subj_num)
        fit<-gbmt::gbmt(x.names=vars,unit="subj_num",time="time_num",ng=g,d=2,data=dat,
          scaling=0,nstart=3,maxit=1000,quiet=TRUE)
        stopifnot(!is.null(names(fit$assign)))
        pred<-as.integer(fit$assign[as.character(ids)]);em<-fit$em
        if(is.matrix(em)) {j<-which.min(abs(em[,"logLik"]-fit$logLik));conv<-em[j,"converged"];iterations<-em[j,"n.iter"]}
        else {conv<-em["converged"];iterations<-em["n.iter"]}
      } else {
        models<-lapply(vars,function(v)flexmix::FLXMRglm(as.formula(paste(v,"~ time_num"))))
        fit<-flexmix::flexmix(~1|subj_num,data=dat,k=g,model=models)
        p<-tapply(flexmix::clusters(fit),dat$subj_num,function(v){stopifnot(length(unique(v))==1L);v[1]})
        pred<-as.integer(p[as.character(ids)]);conv<-as.integer(fit@converged);iterations<-fit@iter
      }
      stopifnot(length(pred)==400,!anyNA(pred))
      fit_path<-file.path(root,"shared/fits",sub("\\.rds$","_fit.rds",basename(path)))
      atomic_rds(fit,fit_path)
      list(ARI=ari(pred,input$truth),CHI=chi(input$flat,pred),occupied_g=length(unique(pred)),
        converged=as.integer(conv),iterations=as.integer(iterations),eligible=isTRUE(conv==1),
        assignments=data.frame(subj_num=ids,true_group=input$truth,predicted_group=pred),error="")
    },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
      error=function(e)list(ARI=NA_real_,CHI=NA_real_,occupied_g=NA_integer_,converged=NA_integer_,
        iterations=NA_integer_,eligible=FALSE,assignments=NULL,error=conditionMessage(e)))
    body$elapsed_sec<-proc.time()[["elapsed"]]-start;body$elapsed_scope<-"candidate fitting"
    body$fitting_seed<-fitting_seed;body$warnings<-paste(unique(warnings),collapse=" | ")
    body$session_info<-capture.output(sessionInfo());save_result(root,row,method,g,prof,body)
  })
}
fit_kml_batch <- function(root,row) {
  method<-"KML3D";prof<-profile(method);input<-load_input(root,row)
  existing<-lapply(2:5,function(g)cached(root,row,method,g,prof,input))
  if(all(!vapply(existing,is.null,logical(1))))return(existing)
  # Preserve the original joint G=2:5 RNG stream: never split this batch.
  path<-result_path(root,row,method,2,prof)
  with_case_lock(path,{
    options(rgl.useNULL=TRUE);Sys.setenv(RGL_USE_NULL="TRUE")
    suppressPackageStartupMessages(library(kml3d))
    fitting_seed<-95300L+100L*row$seed;set.seed(fitting_seed)
    dat<-input$dat;arr<-array(NA_real_,c(400,14,length(input$vars)))
    for(j in seq_along(input$vars))arr[,,j]<-t(matrix(dat[[input$vars[j]]],nrow=14))
    fit_path<-file.path(root,"shared/fits",sub("\\.rds$","_batch_fit.rds",basename(path)))
    warnings<-character();start<-proc.time()[["elapsed"]]
    fit<-withCallingHandlers({
      if(file.exists(fit_path)) {
        state<-readRDS(fit_path)
        stopifnot(identical(state$input_md5,as.character(row$input_md5)),identical(state$profile,prof))
        state$fit
      } else {
        f<-clusterLongData3d(arr);kml3d(f,nbClusters=2:5,nbRedrawing=5,toPlot="none")
        atomic_rds(list(fit=f,input_md5=as.character(row$input_md5),profile=prof),fit_path);f
      }
    },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
    elapsed<-proc.time()[["elapsed"]]-start
    lapply(2:5,function(g) {
      old<-cached(root,row,method,g,prof,input);if(!is.null(old))return(old)
      pred<-as.integer(factor(getClusters(fit,g)));stopifnot(length(pred)==400,!anyNA(pred))
      save_result(root,row,method,g,prof,list(ARI=ari(pred,input$truth),CHI=chi(input$flat,pred),
        occupied_g=length(unique(pred)),converged=NA_integer_,iterations=NA_integer_,eligible=TRUE,
        assignments=data.frame(subj_num=input$ids,true_group=input$truth,predicted_group=pred),error="",
        fitting_seed=fitting_seed,elapsed_sec=elapsed,elapsed_scope="joint G2to5 batch; count once per input",
        warnings=paste(unique(warnings),collapse=" | "),session_info=capture.output(sessionInfo())))
    })
  })
}
fit_lcmm <- function(root,row,nproc=1L) {
  method<-"LCMM";g<-2L;prof<-profile(method);input<-load_input(root,row)
  old<-cached(root,row,method,g,prof,input);if(!is.null(old))return(old)
  path<-result_path(root,row,method,g,prof)
  with_case_lock(path,{
    suppressPackageStartupMessages(library(lcmm))
    dat<-input$dat;vars<-input$vars;ids<-input$ids
    fitting_seed<-95301L+100L*(row$seed-1L);set.seed(fitting_seed)
    state_dir<-file.path(root,"shared/lcmm_states",sub("\\.rds$","",basename(path)))
    dir.create(state_dir,recursive=TRUE,showWarnings=FALSE)
    init_path<-file.path(state_dir,"initialization.rds");warnings<-character();start<-proc.time()[["elapsed"]]
    body<-tryCatch(withCallingHandlers({
      if(file.exists(init_path)) {init<-readRDS(init_path);stopifnot(init$input_md5==row$input_md5)}
      else {
        univariate<-lapply(vars,function(v)do.call(hlme,list(fixed=as.formula(paste(v,"~ time_num")),
          random=~1,subject="subj_num",data=quote(dat),maxiter=200,verbose=FALSE)))
        stopifnot(all(vapply(univariate,function(f)f$conv==1,logical(1))))
        m1<-mpjlcmm(longitudinal=univariate,subject="subj_num",ng=1,data=dat,maxiter=200,nproc=nproc,verbose=FALSE)
        if(m1$conv!=1)stop("LCMM one-class initialization did not converge; code ",m1$conv)
        init<-list(univariate=univariate,m1=m1,input_md5=row$input_md5);atomic_rds(init,init_path)
      }
      templates<-lapply(seq_along(vars),function(j)do.call(hlme,list(
        fixed=as.formula(paste(vars[j],"~ time_num")),mixture=~1,random=~1,subject="subj_num",
        data=quote(dat),ng=2,B=init$univariate[[j]],maxiter=0,verbose=FALSE)))
      minit<-init$m1;starts<-vector("list",3)
      set.seed(fitting_seed)
      for(s in 1:3) {
        f<-file.path(state_dir,paste0("start",s,".rds"))
        if(file.exists(f)) {starts[[s]]<-readRDS(f);stopifnot(starts[[s]]$input_md5==row$input_md5,
          starts[[s]]$fitting_seed==fitting_seed);assign(".Random.seed",starts[[s]]$rng_after,.GlobalEnv)}
        else {
          short<-mpjlcmm(longitudinal=templates,subject="subj_num",ng=2,data=dat,
            B=random(minit),maxiter=30,nproc=nproc,verbose=FALSE)
          starts[[s]]<-list(fit=short,input_md5=row$input_md5,fitting_seed=fitting_seed,rng_after=.Random.seed)
          atomic_rds(starts[[s]],f)
        }
      }
      best<-which.max(vapply(starts,function(x)x$fit$loglik,numeric(1)))
      fit<-mpjlcmm(longitudinal=templates,subject="subj_num",ng=2,data=dat,
        B=starts[[best]]$fit$best,maxiter=200,nproc=nproc,verbose=FALSE)
      atomic_rds(fit,file.path(root,"shared/fits",sub("\\.rds$","_fit.rds",basename(path))))
      pred<-as.integer(fit$pprob$class[match(ids,fit$pprob$subj_num)]);stopifnot(!anyNA(pred))
      list(ARI=ari(pred,input$truth),CHI=chi(input$flat,pred),occupied_g=length(unique(pred)),
        converged=as.integer(fit$conv==1),convergence_code=fit$conv,iterations=fit$niter,eligible=isTRUE(fit$conv==1),
        assignments=data.frame(subj_num=ids,true_group=input$truth,predicted_group=pred),error="")
    },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
      error=function(e)list(ARI=NA_real_,CHI=NA_real_,occupied_g=NA_integer_,converged=NA_integer_,
        iterations=NA_integer_,eligible=FALSE,assignments=NULL,error=conditionMessage(e)))
    body$elapsed_sec<-proc.time()[["elapsed"]]-start;body$elapsed_scope<-"this invocation; resumed states may contain earlier work"
    body$fitting_seed<-fitting_seed;body$warnings<-paste(unique(warnings),collapse=" | ")
    body$session_info<-capture.output(sessionInfo());save_result(root,row,method,g,prof,body)
  })
}
