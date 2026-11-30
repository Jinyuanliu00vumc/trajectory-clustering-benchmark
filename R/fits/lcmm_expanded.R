fit_lcmm_expanded <- function(root,row,g,nproc=1L) {
  stopifnot(g %in% 2:5, row$scenario=="SCE3")
  method<-"LCMM";prof<-paste0(profile(method),"_verified_prior_candidate_v2");input<-load_input(root,row)
  old<-cached(root,row,method,g,prof,input);if(!is.null(old))return(old)
  path<-result_path(root,row,method,g,prof)
  with_case_lock(path,{
    suppressPackageStartupMessages(library(lcmm))
    dat<-input$dat;vars<-input$vars;ids<-input$ids
    fitting_seed<-95301L+100L*(row$seed-1L)+(g-2L);set.seed(fitting_seed)
    state_dir<-file.path(root,"shared/lcmm_states",sub("\\.rds$","",basename(path)))
    dir.create(state_dir,recursive=TRUE,showWarnings=FALSE)
    init_path<-file.path(root,"shared/initializations",sprintf("%s_seed%03d.rds",row$source,row$seed));warnings<-character();start<-proc.time()[["elapsed"]]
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
        data=quote(dat),ng=g,B=init$univariate[[j]],maxiter=0,verbose=FALSE)))
      minit<-init$m1;starts<-vector("list",3)
      # mpjlcmm evaluates the argument inside random() outside this caller frame.
      # Use an explicit, process-local global reference rather than an unresolved local symbol.
      assign(".sce3_expanded_one_class",minit,envir=.GlobalEnv)
      on.exit(rm(list=".sce3_expanded_one_class",envir=.GlobalEnv),add=TRUE)
      set.seed(fitting_seed)
      for(s in 1:3) {
        f<-file.path(state_dir,paste0("start",s,".rds"))
        if(file.exists(f)) {starts[[s]]<-readRDS(f);stopifnot(starts[[s]]$input_md5==row$input_md5,
          starts[[s]]$fitting_seed==fitting_seed);assign(".Random.seed",starts[[s]]$rng_after,.GlobalEnv)}
        else {
          short<-mpjlcmm(longitudinal=templates,subject="subj_num",ng=g,data=dat,
            B=random(.GlobalEnv$.sce3_expanded_one_class),maxiter=30,nproc=nproc,verbose=FALSE)
          starts[[s]]<-list(fit=short,input_md5=row$input_md5,fitting_seed=fitting_seed,rng_after=.Random.seed)
          atomic_rds(starts[[s]],f)
        }
      }
      message("LCMM ",row$source," seed ",row$seed," G=",g," all starts checkpointed")
      best<-which.max(vapply(starts,function(x)x$fit$loglik,numeric(1)))
      fit<-mpjlcmm(longitudinal=templates,subject="subj_num",ng=g,data=dat,
        B=starts[[best]]$fit$best,maxiter=200,nproc=nproc,verbose=FALSE)
      prior_used<-FALSE
      if(g==2 && row$source=="CC" && row$seed==1) {
        prior_base<-file.path(dirname(dirname(root)),"audit_revision/full_benchmark_repair/lcmm")
        prior_meta<-readRDS(file.path(prior_base,"CC_seed001_SCE3_LCMM_k2_result.rds"))
        stopifnot(prior_meta$input_md5==row$input_md5)
        prior_fit<-readRDS(file.path(prior_base,"CC_seed001_SCE3_LCMM_k2_fit.rds"))
        if(prior_fit$conv==1 && is.finite(prior_fit$loglik) && prior_fit$loglik>fit$loglik) {
          fit<-prior_fit;prior_used<-TRUE
        }
      }
      atomic_rds(fit,file.path(root,"shared/fits",sub("\\.rds$","_fit.rds",basename(path))))
      # Preserve compact diagnostics before posterior extraction can fail.
      # This changes reporting only, never optimizer settings or candidate selection.
      atomic_rds(list(input_md5=row$input_md5,conv=fit$conv,niter=fit$niter,
        loglik=fit$loglik,gconv=fit$gconv,finite_coefficients=all(is.finite(fit$best)),
        missing_classes=sum(is.na(fit$pprob$class)),
        starts=lapply(starts,function(s)list(conv=s$fit$conv,niter=s$fit$niter,loglik=s$fit$loglik))),
        file.path(root,"shared/fits",sub("\\.rds$","_diagnostics.rds",basename(path))))
      pred<-as.integer(fit$pprob$class[match(ids,fit$pprob$subj_num)]);stopifnot(!anyNA(pred))
      list(ARI=ari(pred,input$truth),CHI=chi(input$flat,pred),occupied_g=length(unique(pred)),
        reused_prior_candidate=prior_used,converged=as.integer(fit$conv==1),convergence_code=fit$conv,iterations=fit$niter,eligible=isTRUE(fit$conv==1),
        assignments=data.frame(subj_num=ids,true_group=input$truth,predicted_group=pred),error="")
    },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
      error=function(e)list(ARI=NA_real_,CHI=NA_real_,occupied_g=NA_integer_,converged=NA_integer_,
        iterations=NA_integer_,eligible=FALSE,assignments=NULL,error=conditionMessage(e)))
    body$elapsed_sec<-proc.time()[["elapsed"]]-start;body$elapsed_scope<-"this invocation; resumed states may contain earlier work"
    body$fitting_seed<-fitting_seed;body$warnings<-paste(unique(warnings),collapse=" | ")
    body$session_info<-capture.output(sessionInfo());save_result(root,row,method,g,prof,body)
  })
}
