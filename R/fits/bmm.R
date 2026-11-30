# Diagnostic screening is necessary, but passing it is not a proof of convergence.
bmm_parameters <- function(chain) {
    blocks<-list(deviance=matrix(chain$Deviance,ncol=1),conditional_deviance=matrix(chain$Cond.Deviance,ncol=1),
      residual_sd=chain$sigma_eps,fixed_effects=chain$alpha,
      weights=mixAK::NMixChainComp(chain,param="w_b",relabel=TRUE),
      means=mixAK::NMixChainComp(chain,param="mu_b",relabel=TRUE),
      covariance=mixAK::NMixChainComp(chain,param="Sigma_b",relabel=TRUE),
      correlation=mixAK::NMixChainComp(chain,param="cor_b",relabel=TRUE))
    pieces<-lapply(names(blocks),function(nm) {
      x<-blocks[[nm]];if(is.null(x))return(NULL)
      x<-as.matrix(x);if(!ncol(x))return(NULL)
      colnames(x)<-paste0(nm,"_",seq_len(ncol(x)));x
    });do.call(cbind,pieces)
}
bmm_checks <- function(relabeled) {
  a<-bmm_parameters(relabeled[[1]]);b<-bmm_parameters(relabeled[[2]])
  stopifnot(identical(dim(a),dim(b)),nrow(a)>3,ncol(a)>0)
  do.call(rbind,lapply(seq_len(ncol(a)),function(j) {
    v<-tryCatch({
      if(!all(is.finite(c(a[,j],b[,j]))))stop("nonfinite draws")
      chains<-coda::mcmc.list(coda::mcmc(a[,j]),coda::mcmc(b[,j]))
      c(rhat=coda::gelman.diag(chains,autoburnin=FALSE,multivariate=FALSE)$psrf[1,1],
        ess=unname(coda::effectiveSize(chains))[1])
    },error=function(e)c(rhat=Inf,ess=0))
    data.frame(quantity=colnames(a)[j],rhat=v[1],effective_size=v[2])
  }))
}
bmm_trace_pdf <- function(relabeled,checks,path) {
  a<-bmm_parameters(relabeled[[1]]);b<-bmm_parameters(relabeled[[2]])
  # Inspect the worst monitored parameters plus deviance, using a fixed rule.
  selected<-unique(c(grep("^deviance_",colnames(a)),head(order(-checks$rhat),12)))
  grDevices::pdf(path,width=9,height=8);on.exit(grDevices::dev.off(),add=TRUE)
  graphics::par(mfrow=c(3,2),mar=c(3,3,3,1))
  for(j in selected) {
    graphics::matplot(cbind(a[,j],b[,j]),type="l",lty=1,col=c("#007A87","#B13B59"),
      xlab="Retained draw",ylab="Parameter",main=paste0(colnames(a)[j],"; Rhat=",signif(checks$rhat[j],3)))
  }
}
fit_bmm <- function(root,row,burn=1600L,keep=3200L,thin=2L) {
  method<-"BMM";g<-2L;prof<-profile(method,burn,keep,thin);input<-load_input(root,row)
  old<-cached(root,row,method,g,prof,input);if(!is.null(old))return(old)
  path<-result_path(root,row,method,g,prof)
  with_case_lock(path,{
    dat<-input$dat;vars<-input$vars;ids<-input$ids
    fitting_seed<-95301L+100L*(row$seed-1L);set.seed(fitting_seed)
    stem<-file.path(root,"shared/fits",sub("\\.rds$","",basename(path)))
    raw_path<-paste0(stem,"_original_chains.rds");aligned_path<-paste0(stem,"_joint_relabel.rds")
    warnings<-character();start<-proc.time()[["elapsed"]]
    body<-tryCatch(withCallingHandlers({
      if(file.exists(raw_path)) {
        state<-readRDS(raw_path)
        stopifnot(identical(state$input_md5,as.character(row$input_md5)),identical(state$profile,prof))
        fit<-state$fit
      } else {
        fit<-mixAK::GLMM_MCMC(y=as.matrix(dat[vars]),dist=rep("gaussian",length(vars)),
          id=as.integer(factor(dat$subj_num)),x=rep(list("empty"),length(vars)),
          z=replicate(length(vars),matrix(dat$time_num,ncol=1),simplify=FALSE),
          random.intercept=rep(FALSE,length(vars)),nMCMC=c(burn=burn,keep=keep,thin=thin,info=keep),
          prior.b=list(priorK="fixed",Kmax=2),init.b=list(K=2),PED=TRUE,silent=TRUE)
        atomic_rds(list(fit=fit,input_md5=as.character(row$input_md5),profile=prof),raw_path)
      }
      if(file.exists(aligned_path)) {
        state<-readRDS(aligned_path)
        stopifnot(identical(state$input_md5,as.character(row$input_md5)),identical(state$profile,prof))
        aligned<-state$fit
      } else {
        aligned<-mixAK::NMixRelabel(fit,type="stephens",jointly=TRUE,prob=numeric(0),silent=TRUE)
        atomic_rds(list(fit=aligned,input_md5=as.character(row$input_md5),profile=prof),aligned_path)
      }
      checks<-bmm_checks(aligned)
      bmm_trace_pdf(aligned,checks,paste0(stem,"_traces.pdf"))
      pass<-all(is.finite(checks$rhat)) && all(checks$rhat<=1.10) &&
        all(is.finite(checks$effective_size)) && all(checks$effective_size>=100)
      prob<-aligned[[1]]$poster.comp.prob
      stopifnot(nrow(prob)==400,ncol(prob)==2,all(is.finite(prob)),
        max(abs(rowSums(prob)-1))<1e-6,isTRUE(all.equal(prob,aligned[[2]]$poster.comp.prob)))
      pred<-max.col(prob,ties.method="first")
      atomic_csv(checks,paste0(stem,"_diagnostics.csv"))
      list(ARI=ari(pred,input$truth),CHI=chi(input$flat,pred),occupied_g=length(unique(pred)),
        converged=NA_integer_,iterations=NA_integer_,eligible=pass,
        diagnostic_max_rhat=max(checks$rhat),diagnostic_min_ess=min(checks$effective_size),
        diagnostic_checks=checks,diagnostic_thresholds="Rhat<=1.10, ESS>=100 for every monitored parameter",
        assignments=data.frame(subj_num=ids,true_group=input$truth,predicted_group=pred),error="")
    },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
      error=function(e)list(ARI=NA_real_,CHI=NA_real_,occupied_g=NA_integer_,converged=NA_integer_,
        iterations=NA_integer_,eligible=FALSE,assignments=NULL,error=conditionMessage(e)))
    body$elapsed_sec<-proc.time()[["elapsed"]]-start;body$elapsed_scope<-"this invocation; cached chain work excluded"
    body$fitting_seed<-fitting_seed;body$warnings<-paste(unique(warnings),collapse=" | ")
    body$session_info<-capture.output(sessionInfo());save_result(root,row,method,g,prof,body)
  })
}
gate_path <- function(root,prof)file.path(root,"shared/gates",paste0(prof,".rds"))
run_bmm_gate <- function(root,rows,burn,keep,thin) {
  prof<-profile("BMM",burn,keep,thin)
  test<-rows[rows$source=="CC" & rows$seed==1,]
  if(nrow(test)!=2 || !setequal(test$scenario,scenarios))stop("Gate needs CC seed 1 in both scenarios; omit filters.")
  ans<-lapply(seq_len(nrow(test)),function(i)fit_bmm(root,test[i,],burn,keep,thin))
  tab<-do.call(rbind,lapply(ans,function(x)data.frame(scenario=x$scenario,eligible=x$eligible,
    max_rhat=if(is.null(x$diagnostic_max_rhat))NA_real_ else x$diagnostic_max_rhat,
    min_ess=if(is.null(x$diagnostic_min_ess))NA_real_ else x$diagnostic_min_ess,error=x$error)))
  gate<-list(profile=prof,passed=all(tab$eligible),cases=test[c("source","seed","scenario","input_md5")],
    diagnostics=tab,checked_at=as.character(Sys.time()))
  atomic_rds(gate,gate_path(root,prof));print(tab,row.names=FALSE)
  if(!gate$passed)stop("BMM GATE DID NOT PASS. Do not launch the batch. Return diagnostics for review; no automatic chain extension.")
  message("BMM gate passed the numerical screening. Every batch fit will still be checked individually.")
}
require_bmm_gate <- function(root,rows,burn,keep,thin) {
  prof<-profile("BMM",burn,keep,thin);path<-gate_path(root,prof)
  if(!file.exists(path))stop("Run --phase=bmm-gate for this exact chain configuration first.")
  gate<-readRDS(path);stopifnot(identical(gate$profile,prof))
  if(!isTRUE(gate$passed))stop("BMM gate failed; batch is blocked.")
  allrows<-manifest(root);for(i in seq_len(nrow(gate$cases))) {
    z<-gate$cases[i,];r<-allrows[allrows$source==z$source & allrows$seed==z$seed & allrows$scenario==z$scenario,]
    stopifnot(nrow(r)==1,r$input_md5==z$input_md5)
  }
}
