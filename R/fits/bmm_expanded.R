# Generalize the established corrected-input BMM to fixed G=2:5.
# No automatic chain extension, changes to outcome model, or diagnostic exclusions.
source("R/fits/bmm.R")
label_distance<-function(a,b,g) {
 tab<-table(factor(a,levels=seq_len(g)),factor(b,levels=seq_len(g)))
 permute<-function(x)if(length(x)==1)list(x)else unlist(lapply(seq_along(x),function(j)
  lapply(permute(x[-j]),function(v)c(x[j],v))),recursive=FALSE)
 best<-max(vapply(permute(seq_len(g)),function(p)sum(tab[cbind(seq_len(g),p)]),numeric(1)))
 length(a)-best
}
fit_bmm_expanded<-function(root,row,g,burn=1600L,keep=3200L,thin=2L,initial_states=NULL) {
 stopifnot(row$scenario=="SCE3",g%in%2:5,burn==1600,keep==3200,thin==2)
 method<-"BMM";prof<-profile(method,burn,keep,thin);input<-load_input(root,row)
 if(!is.null(initial_states)) {
  stopifnot(initial_states$g==g,initial_states$input_md5==row$input_md5)
  prof<-sub("gaussian_fixed","gaussian_blup_kmeans_initialized_fixed",prof,fixed=TRUE)
 }
 # Preserve the separately approved, completed longer-burn result; do not refit it at the old length.
 if(g==2 && row$source=="CC" && row$seed==9) {
  prior_prof<-profile(method,6400,keep,thin)
  prior_path<-result_path(root,row,method,g,prior_prof)
  if(file.exists(prior_path))return(validate_result(readRDS(prior_path),row,method,g,prior_prof,input))
 }
 old<-cached(root,row,method,g,prof,input)
 if(!is.null(old))return(old)
 path<-result_path(root,row,method,g,prof)
 with_case_lock(path,{
  key<-sub("\\.rds$","",basename(path));stem<-file.path(root,"shared/fits",key)
  fitting_seed<-95301L+100L*(row$seed-1L)+(g-2L);set.seed(fitting_seed)
  start<-proc.time()[["elapsed"]];warnings<-character()
  ans<-tryCatch(withCallingHandlers({
   dat<-input$dat;vars<-input$vars;raw_path<-paste0(stem,"_original_chains.rds")
   if(file.exists(raw_path)) {
    state<-readRDS(raw_path);stopifnot(state$input_md5==row$input_md5,state$profile==prof,state$g==g)
    fit<-state$fit
   } else {
    fitargs<-list(y=as.matrix(dat[vars]),dist=rep("gaussian",length(vars)),
     id=as.integer(factor(dat$subj_num)),x=rep(list("empty"),length(vars)),
     z=replicate(length(vars),matrix(dat$time_num,ncol=1),simplify=FALSE),
     random.intercept=rep(FALSE,length(vars)),
     nMCMC=c(burn=burn,keep=keep,thin=thin,info=keep),
     prior.b=list(priorK="fixed",Kmax=g),init.b=list(K=g),PED=TRUE,silent=TRUE)
    if(!is.null(initial_states)) {
     fitargs$init.b<-initial_states$chain1;fitargs$init2.b<-initial_states$chain2
     fitargs$scale.b<-initial_states$scale
    }
    fit<-do.call(mixAK::GLMM_MCMC,fitargs)
    if(!is.null(initial_states))for(j in 1:2) {
     stopifnot(isTRUE(all.equal(fit[[j]]$prior.b,initial_states$reference_prior_b,check.attributes=FALSE)),
       isTRUE(all.equal(fit[[j]]$prior.alpha,initial_states$reference_prior_alpha,check.attributes=FALSE)),
       isTRUE(all.equal(fit[[j]]$prior.eps,initial_states$reference_prior_eps,check.attributes=FALSE)))
    }
    atomic_rds(list(fit=fit,input_md5=row$input_md5,profile=prof,g=g),raw_path)
   }
   message("BMM sampling saved: ",row$source," seed ",row$seed," G=",g)
   obj<-mixAK::NMixRelabel(fit,type="stephens",jointly=TRUE,prob=numeric(0),keep.comp.prob=TRUE,silent=TRUE)
   stopifnot(identical(dim(obj[[1]]$comp.prob),c(as.integer(keep),as.integer(400*g))),
    identical(dim(obj[[2]]$comp.prob),c(as.integer(keep),as.integer(400*g))))
   idx<-matrix(seq_len(400*g),400,g,byrow=TRUE)
   probability<-function(d) {
    p<-matrix(colMeans(d)[idx],400,g)
    stopifnot(all(is.finite(p)),max(abs(rowSums(p)-1))<1e-6)
    p
   }
   pooled<-probability(rbind(obj[[1]]$comp.prob,obj[[2]]$comp.prob))
   stopifnot(max(abs(pooled-obj[[1]]$poster.comp.prob))<1e-6)
   probs<-list(pooled=pooled)
   for(j in 1:2) {
    d<-obj[[j]]$comp.prob
    probs[[paste0("chain",j)]]<-probability(d)
    probs[[paste0("chain",j,"_first")]]<-probability(d[seq_len(keep/2),,drop=FALSE])
    probs[[paste0("chain",j,"_last")]]<-probability(d[seq(keep/2+1,keep),,drop=FALSE])
   }
   pred<-lapply(probs,max.col,ties.method="first")
   stability<-do.call(rbind,lapply(names(pred),function(nm)data.frame(subset=nm,
    ARI_vs_truth=ari(pred[[nm]],input$truth),ARI_vs_pooled=ari(pred[[nm]],pred$pooled),
    disagree_vs_pooled=label_distance(pred[[nm]],pred$pooled,g))))
   checks<-bmm_checks(obj)
   chain_diff<-label_distance(pred$chain1,pred$chain2,g)
   dev<-checks$rhat[checks$quantity=="deviance_1"]
   review<-chain_diff>20 || any(stability$disagree_vs_pooled>20) ||
    length(unique(pred$pooled))<2 || any(!is.finite(checks$rhat)) || dev>1.1
   # This is an operational inspection trigger, not proof of invalidity or an exclusion rule.
   atomic_csv(checks,paste0(stem,"_parameters.csv"))
   atomic_csv(stability,paste0(stem,"_classifications.csv"))
   subassign<-data.frame(subj_num=input$ids,true_group=input$truth)
   for(nm in names(pred))subassign[[nm]]<-pred[[nm]]
   atomic_csv(subassign,paste0(stem,"_subset_assignments.csv"))
   for(j in 1:2){obj[[j]]$comp.prob<-NULL;obj[[j]]$comp.prob_b<-NULL}
   atomic_rds(list(fit=obj,input_md5=row$input_md5,profile=prof,g=g),paste0(stem,"_joint_relabel.rds"))
   list(ARI=ari(pred$pooled,input$truth),CHI=chi(input$flat,pred$pooled),
    occupied_g=length(unique(pred$pooled)),converged=NA_integer_,eligible=NA,
    classification_integrity_verified=TRUE,status="diagnostics_pending_review",
    operational_review_required=review,chain_disagreements=chain_diff,
    max_subset_disagreements=max(stability$disagree_vs_pooled),
    diagnostic_max_rhat=max(checks$rhat),diagnostic_min_ess=min(checks$effective_size),
    deviance_rhat=dev,parameter_checks=checks,classification_checks=stability,
    assignments=data.frame(subj_num=input$ids,true_group=input$truth,predicted_group=pred$pooled),error="")
  },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
   error=function(e)list(ARI=NA_real_,CHI=NA_real_,occupied_g=NA_integer_,converged=NA_integer_,
    eligible=NA,operational_review_required=TRUE,assignments=NULL,error=conditionMessage(e)))
  ans$elapsed_sec<-proc.time()[["elapsed"]]-start;ans$elapsed_scope<-"this invocation; cached sampling excluded"
  ans$fitting_seed<-fitting_seed;ans$warnings<-paste(unique(warnings),collapse=" | ")
  ans$session_info<-capture.output(sessionInfo());save_result(root,row,method,g,prof,ans)
 })
}
