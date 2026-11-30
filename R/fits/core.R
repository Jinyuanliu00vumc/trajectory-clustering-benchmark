# Portable shared utilities. Sourcing this file never launches a fit.
bundle_version <- "reduced-ten-v1"
sources <- c("CC","MICE_L","MICE_CS","LME_S","LME_F")
scenarios <- c("SCE2","SCE3")
visits <- c("screening","baseline",paste0("month_",sprintf("%02d",seq(2,24,2))))
time_values <- c(-1,0,seq(2,24,2))
parse_cli <- function() {
  x<-commandArgs(trailingOnly=TRUE); out<-list()
  for(a in x) {
    if(!startsWith(a,"--"))stop("Use --name=value arguments: ",a)
    s<-strsplit(sub("^--","",a),"=",fixed=TRUE)[[1]]
    out[[s[1]]]<-if(length(s)>1)paste(s[-1],collapse="=") else TRUE
  }
  out
}
opt <- function(cli,n,default) if(is.null(cli[[n]]))default else cli[[n]]
csv_values <- function(x) strsplit(as.character(x),",",fixed=TRUE)[[1]]
atomic_rds <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile("checkpoint-",tmpdir=dirname(path));on.exit(unlink(tmp),add=TRUE)
  saveRDS(x,tmp,version=2);if(!file.rename(tmp,path))stop("Could not save ",path)
}
atomic_csv <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile("table-",tmpdir=dirname(path));on.exit(unlink(tmp),add=TRUE)
  write.csv(x,tmp,row.names=FALSE,na="");if(!file.rename(tmp,path))stop("Could not save ",path)
}
ari <- function(a,b) {
  tab<-table(a,b);c2<-function(x)x*(x-1)/2
  obs<-sum(c2(tab));r<-sum(c2(rowSums(tab)));c<-sum(c2(colSums(tab)))
  expected<-r*c/c2(sum(tab));denom<-(r+c)/2-expected
  if(denom==0)return(if(identical(as.integer(factor(a)),as.integer(factor(b))))1 else 0)
  (obs-expected)/denom
}
chi <- function(x,p) {
  g<-length(unique(p));n<-nrow(x);within<-between<-0;mu<-colMeans(x)
  if(g<2 || g>=n)return(NA_real_)
  for(label in unique(p)) {
    z<-x[p==label,,drop=FALSE];m<-colMeans(z)
    within<-within+sum(sweep(z,2,m,"-")^2)
    between<-between+nrow(z)*sum((m-mu)^2)
  }
  if(within<=0)return(NA_real_)
  (between/(g-1))/(within/(n-g))
}
profile <- function(method,burn=1600L,keep=3200L,thin=2L) switch(method,
  GBMT="gaussian_quadratic_scaling0_starts3_iter1000_v1",
  flexmix="gaussian_linear_subject_grouped_v1",
  KML3D="joint_G2to5_redrawings5_seed95300plus100seed_v1",
  LCMM="feature_intercepts_classspecific_slopes_common_randomintercepts_starts3x30_iter200_v1",
  BMM=sprintf("gaussian_fixedintercepts_randomslopes_jointStephens_burn%d_keep%d_thin%d_v1",burn,keep,thin),
  stop("Unknown method ",method))
filename <- function(source,seed,scenario,method,g,prof) {
  suffix<-if(method=="BMM")sub(".*_(burn[0-9]+_keep[0-9]+_thin[0-9]+)_v1$","\\1",prof) else "v1"
  sprintf("%s_seed%03d_%s_%s_G%d_%s.rds",source,as.integer(seed),scenario,method,as.integer(g),suffix)
}
result_path <- function(root,row,method,g,prof)file.path(root,"shared/results",
  filename(row$source,row$seed,row$scenario,method,g,prof))
manifest <- function(root,cli=list()) {
  z<-read.csv(file.path(root,"shared/input_manifest.csv"),stringsAsFactors=FALSE)
  if(!is.null(cli$source))z<-z[z$source%in%csv_values(cli$source),]
  if(!is.null(cli$scenario))z<-z[z$scenario%in%csv_values(cli$scenario),]
  if(!is.null(cli$seed))z<-z[z$seed%in%as.integer(csv_values(cli$seed)),]
  if(!nrow(z))stop("No matching inputs")
  z
}
load_input <- function(root,row) {
  path<-file.path(root,row$relative_path)
  if(!identical(unname(tools::md5sum(path)),as.character(row$input_md5)))stop("Input hash mismatch: ",path)
  dat<-read.csv(path);vars<-if(row$scenario=="SCE2")c("ma_tot","hars_score")else paste0("PC",1:10)
  stopifnot(nrow(dat)==5600,!anyDuplicated(dat[c("subj_num","visit")]),!anyNA(dat[vars]))
  if(row$scenario=="SCE2")dat[vars]<-scale(dat[vars])
  dat$time_num<-time_values[match(dat$visit,visits)]
  dat<-dat[order(dat$subj_num,match(dat$visit,visits)),]
  ids<-sort(unique(dat$subj_num));stopifnot(length(ids)==400)
  truth<-dat$condition[match(ids,dat$subj_num)]
  flat<-do.call(cbind,lapply(visits,function(v) {
    z<-dat[dat$visit==v,];as.matrix(z[match(ids,z$subj_num),vars,drop=FALSE])
  }))
  list(dat=dat,vars=vars,ids=ids,truth=truth,flat=flat)
}
validate_result <- function(x,row,method,g,prof,input=NULL) {
  stopifnot(x$source==row$source,x$seed==row$seed,x$scenario==row$scenario,
    x$method==method,x$g==g,identical(x$input_md5,as.character(row$input_md5)),identical(x$profile,prof))
  if(!is.null(input) && !nzchar(x$error)) {
    a<-x$assignments;stopifnot(nrow(a)==400,!anyDuplicated(a$subj_num))
    a<-a[match(input$ids,a$subj_num),]
    stopifnot(!anyNA(a$predicted_group),identical(as.character(a$true_group),as.character(input$truth)),
      abs(ari(a$predicted_group,input$truth)-x$ARI)<1e-10,
      length(unique(a$predicted_group))==x$occupied_g)
    c<-chi(input$flat,a$predicted_group)
    stopifnot((is.na(c)&&is.na(x$CHI)) || abs(c-x$CHI)<1e-7)
  }
  x
}
cached <- function(root,row,method,g,prof,input=NULL) {
  path<-result_path(root,row,method,g,prof)
  if(!file.exists(path))return(NULL)
  validate_result(readRDS(path),row,method,g,prof,input)
}
save_result <- function(root,row,method,g,prof,body) {
  x<-c(list(source=as.character(row$source),seed=as.integer(row$seed),scenario=as.character(row$scenario),
    method=method,g=as.integer(g),input_md5=as.character(row$input_md5),profile=prof,
    bundle_version=bundle_version),body)
  atomic_rds(x,result_path(root,row,method,g,prof));x
}
with_case_lock <- function(path,code) {
  lock<-paste0(path,".lock");dir.create(dirname(lock),recursive=TRUE,showWarnings=FALSE)
  if(!dir.create(lock,showWarnings=FALSE))stop("Case locked by another process: ",lock,
    ". If interrupted, verify no process is using it before removing this lock directory.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE);force(code)
}
run_jobs <- function(jobs,fun,workers=1L) {
  workers<-as.integer(workers);stopifnot(workers>=1,workers<=8)
  Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1")
  safe<-function(job)tryCatch(fun(job),error=function(e) {
    message("JOB STOPPED: ",conditionMessage(e));structure(conditionMessage(e),class="job_error")})
  if(workers>1 && .Platform$OS.type!="windows") {
    ans<-parallel::mclapply(jobs,safe,mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE)
  } else {
    if(workers>1)warning("Windows: using serial jobs. Split source/scenario jobs across separate R processes instead.")
    ans<-lapply(jobs,safe)
  }
  failures<-vapply(ans,function(x)inherits(x,c("job_error","try-error")),logical(1))
  if(any(failures))stop(sum(failures)," jobs stopped; saved checkpoints remain reusable. Review the log.")
  invisible(ans)
}
check_packages <- function(methods) {
  if(nzchar(Sys.getenv("REVISION_R_LIB"))) .libPaths(c(Sys.getenv("REVISION_R_LIB"),.libPaths()))
  packages<-unique(unname(c(GBMT="gbmt",flexmix="flexmix",KML3D="kml3d",LCMM="lcmm",BMM="mixAK")[methods]))
  if("BMM"%in%methods)packages<-c(packages,"coda")
  expected<-c(gbmt="0.1.4",flexmix="2.3.21",lcmm="2.2.2",mixAK="5.8",coda="0.19.4.1",kml3d="2.4.6.1")
  for(p in packages) {
    if(!requireNamespace(p,quietly=TRUE))stop("Missing package ",p," in this R installation. See README.")
    actual<-as.character(utils::packageVersion(p))
    if(!is.na(expected[p]) && actual!=expected[p])warning("Package ",p," version ",actual,
      " differs from frozen audit version ",expected[p],". Record and review version differences before pooling results.")
  }
}
report_plan <- function(root,rows,methods,gs,burn=1600L,keep=3200L,thin=2L) {
  out<-list()
  for(method in methods) {
    available<-eligible<-0L
    for(i in seq_len(nrow(rows)))for(g in gs) {
      x<-cached(root,rows[i,],method,g,profile(method,burn,keep,thin))
      available<-available+!is.null(x);eligible<-eligible+(!is.null(x)&&isTRUE(x$eligible))
    }
    out[[method]]<-data.frame(method,candidate_groups=paste(gs,collapse=","),
      target_candidates=nrow(rows)*length(gs),cached_candidates=available,eligible_cached=eligible,
      uncached_candidates=nrow(rows)*length(gs)-available)
  }
  do.call(rbind,out)
}
