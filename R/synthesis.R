# Frozen corrected generator and visit-varying PCA helpers; no fitting on source().
visits <- c("screening", "baseline", paste0("month_",sprintf("%02d",seq(2,24,2))))
time_values <- c(-1,0,seq(2,24,2))
items <- c(paste0("ma_",1:10),paste0("hars_",1:14,"_sev"))
features <- c("ma_tot","hars_score",items)

to_wide <- function(dat, vars) {
  stopifnot(!anyDuplicated(dat[c("subj_num","visit")]))
  ids <- sort(unique(dat$subj_num))
  mat <- matrix(NA_real_,length(ids),length(vars)*length(visits))
  for(t in seq_along(visits)) {
    z <- dat[dat$visit==visits[t], ]
    mat[, (t-1L)*length(vars)+seq_along(vars)] <- as.matrix(z[match(ids,z$subj_num),vars,drop=FALSE])
  }
  list(matrix=mat, ids=ids)
}

repair_correlation <- function(r) {
  r <- (r+t(r))/2
  eig <- eigen(r,symmetric=TRUE)
  # Spectral flooring gives an explicitly checked positive-definite approximation.
  # Record its size; this is not the student's nonconverged nearPD result.
  fixed <- tcrossprod(sweep(eig$vectors,2,sqrt(pmax(eig$values,1e-7)),"*"))
  fixed <- cov2cor(fixed)
  stopifnot(all(is.finite(fixed)),max(abs(diag(fixed)-1))<1e-10)
  chol(fixed)
  list(matrix=fixed,min_eigen_before=min(eig$values),
       min_eigen_after=min(eigen(fixed,symmetric=TRUE,only.values=TRUE)$values),
       max_adjustment=max(abs(fixed-r)),mean_adjustment=mean(abs(fixed-r)))
}

fit_generator <- function(dat) {
  wide <- to_wide(dat,features)$matrix
  stopifnot(!anyNA(wide))
  suppressWarnings(r <- cor(wide,method="spearman"))
  undefined <- sum(!is.finite(r))
  r[!is.finite(r)] <- 0
  diag(r) <- 1
  target <- r
  r <- 2*sin(pi*r/6)
  adj <- repair_correlation(r)
  list(wide=wide,chol=chol(adj$matrix),diagnostic=adj,
       target=target,undefined=undefined)
}

sample_generator <- function(fit,n,seed) {
  set.seed(seed)
  z <- matrix(rnorm(n*ncol(fit$wide)),n,ncol(fit$wide)) %*% fit$chol
  u <- pnorm(z)
  simulated <- matrix(NA_real_,n,ncol(u))
  for(j in seq_len(ncol(u))) {
    observed <- sort(fit$wide[,j])
    simulated[,j] <- observed[pmax(1L,pmin(length(observed),ceiling(u[,j]*length(observed))))]
    stopifnot(all(simulated[,j] %in% observed))
  }
  simulated
}

to_long <- function(mat,group,start) {
  n <- nrow(mat); p <- length(features)
  values <- matrix(NA_real_,n*length(visits),p)
  for(t in seq_along(visits)) values[seq(t,nrow(values),by=length(visits)),] <-
    mat[,(t-1L)*p+seq_len(p),drop=FALSE]
  z <- data.frame(subj_num=rep(seq(start,length.out=n),each=length(visits)),
                  visit=rep(visits,n),condition=group,values,check.names=FALSE)
  names(z)[4:ncol(z)] <- features
  z
}

prepare_visit_pca <- function(dat,n_pc=10) {
  x <- as.matrix(dat[items])
  variable <- apply(x,2,sd)>0
  stopifnot(!anyNA(x),sum(variable)>=n_pc)
  # One pooled item basis shared across all visits in this replicate.
  # No group labels enter fitting or projection.
  fit <- prcomp(x[,variable,drop=FALSE],center=TRUE,scale.=TRUE)
  scores <- fit$x[,seq_len(n_pc),drop=FALSE]
  z <- dat[c("subj_num","visit","condition")]
  z <- cbind(z,as.data.frame(scores))
  z$time_num <- time_values[match(z$visit,visits)]
  list(data=z,fit=fit,variance=sum(fit$sdev[seq_len(n_pc)]^2)/sum(fit$sdev^2))
}

