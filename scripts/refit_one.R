# Refit an approved SCE2 or SCE3 synthetic dataset using the saved fast-method specifications.
source("R/fits/core.R")
source("R/fits/fitters.R")
opts <- parse_cli()
method <- opt(opts,"method","flexmix")
scenario <- opt(opts,"scenario","SCE2")
strategy <- opt(opts,"source","CC")
seed <- as.integer(opt(opts,"seed",1))
requested <- as.integer(csv_values(opt(opts,"k","2,3,4,5")))
stopifnot(method %in% c("GBMT","flexmix","KML3D"),length(requested)>0L,
          all(requested %in% 2:5),!anyDuplicated(requested),length(seed)==1L,!is.na(seed))
root <- normalizePath(".")
rows <- read.csv("data/synthetic/manifest.csv",stringsAsFactors=FALSE)
row <- rows[rows$scenario==scenario & rows$source==strategy & rows$seed==seed,]
stopifnot(nrow(row)==1L)
work <- file.path(root,"output/refits")
dir.create(work,recursive=TRUE,showWarnings=FALSE)
# Store the checkpoint directory under output, with no duplicate copies of the inputs.
# The manifest path is resolved against that directory by the original loading helper.
row$relative_path <- file.path("..","..",row$relative_path)
check_packages(method)
if(method=="KML3D") {
  all_results <- fit_kml_batch(work,row)
  results <- all_results[requested-1L]
} else {
  results <- lapply(requested,function(k) fit_fast(work,row,method,k))
}
small <- do.call(rbind,lapply(results,function(fit) data.frame(
  requested_k=fit$g,occupied_k=fit$occupied_g,ARI=fit$ARI,CHI=fit$CHI,
  usable=fit$eligible,elapsed_seconds=fit$elapsed_sec)))
print(small,row.names=FALSE)
