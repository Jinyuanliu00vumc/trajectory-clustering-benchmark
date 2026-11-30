# Usage: Rscript --vanilla scripts/generate_from_completed.R COMPLETED.csv OUTPUT_DIR SEED
# Run only with records you are authorized to use, in the relevant data environment.
source("R/synthesis.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
seed <- as.integer(args[3])
stopifnot(!is.na(seed))
data <- read.csv(args[1],stringsAsFactors=FALSE)
stopifnot(all(c("subj_num","condition","visit",features) %in% names(data)),
          identical(sort(unique(data$condition)),c("Control","Remitted")))
# Preserve the group order and seeds used for the benchmark's clinical generator.
groups <- c("Remitted","Control")
synthetic <- do.call(rbind,lapply(seq_along(groups),function(i) {
  label <- groups[i]
  fit <- fit_generator(data[data$condition==label,])
  to_long(sample_generator(fit,200L,seed+(i-1L)*1000L),label,1L+(i-1L)*200L)
}))
pca <- prepare_visit_pca(synthetic)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
write.csv(synthetic,file.path(args[2],"synthetic_total_and_item_scores.csv"),row.names=FALSE)
write.csv(pca$data,file.path(args[2],"synthetic_item_pc_trajectories.csv"),row.names=FALSE)
