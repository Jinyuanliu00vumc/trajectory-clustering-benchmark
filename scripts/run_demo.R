# Run from the repository root. The source records are generated independently here.
source("R/fits/core.R")
source("R/synthesis.R")
set.seed(13284)
n_per_group <- 36L
n <- 2L * n_per_group
group <- rep(c("A", "B"), each=n_per_group)
subject_effect <- rnorm(n)
source_data <- expand.grid(visit=visits,subj_num=seq_len(n),stringsAsFactors=FALSE)
t <- time_values[match(source_data$visit,visits)]/24
ids <- source_data$subj_num
is_b <- group[ids]=="B"
source_data$condition <- group[ids]
for (j in seq_along(features)) {
  source_data[[features[j]]] <- 0.6*subject_effect[ids] + 0.5*t +
    is_b*(0.5+1.2*t)*cos(j/6) + rnorm(nrow(source_data),sd=0.55)
}
# Remove a visit for twelve participants. Both strategies start from the same rows.
miss <- ids %in% c(1:6,37:42) & source_data$visit=="month_08"
source_data[miss,features] <- NA_real_
complete_ids <- setdiff(seq_len(n),unique(ids[miss]))
complete_cases <- source_data[ids %in% complete_ids,]
visit_median <- source_data
for (feature in features) {
  medians <- tapply(source_data[[feature]],source_data$visit,median,na.rm=TRUE)
  visit_median[[feature]][miss] <- medians[source_data$visit[miss]]
}

run_strategy <- function(name, source) {
  groups <- sort(unique(source$condition))
  synthetic <- do.call(rbind,lapply(seq_along(groups),function(i) {
    g <- groups[[i]]
    fit <- fit_generator(source[source$condition==g,])
    to_long(sample_generator(fit,50L,740L+i),g,1L+(i-1L)*50L)
  }))
  features_to_cluster <- c("ma_tot","hars_score")
  synthetic[features_to_cluster] <- scale(synthetic[features_to_cluster])
  input <- to_wide(synthetic,features_to_cluster)
  truth <- synthetic$condition[match(input$ids,synthetic$subj_num)]
  run_candidate <- function(method,k) {
    if (method=="k-means") {
      set.seed(1380L+k)
      assignment <- kmeans(input$matrix,centers=k,nstart=5L)$cluster
    } else {
      assignment <- cutree(hclust(dist(input$matrix),method="ward.D2"),k=k)
    }
    data.frame(preprocessing=name,method=method,requested_k=k,occupied_k=length(unique(assignment)),
      ARI=ari(truth,assignment),CHI=chi(input$matrix,assignment))
  }
  do.call(rbind,lapply(c("k-means","Ward"),function(method) {
    results <- do.call(rbind,lapply(2:5,function(k) run_candidate(method,k)))
    selected <- order(-results$CHI,results$requested_k)[1]
    results$known_count <- results$requested_k==2L
    results$selected <- seq_len(nrow(results))==selected
    results
  }))
}

results <- rbind(run_strategy("complete cases",complete_cases),run_strategy("visit median",visit_median))
stopifnot(nrow(results)==16,sum(results$known_count)==4,sum(results$selected)==4)
dir.create("output",showWarnings=FALSE)
write.csv(results,"output/demo_candidate_metrics.csv",row.names=FALSE)
print(results[results$known_count | results$selected,],row.names=FALSE)
