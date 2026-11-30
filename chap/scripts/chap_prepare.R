args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript chap_prepare.R INPUT_DTA OUTPUT_DIRECTORY")
input_file <- args[[1L]]
output <- args[[2L]]
dir.create(output, showWarnings = FALSE, recursive = TRUE)

visits <- as.data.frame(haven::read_dta(input_file))
visits <- visits[order(visits$episode, visits$visitga), ]
stopifnot(length(unique(visits$episode)) == 3934L,
          all(visits$period2 == 2),
          !anyDuplicated(visits[c("episode", "visitga")]),
          all(is.finite(visits$sbp)), all(is.finite(visits$dbp)))
episode <- unique(visits$episode)
subject <- match(visits$episode, episode)
evaluation_grid <- seq(min(visits$visitga), max(visits$visitga), length.out = 401)
visit_rows <- split(seq_len(nrow(visits)), subject)
pred_batches <- split(seq_along(episode), ceiling(seq_along(episode) / 100))

prepare_outcome <- function(outcome) {
  message("Estimating FACE model for ", outcome)
  dat <- data.frame(argvals = visits$visitga, subj = subject, y = visits[[outcome]])
  face_fit <- face::face.sparse(dat, argvals.new = evaluation_grid,
                                calculate.scores = TRUE, pve = 0.99)
  scores <- matrix(NA_real_, length(episode), face_fit$npc)
  population_mean <- numeric(nrow(visits))
  for (batch in pred_batches) {
    row <- unlist(visit_rows[batch], use.names = FALSE)
    pred <- predict(face_fit, dat[row, ])
    scores[pred$rand_eff$subj, ] <- pred$rand_eff$scores
    population_mean[row] <- pred$mu.pred
  }
  stopifnot(all(is.finite(scores)), all(is.finite(population_mean)))
  basis <- vapply(
    seq_len(face_fit$npc),
    function(j) approx(face_fit$argvals.new, face_fit$eigenfunctions[, j],
                        xout = visits$visitga)$y,
    numeric(nrow(visits))
  )
  stopifnot(all(is.finite(basis)))
  message(outcome, ": FACE retained ", ncol(scores), " components")
  list(scores = scores, basis = basis, mean = population_mean,
       npc = face_fit$npc)
}

sbp <- prepare_outcome("sbp")
dbp <- prepare_outcome("dbp")
scores <- cbind(sbp$scores, dbp$scores)
# PCA on centered FPCA scores in their original scale.
joint_pca <- prcomp(scores, center = TRUE, scale. = FALSE)
stopifnot(ncol(scores) >= 5L)
keep <- seq_len(5L)
pc <- joint_pca$x[, keep, drop = FALSE]
fraction <- joint_pca$sdev^2 / sum(joint_pca$sdev^2)
# Back-project the five joint scores to FPCA coefficients and reconstruct the
# two measurements on each episode's own observed gestational visit times.
coef <- sweep(pc %*% t(joint_pca$rotation[, keep, drop = FALSE]),
              MARGIN = 2L, STATS = joint_pca$center, FUN = "+")
model_data <- data.frame(
  Subject = factor(subject, levels = seq_along(episode)),
  Time = visits$visitga,
  sbp = sbp$mean + rowSums(sbp$basis * coef[subject, seq_len(sbp$npc), drop = FALSE]),
  dbp = dbp$mean + rowSums(dbp$basis * coef[subject, sbp$npc + seq_len(dbp$npc), drop = FALSE])
)
stopifnot(all(is.finite(model_data$sbp)), all(is.finite(model_data$dbp)))

saveRDS(list(model_data = model_data, scores = pc, pve = fraction,
             npc = c(sbp = sbp$npc, dbp = dbp$npc), episode = episode),
        file.path(output, "chap_model_input.rds"))
message("Five joint PCs explained ", signif(sum(fraction[keep]) * 100, 5), "%")
