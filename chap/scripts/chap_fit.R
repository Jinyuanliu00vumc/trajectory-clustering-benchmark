args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript chap_fit.R FIT_DIRECTORY")
output <- args[[1L]]
inputs <- readRDS(file.path(output, "chap_model_input.rds"))
data <- inputs$model_data
counts <- table(data$Subject)
two_visit <- names(counts[counts == 2L])
# The package requires three times per episode for a quadratic fit. For the few
# episodes with two visits, interpolate a midpoint within their observed span.
if (length(two_visit)) {
  two_rows <- data[data$Subject %in% two_visit, ]
  midpoints <- aggregate(two_rows[c("Time", "sbp", "dbp")], by = two_rows["Subject"], FUN = mean)
  data <- rbind(data, midpoints)
  data <- data[order(data$Subject, data$Time), ]
}
stopifnot(min(table(data$Subject)) >= 3L, !anyDuplicated(data[c("Subject", "Time")]))
message("Starting GBMT with K=2; interpolated midpoints: ", length(two_visit))
set.seed(20261128)
fit <- gbmt::gbmt(x.names = c("sbp", "dbp"), unit = "Subject", time = "Time",
                  ng = 2, d = 2, data = data, scaling = 0, nstart = 3,
                  maxit = 5000, quiet = FALSE)
stopifnot(length(fit$assign) == length(inputs$episode),
          setequal(names(fit$assign), as.character(seq_along(inputs$episode))),
          length(unique(fit$assign)) == 2L)
saveRDS(fit, file.path(output, "chap_gbmt_fit.rds"))
print(fit$em)
print(table(fit$assign))
