args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript chap_report.R INPUT_DTA FIT_DIRECTORY OUTPUT_DIRECTORY")
}
visits <- as.data.frame(haven::read_dta(args[[1L]]))
private_dir <- args[[2L]]
output <- args[[3L]]
dir.create(output, showWarnings = FALSE, recursive = TRUE)
inputs <- readRDS(file.path(private_dir, "chap_model_input.rds"))
fit <- readRDS(file.path(private_dir, "chap_gbmt_fit.rds"))
raw_cluster <- as.integer(fit$assign[as.character(seq_along(inputs$episode))])
visits <- visits[order(visits$episode, visits$visitga), ]
stopifnot(identical(unique(visits$episode), inputs$episode),
          !anyNA(raw_cluster), length(unique(raw_cluster)) == 2L)
stopifnot(isTRUE(as.logical(fit$em[which.max(fit$em[, "logLik"]), "converged"])))
visit_rows <- split(seq_len(nrow(visits)), match(visits$episode, inputs$episode))
episode_sbp <- vapply(visit_rows, function(row) mean(visits$sbp[row]), numeric(1))
high <- as.integer(names(which.max(tapply(episode_sbp, raw_cluster, mean))))
group_names <- c("Lower mean SBP", "Higher mean SBP")
group <- factor(ifelse(raw_cluster == high, group_names[2L], group_names[1L]),
                levels = group_names)
visits$cluster <- group[match(visits$episode, inputs$episode)]
group_n <- as.integer(table(group))
write.csv(data.frame(episode = inputs$episode, gbmt_cluster = raw_cluster,
                     profile = as.character(group)),
          file.path(private_dir, "chap_gbmt_assignments.csv"), row.names = FALSE)

fixed_features <- c("age", "diabetes", "ckd", "chtndx_any", "nullip", "tobacco")
for (variable in fixed_features) {
  stopifnot(all(vapply(visit_rows, function(i) length(unique(visits[[variable]][i])) == 1L,
                       logical(1))))
}
clinical <- visits[!duplicated(visits$episode), fixed_features]
first_bmi_row <- vapply(visit_rows, function(row) {
  observed <- row[!is.na(visits$bmi[row])]
  if (length(observed)) observed[1L] else NA_integer_
}, integer(1))
clinical$bmi <- visits$bmi[first_bmi_row]
clinical$bmi_ga <- visits$visitga[first_bmi_row]
clinical$cluster <- group

variables <- c(age = "Maternal age, years", bmi = "First recorded BMI, kg/m^2",
               chtndx_any = "Recorded chronic hypertension diagnosis",
               diabetes = "Type 2 diabetes", ckd = "Chronic kidney disease",
               nullip = "Nulliparous", tobacco = "Recorded tobacco use")
summaries <- lapply(names(variables), function(v) {
  values <- split(clinical[[v]], group)
  n <- vapply(values, function(x) sum(!is.na(x)), integer(1))
  if (v %in% c("age", "bmi")) {
    means <- vapply(values, mean, numeric(1), na.rm = TRUE)
    sd <- vapply(values, sd, numeric(1), na.rm = TRUE)
    cells <- sprintf("%.1f (%.1f)", means, sd)
    delta <- unname(diff(means))
    unit <- if (v == "age") "years" else "kg/m^2"
  } else {
    stopifnot(all(na.omit(clinical[[v]]) %in% c(0, 1)))
    cases <- vapply(values, function(x) sum(x == 1, na.rm = TRUE), integer(1))
    pct <- 100 * cases / n
    cells <- sprintf("%d/%d (%.1f%%)", cases, n, pct)
    delta <- unname(diff(pct))
    unit <- "percentage points"
  }
  data.frame(variable = v, characteristic = variables[[v]],
             lower = cells[1L], higher = cells[2L],
             lower_observed = n[1L], higher_observed = n[2L],
             difference = delta, unit = unit)
})
summary <- do.call(rbind, summaries)
write.csv(summary, file.path(output, "chap_clinical_summary.csv"), row.names = FALSE)

week <- aggregate(visits[c("sbp", "dbp")],
                  by = visits[c("episode", "wk", "cluster")], FUN = mean)
weekly <- do.call(rbind, lapply(c("sbp", "dbp"), function(outcome) {
  combinations <- split(week, list(week$wk, week$cluster), drop = TRUE)
  do.call(rbind, lapply(combinations, function(d) {
    bp <- d[[outcome]]
    data.frame(week = d$wk[1L], cluster = d$cluster[1L],
               measure = toupper(outcome), n = length(bp), mean = mean(bp),
               q25 = quantile(bp, 0.25, names = FALSE),
               q75 = quantile(bp, 0.75, names = FALSE))
  }))
}))
support <- aggregate(n ~ week + measure, data = weekly,
                     FUN = function(n) if (length(n) == 2L) min(n) else 0L)
k <- paste(weekly$week, weekly$measure)
eligible <- paste(support$week[support$n >= 20L], support$measure[support$n >= 20L])
figure_data <- weekly[k %in% eligible, ]
stopifnot(length(unique(figure_data$week)) > 15L)
write.csv(weekly, file.path(output, "chap_weekly_summary.csv"), row.names = FALSE)

library(ggplot2)
library(patchwork)

count_data <- data.frame(
  method = factor(c("GBMT", "flexmix", "LCMM", "mixAK"),
                  levels = c("mixAK", "LCMM", "flexmix", "GBMT")),
  count = c(2L, 2L, 2L, 3L)
)
count_panel <- ggplot(count_data, aes(count, method)) +
  geom_point(aes(shape = count == 3L), color = "#12658B", size = 2.45) +
  geom_text(data = subset(count_data, count == 3L),
            label = "Third cluster: 40 episodes", nudge_x = 0.17,
            hjust = 0, color = "#17232E", size = 3.05) +
  scale_shape_manual(values = c(16, 18), guide = "none") +
  scale_x_continuous(breaks = 2:5, limits = c(1.85, 5.15), expand = expansion(0)) +
  labs(title = "a  Cluster count selected by CHI (original analysis)",
       x = "Selected cluster count", y = NULL) +
  theme_classic(base_size = 10) +
  theme(panel.grid.major.x = element_line(color = "#DFE5EB", linewidth = 0.3),
        axis.ticks.y = element_blank(), plot.title = element_text(face = "bold", size = 10.5),
        plot.title.position = "plot", plot.margin = margin(5, 8, 6, 5))

colors <- setNames(c("#18799B", "#B95631"), group_names)
legend <- setNames(sprintf("%s (n = %s)", group_names,
                            format(group_n, big.mark = ",", trim = TRUE)), group_names)
individual <- rbind(
  data.frame(episode = visits$episode, time = visits$visitga,
             cluster = visits$cluster, measure = "SBP", pressure = visits$sbp),
  data.frame(episode = visits$episode, time = visits$visitga,
             cluster = visits$cluster, measure = "DBP", pressure = visits$dbp)
)
profile_panel <- ggplot(figure_data, aes(week + 0.5, mean, color = cluster, fill = cluster)) +
  geom_line(data = individual, aes(time, pressure, group = episode, color = cluster),
            inherit.aes = FALSE, linewidth = 0.18, alpha = 0.055, show.legend = FALSE) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.17, color = NA) +
  geom_line(linewidth = 0.90) +
  facet_wrap(~factor(measure, levels = c("SBP", "DBP")), scales = "free_y",
             labeller = as_labeller(c(SBP = "Systolic blood pressure", DBP = "Diastolic blood pressure"))) +
  scale_color_manual(values = colors, labels = legend) +
  scale_fill_manual(values = colors, labels = legend) +
  scale_x_continuous(breaks = seq(5, 40, by = 5)) +
  labs(title = "b  Blood pressure trajectories in the two-cluster GBMT refit",
       x = "Gestational week", y = "Blood pressure (mm Hg)", color = NULL, fill = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"), panel.spacing = grid::unit(1, "lines"),
        plot.title = element_text(face = "bold", size = 10.5), plot.title.position = "plot",
        plot.margin = margin(5, 8, 5, 5))
p <- (count_panel / profile_panel) + plot_layout(heights = c(1.75, 3.45))
ggsave(file.path(output, "chap_gbmt_profiles.pdf"), p, width = 7.0, height = 5.2,
       useDingbats = FALSE)
ggsave(file.path(output, "chap_gbmt_profiles.png"), p, width = 7.0, height = 5.2,
       dpi = 350, bg = "white")

source_bp <- aggregate(visits[c("sbp","dbp")], by = visits[c("episode", "cluster")], FUN = mean)
bp_summary <- aggregate(source_bp[c("sbp", "dbp")], by = source_bp["cluster"], FUN = mean)
metadata <- data.frame(
    episodes = length(inputs$episode), observed_visits = nrow(visits),
    visit_min = min(visits$visitga), visit_max = max(visits$visitga),
    lower_n = group_n[1L], higher_n = group_n[2L],
    sbp_fpcs = unname(inputs$npc["sbp"]), dbp_fpcs = unname(inputs$npc["dbp"]),
    pca5_pve = sum(inputs$pve[seq_len(5)]),
    bmi_ga_lower = median(clinical$bmi_ga[group == group_names[1L]], na.rm = TRUE),
    bmi_ga_higher = median(clinical$bmi_ga[group == group_names[2L]], na.rm = TRUE),
    min_week = min(figure_data$week), max_week = max(figure_data$week),
    mean_sbp_lower = bp_summary$sbp[1L], mean_sbp_higher = bp_summary$sbp[2L],
    mean_dbp_lower = bp_summary$dbp[1L], mean_dbp_higher = bp_summary$dbp[2L])
write.csv(metadata, file.path(output, "chap_analysis_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output, "session_info.txt"))
print(metadata)
print(summary, row.names = FALSE)
print(fit$em)
