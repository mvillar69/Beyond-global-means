# Water temperature analysis: Beyond global means
# Inputs: seven quality-controlled Excel workbooks, sheet R, date and temperature.
# Verify daily input before running; use 3hour for original logger observations.
# No interpolation. All inference uses observed monthly means.

# 1. Configuration and dependencies ------------------------------------------------
# Run in a fresh R session from the repository root.

required <- c("readxl", "dplyr", "tidyr", "lubridate", "ggplot2", "glmmTMB", "emmeans", "patchwork")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install packages: ", paste(missing, collapse = ", "))
library(dplyr)
library(lubridate)
library(ggplot2)
library(glmmTMB)
data_dir <- Sys.getenv("LAKE_DATA_DIR", unset = "data")
files <- file.path(data_dir, paste0("temperatures_", c("LaCaldera2mfondo", "LaCaldera2msup", "LagunaLarga2m", "LagunaLarga4m", "LagunaLarga6m", "RioSeco", "AguasVerdes"), ".xlsx"))
if (!all(file.exists(files))) stop("Missing files: ", paste(files[!file.exists(files)], collapse = ", "))

input_resolution <- "daily"
stopifnot(input_resolution %in% c("daily", "3hour"))
min_daily_records <- if (input_resolution == "daily") 1L else 6L
min_month_coverage <- 0.75

# Define the absolute output directory
out_dir <- Sys.getenv("LAKE_OUTPUT_DIR", unset = file.path(data_dir, "publication_temperature_results"))

# Create the output directory if it does not exist
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

# Verify that the directory exists
if (!dir.exists(out_dir)) {
  stop("Unable to create output directory: ", out_dir)
}

# Verify writing permissions
if (file.access(out_dir, mode = 2) != 0) {
  stop("Output directory is not writable: ", out_dir)
}

# Prevent mixing outputs from different runs.
if (length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory is not empty. Choose a new LAKE_OUTPUT_DIR.")
}

# Display the output directory
message("All results will be saved in: ", out_dir)

# 2. Input validation and monthly aggregation ------------------------------------
read_observed <- function(path) {
  message("Reading: ", basename(path))
  n_cols <- ncol(readxl::read_excel(path, sheet = "R", n_max = 0))
  if (n_cols < 2L) stop("Expected at least two columns: ", path)
  x <- readxl::read_excel(path, sheet = "R",
    col_types = c("date", "numeric", rep("skip", n_cols - 2L)))
  names(x) <- c("timestamp", "temp")
  x <- x %>% filter(!is.na(timestamp), is.finite(temp)) %>%
    group_by(timestamp) %>% summarise(temp = mean(temp), .groups = "drop") %>%
    mutate(sensor = tools::file_path_sans_ext(basename(path)),
           day = as.Date(timestamp, tz = "UTC"))
  counts <- table(x$day)
  if (!length(counts)) stop("No valid observations: ", path)
  if (input_resolution == "3hour" && max(counts) < 6L)
    stop("Input appears daily or sparse: inspect ", path,
         ". Set input_resolution = 'daily' only for verified daily means.")
  if (input_resolution == "daily" && max(counts) > 1L)
    stop("Multiple observations per day in daily input: ", path)
  x
}
observed <- bind_rows(lapply(files, read_observed))
daily_observed <- observed %>% group_by(sensor, day) %>%
  summarise(temp = mean(temp), n_records = n(), .groups = "drop") %>%
  filter(n_records >= min_daily_records)
monthly_all <- daily_observed %>%
  mutate(year = year(day), month_num = month(day)) %>%
  group_by(sensor, year, month_num) %>%
  summarise(temp = mean(temp), n_days = n(),
            days_month = days_in_month(first(day)), .groups = "drop") %>%
  mutate(coverage = n_days / days_month)
monthly_all <- monthly_all %>% mutate(date = as.Date(sprintf("%04d-%02d-01", year, month_num))) %>% group_by(sensor) %>% tidyr::complete(date = seq(min(date), max(date), by = "month"), fill = list(n_days = 0L, coverage = 0)) %>% ungroup() %>% mutate(year = year(date), month_num = month(date), days_month = days_in_month(date))
write.csv(monthly_all, file.path(out_dir, "monthly_coverage.csv"), row.names = FALSE)
monthly <- monthly_all %>% filter(coverage >= min_month_coverage) %>%
  mutate(date = as.Date(sprintf("%04d-%02d-01", year, month_num)),
         decimal_year = year + (month_num - 0.5)/12,
         sensor = factor(sensor), month = factor(month_num, levels = 1:12),
         month_id = factor(date)) %>% arrange(sensor, date)
stopifnot(nlevels(monthly$sensor) == length(files), all(table(monthly$sensor, monthly$month) > 0))
# Full calendar index retains gaps in the AR(1) covariance.
monthly$tm <- 12L * (monthly$year - min(monthly$year)) + monthly$month_num
monthly$tm_f <- factor(monthly$tm, levels = seq_len(max(monthly$tm)))
time_origin <- mean(monthly$decimal_year)
monthly$t <- monthly$decimal_year - time_origin
write.csv(monthly, file.path(out_dir, "monthly_observed.csv"), row.names = FALSE)
coverage_summary <- monthly %>% group_by(sensor) %>% summarise(n_months = n(), first = min(date), last = max(date), .groups = "drop")
write.csv(coverage_summary, file.path(out_dir, "Table_S13_coverage.csv"), row.names = FALSE)

# 3. Model fitting and inference ------------------------------------------------
# Both models use ML and identical covariance structures and observations.
# Sensor-specific monthly climatologies; shared calendar-month random intercept;
# latent sensor-specific AR(1) process (common variance and rho) with independent error constrained near zero.
fit_sensor <- function(formula, dat = monthly, dispersion = ~0) {
  glmmTMB::glmmTMB(
    formula, data = dat, family = gaussian(), REML = FALSE, dispformula = dispersion,
    control = glmmTMB::glmmTMBControl(
      optimizer = optim, optArgs = list(method = "BFGS"),
      optCtrl = list(maxit = 10000, reltol = 1e-10)
    )
  )
}
full_formula <- temp ~ sensor * month + t * sensor + (1 | month_id) + ar1(tm_f + 0 | sensor)
null_formula <- temp ~ sensor * month + t + (1 | month_id) + ar1(tm_f + 0 | sensor)
message("Fitting full model (BFGS)...")
m1 <- fit_sensor(full_formula)
message("Fitting reduced model (BFGS)...")
m0 <- fit_sensor(null_formula)
check_fit <- function(m) {
  if (!isTRUE(m$sdr$pdHess) || !isTRUE(m$fit$convergence == 0) || !is.finite(as.numeric(logLik(m))))
    stop("Model convergence/Hessian failure: inspect fit before inference.")
  invisible(m)
}
print(data.frame(model = c("Full", "Reduced"),
  convergence = c(m1$fit$convergence, m0$fit$convergence),
  pdHess = c(m1$sdr$pdHess, m0$sdr$pdHess),
  logLik = c(as.numeric(logLik(m1)), as.numeric(logLik(m0)))))
# Print variance and correlation components
print(glmmTMB::VarCorr(m1))
print(glmmTMB::VarCorr(m0))

# Diagnose potential convergence problems
for (m in list(m1, m0)) {
  if (!isTRUE(m$sdr$pdHess) ||
      !isTRUE(m$fit$convergence == 0)) {
    glmmTMB::diagnose(m)
  }
}
# Verify model convergence
check_fit(m1)
check_fit(m0)

if (as.numeric(logLik(m1) - logLik(m0)) < -1e-5)
  stop("Full model has lower likelihood than reduced model; inspect optimization.")
# Table S11 replacement: global likelihood-ratio test (6 df for seven sensors).
# This is an asymptotic chi-square test, not an ordinary ANCOVA F test.
global_test <- anova(m0, m1)
print(global_test)
write.csv(as.data.frame(global_test), file.path(out_dir, "Table_S11_global_LRT.csv"))

# Sensor slopes and all 21 pairwise comparisons; retain manuscript Bonferroni adjustment.
pend <- emmeans::emtrends(m1, ~ sensor, var = "t")
# Rescale the entire contrast grid, including its covariance, to degrees C/decade.
pend10 <- emmeans::contrast(pend, method = setNames(lapply(seq_len(nlevels(monthly$sensor)), function(i) 10 * diag(nlevels(monthly$sensor))[i, ]), as.character(as.data.frame(pend)$sensor)))
slopes <- as.data.frame(summary(pend10, infer = c(TRUE, TRUE), adjust = "none"))
pairwise_slopes <- as.data.frame(summary(pairs(pend10, adjust = "bonferroni"), infer = c(TRUE, TRUE), adjust = "bonferroni"))
network_slope <- as.data.frame(summary(emmeans::contrast(pend, list(network_mean = rep(10/nlevels(monthly$sensor), nlevels(monthly$sensor)))), infer = c(TRUE, TRUE)))
print(slopes); print(pairwise_slopes); print(network_slope)
write.csv(slopes, file.path(out_dir, "Table_S10_sensor_slopes.csv"), row.names = FALSE)
write.csv(pairwise_slopes, file.path(out_dir, "Table_S12_pairwise_per_decade.csv"), row.names = FALSE)
write.csv(network_slope, file.path(out_dir, "network_mean_per_decade.csv"), row.names = FALSE)

# 4. Diagnostics and publication plots ------------------------------------------
# Display figures in interactive R sessions (including RStudio Source).
# Disable display for unattended runs with LAKE_SHOW_PLOTS=false.
show_plots <- interactive() &&
  tolower(Sys.getenv("LAKE_SHOW_PLOTS", unset = "true")) == "true"

# Explicit printing is required inside functions and sourced scripts.
# File export uses separate graphics devices managed by ggsave().
save_plot <- function(p, name, width = 9, height = 6) {
  message("Plot: ", name)
  if (show_plots) print(p)

  ggsave(file.path(out_dir, paste0(name, ".png")), p,
         width = width, height = height, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p,
         width = width, height = height, device = grDevices::cairo_pdf)
  invisible(p)
}
pretty_sensor <- function(x) sub("^temperatures_", "", as.character(x))
plot_font <- Sys.getenv("LAKE_PLOT_FONT", unset = "serif")
if (!capabilities("cairo")) stop("Cairo graphics support is required for PDF export.")
plot_theme <- theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
# Monthly coverage, including months with no valid daily observations within each sensor record.
coverage_plot_data <- monthly_all %>% mutate(sensor_label = pretty_sensor(sensor))
p_coverage <- ggplot(coverage_plot_data, aes(date, coverage)) +
  geom_col(width = 25) + geom_hline(yintercept = min_month_coverage, colour = "red", linetype = 2) +
  facet_wrap(~sensor_label) + labs(x = "Year", y = "Fraction of days observed") + plot_theme
save_plot(p_coverage, "Fig_S13_coverage", 11, 7)

# Marginal residuals retain modeled dependence: descriptive checks only.
diagnostic_data <- monthly %>% mutate(
  fitted_marginal = predict(m1, type = "response", re.form = NA),
  residual = temp - fitted_marginal,
  sensor_label = pretty_sensor(sensor))
p_qq <- ggplot(diagnostic_data, aes(sample = residual)) +
  stat_qq(alpha = .6) + stat_qq_line(colour = "red") +
  labs(x = "Theoretical quantiles", y = "Marginal residual quantiles (°C)") + plot_theme
save_plot(p_qq, "diagnostic_QQ", 6, 5)
p_fitted <- ggplot(diagnostic_data, aes(fitted_marginal, residual)) +
  geom_point(alpha = .5) + geom_hline(yintercept = 0, linetype = 2) +
  labs(x = "Marginal fitted temperature (°C)", y = "Marginal residual (°C)") + plot_theme
save_plot(p_fitted, "diagnostic_residuals_fitted", 6, 5)
p_residuals <- ggplot(diagnostic_data, aes(date, residual)) +
  geom_point(alpha = .6) + geom_hline(yintercept = 0, linetype = 2) +
  facet_wrap(~sensor_label) + labs(x = "Year", y = "Marginal residual (°C)") + plot_theme
save_plot(p_residuals, "monthly_model_residuals", 11, 7)
# Observations and marginal model predictions (seasonality + linear trend).
p_observed <- ggplot(diagnostic_data, aes(date)) +
  geom_point(aes(y = temp), alpha = .5, size = 1) +
  geom_line(aes(y = fitted_marginal), colour = "#0072B2", linewidth = .6) +
  facet_wrap(~sensor_label) + labs(x = "Year", y = "Monthly temperature (°C)",
  caption = "Points: observations; blue: fixed-effect predictions") + plot_theme
save_plot(p_observed, "monthly_observed_and_fitted", 11, 7)

# ============================================================
# Prepare data for the warming-rate forest plot
# ============================================================

# Identify confidence interval column names
lo <- intersect(c("lower.CL", "asymp.LCL"), names(slopes))[1]
hi <- intersect(c("upper.CL", "asymp.UCL"), names(slopes))[1]

stopifnot(!is.na(lo), !is.na(hi))

# Individual sensor warming rates
forest_individual <- data.frame(
  sensor = sub("^temperatures_", "", slopes$contrast),
  estimate = slopes$estimate,
  lower = slopes[[lo]],
  upper = slopes[[hi]],
  type = "Individual sensor"
)

# Assign publication-ready sensor names
forest_individual$sensor <- dplyr::recode(
  forest_individual$sensor,
  "LaCaldera2msup" = "La Caldera Upper 2m",
  "LaCaldera2mfondo" = "La Caldera Bottom 2m",
  "LagunaLarga2m" = "Laguna Larga 2m",
  "LagunaLarga4m" = "Laguna Larga 4m",
  "LagunaLarga6m" = "Laguna Larga 6m",
  "RioSeco" = "Río Seco",
  "AguasVerdes" = "Aguas Verdes"
)

# Calculate the four-lake mean, weighting each lake equally
sensor_ids <- as.character(as.data.frame(pend)$sensor)

lake_weights <- c(
  temperatures_LaCaldera2msup = 1/8,
  temperatures_LaCaldera2mfondo = 1/8,
  temperatures_LagunaLarga2m = 1/12,
  temperatures_LagunaLarga4m = 1/12,
  temperatures_LagunaLarga6m = 1/12,
  temperatures_RioSeco = 1/4,
  temperatures_AguasVerdes = 1/4
)

stopifnot(setequal(sensor_ids, names(lake_weights)))
stopifnot(abs(sum(lake_weights) - 1) < 1e-10)

# Model-based contrast in degrees Celsius per decade
four_lake_mean <- as.data.frame(
  summary(
    emmeans::contrast(
      pend,
      method = list(
        four_lake_mean = unname(10 * lake_weights[sensor_ids])
      )
    ),
    infer = c(TRUE, TRUE),
    adjust = "none"
  )
)

# Identify confidence interval columns
mean_lo <- intersect(
  c("lower.CL", "asymp.LCL"),
  names(four_lake_mean)
)[1]

mean_hi <- intersect(
  c("upper.CL", "asymp.UCL"),
  names(four_lake_mean)
)[1]

stopifnot(!is.na(mean_lo), !is.na(mean_hi))

# Prepare four-lake mean for plotting
forest_mean <- data.frame(
  sensor = "Four-lake mean",
  estimate = four_lake_mean$estimate,
  lower = four_lake_mean[[mean_lo]],
  upper = four_lake_mean[[mean_hi]],
  type = "Four-lake mean"
)

# Combine individual sensors and four-lake mean
forest_all <- dplyr::bind_rows(
  forest_individual,
  forest_mean
)

# Define vertical order in the figure (bottom to top)
forest_all$sensor <- factor(
  forest_all$sensor,
  levels = c(
    "Four-lake mean",
    "Aguas Verdes",
    "Río Seco",
    "Laguna Larga 6m",
    "Laguna Larga 4m",
    "Laguna Larga 2m",
    "La Caldera Bottom 2m",
    "La Caldera Upper 2m"
  )
)

# Verify plotting data
print(forest_all)

# Export numerical results
write.csv(
  forest_all,
  file.path(out_dir, "Table_warming_rates_four_lake_mean.csv"),
  row.names = FALSE
)

# ============================================================
# Warming rates and model-based pointwise 95% confidence intervals
# ============================================================

p_slopes <- ggplot(forest_all, aes(estimate, sensor)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "black", linewidth = 0.8) +
  geom_hline(yintercept = 1.5, colour = "grey70", linewidth = 0.6) +
  geom_segment(aes(x = lower, xend = upper, yend = sensor, colour = type),
               linewidth = 1.3) +
  geom_point(aes(colour = type, shape = type, size = type)) +
  scale_colour_manual(values = c("Individual sensor" = "black", "Four-lake mean" = "#D55E00")) +
  scale_shape_manual(values = c("Individual sensor" = 16, "Four-lake mean" = 18)) +
  scale_size_manual(values = c("Individual sensor" = 4.5, "Four-lake mean" = 6.5)) +
  labs(x = "Warming rate (°C/decade; 95% CI)", y = NULL) +
  plot_theme +
  theme(
    text = element_text(family = plot_font, size = 18, colour = "black"),
    axis.text.x = element_text(size = 18, colour = "black", margin = margin(t = 5)),
    axis.text.y = element_text(size = 18, colour = "black", margin = margin(r = 8)),
    axis.title.x = element_text(size = 20, colour = "black", margin = margin(t = 10)),
    axis.title.y = element_text(size = 20, colour = "black"),
    legend.position = "none",
    axis.ticks = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.length = grid::unit(3, "mm"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.4),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(10, 15, 10, 10)
  )

save_plot(p_slopes, "sensor_warming_rates", 12, 4)

# Pairwise contrasts: simultaneous Bonferroni confidence intervals.
plo <- intersect(c("lower.CL", "asymp.LCL"), names(pairwise_slopes))[1]
phi <- intersect(c("upper.CL", "asymp.UCL"), names(pairwise_slopes))[1]
stopifnot(!is.na(plo), !is.na(phi))
pair_plot_data <- data.frame(contrast = gsub("temperatures_", "", pairwise_slopes$contrast),
  estimate = pairwise_slopes$estimate, lower = pairwise_slopes[[plo]], upper = pairwise_slopes[[phi]],
  significant = pairwise_slopes$p.value < .05)
p_pairs <- ggplot(pair_plot_data, aes(estimate, reorder(contrast, estimate), colour = significant)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_segment(aes(x = lower, xend = upper, yend = reorder(contrast, estimate)), linewidth = .6) +
  geom_point(size = 2) + scale_colour_manual(values = c("FALSE" = "grey45", "TRUE" = "#0072B2")) +
  labs(x = "Difference in warming rate (°C/decade; Bonferroni 95% CI)", y = NULL, colour = "Adjusted p < 0.05") + plot_theme
save_plot(p_pairs, "Fig_S12_pairwise", 10, 10)

# 5. Covariance sensitivity -----------------------------------------------------
# Alternative covariance models; no-AR model needs free residual variance.
valid_fit <- function(m) !is.null(m) && isTRUE(m$sdr$pdHess) &&
  isTRUE(m$fit$convergence == 0) && is.finite(as.numeric(logLik(m)))
safe_fit <- function(formula, dispersion) tryCatch(
  fit_sensor(formula, dispersion = dispersion),
  error = function(e) { message(conditionMessage(e)); NULL })
no_ar <- safe_fit(temp ~ sensor * month + t * sensor + (1 | month_id), ~1)
no_shared <- safe_fit(temp ~ sensor * month + t * sensor + ar1(tm_f + 0 | sensor), ~0)
candidates <- list(Full_model = m1, Without_AR1 = no_ar, Without_shared_month = no_shared)
ok <- vapply(candidates, valid_fit, logical(1))
status <- data.frame(model = names(ok), valid = unname(ok))
print(status)
write.csv(status, file.path(out_dir, "covariance_model_convergence.csv"), row.names = FALSE)
if (sum(ok) >= 2L) {
  aic <- vapply(candidates[ok], AIC, numeric(1))
  aic_table <- data.frame(model = names(aic), AIC = unname(aic), delta_AIC = unname(aic - min(aic)))
  aic_table <- aic_table[order(aic_table$AIC), ]
  print(aic_table)
  write.csv(aic_table, file.path(out_dir, "covariance_model_AIC.csv"), row.names = FALSE)
} else message("Fewer than two valid covariance models; AIC comparison unavailable.")
# Simulation checks optional; use ggplot instead of base graphics.
if (requireNamespace("DHARMa", quietly = TRUE)) {
  tryCatch({
    sim_res <- DHARMa::simulateResiduals(m1, n = 250, seed = 2026)
    sim_df <- data.frame(u = sim_res$scaledResiduals)
    p_sim <- ggplot(sim_df, aes(sample = u)) +
      stat_qq(distribution = qunif) + stat_qq_line(distribution = qunif) +
      labs(x = "Uniform quantiles", y = "Simulated scaled residual quantiles") + plot_theme
    save_plot(p_sim, "diagnostic_simulation_QQ", 6, 5)
  }, error = function(e) message("Optional simulation diagnostic failed: ", conditionMessage(e)))
}

# Plot fixed-effect linear changes relative to each sensor's fitted value at t=0.
# These are temperature changes (degrees C), not rates on the vertical axis.
plot_data <- monthly %>% group_by(sensor) %>%
  summarise(start = min(decimal_year), end = max(decimal_year), .groups = "drop") %>%
  left_join(data.frame(sensor = as.character(as.data.frame(pend)$sensor),
                       slope = as.data.frame(pend)$t.trend), by = "sensor")
trend_plot <- ggplot(plot_data, aes(color = sensor)) +
  geom_segment(aes(x = start, xend = end, y = slope * (start-time_origin),
                   yend = slope * (end-time_origin)), linewidth = 1) +
  labs(x = "Year", y = "Model-estimated temperature change (°C)", color = "Sensor") + theme_bw()
save_plot(trend_plot, "monthly_model_trends", 9, 5)
saveRDS(list(full = m1, reduced = m0, time_origin = time_origin), file.path(out_dir, "models.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

# 6. Common-period sensitivity --------------------------------------------------
# Sensitivity: common calendar period, retaining gaps in the AR1 index.
start_common <- max(coverage_summary$first); end_common <- min(coverage_summary$last)
common <- monthly %>% filter(date >= start_common, date <= end_common)
common$month_id <- droplevels(common$month_id)
if (nrow(common) > 0L) {
  common$tm_f <- factor(common$tm, levels = seq(min(common$tm), max(common$tm)))
}
common_ok <- nrow(common) > 0 && all(table(common$sensor, common$month) > 0)
if (common_ok) {
  c0 <- tryCatch(fit_sensor(null_formula, common), error = function(e) NULL)
  c1 <- tryCatch(fit_sensor(full_formula, common), error = function(e) NULL)
  common_ok <- valid_fit(c0) && valid_fit(c1) && as.numeric(logLik(c1)-logLik(c0)) >= -1e-5
}
write.csv(data.frame(start = start_common, end = end_common, valid = common_ok), file.path(out_dir,"common_period_status.csv"), row.names = FALSE)
if (common_ok) {
  write.csv(as.data.frame(anova(c0,c1)), file.path(out_dir,"Table_S14_common_LRT.csv"))
  cp <- emmeans::emtrends(c1, ~sensor, var="t")
  cs <- as.data.frame(summary(emmeans::contrast(cp, method=setNames(lapply(seq_len(nlevels(monthly$sensor)), function(i) 10*diag(nlevels(monthly$sensor))[i,]), as.character(as.data.frame(cp)$sensor))), infer=c(TRUE,TRUE)))
  write.csv(cs,file.path(out_dir,"Table_S14_common_slopes.csv"),row.names=FALSE)
  ci_data <- function(x, period) {
    lower <- intersect(c("lower.CL", "asymp.LCL"), names(x))[1]
    upper <- intersect(c("upper.CL", "asymp.UCL"), names(x))[1]
    stopifnot(!is.na(lower), !is.na(upper))
    data.frame(contrast = x$contrast, estimate = x$estimate,
               lower = x[[lower]], upper = x[[upper]], period = period)
  }
  comp <- bind_rows(ci_data(slopes, "Full record"), ci_data(cs, "Common period"))
  save_plot(ggplot(comp,aes(estimate,pretty_sensor(contrast),colour=period))+geom_vline(xintercept=0,linetype=2)+geom_point(position=position_dodge(width=.5))+geom_errorbar(aes(xmin=lower,xmax=upper),orientation="y",width=.2,position=position_dodge(width=.5))+labs(x="Warming rate (°C/decade)",y=NULL)+plot_theme,"Fig_S15_common_period",9,5)
}
# 7. Exploratory contrasts ------------------------------------------------------
# Exploratory contrasts: within-lake depth and deviations from sensor mean.
ids <- as.character(as.data.frame(pend)$sensor)
w <- function(a,b) { z <- setNames(numeric(length(ids)),ids); stopifnot(all(c(a,b) %in% ids)); z[a] <- 10; z[b] <- -10; unname(z) }
prefix <- "temperatures_"
planned <- list(Caldera_surface_minus_bottom=w(paste0(prefix,"LaCaldera2msup"),paste0(prefix,"LaCaldera2mfondo")), Larga_2m_minus_4m=w(paste0(prefix,"LagunaLarga2m"),paste0(prefix,"LagunaLarga4m")), Larga_2m_minus_6m=w(paste0(prefix,"LagunaLarga2m"),paste0(prefix,"LagunaLarga6m")), Larga_4m_minus_6m=w(paste0(prefix,"LagunaLarga4m"),paste0(prefix,"LagunaLarga6m")))
write.csv(as.data.frame(summary(emmeans::contrast(pend,planned),infer=c(TRUE,TRUE),adjust="bonferroni")),file.path(out_dir,"Table_S15_depth_contrasts.csv"),row.names=FALSE)
# Use direct weights so estimate, SE and confidence intervals share decadal units.
n <- length(ids); dev <- setNames(lapply(seq_len(n),function(i) 10*(diag(n)[i,]-1/n)),ids)
write.csv(as.data.frame(summary(emmeans::contrast(pend,dev),infer=c(TRUE,TRUE),adjust="bonferroni")),file.path(out_dir,"Table_S16_network_deviations.csv"),row.names=FALSE)
# 8. Manuscript figures and provenance ------------------------------------------
# Figure 4: same fitted model for estimates and trajectories.
fig4 <- patchwork::wrap_plots(p_slopes, trend_plot, p_observed, ncol=1, heights=c(1,1,1.7)) + patchwork::plot_annotation(tag_levels="A")
save_plot(fig4,"Fig_4",11,15)
save_plot(patchwork::wrap_plots(p_qq,p_fitted,p_residuals,ncol=1),"Fig_S14_diagnostics",11,13)
# Record package citations and session for manuscript verification.
writeLines(capture.output(citation("glmmTMB"),citation("emmeans")),file.path(out_dir,"software_citations.txt"))

# 9. Parametric bootstrap -------------------------------------------------------
run_bootstrap <- tolower(Sys.getenv("LAKE_RUN_BOOTSTRAP", "true")) == "true"
if (run_bootstrap) {
  # Optional parametric bootstrap of the global null (preserves modeled dependence).
  # Increase to 999 or more for final inference; failed refits are reported.
  B <- as.integer(Sys.getenv("LAKE_BOOTSTRAP_REPS", "999"))
  stopifnot(length(B) == 1L, !is.na(B), B > 0L)
  set.seed(2026)
  observed_lr <- max(0, 2 * as.numeric(logLik(m1) - logLik(m0)))
  boot_lr <- rep(NA_real_, B)
  for (i in seq_len(B)) {
    if (i %% 25L == 0L) message("Bootstrap: ", i, "/", B)
    boot_lr[i] <- tryCatch({
      dat <- monthly
      dat$temp <- simulate(m0, nsim = 1)[[1]]
      b0 <- fit_sensor(null_formula, dat); b1 <- fit_sensor(full_formula, dat)
      check_fit(b0); check_fit(b1)
      lr <- 2 * as.numeric(logLik(b1) - logLik(b0))
      if (lr < -1e-5) stop("Negative likelihood ratio")
      max(0, lr)
    }, error = function(e) NA_real_)
  }
  write.csv(data.frame(replicate = seq_len(B), LR = boot_lr),
            file.path(out_dir, "bootstrap_replicates.csv"), row.names = FALSE)
  n_ok <- sum(is.finite(boot_lr))
  boot_p <- if (n_ok >= 0.95 * B && n_ok > 0) (1 + sum(boot_lr >= observed_lr, na.rm = TRUE))/(1 + n_ok) else NA_real_
  bootstrap_result <- data.frame(LR = observed_lr, p_bootstrap = boot_p, successful = n_ok, requested = B)
  print(bootstrap_result)
  write.csv(bootstrap_result, file.path(out_dir, "global_bootstrap.csv"), row.names = FALSE)
  if (is.na(boot_p)) warning("Too many failed bootstrap fits; do not interpret bootstrap p-value.")

}

