# Standalone sensitivity test: seasonal activity (M7)
# Run from the project root, after the existing targets pipeline has been built.
# Does not modify targets, cached fits or manuscript figures.

library(mgcv)
library(dplyr)
library(tidyr)
library(ggplot2)

source("R/seasonal_figures.R")

# 1. Existing data and Gaussian reference -------------------------------------
raw <- targets::tar_read(act_seasonal)
m_gaussian <- targets::tar_read(seasonal_activity_final)
obs_feeding <- targets::tar_read(seasonal_activity_feeding_supp_plot)$layers[[1]]$data
obs_sex <- targets::tar_read(seasonal_activity_sex_supp_plot)$layers[[1]]$data
stopifnot(all(c("doy", "group", "y_obs") %in% names(obs_feeding)),
          all(c("doy", "group", "y_obs") %in% names(obs_sex)),
          all(is.finite(raw$y)), all(raw$y >= 0 & raw$y <= 100))

# Preserve original observations and AR sequence order.
dat <- raw |>
  mutate(population = factor(population), ID = factor(ID)) |>
  arrange(population, ID, date) |>
  group_by(population, ID) |>
  mutate(AR_start = is.na(lag(date)) | as.integer(date - lag(date)) != 1L) |>
  ungroup() |>
  mutate(y_pct = y, y = y / 100)

# Beta requires 0 < y < 1. Explicit sensitivity-test boundary choice:
# clip to 0.1% and 99.9%, without modifying the original observations.
eps <- 0.0001
print(tibble(
  n = nrow(dat),
  zeros = sum(dat$y == 0),
  hundreds = sum(dat$y == 1),
  percent_clipped = 100 * mean(dat$y < eps | dat$y > 1 - eps)
))
dat$y <- pmin(pmax(dat$y, eps), 1 - eps)

# 2. Fit the same final M7 structure ------------------------------------------
f <- y ~ winter_feeding + sex + population +
  s(doy, bs = "cc", k = 12) +
  s(doy, by = feeding_by, bs = "cc", k = 12) +
  s(doy, by = sex_by, bs = "cc", k = 12) +
  s(doy, by = population_by, bs = "cc", k = 6) +
  s(ID, bs = "re")

fit_beta <- function(rho) {
  bam(f, data = dat, weights = w,
      family = betar(link = "logit", eps = eps),
      knots = list(doy = c(0.5, 365.5)),
      method = "fREML", discrete = TRUE,
      rho = rho, AR.start = AR_start)
}

m_beta <- fit_beta(0.3)   # same initial rho as seasonal activity
m_beta_noAR <- fit_beta(0)

# 3. Diagnostics --------------------------------------------------------------
folder <- "outputs/beta_test"
dir.create(folder, recursive = TRUE, showWarnings = FALSE)

print(summary(m_beta))
print(concurvity(m_beta, full = TRUE))
set.seed(123)
png(file.path(folder, "beta_diagnostics.png"), width = 1400, height = 1200, res = 150)
par(mfrow = c(2, 2))
gam.check(m_beta, type = "deviance")
dev.off()

# Compare fitted values on the ORIGINAL percentage scale, including ID effects.
pct_gaussian <- as.numeric(predict(m_gaussian, newdata = as.data.frame(dat), type = "response"))
pct_beta <- 100 * fitted(m_beta)
score <- function(fit) {
  stopifnot(length(fit) == nrow(dat), all(is.finite(fit)))
  r <- dat$y_pct - fit
  tibble(MAE_pp = mean(abs(r)), RMSE_pp = sqrt(mean(r^2)),
         min_fit_pct = min(fit), max_fit_pct = max(fit),
         outside_pct = 100 * mean(fit < 0 | fit > 100))
}
comparison <- bind_rows(Gaussian = score(pct_gaussian),
                        Beta = score(pct_beta), .id = "Model")
print(comparison)

# Residual lag-1 correlation within uninterrupted sequences.
i <- which(!dat$AR_start & seq_len(nrow(dat)) > 1L)
lag1 <- function(r) {
  if (length(r) != nrow(dat) || length(i) < 2L) return(NA_real_)
  cor(r[i], r[i - 1L], use = "complete.obs")
}
print(c(Beta_noAR_deviance = lag1(residuals(m_beta_noAR, type = "deviance")),
        Beta_AR_adjusted = lag1(m_beta$std.rsd)))
# AIC is deliberately not compared: response scale, endpoint adjustment and
# AR approximation differ between these fits. MAE/RMSE above are in-sample only.

# 4. Standardised predictions, excluding individual random intercepts ---------
grid <- expand_grid(
  doy = 1:365,
  population = levels(dat$population),
  sex = intersect(levels(dat$sex), as.character(dat$sex)),
  winter_feeding = intersect(levels(dat$winter_feeding), as.character(dat$winter_feeding))
) |>
  mutate(
    population = factor(population, levels = levels(dat$population)),
    sex = factor(sex, levels = levels(dat$sex)),
    winter_feeding = factor(winter_feeding, levels = levels(dat$winter_feeding)),
    population_by = ordered(as.character(population), levels = levels(dat$population_by)),
    sex_by = ordered(as.character(sex), levels = levels(dat$sex_by)),
    feeding_by = ordered(as.character(winter_feeding), levels = levels(dat$feeding_by)),
    ID = factor(levels(dat$ID)[1], levels = levels(dat$ID))
  )

X <- predict(m_beta, newdata = as.data.frame(grid),
             type = "lpmatrix", discrete = FALSE)
X[, grepl("^s\\(ID\\)", colnames(X))] <- 0
stopifnot(identical(colnames(X), names(coef(m_beta))))
mu <- plogis(drop(X %*% coef(m_beta)))
V <- vcov(m_beta, unconditional = TRUE)

# Average response-scale predictions, NOT the linear predictors.
# Approximate pointwise 95% CIs: delta method for the standardised mean,
# on its logit scale to keep both confidence bounds within 0-100%.
standardise <- function(focal, variable, ids, labels) {
  g <- (match(as.character(grid[[variable]]), ids) - 1L) * 365L + grid$doy
  stopifnot(!anyNA(g))
  n <- tabulate(g, nbins = 730L)
  stopifnot(all(n > 0L), length(unique(n)) == 1L)
  mean_mu <- drop(rowsum(matrix(mu, ncol = 1), g, reorder = TRUE)) / n
  D <- sweep(rowsum(X * (mu * (1 - mu)), g, reorder = TRUE), 1, n, "/")
  se <- sqrt(pmax(0, rowSums((D %*% V) * D)))
  se_logit <- se / (mean_mu * (1 - mean_mu))

  expand_grid(series_id = ids, doy = 1:365) |>
    mutate(focal = .env$focal,
           group = rep(labels, each = 365),
           population = "All populations",
           winter_feeding = if (.env$focal == "feeding_all") series_id else "Both",
           fit = 100 * mean_mu,
           lower = 100 * plogis(qlogis(mean_mu) - 1.96 * se_logit),
           upper = 100 * plogis(qlogis(mean_mu) + 1.96 * se_logit))
}

annual_beta <- list(curves = bind_rows(
  standardise("feeding_all", "winter_feeding", c("no", "yes"), c("Unfed", "Fed")),
  standardise("sex_all", "sex", c("f", "m"), c("Female", "Male"))
))

# 5. Supplementary plots: same observed points and style as Gaussian figures ---
plot_beta <- function(focal, obs) {
  plot_seasonal_annual(annual_beta, focal = focal,
                      y_label = "Activity (%)", observations = obs) +
    theme(axis.title = element_text(size = 13),
          axis.text = element_text(size = 11, colour = "black"))
}
p_feeding <- plot_beta("feeding_all", obs_feeding)
p_sex <- plot_beta("sex_all", obs_sex)

print(p_feeding)
print(p_sex)
ggsave(file.path(folder, "beta_activity_feeding.png"), p_feeding,
       width = 7.2, height = 4.6, dpi = 400, bg = "white")
ggsave(file.path(folder, "beta_activity_sex.png"), p_sex,
       width = 7.2, height = 4.6, dpi = 400, bg = "white")

# Keep the trial fit for further diagnostics without changing the pipeline.
saveRDS(m_beta, file.path(folder, "seasonal_activity_beta.rds"))
