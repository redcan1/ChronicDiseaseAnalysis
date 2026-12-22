# 03_models.R -- OLS -> diagnose spatial dependence -> spatial lag / spatial error
library(tidyverse)
library(sf)
library(spdep)
library(spatialreg)
library(car)
library(broom)
set.seed(42)

OUTCOME <- "diabetes"
obj <- readRDS("data/ga_weights.rds"); ga <- obj$ga; lw <- obj$lw

f <- reformulate(c("med_income_k", "pct_uninsured", "pct_65plus",
                   "pct_poverty", "pct_ba", "pct_black"), response = OUTCOME)

# ---- 1. OLS baseline ---------------------------------------------------------
ols <- lm(f, data = ga)
print(summary(ols))
print(vif(ols))                      # multicollinearity check (income vs poverty especially)

# ---- 2. Is there leftover spatial structure? --------------------------------
ga$ols_resid <- resid(ols)
mi_resid <- moran.test(ga$ols_resid, lw)
print(mi_resid)
# Lagrange multiplier tests: which spatial model does the data point to?
lm_tests <- lm.RStests(ols, lw, test = c("LMerr", "LMlag", "RLMerr", "RLMlag"))
print(lm_tests)

# ---- 3. Spatial models -------------------------------------------------------
sar <- lagsarlm(f, data = ga, listw = lw)     # spatial lag:   y = rho*Wy + Xb + e
sem <- errorsarlm(f, data = ga, listw = lw)   # spatial error: y = Xb + u, u = lambda*Wu + e
print(summary(sar)); print(summary(sem))

# Residual autocorrelation after each model
mi_sar <- moran.test(resid(sar), lw)
mi_sem <- moran.test(resid(sem), lw)

# ---- 4. Comparison table -----------------------------------------------------
n <- nrow(ga)
fit_tbl <- tibble(
  model = c("OLS", "Spatial lag (SAR)", "Spatial error (SEM)"),
  AIC   = c(AIC(ols), AIC(sar), AIC(sem)),
  logLik = c(as.numeric(logLik(ols)), as.numeric(logLik(sar)), as.numeric(logLik(sem))),
  spatial_param = c(NA, unname(sar$rho), unname(sem$lambda)),
  resid_morans_I = c(unname(mi_resid$estimate[1]), unname(mi_sar$estimate[1]), unname(mi_sem$estimate[1])),
  resid_moran_p  = c(mi_resid$p.value, mi_sar$p.value, mi_sem$p.value)
)
# Pseudo-R2 (squared correlation of fitted vs observed)
fit_tbl$pseudo_R2 <- c(cor(fitted(ols), ga[[OUTCOME]])^2,
                       cor(fitted(sar), ga[[OUTCOME]])^2,
                       cor(fitted(sem), ga[[OUTCOME]])^2)
print(fit_tbl)
write_csv(fit_tbl, "outputs/tables/model_comparison.csv")

# Coefficients side by side
coefs <- bind_rows(
  tidy(ols) |> mutate(model = "OLS") |> select(model, term, estimate, std.error, p.value),
  tibble(model = "SAR", term = names(coef(sar)), estimate = coef(sar),
         std.error = sqrt(diag(vcov(sar)))[names(coef(sar))]) |>
    mutate(p.value = 2 * pnorm(-abs(estimate / std.error))),
  tibble(model = "SEM", term = names(coef(sem)), estimate = coef(sem),
         std.error = sqrt(diag(vcov(sem)))[names(coef(sem))]) |>
    mutate(p.value = 2 * pnorm(-abs(estimate / std.error)))
)
write_csv(coefs, "outputs/tables/coefficients.csv")

# Direct / indirect (spillover) effects for the lag model: coefficients are NOT marginal effects
imp <- impacts(sar, listw = lw, R = 500)
imp_sum <- summary(imp, zstats = TRUE, short = TRUE)
print(imp_sum)
capture.output(print(imp_sum), file = "outputs/tables/sar_impacts.txt")

# ---- 5. Residual maps: OLS vs best spatial model -----------------------------
best <- if (AIC(sar) < AIC(sem)) sar else sem
ga$resid_best <- resid(best)
lim <- max(abs(c(ga$ols_resid, ga$resid_best)))
rmap <- function(col, ttl) ggplot(ga) + geom_sf(aes(fill = .data[[col]]), color = NA) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim),
                       name = "Residual") + labs(title = ttl) + theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))
ggsave("outputs/maps/04_resid_ols.png",  rmap("ols_resid",  "OLS residuals"),  width = 7, height = 7.5, dpi = 200, bg = "white")
ggsave("outputs/maps/05_resid_spatial.png",
       rmap("resid_best", paste("Residuals:", if (identical(best, sar)) "spatial lag" else "spatial error")),
       width = 7, height = 7.5, dpi = 200, bg = "white")

saveRDS(list(ols = ols, sar = sar, sem = sem, fit_tbl = fit_tbl), "data/models.rds")
