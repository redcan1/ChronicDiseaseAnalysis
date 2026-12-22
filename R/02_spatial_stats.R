# 02_spatial_stats.R -- Global Moran's I, LISA clusters, Getis-Ord Gi* hot spots
library(tidyverse)
library(sf)
library(spdep)
set.seed(42)

OUTCOME <- "diabetes"          # change to "obesity" etc. to repeat
ga <- readRDS("data/ga_tracts.rds")

# ---- Neighbours: queen contiguity; drop island tracts with no neighbours ------
nb <- poly2nb(ga, queen = TRUE)
islands <- which(card(nb) == 0)
if (length(islands)) {
  message("Dropping ", length(islands), " island tract(s) with no contiguous neighbours")
  ga <- ga[-islands, ]
  nb <- poly2nb(ga, queen = TRUE)
}
lw <- nb2listw(nb, style = "W")
saveRDS(list(ga = ga, nb = nb, lw = lw), "data/ga_weights.rds")

y <- ga[[OUTCOME]]

# ---- 1. Global Moran's I -----------------------------------------------------
mi    <- moran.test(y, lw)
mi_mc <- moran.mc(y, lw, nsim = 999)
print(mi); print(mi_mc)
global <- tibble(outcome = OUTCOME,
                 morans_I = unname(mi$estimate["Moran I statistic"]),
                 z = unname(mi$statistic), p_value = mi$p.value,
                 p_mc = mi_mc$p.value)
write_csv(global, "outputs/tables/global_morans_i.csv")

# ---- 2. LISA (local Moran) ---------------------------------------------------
lisa <- localmoran_perm(y, lw, nsim = 999)
p_col <- grep("Sim", colnames(lisa), value = TRUE)[1]   # simulation-based p-value
zy    <- as.numeric(scale(y))
lag_z <- lag.listw(lw, zy)
ga$lisa_p <- p.adjust(lisa[, p_col], method = "fdr")
ga$lisa <- case_when(
  ga$lisa_p >= 0.05          ~ "Not significant",
  zy > 0 & lag_z > 0         ~ "High-High",
  zy < 0 & lag_z < 0         ~ "Low-Low",
  zy > 0 & lag_z < 0         ~ "High-Low",
  TRUE                       ~ "Low-High"
) |> factor(levels = c("High-High", "High-Low", "Low-High", "Low-Low", "Not significant"))

# ---- 3. Getis-Ord Gi* --------------------------------------------------------
lw_star <- nb2listw(include.self(nb), style = "W")
ga$gi_z <- as.numeric(localG(y, lw_star))
ga$gi_p <- p.adjust(2 * pnorm(-abs(ga$gi_z)), method = "fdr")
ga$gi <- case_when(
  ga$gi_p < 0.05 & ga$gi_z > 0 ~ "Hot spot",
  ga$gi_p < 0.05 & ga$gi_z < 0 ~ "Cold spot",
  TRUE                         ~ "Not significant"
) |> factor(levels = c("Hot spot", "Not significant", "Cold spot"))

print(table(ga$lisa)); print(table(ga$gi))
write_csv(st_drop_geometry(count(ga, lisa)), "outputs/tables/lisa_counts.csv")
write_csv(st_drop_geometry(count(ga, gi)),   "outputs/tables/gi_counts.csv")

# ---- Maps --------------------------------------------------------------------
theme_map <- theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "right")
save_map <- function(p, f) ggsave(file.path("outputs/maps", f), p, width = 7, height = 7.5, dpi = 200, bg = "white")

p_rate <- ggplot(ga) + geom_sf(aes(fill = .data[[OUTCOME]]), color = NA) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "% adults") +
  labs(title = paste("Crude", OUTCOME, "prevalence by tract, Georgia"),
       caption = "Source: CDC PLACES; ACS 5-year") + theme_map
p_lisa <- ggplot(ga) + geom_sf(aes(fill = lisa), color = NA) +
  scale_fill_manual(name = "LISA cluster", drop = FALSE, values = c(
    "High-High" = "#b2182b", "High-Low" = "#ef8a62", "Low-High" = "#67a9cf",
    "Low-Low" = "#2166ac", "Not significant" = "grey88")) +
  labs(title = paste("LISA clusters:", OUTCOME), subtitle = "FDR-adjusted p < 0.05") + theme_map
p_gi <- ggplot(ga) + geom_sf(aes(fill = gi), color = NA) +
  scale_fill_manual(name = "Gi*", values = c(
    "Hot spot" = "#b2182b", "Not significant" = "grey88", "Cold spot" = "#2166ac")) +
  labs(title = paste("Getis-Ord Gi* hot spots:", OUTCOME), subtitle = "FDR-adjusted p < 0.05") + theme_map
save_map(p_rate, "01_rate.png"); save_map(p_lisa, "02_lisa.png"); save_map(p_gi, "03_gi_star.png")

saveRDS(ga, "data/ga_clusters.rds")
