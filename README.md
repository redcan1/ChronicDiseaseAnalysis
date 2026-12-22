# Spatial Clustering of Diabetes in Georgia

Do chronic disease rates cluster geographically beyond what demographics explain, and what happens to a
regression model when they do? This project joins CDC PLACES tract-level diabetes prevalence to Census
ACS socioeconomic data for **2,763 Georgia census tracts**, maps where diabetes clusters, and compares
ordinary least squares with spatial regression models.

<p align="center">
  <img src="outputs/maps/01_rate.png" width="45%" alt="Diabetes prevalence by census tract, Georgia">
  <img src="outputs/maps/03_gi_star.png" width="45%" alt="Getis-Ord Gi* hot and cold spots for diabetes">
</p>

## Key findings

- **Diabetes is strongly clustered.** Global Moran's I = **0.63** (p < 0.001): tracts look much more like
  their neighbors than chance would produce.
- **Clear hot and cold spots.** Getis-Ord Gi* finds **294 hot-spot** and **336 cold-spot** tracts
  (FDR-adjusted p < 0.05). Hot spots cover southwest Georgia and a central/east-central band, including
  Augusta, Macon, Albany and Columbus. The main cold spot is north metro Atlanta: Fulton, DeKalb and
  Cobb counties hold 238 of the 268 Low-Low LISA tracts.
- **OLS misses the spatial structure.** Demographics explain a lot (R² = 0.75), but OLS residuals are
  still clustered (Moran's I = 0.20), so its standard errors are too small.
- **Spatial models fit better.** The spatial lag model has the lowest AIC; the spatial error model is the
  only one that leaves no residual clustering.
- **Effects spill over.** In the lag model about one third of each predictor's total effect works through
  neighboring tracts. For example, +10 points of population aged 65+ is associated with +1.6 points of
  diabetes prevalence in the tract itself and +0.8 more through its neighbors.

| Model | AIC | Spatial parameter | Residual Moran's I (p) | Pseudo-R² |
|---|---|---|---|---|
| OLS | 12,017 | – | 0.198 (< 0.001) | 0.754 |
| Spatial lag (SAR) | **11,650** | ρ = 0.34 | 0.029 (0.004) | 0.789 |
| Spatial error (SEM) | 11,726 | λ = 0.49 | −0.021 (0.97) | 0.790 |

The full write-up, with LISA cluster and residual maps, is in [`outputs/report.docx`](outputs/report.docx).

## Data

- **Outcome:** crude prevalence of diagnosed diabetes among adults, from
  [CDC PLACES](https://www.cdc.gov/places/) census-tract data (2023 data year).
- **Predictors:** ACS 5-year estimates (2018–2022) for median household income, % uninsured, % aged 65+,
  % below poverty, % with a bachelor's degree or higher, and % Black.
- Both sources are joined on tract GEOID; tracts with no population or missing values are dropped.

## Methods

1. **Spatial weights:** queen contiguity, row-standardized. Tracts with no neighbors are dropped.
2. **Global clustering:** Moran's I, both the analytic test and a 999-permutation test.
3. **Local clusters:** LISA (local Moran's I, 999 permutations) and Getis-Ord Gi\*. Local p-values use a
   Benjamini–Hochberg FDR correction; without it about 5% of tracts would be flagged by chance.
4. **Regression:** OLS baseline → residual Moran's I and Lagrange multiplier tests → spatial lag and
   spatial error models fit by maximum likelihood, compared by AIC and residual autocorrelation.
   Lag-model coefficients are not marginal effects, so direct and indirect (spillover) impacts are
   reported separately.

## Limitations

- PLACES values are model-based small-area estimates, already smoothed using geography and demographics,
  which likely inflates both spatial autocorrelation and model fit.
- These are tract-level associations, not individual risk. % Black is a compositional control that likely
  stands in for unmeasured structural factors (access to care, food environment, segregation).
- Median income has a small positive coefficient because it overlaps with poverty and education
  (VIF 3.2), so it shouldn't be interpreted alone.
- Results depend on the choice of contiguity weights. Lag and error models each win on one criterion; a
  spatial Durbin model is a natural next step.

## Reproduce

Requires R (≥ 4.3) and a free [Census API key](https://api.census.gov/data/key_signup.html).

```r
source("R/00_setup.R")        # install packages; set your key once with
                              # tidycensus::census_api_key("KEY", install = TRUE)
source("R/01_get_data.R")     # download PLACES + ACS, join, save data/ga_tracts.rds
source("R/02_spatial_stats.R")# Moran's I, LISA, Gi*, maps -> outputs/maps/
source("R/03_models.R")       # OLS, SAR, SEM -> outputs/tables/
rmarkdown::render("report.Rmd", output_dir = "outputs")
```

To analyze another outcome, set `OUTCOME` at the top of scripts 02 and 03 to `"obesity"`, `"bphigh"` or
`"csmoking"`. CDC changes the PLACES dataset ID each annual release; if the download fails, update
`PLACES_ID` in `R/01_get_data.R`.

```
R/            analysis scripts, run in order
report.Rmd    report source (reads results from outputs/ and data/)
outputs/      maps, tables and the rendered report
```
