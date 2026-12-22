# Spatial Clustering of Chronic Disease in Georgia

CDC PLACES tract-level diabetes prevalence joined to ACS socioeconomic variables, tested for
spatial clustering (Moran's I, LISA, Getis-Ord Gi*), then modeled with OLS vs. spatial lag / spatial error.

## Run order
1. `R/00_setup.R`: install packages, set Census API key (free).
2. `R/01_get_data.R`: download PLACES + ACS, join by GEOID, save `data/ga_tracts.rds`.
   - Check `PLACES_ID` (CDC changes the dataset ID each annual release) and `ACS_YEAR`.
3. `R/02_spatial_stats.R`: Moran's I, LISA and Gi* hot spots, maps in `outputs/maps/`.
4. `R/03_models.R`: OLS, LM diagnostics, SAR and SEM, comparison tables in `outputs/tables/`.
5. Fill in the numbers from `outputs/tables/` in your write-up.

Change `OUTCOME` at the top of scripts 02 and 03 to `"obesity"`, `"bphigh"`, or `"csmoking"` to repeat.

## Method notes
- **Weights:** queen contiguity, row-standardized. Island tracts (no neighbours) are dropped.
- **Multiple testing:** LISA and Gi* p-values are FDR-adjusted (otherwise ~5% of tracts light up by chance).
- **Why spatial models:** if OLS residuals still show significant Moran's I, the independence
  assumption is violated and SEs are too small. Use the Lagrange multiplier tests to choose between
  lag and error (robust versions break ties), then confirm via AIC and residual Moran's I.
- **Interpretation:** in the lag model, coefficients are not marginal effects. Use the
  direct/indirect impacts in `outputs/tables/sar_impacts.txt`.
- PLACES values are modeled small-area estimates (MRP), not direct measurements. They are already
  spatially smoothed, which can inflate autocorrelation. Mention this as a limitation.

## Write-up skeleton (1-2 pages)
1. Question and data (tracts, year, variables)
2. Map of rate, then LISA and Gi* maps
3. Moran's I (value, p) and number of HH tracts / hot spots, where they are (e.g., rural south Georgia, Black Belt, metro Atlanta south side; check against your maps)
4. OLS vs. spatial model table: AIC, residual Moran's I before/after, rho or lambda
5. Findings with numbers, e.g. "Each $10k higher median income associated with X pp lower diabetes prevalence; the spatial lag model reduced AIC by Y and residual Moran's I from A to B."
6. Limitations
