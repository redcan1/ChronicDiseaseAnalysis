# 00_setup.R -- install packages and store your Census API key (run once)
pkgs <- c("tidyverse", "sf", "tidycensus", "spdep", "spatialreg",
          "car", "broom", "scales", "patchwork", "rmarkdown", "knitr")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing)

# Free key: https://api.census.gov/data/key_signup.html
# Then run once (uncomment, paste your key):
# tidycensus::census_api_key("YOUR_KEY_HERE", install = TRUE)

for (d in c("data", "outputs/maps", "outputs/tables")) dir.create(d, recursive = TRUE, showWarnings = FALSE)
