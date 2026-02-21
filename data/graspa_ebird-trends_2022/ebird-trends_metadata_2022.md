# eBird Trends Data Products 2022

eBird Trends data are released as a set of two files for each species: a [GeoPackage](https://www.geopackage.org/) containing the trends data itself and a CSV file containing information on the model for each species. All trends are estimated on a 27 km by 27 km grid for a single season per species (breeding, non-breeding, or resident). For further details on the methodology used to estimate these trends consult the associated paper:

Fink, D., Johnston, A., Strimas-Mackey, M., Auer, T., Hochachka, W. M., Ligocki, S., Oldham Jaromczyk, L., Robinson, O., Wood, C., Kelling, S., & Rodewald, A. D. (2023). A Double machine learning trend model for citizen science data. Methods in Ecology and Evolution, 00, 1–14. https://doi.org/10.1111/2041-210X.14186

## Trends GeoPackage

The GeoPackage for a given species contains the trend estimates at each grid cell, represented as a circle with area scaled to the estimated relative abundance at the middle of the trend time period. These circles are the same as those shown in the interactive trends viewer on the eBird Status and Trends website. The location (longitude/latitude) of the center of each cell is also provided if you prefer to use the trends data as points rather than circles. Each circle is associated with the following attribute data:

- `species_code`: the alphanumeric eBird species code uniquely identifying the species.
- `season`:  season that the trend was estimated for: breeding, nonbreeding, or resident.
- `start_year/end_year`: the start and end years of the trend time period.
- `start_date/end_date`: the start and end dates (`MM-DD` format) of the season for which the trend was estimated.
- `srd_id`: unique integer identifier for the grid cell.
- `longitude/latitude`: longitude and latitude of the grid cell center.
- `abd`: relative abundance estimate for the middle of the trend time period (e.g. 2014 for a 2007-2021 trend).
- `abd_ppy`: the median estimated percent per year change in relative abundance.
- `abd_ppy_lower/abd_ppy_upper`: the 80% confidence interval for the estimated percent per year change in relative abundance.
- `abd_ppy_nonzero`: a logical (TRUE/FALSE) value indicating if the 80% confidence limits overlap zero (FALSE) or don't overlap zero (TRUE)
- `abd_trend`: the median estimated cumulative change in relative abundance over the trend time period.
- `abd_trend_lower/abd_trend_upper`: the 80% confidence interval for the estimated cumulative change in relative abundance over the trend time period.

## Model summary CSV

This CSV file contains model-level information for the trend model, with a single row for each species. The two predictive performance metrics (`rsquared` and `beta0`) are based on a comparison of actual and estimated percent per year trends for a suite of simulations (see Fink et al. 2023 for further details). The following columns are included:

- `species_code`: the alphanumeric eBird species code uniquely identifying the species.
- `common_name`: the English common name of the species.
-  `season`: season that the trend was estimated for: breeding, nonbreeding, or resident.
- `modeled_region`: the geographic region that the trend model was run for. Note that broadly distributed species (e.g. Barn Swallow) will only have trend estimates for a regional subset of their full range.
- `start_year/end_year`: the start and end years of the trend time period.
- `start_date/end_date`: the start and end dates (`MM-DD` format) of the season for which the trend was estimated.
- `rsquared`: R-squared value comparing the actual and estimated trends from the simulations.
- `beta0`: the intercept of a linear model fitting actual vs. estimated trends (`actual ~ estimated`) for the simulations. Positive values of `beta0` indicate that the models are systematically *underestimating* the simulated trend for this species.

The modeled regions are defined as follows:

- `aus_nz`: Australia and New Zealand
- `iberia`: Spain and Portugal
- `india_se_asia`: India, Nepal, Bhutan, Sri Lanka, Thailand, Cambodia, Malaysia, Brunei, Singapore, and Philippines
- `japan`: Japan
- `north_america`: North America including Mexico, Central America, and the Caribbean, but excluding Nunavut, North West Territories, and Hawaii
- `south_africa`: South Africa, Lesotho, and Eswatini
- `south_america`: Colombia, Ecuador, Peru, Chile, Argentina, and Uruguay
- `taiwan`: Taiwan
- `turkey_plus`: Turkey, Cyprus, Israel, Palestine, Greece, Armenia, and Georgia
