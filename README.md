# Senegal mass drug administration trial transportability analysis
This study uses a causal inference transportability analysis to assess the generalizability of a mass drug administration (MDA) trial in Senegal to a broader population. The analysis is conducted using data from the MDA trial and additional data sources, including remote sensing data.

## Directory structure
**`0-config.R` :** configuration file that sets data directories, sources base functions, and loads required libraries.

**`0-base-functions.R`:** file containing miscellaneous custom functions

**`0-spatial-data-processing` :** folder containing Google Earth Engine (GEE) JavaScript API code for retrieving remote sensing data.

**`1-dm` :** folder containing data processing scripts. Reproduce all data processing steps using `0-run-dm.sh`. 

**`2-analysis` :** folder containing data analysis scripts 
* `1-effect-modification` : assessment of effect measure modification and sensitivity analyses in Stata. The order in which to run scripts is listed in `0-run-em.txt`.
* `2-transportability` : transportability analyses in R. Reproduce all data processing steps using `0-run-analysis.sh`. It is recommended that bootstrapping in `1-transportability.R` be run on a computing cluster.

**`3-figure-table-scripts` :** folder containing figure generation scripts. Reproduce all figures and tables using `0-run-fig-tables.sh`. 

**`4-results` :** folder where analysis results are stored

**`5-figures-tables` :** folder containing figures and tables
