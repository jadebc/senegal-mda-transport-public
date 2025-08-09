#!/bin/bash

R CMD BATCH 1-SEN_Admin_merge-monthly.R
R CMD BATCH 2-SEN_Admin_merge-monthly-village.R
R CMD BATCH 3-create-analysis-data-monthly.R
R CMD BATCH 4-make-trial-site-shapefile.R
R CMD BATCH 5-create-analysis-data-monthly-validation.R
