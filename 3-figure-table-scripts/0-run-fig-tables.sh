#!/bin/bash

R CMD BATCH fig2-trial-EM-combined.R &
R CMD BATCH fig3-map-covariates.R &
R CMD BATCH fig5-map-transported-estimates-2021.R &
R CMD BATCH fig6-covs-transported-estimates-2021.R &

R CMD BATCH sfig5-modifiers-time.R &
R CMD BATCH sfig6-covs-not-transported.R &
R CMD BATCH sfig7-study-external-characteristics.R &
R CMD BATCH sfig8-pS-GID4.R &
R CMD BATCH sfig13-map-validation.R &
R CMD BATCH sfig14-coverage-by-covs.R &
R CMD BATCH sfig16-compare-malaria-prev.R &
R CMD BATCH sfig17a-diagnostics.R &
R CMD BATCH sfig17b-outcome-calibration-plot.R &

R CMD BATCH EDfig1-map-transported-estimates-2022.R &
R CMD BATCH EDfig2-covs-transported-estimates-2022.R &


R CMD BATCH stable1-modifiers-arm.R &
R CMD BATCH stable2-intx-strat.R &
R CMD BATCH stable3-intx-results.R &
