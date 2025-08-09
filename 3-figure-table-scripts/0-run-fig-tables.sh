#!/bin/bash

R CMD BATCH fig1-map-covariates.R &
R CMD BATCH fig2-trial-EM-combined.R &
R CMD BATCH fig3-map-transported-estimates-2021.R &
R CMD BATCH fig4-covs-transported-estimates-2021.R &
R CMD BATCH sfig1-modifiers-time.R &
R CMD BATCH sfig2-covs-not-transported.R &
R CMD BATCH sfig3-study-external-characteristics.R &
R CMD BATCH sfig4-pS-GID4.R &
R CMD BATCH sfig5-map-transported-estimates-2022.R &
R CMD BATCH sfig6-covs-transported-estimates-2022.R &
R CMD BATCH sfig7-map-validation.R &
R CMD BATCH sfig8-coverage-by-covs.R &
R CMD BATCH sfig9-compare-malaria-prev.R &

R CMD BATCH stable1-modifiers-arm.R &
R CMD BATCH stable2-intx-strat.R &
R CMD BATCH stable3-intx-results.R &
