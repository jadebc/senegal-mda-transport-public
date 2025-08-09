#!/bin/bash

R CMD BATCH 1-transportability.R
R CMD BATCH 2-compile_bootstrap.R
R CMD BATCH 3-transportability-validate.R
