capture log close
log using "mda-transport/2-analysis/1-effect-modification/1-em-strat-2021.log", replace
**********************************************
* Senegal MDA Transportability study
* Assess effect measure modification in original trial

* Fit model within each stratum of each modifier
* and save IRRs and confidence intervals
**********************************************

* assess EM
clear all

insheet using "trial-data-EM-yearly.csv"

* N=1080
count

capture drop mda
gen mda=0
replace mda=1 if year>2020 & arm=="MDA"

capture drop postmda
gen postmda=0
replace postmda=1 if year==2022 & arm=="MDA"

* Generate GID4 categorical variable
gen gid4 = ""
replace gid4 = "SEN.12.4.1.1_1" if inlist(vnum,  1,  2,  3,  4,  5,  6,  7,  8,  9, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 56 )
replace gid4 = "SEN.12.4.1.2_1" if inlist(vnum, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 57, 58, 59, 60 )
replace gid4 = "SEN.12.4.3.2_1" if inlist(vnum, 35, 36, 37, 38, 39, 40 )
replace gid4 = "SEN.12.4.3.3_1" if inlist(vnum, 10, 11, 41, 42, 43, 44, 45 )

* Create binary variables for each GID4 category
gen gid4_1 = 0
replace gid4_1 = 1 if gid4 == "SEN.12.4.1.1_1"

gen gid4_2 = 0
replace gid4_2 = 1 if gid4 == "SEN.12.4.1.2_1"

gen gid4_3 = 0
replace gid4_3 = 1 if gid4 == "SEN.12.4.3.2_1"

gen gid4_4 = 0
replace gid4_4 = 1 if gid4 == "SEN.12.4.3.3_1"

* Label the binary variables
label variable gid4_1 "SEN.12.4.1.1_1"
label variable gid4_2 "SEN.12.4.1.2_1"
label variable gid4_3 "SEN.12.4.3.2_1"
label variable gid4_4 "SEN.12.4.3.3_1"


* Create variable list for reri calcualtion with all the re-coded variables as protective
local varlist gid4_1 gid4_2 gid4_3 gid4_4 pop_density_above_median temp_mean_day_t0_above_median temp_mean_day_t1_above_median temp_mean_day_t2_above_median temp_mean_night_t0_above_median temp_mean_night_t1_above_median temp_mean_night_t2_above_median evi_t1_above_median evi_t2_above_median sw_t0_above_median sw_t1_above_median sw_t2_above_median precip_mean_t1_above_median precip_mean_t2_above_median precip_min_t1_above_median precip_min_t2_above_median precip_max_t1_above_median precip_max_t2_above_median  hf_motorized_time_above_median hf_walk_time_above_median  age_u10_above_median nighttimelight_above_median

* Initialize the Excel file with headers
putexcel set "intx_stratified_results_2021.xlsx", replace

putexcel A1 = "Variable" B1 = "Lower_Coef" C1 = "Lower_SE" D1 = "Lower_CI_Lower" E1 = "Lower_CI_Upper" ///
        F1 = "Higher_Coef" G1 = "Higher_SE" H1 = "Higher_CI_Lower" I1 = "Higher_CI_Upper" ///
        J1 = "Convergence_Status" K1 = "Model_Type"

local row = 2

foreach x of local varlist {

	 display "`x'"

        local model_type = "Unadjusted"
        local convergence_status = "OK"

        // Lower level (Z==0)
        preserve
        keep if `x' == 0
        capture noisily xtpoisson numcases i.mda i.postmda ib2.year dsdom_atcasetime, e(vilpopavg) i(vnum) irr vce(robust)

        if _rc == 0 {
            matrix results_lower = r(table)
            local coef_lower = results_lower[1,2]
            local se_lower = results_lower[2,2]
            local lower_ci_lower = results_lower[5,2]
            local upper_ci_lower = results_lower[6,2]
        }

        clear
        restore

        // Upper level (Z==1)
        preserve
        keep if `x' == 1
        capture noisily xtpoisson numcases i.mda i.postmda ib2.year dsdom_atcasetime, e(vilpopavg) i(vnum) irr vce(robust)

        if _rc == 0 {
            matrix results_higher = r(table)
            local coef_higher = results_higher[1,2]
            local se_higher = results_higher[2,2]
            local lower_ci_higher = results_higher[5,2]
            local upper_ci_higher = results_higher[6,2]
        }

        clear
        restore

    // Get variable label
    local varlabel : variable label `x'
    if "`varlabel'" == "" {
        local varlabel `x'
    }

    // Save results to Excel
    putexcel A`row' = "`varlabel'"
    putexcel B`row' = `coef_lower'
    putexcel C`row' = `se_lower'
    putexcel D`row' = `lower_ci_lower'
    putexcel E`row' = `upper_ci_lower'
    putexcel F`row' = `coef_higher'
    putexcel G`row' = `se_higher'
    putexcel H`row' = `lower_ci_higher'
    putexcel I`row' = `upper_ci_higher'
    putexcel J`row' = "`convergence_status'"
    putexcel K`row' = "`model_type'"

    local row = `row' + 1
}

putexcel close

log close
