capture log close 
log using "mda-transport/2-analysis/1-effect-modification/4-em-intx-calc-2022.log", replace
**********************************************
* Senegal MDA Transportability study
* Assess effect measure modification in original trial

* On the multiplicative and additive scales
* Include interaction term between modifier and treatment

* Calculate RERI and ratio scale interaction 
**********************************************
clear all
set more off

* Load your data
insheet using "trial-data-EM-yearly.csv"

* Generate necessary variables (as in your original script)
gen mda = 0
replace mda = 1 if year > 2020 & arm == "MDA"

gen postmda = 0
replace postmda = 1 if year == 2022 & arm == "MDA"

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

* Recode non-gid variables as protective
local varlist gid4_1 gid4_2 gid4_3 gid4_4 pop_density_above_median temp_mean_day_t0_above_median temp_mean_day_t1_above_median temp_mean_day_t2_above_median temp_mean_night_t0_above_median temp_mean_night_t1_above_median temp_mean_night_t2_above_median evi_t1_above_median evi_t2_above_median precip_mean_t1_above_median precip_mean_t2_above_median precip_min_t1_above_median precip_min_t2_above_median precip_max_t1_above_median precip_max_t2_above_median hf_motorized_time_above_median hf_walk_time_above_median age_u10_above_median nighttimelight_above_median

capture program drop analyze_interaction
program define analyze_interaction
    syntax varlist

    * Create a new Excel file
    putexcel set "intx_measure_results_2022.xlsx", replace

    * Add headers to the Excel file
    putexcel A1 = "Variable" B1 = "RR10_vs_00_est" C1 = "RR10_vs_00_lb" D1 = "RR10_vs_00_ub" ///
             E1 = "RR11_vs_00_est" F1 = "RR11_vs_00_lb" G1 = "RR11_vs_00_ub" ///
             H1 = "Ratio_scale_expected" I1 = "Ratio_scale_est" J1 = "Ratio_Scale_p" ///
			 K1 = "RERI" L1 = "RERI_lb" M1 = "RERI_ub" N1 = "RERI_p"

    local row = 2

    foreach var of local varlist {
        di "Analyzing `var'"

        * Run the model
        xtpoisson numcases i.mda i.postmda##i.`var' i.year##i.`var'   dsdom_atcasetime  , e(vilpopavg) i(vnum) irr vce(robust)

        * Store results
        estimates store model_results

        * RR for mda + modifier level 0 vs. control + modifier level 0  
        lincom 1.postmda, irr
        local RR10_vs_00 = r(estimate)
        local RR10_vs_00_lb = r(lb)
        local RR10_vs_00_ub = r(ub)

		* RR for mda + modifier level 1 vs. control + modifier level 1 
		lincom 1.postmda#1.`var', irr
		local RR11_vs_00 = r(estimate)
		local RR11_vs_00_lb = r(lb)
		local RR11_vs_00_ub = r(ub)

        * Ratio scale measure of interaction
        nlcom (interaction_ratio: exp(_b[1.postmda#1.`var']) / (exp(_b[1.postmda]) * exp(_b[1.`var']))) 
		matrix results = r(table)
		local ratio_scale_est = results[1,1]
		
		test 1.postmda#1.`var'
        local ratio_scale_p = r(p)
		
		* Ratio scale expected value
        nlcom (expected_value: exp(_b[1.postmda]) * exp(_b[1.`var']))
		matrix expected_results = r(table)
		local ratio_scale_expected = expected_results[1,1]
		
		* Extract effect of postmda
		lincom 1.postmda, irr
		local postmda_est = r(estimate)

		* Extract effect of mda
		lincom 1.mda, irr
		local mda_est = r(estimate)

		* Extract effect of var when var = 1
		lincom 1.`var', irr
		local var_est = r(estimate)
		
		gen mda_reri = mda
		gen postmda_reri = postmda
		gen var_reri = `var'

		* Check if mda is protective
		if `mda_est' < 1 {
			di "mda is protective. Recoding for RERI calculation."
			recode mda_reri (0=1) (1=0)
		}

		if `postmda_est' < 1 {
			di "postmda is protective. Recoding for RERI calculation."
			recode postmda_reri (0=1) (1=0)
		}

		* Check if effect modifier is protective
		if `var_est' < 1 {
			recode var_reri (0=1) (1=0)
		}
        
        * Calculate RERI using the new variables
        xtpoisson numcases i.mda_reri i.postmda_reri##i.var_reri i.year##i.var_reri i.var_reri  dsdom_atcasetime, e(vilpopavg) i(vnum) irr vce(robust)
        
        nlcom (RERI: exp(_b[1.postmda_reri#1.var_reri]) - exp(_b[1.postmda_reri]) - exp(_b[1.var_reri]) + 1)
        matrix results = r(table)
        local RERI = results[1,1]
        local RERI_lb = results[5,1]
        local RERI_ub = results[6,1]
        local RERI_p = results[4,1]
		
		* Clean up
        drop mda_reri postmda_reri var_reri

        * Write results to Excel
        putexcel A`row' = "`var'" ///
                 B`row' = `RR10_vs_00' C`row' = `RR10_vs_00_lb' D`row' = `RR10_vs_00_ub' ///
                 E`row' = `RR11_vs_00' F`row' = `RR11_vs_00_lb' G`row' = `RR11_vs_00_ub' ///
                 H`row' = `ratio_scale_expected' I`row' = `ratio_scale_est' J`row' = `ratio_scale_p' ///
				 K`row' = `RERI' L`row' = `RERI_lb' M`row' = `RERI_ub' N`row' = `RERI_p'

        local ++row
    }
end

* Run the analysis
analyze_interaction `varlist'

log close
