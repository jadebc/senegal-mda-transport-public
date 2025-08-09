capture log close
log using "mda-transport/2-analysis/1-effect-modification/5-trial-sensitivity.log", replace 
**********************************************
* Senegal MDA Transportability study
* Sensitivity analyses of primary outcome analysis
* Without diff-in-diff or population offset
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

*------------------------------------------------
* original analysis
*------------------------------------------------
* unadjusted model  - including dsdom like in main paper unadjusted analysis 
xtpoisson numcases i.mda i.postmda i.year dsdom_atcasetime, e(vilpopavg) i(vnum) irr vce(robust)
* 2021
lincom 1.mda, irr
* 2022
lincom 1.mda+1.postmda, irr

* unadjusted model  - completely unadjusted 
xtpoisson numcases i.mda i.postmda i.year , e(vilpopavg) i(vnum) irr vce(robust)
* 2021
lincom 1.mda, irr
* 2022
lincom 1.mda+1.postmda, irr

* adjusted  model 
xtpoisson numcases i.mda i.postmda ib2.year malariaprevalence pop_under10 distanceaupskm vilpopavg dsdom_atcasetime olddsdom, e(vilpopavg) i(vnum) irr vce(robust)
* 2021
lincom 1.mda, irr
* 2022
lincom 1.mda+1.postmda, irr


*------------------------------------------------
* no population offset 
*------------------------------------------------
* unadjusted model  - including dsdom like in main paper unadjusted analysis 
xtpoisson numcases i.mda i.postmda i.year dsdom_atcasetime, i(vnum) irr vce(robust)
* 2021
lincom 1.mda, irr
* 2022
lincom 1.mda+1.postmda, irr

* unadjusted model  - completely unadjusted 
xtpoisson numcases i.mda i.postmda i.year dsdom_atcasetime, i(vnum) irr vce(robust)
* 2021
lincom 1.mda, irr
* 2022
lincom 1.mda+1.postmda, irr


* adjusted  model 
xtpoisson numcases i.mda i.postmda ib2.year malariaprevalence pop_under10 distanceaupskm vilpopavg dsdom_atcasetime olddsdom, i(vnum) irr vce(robust)
* 2021
lincom 1.mda, irr
* 2022
lincom 1.mda+1.postmda, irr



*------------------------------------------------
* without DID
*------------------------------------------------
* unadjusted model 2021
xtpoisson numcases i.mda dsdom_atcasetime if year==2021, e(vilpopavg) i(vnum) irr vce(robust)
lincom 1.mda, irr

* unadjusted model 2022
xtpoisson numcases i.postmda dsdom_atcasetime if year==2022, e(vilpopavg) i(vnum) irr vce(robust)
lincom 1.postmda, irr


* adjusted  model  2021
xtpoisson numcases i.mda  malariaprevalence pop_under10 distanceaupskm vilpopavg dsdom_atcasetime olddsdom if year==2021, i(vnum) irr vce(robust)
lincom 1.mda, irr

* 2022
xtpoisson numcases i.postmda  malariaprevalence pop_under10 distanceaupskm vilpopavg dsdom_atcasetime olddsdom if year==2022, i(vnum) irr vce(robust)
lincom 1.postmda, irr



log close



