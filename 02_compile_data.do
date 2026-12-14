/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 2: Compilation of the surveys

	BHPS (18 waves), Understanding Society (12 waves) and NCDS 1958.
	Original data are read only. No analytical variables are constructed here.
	Run from the root of the new replication folder.
*/

version 16.0
clear all
set more off


**# 0. Paths.
*===============================================================================

* Edit these two paths on your computer. Keep the source data outside GitHub.
global RAW_ROOT "/path/to/UKDA-6931-stata_SL/stata/stata13_se"
global NCDS_ROOT "/path/to/NCDS1958"



global DATA "`c(pwd)'/data"
capture mkdir "${DATA}"

* Temporary files disappear when this do-file finishes.
tempfile bhps ukhls

* Private record of requested variables absent from individual BHPS waves.
capture file close audit
file open audit using "${DATA}/absent_requested_variables.csv", write replace
file write audit "wave,requested,status" _n


**# 1. British Household Panel Survey (waves a-r)
*===============================================================================

// Define the directory where BHPS data files are stored
local data_dir "${RAW_ROOT}/bhps"

// Define a list of waves and the variables you want to extract from each wave
local waves "a b c d e f g h i j k l m n o p q r "

// Loop over each wave

local i =1
foreach wave of local waves {

	if (`i' >= 12) {
		local vars " istrtdathh istrtdatd pidp hidp sex doby vote* qfedhi  istrtdaty scend istrtdaty gor_dv dobm* age*  jbstat f116 f139 maju   paju plbornc sctype tuin1 "

	}
	else if (`i' >= 11) {
		local vars " j1soc90 istrtdathh istrtdatd pidp hidp sex doby vote* qfedhi  istrtdaty scend istrtdaty gor_dv dobm* age*  jbstat f116 f139 maju   paju plbornc sctype tuin1 masoc00_cc pasoc00_cc"

	}
	else if (`i' >= 8) {
		local vars " j1soc90 istrtdathh istrtdatd pidp hidp sex doby vote* qfedhi  istrtdaty scend istrtdaty gor_dv dobm* age*  jbstat f116 f139 maju   paju plbornc sctype fednt1 tuin1  "

	}
	else{
		local vars " race istrtdathh istrtdatd pidp hidp sex doby vote* qfedhi  istrtdaty scend istrtdaty gor_dv dobm* age*  jbstat f116 f139 plbornc sctype tuin1 "
	}

	* BHPS asks age-14 parent questions in wave 1 (a) and waves 8-18 (h-r).
	* The previous code omitted both variables from the wave-1 extract.
	if (`i' == 1) {
		local vars "`vars' maju paju"
	}

	if (`i' == 2 | `i' == 4 | `i' == 6 | `i' == 8 | `i' == 11 | `i' == 13 |`i' == 16   ){
		local vars "`vars' oppolc"
	}

	if (`i' == 1 | `i' == 3 | `i' == 5 | `i' == 7 | `i' == 10 | `i' == 14 | `i' == 17  ){
		local vars "`vars'   opsoc*  "
	}
	// Load the dataset for the current wave

	use "`data_dir'/b`wave'_indresp_protect.dta", clear

	rename b`wave'_* *

	* Check Wave 1 parental questions AFTER loading and removing ba_ prefix.
	* In the source file these are ba_maju and ba_paju, not maju/paju.
	if (`i' == 1) {
		foreach v in maju paju {
			capture confirm numeric variable `v'
			if _rc {
				display as error "BHPS wave 1: expected b`wave'_`v' (renamed to `v') not found or nonnumeric"
				exit 111
			}
		}
	}

	rename doby doby_dv
	local vars : subinstr local vars "doby " "doby_dv ", all

	// Keep only the desired variables
	* The questionnaires have wave-specific modules; do not fail on absent variables.
	local found ""
	foreach wanted of local vars {
		capture unab matches : `wanted'
		if !_rc local found "`found' `matches'"
		else file write audit "`wave',`wanted',absent" _n
	}
	* Detailed school certificate indicators and harmonised qualification (BHPS).
	foreach wanted in qfeda qfedb qfedc qfedf qfedg qfedh hiqual_dv {
		capture confirm variable `wanted'
		if !_rc local found "`found' `wanted'"
		else file write audit "bhps_`wave',`wanted',absent_qualification" _n
	}
	local found : list uniq found
	keep `found'
	* Preserve qfedhi distinctly from UKHLS qfhigh pending category validation.

	// Add a wave identifier variable
	gen wave = "`wave'"
	gen str5 source_survey = "BHPS"

	gen wave_t = `i'

	* Append the preceding waves; keep the accumulated panel in a temporary file.
	if `i' > 1 {
		append using "`bhps'"
	}
	save "`bhps'", replace

	local i = `i' + 1
}

/*
Note on the "vote" variables.
These range from vote1 to vote9 in the bhps.

 - They first ask if a person supports a party (vote1).
 - If the person says no, then they ask if that person fells closer to one party
than another (vote2)

 - vote4 (which party) is then asked if vote1 =1 or vote1=2 AND vote2 = 1
 - vote5 (how strongly) if vote1 =1 or vote1=2 AND vote2 = 1
*/

**# 2. Understanding Society (waves a-l)
*===============================================================================

// Define the directory where Understanding Society files are stored
local data_dir "${RAW_ROOT}/ukhls"


// Define a list of waves and the variables you want to extract from each wave
local waves "a b c d e f g h i j k l "
local i = 1

// Loop over each wave


foreach wave of local waves {
	// Load the dataset for the current wave

	use "`data_dir'/`wave'_indresp_protect.dta", clear

	rename `wave'_* *

	// Keep only the desired variables
	if("`wave'" == "c"){

		local vars "big5* cg*_dv  j1soc90 age_dv ethn_dv istrtdathh istrtdatd  pidp hidp sex doby_dv vote* jbstat   istrtdaty scend gor_dv age_dv fimnprben_dv fimnsben_dv bendis3 bendis5 maju dobm*  paju plbornc  qfhigh "

	}
	else if ("`wave'" == "a"){

		local vars " j1soc90  age_dv ethn_dv istrtdathh istrtdatd  pidp hidp sex doby_dv vote* jbstat   istrtdaty scend gor_dv age_dv fimnprben_dv fimnsben_dv bendis3 bendis5 maju   paju plbornc dobm*  qfhigh "

	}
	else {

		local vars " j1soc90  age_dv ethn_dv istrtdathh istrtdatd  pidp hidp sex doby_dv vote* jbstat dobm*  istrtdaty scend gor_dv age_dv fimnprben_dv fimnsben_dv bendis3 bendis5 maju   paju plbornc  ftqual qfhigh masoc00_cc pasoc00_cc "

	}

	if("`wave'" == "b" | "`wave'" == "d"| "`wave'" == "f"| "`wave'" == "h" | "`wave'" == "j"){
		local vars "`vars' chargv volun tuin1"
	}
	if("`wave'" == "d" | "`wave'" == "h"| "`wave'" == "l"){
		local vars "`vars'  oprlg2"
	}

	if("`wave'" == "d" | "`wave'" == "j"){
		local vars "`vars'  scenv*"
	}

	if("`wave'" == "h" | "`wave'" == "j"| "`wave'" == "k" | "`wave'" == "l" ){
		local vars "`vars'  eumem"
	}


	if( "`wave'" == "l" ){
		local vars "`vars'  opsoc* tuin1 "
	}


	* hiqual_dv exists in UKHLS individual response files for waves a-l.
	* Required for comparable BHPS-UKHLS qualification outcomes.
	capture confirm variable hiqual_dv
	if _rc {
		display as error "FATAL: hiqual_dv absent from UKHLS wave `wave'"
		exit 111
	}
	local vars "`vars' hiqual_dv"

	keep `vars'

	// Add a wave identifier variable
	gen wave = "us_`wave'"
	gen str5 source_survey = "UKHLS"


	gen wave_t = `i'
	* Append the preceding waves; keep the accumulated panel in a temporary file.
	if `i' > 1 {
		append using "`ukhls'"
	}
	save "`ukhls'", replace

	local i = `i' + 1
}

/*

	Note on the "vote" variables in US.
	These range from vote1 to vote10 in US.

	 - They first ask if a person supports a party (vote1).
	 - If the person says no, then they ask if that person fells closer to one party
	than another (vote2)

	 - vote4 (which party) is then asked if vote1 =1 or vote1=2 AND vote2 = 1
	 - vote5 (how strongly) if vote1 =1 or vote1=2 AND vote2 = 1
	 - Then vote6 is asked to everyone "interestest in politics".

*/

**# 3. Combine the two surveys.
*===============================================================================

append using "`bhps'"

replace wave_t = wave_t + 18 if source_survey == "UKHLS"

isid pidp wave_t
save "${DATA}/all_waves_compiled.dta", replace

file close audit


**# 4. National Child Development Study (1958).
*===============================================================================

local root "${NCDS_ROOT}"
local f0123 "`root'/UKDA-5565-stata/stata/stata13/ncds0123.dta"
local f4 "`root'/UKDA-5566-stata/stata/stata13/ncds4.dta"
local f5 "`root'/UKDA-5567-stata/stata/stata13_se/ncds5cmi.dta"
local f6 "`root'/UKDA-5578-stata/stata/stata13_se/ncds6_v2.dta"

foreach f in "`f0123'" "`f4'" "`f5'" "`f6'" {
	confirm file "`f'"
}

use "`f0123'", clear
isid ncdsid
local N_initial = _N

* Keep the original age-16 cohort as the master sample.
merge 1:1 ncdsid using "`f4'", ///
	keep(master match) keepusing(n5959 n5960 n5964 agelsch n4651 n4653) gen(_m4)
noi tab _m4
merge 1:1 ncdsid using "`f5'", keep(master match) ///
	keepusing(n509514 n509516 n509523 n509527 n509528 n509556 ///
	n509560 n509562 n509563 n509565 n509567 n509569 ///
	n509663 n509667 n509670 n509714 n509715 n504635 n504636) gen(_m5)
noi tab _m5
merge 1:1 ncdsid using "`f6'", ///
	keep(master match) keepusing(vote97 votewho) gen(_m6)
noi tab _m6
isid ncdsid
assert _N == `N_initial'

save "${DATA}/ncds_compiled.dta", replace
