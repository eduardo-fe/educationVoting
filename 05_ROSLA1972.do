/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 5: The 1972 Raising of the School Leaving Age

	Run from the replication folder after Parts 2 and 3.
*/

version 16.0
clear all
set more off

global DATA   "`c(pwd)'/data"
global TABLES "`c(pwd)'/tables"

capture mkdir "${TABLES}"
foreach folder in first_stage politics economic_attitudes social_attitudes qualifications validity {
	capture mkdir "${TABLES}/`folder'"
}

foreach command in rdrobust rddensity {
	capture which `command'
	if _rc {
		display as error "Install `command' before running this file."
		exit 499
	}
}



**# 1. Functions.
*===============================================================================

* Robust bias-corrected local linear RD. Without TREAT(), estimate a sharp RD.
* The matrix includes bandwidths and sample sizes for subsequent analyses.
* BINARY restricts covariate checks to valid binary observations.

capture program drop do_rdd
program define do_rdd, rclass
	syntax varlist(numeric), RUNNING(varname) [TREAT(varname) BINARY]

	local n : word count `varlist'
	tempname M row
	matrix `M' = J(`n',12,.)

	local fopt ""
	if "`treat'" != "" local fopt "fuzzy(`treat')"

	local i = 1
	foreach y of local varlist {

		local sample ""
		if "`binary'" != "" local sample "if inlist(`y',0,1)"

		quietly rdrobust `y' `running' `sample', c(0) p(1) q(2) ///
			kernel(triangular) bwselect(msetwo) `fopt'

		matrix `row' = (e(tau_bc), e(se_tau_rb), e(pv_rb), ///
			e(ci_l_rb), e(ci_r_rb), e(N), e(h_l), e(h_r), ///
			e(b_l), e(b_r), e(N_h_l), e(N_h_r))
		matrix `M'[`i',1] = `row'

		assert !missing(e(tau_bc),e(se_tau_rb),e(pv_rb),e(ci_l_rb),e(ci_r_rb))
		local ++i
	}

	matrix rownames `M' = `varlist'
	matrix colnames `M' = estimate se p ci_low ci_high n_full h_l h_r b_l b_r n_left n_right

	return matrix results = `M'
end



* Write the estimates already computed by do_rdd. No estimation or sample
* selection takes place in this program. N is the full estimation sample,
* not the number of observations inside the bandwidth.

capture program drop rd_table
program define rd_table
	syntax name, FILE(string) TITLE(string) LABEL(string)

	local bs = char(92)
	tempname tex
	file open `tex' using "`file'", write replace text
	file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering" _n "`bs'small" _n
	file write `tex' "`bs'caption{`title'}" _n "`bs'label{`label'}" _n
	file write `tex' "`bs'begin{tabular}{lrrrrl}" _n "`bs'hline`bs'hline" _n
	file write `tex' "Outcome & Estimate & SE & `bs'(p`bs') & `bs'(N`bs') & 95`bs'% CI `bs'`bs'" _n
	file write `tex' "`bs'midrule" _n

	local outcomes : rownames `namelist'
	local i = 1
	foreach y of local outcomes {

		local name : variable label `y'
		file write `tex' "`name' & " %9.3f (`namelist'[`i',1]) ///
			" & " %9.3f (`namelist'[`i',2]) " & " %9.3f (`namelist'[`i',3]) ///
			" & " %9.0f (`namelist'[`i',6]) " & [" %9.3f (`namelist'[`i',4]) ///
			", " %9.3f (`namelist'[`i',5]) "] `bs'`bs'" _n
		file write `tex' "`bs'addlinespace[0.5em]" _n
		local ++i
	}

	file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}" _n
	file write `tex' "`bs'par`bs'smallskip`bs'begin{minipage}{0.75`bs'textwidth}" _n
	file write `tex' "`bs'footnotesize`bs'normalfont`bs'noindent`bs'leftskip=0pt`bs'rightskip=0pt`bs'parfillskip=0pt plus 1fil" _n
	file write `tex' "`bs'textit{Notes:} Robust bias-corrected local linear fuzzy RD; triangular kernel, with sharp first stage." _n
	file write `tex' "`bs'par`bs'end{minipage}" _n "`bs'end{table}" _n
	file close `tex'
end



**# 2. Load the data and define the outcomes.
*===============================================================================

use "${DATA}/analysis_1957.dta", clear
local definition : char _dta[attitude_definition]
assert "`definition'" == "majority_1_5_v2"

local first_stage         left16

local politics            mostlyLabour        mostlyConservative ///
                          mostlyLeft          mostlyRight        mostlyCentrist ///
                          voted_mostlyLabour  voted_mostlyConservative ///
                          voted_mostlyLeft    voted_mostlyRight  voted_mostlyCentrist ///
                          noInterestedPolitics onAverageLeft     onAverageRight

local economic_attitudes  shareWealth         oneLaw            privateEnterprise ///
                          stateOwned          provideJobs       strongUnions

local social_attitudes    britishValues       censorship        protestAllowed ///
                          tolerantLives       deathPenalty      stiffSentences

local qualifications      noQual              hiqual_gcseplus   hiqual_alevelplus

local running_variables   month_run_rosla     school_year_run_rosla


* Labels used in the manuscript tables (only changed in memory).

label variable mostlyLabour                "Mostly Labour"
label variable mostlyConservative          "Mostly Conservative"
label variable mostlyLeft                  "Mostly left-wing"
label variable mostlyRight                 "Mostly right-wing"
label variable mostlyCentrist              "Mostly centrist"
label variable voted_mostlyLabour          "Voted mostly Labour"
label variable voted_mostlyConservative    "Voted mostly Conservative"
label variable voted_mostlyLeft            "Voted mostly left-wing"
label variable voted_mostlyRight           "Voted mostly right-wing"
label variable voted_mostlyCentrist        "Voted mostly centrist"
label variable noInterestedPolitics        "No interest in politics"
label variable onAverageLeft               "Average left-wing identification"
label variable onAverageRight              "Average right-wing identification"
label variable shareWealth                 "Fair share of wealth"
label variable oneLaw                      "One law for rich and poor"
label variable privateEnterprise           "Private enterprise"
label variable stateOwned                  "State ownership"
label variable provideJobs                 "Government should provide jobs"
label variable strongUnions                "Trade unions"
label variable britishValues               "Traditional British values"
label variable censorship                  "Censorship"
label variable protestAllowed              "Right to protest"
label variable tolerantLives               "Social tolerance"
label variable deathPenalty                "Death penalty"
label variable stiffSentences              "Tougher sentencing"
label variable noQual                      "No qualifications"
label variable hiqual_gcseplus             "GCSE-equivalent or higher"
label variable hiqual_alevelplus           "A-level-equivalent or higher"
label variable left16                      "Stayed until age 16"



**# 3. First stage and fuzzy RD estimates.
*===============================================================================

* Estimate the same models for both definitions of the running variable.
* Keep one small dataset of estimates for power and exclusion sensitivity.

tempfile results
tempname estimates
postfile `estimates' str32 running str32 outcome str8 estimand ///
	double estimate se p ci_low ci_high n_full h_l h_r b_l b_r n_left n_right ///
	using `results', replace

foreach x of local running_variables {

	local title "Month of birth"
	if "`x'" == "school_year_run_rosla" local title "School year"
	local tag : subinstr local x "_" "-", all


	* First stage: discontinuity in remaining at school until age 16.

	do_rdd `first_stage', running(`x')
	matrix FS = r(results)
	matrix list FS


	* Political identification, voting and engagement.

	do_rdd `politics', running(`x') treat(left16)
	matrix POL = r(results)
	matrix list POL


	* Economic attitudes.

	do_rdd `economic_attitudes', running(`x') treat(left16)
	matrix ECO = r(results)
	matrix list ECO


	* Social attitudes.

	do_rdd `social_attitudes', running(`x') treat(left16)
	matrix SOC = r(results)
	matrix list SOC


	* Educational certification.

	do_rdd `qualifications', running(`x') treat(left16)
	matrix QUAL = r(results)
	matrix list QUAL


	* Export the five matrices to the paths used by Overleaf.

	local groups   first_stage politics economic_attitudes social_attitudes qualifications
	local matrices FS          POL      ECO                SOC              QUAL

	forvalues j = 1/5 {

		local group : word `j' of `groups'
		local M     : word `j' of `matrices'
		local caption : subinstr local group "_" " ", all
		local label   : subinstr local group "_" "-", all

		rd_table `M', file("${TABLES}/`group'/`x'.tex") ///
			title("1972 `caption': `title' (01 main RBC)") ///
			label("tab:01-main-rbc-1972-`label'-`tag'")


		* Save the full-precision estimates, not the rounded table entries.

		local kind "fuzzy"
		if `j' == 1 local kind "sharp"
		local rows : rownames `M'
		local i = 1
		foreach y of local rows {
			post `estimates' ("`x'") ("`y'") ("`kind'") ///
				(`M'[`i',1]) (`M'[`i',2]) (`M'[`i',3]) (`M'[`i',4]) ///
				(`M'[`i',5]) (`M'[`i',6]) (`M'[`i',7]) (`M'[`i',8]) ///
				(`M'[`i',9]) (`M'[`i',10]) (`M'[`i',11]) (`M'[`i',12])
			local ++i
		}
	}
}

postclose `estimates'

preserve
	use `results', clear
	isid running outcome estimand
	assert _N == 58
	save "${DATA}/estimates_1972.dta", replace
restore



**# 4. Balance of predetermined characteristics.
*===============================================================================

local characteristics female      white       mumworked14 dadworked14 ///
                      mumdead14   daddead14   mumaway14   dadaway14

label variable female      "Female"
label variable white       "White ethnic background"
label variable mumworked14 "Mother employed at age 14"
label variable dadworked14 "Father employed at age 14"
label variable mumdead14   "Mother deceased by age 14"
label variable daddead14   "Father deceased by age 14"
label variable mumaway14   "Mother absent at age 14"
label variable dadaway14   "Father absent at age 14"


* Sharp RD at the eligibility threshold, not fuzzy schooling effects.

do_rdd `characteristics', running(month_run_rosla) binary
matrix BAL_month = r(results)

do_rdd `characteristics', running(school_year_run_rosla) binary
matrix BAL_year = r(results)

matrix list BAL_month
matrix list BAL_year


* Export both sets of estimates in one table.

local bs = char(92)
tempname tex
file open `tex' using "${TABLES}/validity/rosla_covariate_balance.tex", write replace text
file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering" _n "`bs'scriptsize" _n
file write `tex' "`bs'caption{Discontinuities in predetermined characteristics at the ROSLA cutoff}" _n
file write `tex' "`bs'label{tab:rosla-covariate-balance}" _n
file write `tex' "`bs'begin{tabular}{llrrrr}" _n "`bs'hline`bs'hline" _n
file write `tex' "Running variable & Characteristic & Estimate & Robust SE & Robust 95`bs'% CI & Robust `bs'(p`bs') `bs'`bs'" _n
file write `tex' "`bs'midrule" _n

foreach M in BAL_month BAL_year {

	local title "Month of birth"
	if "`M'" == "BAL_year" local title "School year"
	local i = 1

	foreach y of local characteristics {

		local name : variable label `y'
		file write `tex' "`title' & `name' & " %9.3f (`M'[`i',1]) ///
			" & " %9.3f (`M'[`i',2]) " & [" %9.3f (`M'[`i',4]) ///
			", " %9.3f (`M'[`i',5]) "] & " %9.3f (`M'[`i',3]) " `bs'`bs'" _n
		local title ""
		local ++i
	}
	file write `tex' "`bs'addlinespace[0.5em]" _n
}

file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}" _n
file write `tex' "`bs'par`bs'vspace{.5em}" _n "`bs'begin{minipage}{0.75`bs'textwidth}`bs'footnotesize" _n
file write `tex' "`bs'textit{Notes:} Local-linear sharp regression discontinuity estimates with robust bias correction (`bs'(p=1,q=2`bs')), triangular kernel and separate MSE-optimal bandwidths. The robust standard errors, confidence intervals and `bs'(p`bs')-values are exported directly from Stata rdrobust. Covariates are not instrumented by schooling; tests examine continuity of predetermined characteristics, not effects of education. Results should be assessed jointly, not solely using individual significance thresholds." _n
file write `tex' "`bs'end{minipage}" _n "`bs'end{table}" _n
file close `tex'



**# 5. Continuity of the density of the running variable.
*===============================================================================

* Retain the quarterly test because it appears in the existing appendix table.
* The plotting option is unnecessary: those plots are not in the manuscript.

local runs month_run_rosla quarter_run_rosla school_year_run_rosla
matrix DEN = J(3,4,.)
local i = 1
foreach x of local runs {

	rddensity `x', c(0) all noreg
	assert !missing(e(T_p),e(pv_p),e(T_q),e(pv_q))
	matrix row = (e(T_p), e(pv_p), e(T_q), e(pv_q))
	matrix DEN[`i',1] = row
	local ++i
}

matrix rownames DEN = `runs'
matrix colnames DEN = T_conventional p_conventional T_robust p_robust
matrix list DEN


* Export the density tests.

file open `tex' using "${TABLES}/validity/rosla_density_tests.tex", write replace text
file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering" _n "`bs'small" _n
file write `tex' "`bs'caption{Continuity of birth-cohort density at the 1972 ROSLA cutoff}" _n
file write `tex' "`bs'label{tab:rosla-density}" _n "`bs'begin{tabular}{lrrrr}" _n
file write `tex' "`bs'hline`bs'hline" _n
file write `tex' "Running variable & Conventional `bs'(T`bs') & Conventional `bs'(p`bs') & Robust `bs'(T`bs') & Robust `bs'(p`bs') `bs'`bs'" _n
file write `tex' "`bs'midrule" _n

forvalues i = 1/3 {

	local name "Month of birth"
	if `i' == 2 local name "Quarter of birth"
	if `i' == 3 local name "School year"

	file write `tex' "`name' & " %9.3f (DEN[`i',1]) " & " %9.3f (DEN[`i',2]) ///
		" & " %9.3f (DEN[`i',3]) " & " %9.3f (DEN[`i',4]) " `bs'`bs'" _n
}

file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}" _n
file write `tex' "`bs'par`bs'vspace{.5em}" _n "`bs'begin{minipage}{0.75`bs'textwidth}`bs'footnotesize" _n
file write `tex' "`bs'textit{Notes:} Cattaneo--Jansson--Ma local-polynomial density manipulation tests. Triangular kernel, mass-point adjustment and jackknife VCE; data-driven bandwidths. Discrete/coarsened running variables limit the interpretation of these diagnostics. The additional zero-width binomial tests printed by Stata are not reported because they cannot compare observations on both sides of the cutoff." _n
file write `tex' "`bs'end{minipage}" _n "`bs'end{table}" _n
file close `tex'
