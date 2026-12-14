/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 8: The exclusion restriction

	Run after Parts 3 and 5, from the replication folder.
*/

version 16.0
clear all
set more off

global DATA   "`c(pwd)'/data"
global TABLES "`c(pwd)'/tables"

capture mkdir "${TABLES}"
capture mkdir "${TABLES}/placebos"
capture mkdir "${TABLES}/sensitivity"



**# 1. Table-writing functions.
*===============================================================================

* The placebo matrix contains estimates, standard errors and p-values
* for four specifications. The first three outcomes are continuous scores.
* All subsequent outcomes are binary and are displayed in percentage points.

capture program drop placebo_table
program define placebo_table
	syntax name, FILE(string) TITLE(string) LABEL(string) [ADJUSTED]

	local bs = char(92)
	local dollar = char(36)
	tempname tex
	file open `tex' using "`file'", write replace text
	file write `tex' "`bs'begin{table}[!htbp]" _n "`bs'centering" _n "`bs'scriptsize" _n
	file write `tex' "`bs'setlength{`bs'tabcolsep}{4pt}" _n
	file write `tex' "`bs'renewcommand{`bs'arraystretch}{1.18}" _n
	file write `tex' "`bs'caption{`title'}" _n "`bs'label{`label'}" _n
	file write `tex' "`bs'begin{tabular}{@{}lcccc@{}}" _n "`bs'hline`bs'hline" _n
	file write `tex' "Outcome & " (char(36)) "`bs'pm 2" (char(36)) " months & " (char(36)) "`bs'pm 4" (char(36)) " months & " (char(36)) "`bs'pm 8" (char(36)) " months & Sep -- Aug `bs'`bs'" _n
	file write `tex' "`bs'midrule" _n

	local outcomes : rownames `namelist'
	local i = 1
	foreach y of local outcomes {

		local heading ""
		if `i' == 1  local heading "Cognitive performance (SD)"
		if `i' == 4  local heading "Educational attainment"
		if `i' == 7  local heading "Political identification and voting"
		if `i' == 14 local heading "Supplementary labour-market outcome"
		if "`heading'" != "" {
			file write `tex' "`bs'multicolumn{5}{@{}l}{`bs'emph{`heading'}} `bs'`bs'" _n
		}

		local scale = cond(`i' <= 3,1,100)
		local name : variable label `y'
		file write `tex' "`name'"

		forvalues j = 1/4 {

			local k = 3*`j'-2
			local b = `scale'*`namelist'[`i',`k']
			local p = `namelist'[`i',`k'+2]
			local stars ""
			if `p' < .10 local stars "^{*}"
			if `p' < .05 local stars "^{**}"
			if `p' < .01 local stars "^{***}"
			local sign = cond(`b'>=0,"+","-")
			file write `tex' " & " (char(36)) "`sign'" %6.3f (abs(`b')) "`stars'" (char(36)) ""
		}
		file write `tex' " `bs'`bs'" _n

		forvalues j = 1/4 {
			local k = 3*`j'-1
			file write `tex' " & (" %6.3f (`scale'*`namelist'[`i',`k']) ")"
		}
		file write `tex' " `bs'`bs'" _n "`bs'addlinespace[0.5em]" _n
		local ++i
	}

	file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}" _n "`bs'vspace{2mm}" _n
	file write `tex' "`bs'begin{minipage}{0.75`bs'textwidth}`bs'scriptsize" _n
	file write `tex' "`bs'emph{Notes:} Birth cohorts 1949--1956. Cognitive outcomes in standard-deviation units; other outcomes in percentage points. Standard errors in parentheses, clustered by birth year and month." _n
	file write `tex' "The first three columns use July--October, May--December and January--December, respectively, with separate slopes and birth-year fixed effects. The final column compares September with August using month indicators and birth-year fixed effects." _n
	if "`adjusted'" != "" file write `tex' "Adjusted regressions control for sex and ethnicity; sample sizes can differ from unadjusted regressions." _n
	file write `tex' "" (char(36)) "^{***}p<0.01" (char(36)) ", " (char(36)) "^{**}p<0.05" (char(36)) ", " (char(36)) "^{*}p<0.10" (char(36)) ". The small number of distinct support points warrants caution. These associations do not validate exclusion." _n
	file write `tex' "`bs'end{minipage}" _n "`bs'end{table}" _n
	file close `tex'
end



* The sensitivity matrix contains seven adjusted estimates and the
* sign-change point in percentage points. Formatting makes no estimation choices.

capture program drop sensitivity_table
program define sensitivity_table
	syntax name, FILE(string) TITLE(string) LABEL(string)

	local bs = char(92)
	local dollar = char(36)
	tempname tex
	file open `tex' using "`file'", write replace text
	file write `tex' "`bs'begin{table}[p]" _n "`bs'centering" _n "`bs'begingroup" _n "`bs'scriptsize" _n
	file write `tex' "`bs'setlength{`bs'tabcolsep}{3.2pt}" _n "`bs'renewcommand{`bs'arraystretch}{1.14}" _n
	file write `tex' "`bs'caption{`title'}" _n "`bs'label{`label'}" _n
	file write `tex' "`bs'begin{tabular}{@{}p{0.32`bs'linewidth}rrrrrrrr@{}}" _n "`bs'hline`bs'hline" _n
	file write `tex' "Outcome & -3 pp & -2 pp & -1 pp & 0 pp & +1 pp & +2 pp & +3 pp & " (char(36)) "`bs'delta^*" (char(36)) " (pp) `bs'`bs'" _n
	file write `tex' "`bs'midrule" _n

	local outcomes : rownames `namelist'
	local i = 1
	foreach y of local outcomes {

		local name : variable label `y'
		file write `tex' "`name'"

		forvalues j = 1/8 {
			local b = `namelist'[`i',`j']
			local sign = cond(`b'>=0,"+","-")
			if `j' < 8 file write `tex' " & `sign'" %7.3f (abs(`b'))
			else       file write `tex' " & `sign'" %7.2f (abs(`b'))
		}
		file write `tex' " `bs'`bs'" _n
		local ++i
	}

	file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}" _n
	file write `tex' "`bs'par`bs'vspace{0.5em}" _n "`bs'begin{minipage}{0.75`bs'textwidth}" _n "`bs'footnotesize`bs'raggedright" _n
	file write `tex' "`bs'textit{Notes:} Robust bias-corrected fuzzy RD estimates for " (char(36)) "Y-`bs'delta Z" (char(36)) ", holding the outcome-specific estimation and bias-correction bandwidths fixed at their baseline values. Columns give direct effects in percentage points. The zero column reproduces the main estimates. The sign-change point " (char(36)) "`bs'delta^*" (char(36)) " (pp) is calculated from the linear relationship between the refitted estimates and the hypothesised direct effect; values outside the scenario range are extrapolations. These are point estimates, not confidence bounds or significance thresholds." _n
	file write `tex' "`bs'end{minipage}" _n "`bs'endgroup" _n "`bs'end{table}" _n
	file close `tex'
end



**# 2. Relative age: September boundaries before ROSLA.
*===============================================================================

use "${DATA}/analysis_1957.dta", clear

* All selected cohorts precede the reform. Retain continuous cognitive scores,
* rather than the indicators for above-average performance.

foreach y in cg_num cg_vrb cg_mem {
	capture confirm numeric variable `y'
	if _rc {
		display as error "Continuous cognition absent. Run the revised 03_construct_variables.do first."
		exit 111
	}
}

keep if inrange(doby_clean,1949,1956) & inrange(dobm_clean,1,12)
isid pidp

foreach y in cg_num cg_vrb cg_mem {
	quietly count if !missing(`y')
	assert r(N) > 0
}



* September is zero; August is -1. Pool boundaries across birth years.
* Cluster standard errors by birth-year and birth-month cell.

gen byte r_sept = dobm_clean - 9
gen byte sep_or_later = dobm_clean >= 9
gen long month_year_cell = 12*doby_clean + dobm_clean

local outcomes cg_num cg_vrb cg_mem ///
               noQual hiqual_gcseplus hiqual_alevelplus ///
               mostlyLabour mostlyConservative mostlyLeft mostlyRight ///
               voted_mostlyLabour voted_mostlyConservative ///
               noInterestedPolitics everunemployed

label variable cg_num                       "Numerical ability (SD)"
label variable cg_vrb                       "Verbal ability (SD)"
label variable cg_mem                       "Memory (SD)"
label variable noQual                       "No qualifications"
label variable hiqual_gcseplus              "GCSE-equivalent or higher"
label variable hiqual_alevelplus            "A-level-equivalent or higher"
label variable mostlyLabour                 "Mostly Labour ID"
label variable mostlyConservative           "Mostly Conservative ID"
label variable mostlyLeft                   "Mostly left-wing ID"
label variable mostlyRight                  "Mostly right-wing ID"
label variable voted_mostlyLabour           "Mostly voted Labour"
label variable voted_mostlyConservative     "Mostly voted Conservative"
label variable noInterestedPolitics         "No interest in politics"
label variable everunemployed               "Ever unemployed"



* Unadjusted and adjusted specifications. The adjusted model controls
* for sex and ethnicity, exactly as in the previous implementation.

foreach adjustment in none adjusted {

	local controls ""
	local option ""
	local title "unadjusted estimates"
	if "`adjustment'" == "adjusted" {
		local controls "female white"
		local option "adjusted"
		local title "demographically adjusted estimates"
	}

	local n : word count `outcomes'
	matrix M = J(`n',12,.)
	local i = 1

	foreach y of local outcomes {

		* Pooled local-linear regressions: July--October,
		* May--December and January--December.

		local j = 1
		foreach w in 2 4 8 {

			local lo = -`w'
			local hi = 3
			if `w' == 2 local hi = 1

			quietly regress `y' i.sep_or_later c.r_sept ///
				i.sep_or_later#c.r_sept i.doby_clean `controls' ///
				if inrange(r_sept,`lo',`hi'), vce(cluster month_year_cell)

			quietly lincom 1.sep_or_later
			matrix M[`i',`j']   = r(estimate)
			matrix M[`i',`j'+1] = r(se)
			matrix M[`i',`j'+2] = r(p)
			local j = `j' + 3
		}



		* Seasonal specification: September minus August.

		quietly regress `y' ib8.dobm_clean i.doby_clean `controls', ///
			vce(cluster month_year_cell)

		quietly lincom 9.dobm_clean
		matrix M[`i',10] = r(estimate)
		matrix M[`i',11] = r(se)
		matrix M[`i',12] = r(p)
		local ++i
	}

	matrix rownames M = `outcomes'
	matrix colnames M = b2 se2 p2 b4 se4 p4 b8 se8 p8 b_season se_season p_season
	matrix list M

	local suffix "`adjustment'"
	if "`adjustment'" == "none" local suffix "unadjusted"

	placebo_table M, file("${TABLES}/placebos/pre_rosla_placebo_pooled_`suffix'.tex") ///
		title("Pre-ROSLA September school-year placebo: `title'") ///
		label("tab:pre-rosla-placebo-`adjustment'") `option'
}



**# 3. Sensitivity to violations of the exclusion restriction.
*===============================================================================

use "${DATA}/analysis_1957.dta", clear
local definition : char _dta[attitude_definition]
assert "`definition'" == "majority_1_5_v2"

capture which rdrobust
if _rc exit 499

confirm file "${DATA}/estimates_1972.dta"



* Outcome groups match the six manuscript tables.

local political mostlyLabour mostlyConservative mostlyLeft mostlyRight mostlyCentrist ///
                voted_mostlyLabour voted_mostlyConservative voted_mostlyLeft voted_mostlyRight ///
                voted_mostlyCentrist noInterestedPolitics
local attitudes shareWealth oneLaw privateEnterprise stateOwned provideJobs strongUnions ///
                britishValues censorship protestAllowed tolerantLives deathPenalty stiffSentences ///
                onAverageLeft onAverageRight
local education noQual hiqual_gcseplus hiqual_alevelplus

label variable mostlyLabour                 "Mostly Labour"
label variable mostlyConservative           "Mostly Conservative"
label variable mostlyLeft                   "Mostly left-wing"
label variable mostlyRight                  "Mostly right-wing"
label variable mostlyCentrist               "Mostly centrist"
label variable voted_mostlyLabour           "Voted mostly Labour"
label variable voted_mostlyConservative     "Voted mostly Conservative"
label variable voted_mostlyLeft             "Voted mostly left-wing"
label variable voted_mostlyRight            "Voted mostly right-wing"
label variable voted_mostlyCentrist         "Voted mostly centrist"
label variable noInterestedPolitics         "No interest in politics"
label variable shareWealth                  "Government should redistribute wealth"
label variable oneLaw                       "One law for rich, another for poor"
label variable privateEnterprise            "Private enterprise is best way to solve economic problems"
label variable stateOwned                   "Support for state ownership"
label variable provideJobs                  "Government responsibility to provide jobs"
label variable strongUnions                 "Support for strong trade unions"
label variable britishValues                "Importance of British values"
label variable censorship                   "Support for censorship"
label variable protestAllowed               "Right to protest"
label variable tolerantLives                "Tolerance of different ways of life"
label variable deathPenalty                 "Support for the death penalty"
label variable stiffSentences               "Support for tougher sentences"
label variable onAverageLeft                "Average left-wing party identification"
label variable onAverageRight               "Average right-wing party identification"
label variable noQual                       "No educational qualifications"
label variable hiqual_gcseplus              "GCSE-equivalent qualification or higher"
label variable hiqual_alevelplus            "A-level-equivalent qualification or higher"



* For each outcome, retrieve the full-precision baseline estimates and
* bandwidths from Part 5. Keep the original sample and bandwidths fixed.
* The direct effect is measured in percentage points, while outcomes are
* expressed as proportions.

foreach x in month_run_rosla school_year_run_rosla {

	local suffix "month"
	local title "month of birth"
	if "`x'" == "school_year_run_rosla" {
		local suffix "school_year"
		local title "school year"
	}

	foreach group in political attitudes education {

		local outcomes ``group''
		local n : word count `outcomes'
		matrix S = J(`n',8,.)
		matrix CI = J(`n',4,.)
		local i = 1

		foreach y of local outcomes {

			* Read one baseline row; do not reselect the bandwidths.

			preserve
				use "${DATA}/estimates_1972.dta", clear
				keep if running == "`x'" & outcome == "`y'" & estimand == "fuzzy"
				assert _N == 1
				foreach v in estimate se p ci_low ci_high h_l h_r b_l b_r n_full n_left n_right {
					assert !missing(`v')
					local base_`v' = `v'[1]
				}
			restore



			* Refit Y - delta Z at the original bandwidths.

			tempvar adjusted
			gen double `adjusted' = `y'
			local j = 1

			forvalues d = -3/3 {

				quietly replace `adjusted' = `y' - (`d'/100)*(`x'>=0) ///
					if !missing(`y',`x')

				quietly rdrobust `adjusted' `x', c(0) p(1) q(2) ///
					kernel(triangular) h(`base_h_l' `base_h_r') ///
					b(`base_b_l' `base_b_r') fuzzy(left16)

				assert e(N)==`base_n_full' & e(N_h_l)==`base_n_left' & e(N_h_r)==`base_n_right'
				assert !missing(e(tau_bc),e(se_tau_rb),e(pv_rb),e(ci_l_rb),e(ci_r_rb))
				matrix S[`i',`j'] = e(tau_bc)

				* Retain endpoint confidence intervals for checking the discussion.

				if `d' == -3 {
					matrix CI[`i',1] = e(ci_l_rb)
					matrix CI[`i',2] = e(ci_r_rb)
				}
				if `d' == 3 {
					matrix CI[`i',3] = e(ci_l_rb)
					matrix CI[`i',4] = e(ci_r_rb)
				}

				if `d' == 0 {
					assert abs(e(tau_bc)-`base_estimate') < 1e-7
					assert abs(e(se_tau_rb)-`base_se') < 1e-4
					assert abs(e(pv_rb)-`base_p') < 1e-4
					assert abs(e(ci_l_rb)-`base_ci_low') < 1e-4
					assert abs(e(ci_r_rb)-`base_ci_high') < 1e-4
				}

				local ++j
			}
			drop `adjusted'



			* The relationship is linear in the hypothesised direct effect.
			* Its slope is measured per percentage point. Solve for zero.

			local slope = (S[`i',7]-S[`i',1])/6
			assert abs(`slope') > 1e-12
			forvalues j = 1/7 {
				assert abs(S[`i',`j']-S[`i',4]-(`j'-4)*`slope') < 1e-7
			}
			matrix S[`i',8] = -S[`i',4]/`slope'
			local ++i
		}

		matrix rownames S = `outcomes'
		matrix colnames S = minus3 minus2 minus1 zero plus1 plus2 plus3 tipping_pp
		matrix list S

		matrix rownames CI = `outcomes'
		matrix colnames CI = minus3_lo minus3_hi plus3_lo plus3_hi
		matrix list CI

		sensitivity_table S, file("${TABLES}/sensitivity/sensitivity_`group'_`suffix'.tex") ///
			title("Exclusion sensitivity: `group' (`title')") ///
			label("tab:sensitivity-`group'-`suffix'")
	}
}

display as result "Exclusion restriction analysis complete."
