/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 9: The 1947 increase in the school-leaving age

	Run from the replication folder after Parts 2 and 3.
*/

version 16.0
clear all
set more off

global DATA   "`c(pwd)'/data"
global TABLES "`c(pwd)'/tables"

capture mkdir "${TABLES}"
capture mkdir "${TABLES}/1947"
capture mkdir "${TABLES}/misalignment"
foreach folder in first_stage politics qualifications {
	capture mkdir "${TABLES}/1947/`folder'"
}

capture which rdrobust
if _rc {
	display as error "Install rdrobust before running this file."
	exit 499
}



**# 1. Functions.
*===============================================================================

* Robust bias-corrected local linear RD. Without TREAT(), estimate a sharp RD.
* The matrix includes bandwidths and sample sizes for subsequent analyses.

capture program drop do_rdd
program define do_rdd, rclass
	syntax varlist(numeric), RUNNING(varname) [TREAT(varname)]

	local n : word count `varlist'
	tempname M row
	matrix `M' = J(`n',12,.)

	local fopt ""
	if "`treat'" != "" local fopt "fuzzy(`treat')"

	local i = 1
	foreach y of local varlist {

		quietly rdrobust `y' `running', c(0) p(1) q(2) ///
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



**# 2. Main estimates: April 1933 threshold.
*===============================================================================

use "${DATA}/analysis_1933.dta", clear
isid pidp

local definition : char _dta[attitude_definition]
assert "`definition'" == "majority_1_5_v2"


* Outcomes reported in the appendix and used in the power calculations.

local politics        mostlyLeft       mostlyRight       mostlyCentrist ///
                      noInterestedPolitics onAverageLeft onAverageRight

local qualifications  noQual            hiqual_gcseplus   hiqual_alevelplus ///
                      schoolCert47      anyHistoricSchoolCert

label variable left15                    "Stayed until age 15"
label variable mostlyLeft                "Mostly left-wing"
label variable mostlyRight               "Mostly right-wing"
label variable mostlyCentrist            "Mostly centrist"
label variable noInterestedPolitics      "No interest in politics"
label variable onAverageLeft             "Average left-wing identification"
label variable onAverageRight            "Average right-wing identification"
label variable noQual                     "No qualifications"
label variable hiqual_gcseplus            "GCSE-equivalent or higher"
label variable hiqual_alevelplus          "A-level-equivalent or higher"
label variable schoolCert47               "1947 school certificate"
label variable anyHistoricSchoolCert      "Any historical school certificate"



* First stage and fuzzy RD: use the original unrestricted analytical data.
* Missing running variables, outcomes and treatment are handled by rdrobust.

local x month_run_reform47

do_rdd left15, running(`x')
matrix FS = r(results)
matrix list FS


do_rdd `politics', running(`x') treat(left15)
matrix POL = r(results)
matrix list POL


do_rdd `qualifications', running(`x') treat(left15)
matrix QUAL = r(results)
matrix list QUAL



* Export the three manuscript tables and save full-precision estimates.

tempfile results
tempname estimates
postfile `estimates' str32 running str32 outcome str8 estimand ///
    double estimate se p ci_low ci_high n_full h_l h_r b_l b_r n_left n_right ///
    using `results', replace

local groups   first_stage politics qualifications
local matrices FS          POL      QUAL

forvalues j = 1/3 {

	local group : word `j' of `groups'
	local M     : word `j' of `matrices'
	local caption : subinstr local group "_" " ", all
	local label   : subinstr local group "_" "-", all

	rd_table `M', file("${TABLES}/1947/`group'/`x'.tex") ///
		title("1947 `caption': Month of birth (01 main RBC)") ///
		label("tab:01-main-rbc-1947-`label'-month-run-reform47")


	* Save estimates for Part 7, not rounded table entries.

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

postclose `estimates'

preserve
	use `results', clear
	isid running outcome estimand
	assert _N == 12
	save "${DATA}/estimates_1947.dta", replace
restore



**# 3. Misalignment: data-driven bandwidths.
*===============================================================================

* Restrict all three codings to respondents with recorded month of birth.
* Calendar 1933 includes births on both sides of the legal threshold.

keep if !missing(month_run_reform47,annual_run_reform47,doby_clean,dobm_clean)
assert month_run_reform47 == 12*(doby_clean-1933) + dobm_clean-4
assert annual_run_reform47 == floor(month_run_reform47/12)
assert yob_run_reform47 == doby_clean-1933

local runs month_run_reform47 annual_run_reform47 yob_run_reform47

local comparison left15 mostlyConservative mostlyRight ///
                 voted_mostlyConservative voted_mostlyRight ///
                 mostlyLeft noInterestedPolitics

label variable left15                    "Remaining in school until age 15"
label variable mostlyConservative        "Predominantly Conservative ID"
label variable mostlyRight               "Predominantly right-wing ID"
label variable voted_mostlyConservative  "Predominantly Conservative vote"
label variable voted_mostlyRight         "Predominantly right-wing vote"
label variable mostlyLeft                "Predominantly left-wing ID"



* Each column contains a separate fit with its own MSE-optimal bandwidth.
* Store coefficient, robust SE, robust p-value and effective sample size.

matrix A = J(7,12,.)
local i = 1

foreach y of local comparison {

	local fopt "fuzzy(left15)"
	if "`y'" == "left15" local fopt ""
	local j = 1

	foreach x of local runs {

		quietly rdrobust `y' `x', c(0) p(1) q(2) ///
			kernel(triangular) bwselect(msetwo) `fopt'

		assert !missing(e(tau_bc),e(se_tau_rb),e(pv_rb))
		matrix A[`i',`j'] = (e(tau_bc),e(se_tau_rb),e(pv_rb),e(N_h_l)+e(N_h_r))
		local j = `j' + 4
	}
	local ++i
}

matrix rownames A = `comparison'
matrix list A



**# 4. Misalignment: common sample and fixed bandwidth.
*===============================================================================

* Impose the intersection of the three support windows before estimation.
* Add one running-variable unit to h=b to include the outer points.
* Reload the unrestricted sample for each bandwidth; never trim the
* seven-year sample from the five-year sample.

tempfile base1947
save `base1947', replace

foreach H in 5 7 {

	use `base1947', clear

	keep if abs(month_run_reform47)<=12*`H' ///
	      & abs(annual_run_reform47)<=`H'   ///
	      & abs(yob_run_reform47)<=`H'

	matrix B`H' = J(7,12,.)
	local i = 1

	foreach y of local comparison {

		preserve
			keep if !missing(`y',left15)
			local expected = _N
			assert `expected' >= 100

			local fopt "fuzzy(left15)"
			if "`y'" == "left15" local fopt ""
			local j = 1

			foreach x of local runs {

				local bw = `H'+1
				if "`x'" == "month_run_reform47" local bw = 12*`H'+1

				quietly rdrobust `y' `x', c(0) p(1) q(2) ///
					kernel(triangular) h(`bw') b(`bw') `fopt'

				assert !missing(e(tau_bc),e(se_tau_rb),e(pv_rb))
				assert e(N_h_l)+e(N_h_r) == `expected'
				matrix B`H'[`i',`j'] = (e(tau_bc),e(se_tau_rb),e(pv_rb),`expected')
				local j = `j' + 4
			}
		restore
		local ++i
	}

	matrix rownames B`H' = `comparison'
	matrix list B`H'
}



**# 5. Export the three comparison tables.
*===============================================================================

* The matrices contain all the information required for formatting.
* The calendar-year results are diagnostic, not causal estimates.

local bs = char(92)
tempname tex

foreach M in A B5 B7 {

	local filename "table_1947_yob_comparison"
	local title "1947 compulsory-schooling reform: correctly aligned versus calendar-year running variables"
	local label "tab:1947-year-of-birth-extension"

	if "`M'" != "A" {
		local H = real(substr("`M'",2,.))
		local hm = 12*`H'+1
		local ha = `H'+1
		local filename "table_1947_common_sample_h`H'"
		local title "1947 reform: common estimation samples and fixed `H'-year nominal bandwidth"
		local label "tab:1947-common-sample-h`H'"
	}

	file open `tex' using "${TABLES}/misalignment/`filename'.tex", write replace text
	file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering" _n "`bs'footnotesize" _n
	file write `tex' "`bs'setlength{`bs'tabcolsep}{3.5pt}" _n
	file write `tex' "`bs'caption{`title'}" _n "`bs'label{`label'}" _n
	file write `tex' "`bs'begin{tabular}{p{4.3cm}ccc}" _n "`bs'toprule" _n
	file write `tex' "Outcome & Birth month & April--March & Calendar 1933 `bs'`bs'" _n "`bs'midrule" _n

	local i = 1

	foreach y of local comparison {

		local name : variable label `y'
		file write `tex' "`name'"

		forvalues j = 1(4)9 {

			local stars ""
			if `M'[`i',`j'+2]<0.10 local stars "*"
			if `M'[`i',`j'+2]<0.05 local stars "**"
			if `M'[`i',`j'+2]<0.01 local stars "***"

			local sign ""
			if `M'[`i',`j']>=0 local sign "+"

			file write `tex' " & `bs'shortstack{`bs'(`sign'" %5.3f (`M'[`i',`j'])
			if "`stars'" != "" file write `tex' "^{`stars'}"
			file write `tex' "`bs') `bs'`bs' `bs'((" %5.3f (`M'[`i',`j'+1]) ")`bs')"

			if "`M'" == "A" {
				file write `tex' " `bs'`bs' `bs'scriptsize `bs'(N_h=" %12.0fc (`M'[`i',`j'+3]) "`bs')"
			}
			file write `tex' "}"
		}

		file write `tex' " `bs'`bs'" _n

		if "`M'" != "A" {
			file write `tex' "`bs'multicolumn{4}{r}{`bs'scriptsize Common outcome sample: `bs'(N=" %12.0fc (`M'[`i',4]) "`bs')} `bs'`bs'" _n
		}

		file write `tex' "`bs'addlinespace[2pt]" _n
		if `i'<7 file write `tex' "`bs'midrule" _n
		local ++i
	}

	file write `tex' "`bs'bottomrule" _n "`bs'end{tabular}" _n
	file write `tex' "`bs'par`bs'smallskip`bs'begin{minipage}{`bs'linewidth}`bs'scriptsize" _n
	file write `tex' "`bs'emph{Notes:} First row: sharp RD; remaining rows: fuzzy RD with remaining in school until 15 as treatment. Bias-corrected coefficients and robust standard errors in parentheses; *, ** and *** indicate unadjusted robust significance at 10, 5 and 1 percent. Local linear p=1, q=2, triangular kernel. "

	if "`M'" == "A" {
		file write `tex' "Separate MSE-optimal bandwidths (msetwo); all models require valid birth month. Effective sample sizes and bandwidths can differ across columns. "
	}
	else {
		file write `tex' "Fixed h=b=`hm' months or `ha' annual units. Each outcome uses the same individuals across columns, with nonmissing outcome and treatment, in the intersection of the three `H'-year windows. Kernel weights differ across codings. "
	}

	file write `tex' "Calendar-year estimates are diagnostic, not causal, because January 1933 is not the April 1933 eligibility threshold." _n
	file write `tex' "`bs'end{minipage}" _n "`bs'end{table}" _n
	file close `tex'
}
