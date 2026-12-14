/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 7: Statistical power and minimum detectable effects.

	Run after 05_ROSLA1972.do and 09_reform1947.do.
	For the 1972 and published-study tables only: do 07_power.do rosla
*/

version 16.0
clear all
set more off

args scope
if !inlist("`scope'", "", "rosla") {
	display as error "Use do 07_power.do or do 07_power.do rosla"
	exit 198
}

global DATA   "`c(pwd)'/data"
global TABLES "`c(pwd)'/tables"


**# 1. Power of a two-sided test under the normal approximation.
*===============================================================================

* Treat the estimated robust standard error as fixed across hypothetical effects.
* Solve the exact two-sided normal power equation by bisection.

scalar alpha = 0.05
scalar target_power = 0.80
scalar zcrit = invnormal(1-alpha/2)

scalar lo = 0
scalar hi = 10

forvalues i = 1/60 {
	scalar mid = (lo + hi)/2
	scalar prob = normal(-zcrit-mid) + normal(mid-zcrit)

	if prob < target_power {
		scalar lo = mid
	}
	else {
		scalar hi = mid
	}
}

scalar lambda = (lo + hi)/2
scalar power_check = normal(-zcrit-lambda) + normal(lambda-zcrit)
assert abs(power_check-target_power) < 1e-12

display "Noncentrality parameter for 80% power: " %12.8f lambda



**# 2. Function to write the MDE table for each running variable.
*===============================================================================

* The input dataset contains full-precision fuzzy RBC standard errors.
* Only outcomes explicitly listed in the analysis below enter the table.

capture program drop power_table
program define power_table
	syntax anything(name=namelist), RUNNING(string) FILE(string) TITLE(string) LABEL(string)

	preserve
	keep if running == "`running'" & estimand == "fuzzy"
	isid outcome

	local bs = char(92)
	tempname tex M
	local n : word count `namelist'
	matrix `M' = J(`n',4,.)
	matrix rownames `M' = `namelist'
	matrix colnames `M' = se mde_pp power05 power10


	* Calculate power using unrounded standard errors.

	local i = 1
	foreach y of local namelist {
		quietly summarize se if outcome == "`y'", meanonly
		if r(N) != 1 | missing(r(mean)) | r(mean) <= 0 {
			display as error "Missing or invalid SE: `running', `y'"
			exit 459
		}
		local s = r(mean)
		matrix `M'[`i',1] = `s'
		matrix `M'[`i',2] = 100*lambda*`s'
		matrix `M'[`i',3] = normal(-zcrit-.05/`s') + normal(.05/`s'-zcrit)
		matrix `M'[`i',4] = normal(-zcrit-.10/`s') + normal(.10/`s'-zcrit)
		local ++i
	}

	matrix list `M'


	* The labels and order reproduce the manuscript tables.

	local mostlyLabour             "Predominantly Labour identification"
	local mostlyConservative       "Predominantly Conservative identification"
	local mostlyLeft               "Predominantly left-wing identification"
	local mostlyRight              "Predominantly right-wing identification"
	local mostlyCentrist           "Predominantly centrist identification"
	local voted_mostlyLabour       "Predominantly voted Labour"
	local voted_mostlyConservative "Predominantly voted Conservative"
	local voted_mostlyLeft         "Predominantly voted left-wing"
	local voted_mostlyRight        "Predominantly voted right-wing"
	local voted_mostlyCentrist     "Predominantly voted centrist"
	local noInterestedPolitics    "No interest in politics"
	local noQual                   "No formal qualifications"
	local hiqual_gcseplus           "GCSE-equivalent qualification or higher"
	local hiqual_alevelplus         "A-level-equivalent qualification or higher"
	local schoolCert47             "1947 school certificate"
	local anyHistoricSchoolCert    "Any historical school certificate"


	* Write the LaTeX table directly from the matrix.

	file open `tex' using "`file'", write replace text
	file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering" _n "`bs'small" _n
	file write `tex' "`bs'caption{`title'}" _n "`bs'label{`label'}" _n
	file write `tex' "`bs'begin{adjustbox}{max width=`bs'textwidth}`bs'begin{tabular}{lrrrr}" _n
	file write `tex' "`bs'hline`bs'hline" _n
	file write `tex' "Outcome & RBC SE & MDE (pp) & Power at 5 pp & Power at 10 pp `bs'`bs'" _n
	file write `tex' "`bs'midrule" _n

	local i = 1
	foreach y of local namelist {
		file write `tex' "``y'' & " %5.3f (`M'[`i',1]) ///
			" & " %6.3f (`M'[`i',2]) " & " %5.3f (`M'[`i',3]) ///
			" & " %5.3f (`M'[`i',4]) " `bs'`bs'" _n
		local ++i
	}

	file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}`bs'end{adjustbox}" _n
	file write `tex' "`bs'par`bs'smallskip`bs'begin{minipage}{0.75`bs'textwidth}" _n
	file write `tex' "`bs'footnotesize`bs'normalfont`bs'noindent`bs'leftskip=0pt`bs'rightskip=0pt`bs'parfillskip=0pt plus 1fil" _n
	file write `tex' "`bs'textit{Notes:} MDE at 80`bs'% power and 5`bs'% two-sided significance, conditional on the observed RBC standard error. Power uses a normal approximation; it is not a prospective design-based calculation." _n
	file write `tex' "`bs'par`bs'end{minipage}" _n "`bs'end{table}" _n
	file close `tex'

	restore
end



**# 3. Minimum detectable effects: the 1972 reform.
*===============================================================================

use "${DATA}/estimates_1972.dta", clear
isid running outcome estimand

capture mkdir "${TABLES}"
capture mkdir "${TABLES}/power"

local politics  mostlyLabour        mostlyConservative ///
                mostlyLeft          mostlyRight        mostlyCentrist ///
                voted_mostlyLabour  voted_mostlyConservative ///
                voted_mostlyLeft    voted_mostlyRight  voted_mostlyCentrist ///
                noInterestedPolitics

local education noQual hiqual_gcseplus hiqual_alevelplus


* Month of birth.

power_table `politics' `education', running(month_run_rosla) ///
	file("${TABLES}/power/mde_month_run_rosla.tex") ///
	title("1972 minimum detectable effects: Month of birth") ///
	label("tab:mde-1972-month-run-rosla")


* Academic year.

power_table `politics' `education', running(school_year_run_rosla) ///
	file("${TABLES}/power/mde_school_year_run_rosla.tex") ///
	title("1972 minimum detectable effects: School year") ///
	label("tab:mde-1972-school-year-run-rosla")



**# 4. Minimum detectable effects: the 1947 reform.
*===============================================================================

* This dataset will be produced by 09_reform1947.do, with the same columns
* as estimates_1972.dta. Do not substitute rounded manuscript estimates.

if "`scope'" != "rosla" {
	use "${DATA}/estimates_1947.dta", clear
	isid running outcome estimand

	capture mkdir "${TABLES}/1947"
	capture mkdir "${TABLES}/1947/power"

	local politics  mostlyLeft mostlyRight mostlyCentrist noInterestedPolitics
	local education noQual hiqual_gcseplus hiqual_alevelplus ///
	                schoolCert47 anyHistoricSchoolCert

	power_table `politics' `education', running(month_run_reform47) ///
		file("${TABLES}/1947/power/mde_month_run_reform47.tex") ///
		title("1947 minimum detectable effects: Month of birth") ///
		label("tab:mde-1947-month-run-reform47")
}



**# 5. Statistical power in previous studies.
*===============================================================================

* Published IV standard errors, expressed in percentage points.
* Marshall (2016), Table 1, column 4.
* Cavaille--Marshall (2019), Table 3, Panel H, columns 2, 6 and 7.
* These are published inputs, not estimates produced by the present study.

matrix P = (5.6 \ 3.8 \ 5.8 \ 3.1)
matrix P = P, J(4,4,.)
matrix colnames P = se power02 power05 power10 mde80

local bs = char(92)
local names1 "Marshall (2016): Conservative voting"
local names2 "Cavaill`bs''e--Marshall (2019): anti-immigration (none)"
local names3 "Cavaill`bs''e--Marshall (2019): immigration reduces livability"
local names4 "Cavaill`bs''e--Marshall (2019): closeness to far right"


* The same exact two-sided calculation, now using percentage-point units.

forvalues i = 1/4 {
	local s = P[`i',1]
	local j = 2
	foreach delta in 2 5 10 {
		matrix P[`i',`j'] = 100*(normal(-zcrit-`delta'/`s') + normal(`delta'/`s'-zcrit))
		local ++j
	}
	matrix P[`i',5] = lambda*`s'
}

matrix list P


* Export the comparison table currently written inline in Section 6.

local bs = char(92)
local dollar = char(36)
tempname tex
file open `tex' using "${TABLES}/power/published_power.tex", write replace text
file write `tex' "`bs'begin{table}[htbp]`bs'centering`bs'small" _n
file write `tex' "`bs'caption{Approximate detection probabilities implied by published IV standard errors}`bs'label{tab:marshall_power}" _n
file write `tex' "`bs'begin{tabular}{p{5.2cm}rrrrr}" _n "`bs'hline" _n
file write `tex' " & IV SE & " (char(36)) "`bs'delta=2" (char(36)) " pp & " (char(36)) "`bs'delta=5" (char(36)) " pp & " (char(36)) "`bs'delta=10" (char(36)) " pp & MDE" (char(36)) "_{80}" (char(36)) " `bs'`bs'" _n
file write `tex' "`bs'hline" _n

forvalues i = 1/4 {
	file write `tex' "`names`i'' & " %3.1f (P[`i',1]) ///
		" & " %4.1f (P[`i',2]) "`bs'% & " %4.1f (P[`i',3]) ///
		"`bs'% & " %4.1f (P[`i',4]) "`bs'% & " %4.1f (P[`i',5]) " pp `bs'`bs'" _n
}

file write `tex' "`bs'hline" _n "`bs'end{tabular}" _n
file write `tex' "`bs'begin{minipage}{`bs'linewidth}`bs'vspace{2mm}`bs'footnotesize`bs'emph{Notes:} Standard errors in percentage points. Source: `bs'cite{Marshall2016}, Table 1, column 4; `bs'cite{CavailleMarshall2019}, Table 3, Panel H, columns 2, 6 and 7. The latter panel reports an IV sample size of 14,910 for far-right closeness; its online Appendix Table A17 reports 15,917 for the corresponding first stage.`bs'end{minipage}" _n
file write `tex' "`bs'end{table}" _n
file close `tex'
