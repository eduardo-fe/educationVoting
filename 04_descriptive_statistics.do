/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 4: Descriptive statistics and figures

	Run from the replication folder after Parts 2 and 3.
	All generated results must be reviewed before public release.
*/

version 16.0
clear all
set more off

global DATA    "`c(pwd)'/data"
global TABLES  "`c(pwd)'/tables"
global FIGURES "`c(pwd)'/figures"

capture mkdir "${TABLES}"
capture mkdir "${TABLES}/descriptives"
capture mkdir "${TABLES}/party_transitions"
capture mkdir "${FIGURES}"



**# 1. Descriptive statistics.
*===============================================================================
* A table-writing program: means, standard deviations and valid sample sizes.
* Each column uses the sample specified below; missing outcomes are excluded
* separately for each row. The four descriptive sample definitions are explicit.

capture program drop descriptive_table
program define descriptive_table
	syntax varlist, FILE(string) TITLE(string) LABEL(string)

	local bs = char(92)
	file open tex using "`file'", write replace text
	file write tex "`bs'begin{table}[htbp]" _n
	file write tex "`bs'centering" _n
	file write tex "`bs'small" _n
	file write tex "`bs'caption{`title'}" _n
	file write tex "`bs'label{`label'}" _n
	file write tex "`bs'setlength{`bs'tabcolsep}{3pt}" _n
	file write tex "`bs'begin{tabular}{@{}p{0.32`bs'textwidth}*{4}{>{`bs'centering`bs'arraybackslash}p{0.145`bs'textwidth}}@{}}" _n
	file write tex "`bs'hline`bs'hline" _n
	file write tex "Characteristic & Full sample & Adjacent cohorts & Pre-ROSLA & Post-ROSLA `bs'`bs'" _n
	file write tex "`bs'midrule" _n


	* Construct one row of means, one row of SDs and one row of counts.

	foreach y of local varlist {

		local name : variable label `y'
		local means "`name'"
		local sds   ""
		local ns    ""

		forvalues j = 1/4 {

			local sample ""
			if `j' == 2 local sample "if inrange(school_year_run_rosla,-1,0)"
			if `j' == 3 local sample "if school_year_run_rosla == -1"
			if `j' == 4 local sample "if school_year_run_rosla == 0"

			quietly summarize `y' `sample'

			local m = cond(missing(r(mean)),"--",strtrim(string(r(mean),"%12.3f")))
			local s = cond(missing(r(sd)),"--",strtrim(string(r(sd),"%12.3f")))
			local n = strtrim(string(r(N),"%12.0f"))

			local means "`means' & `m'"
			local sds   "`sds' & (`s')"
			local ns    "`ns' & {`bs'scriptsize `bs'(n=`n'`bs')}"
		}

		file write tex "`means' `bs'`bs'" _n
		file write tex "`sds' `bs'`bs'" _n
		file write tex "`ns' `bs'`bs'" _n
		file write tex "`bs'addlinespace[0.5em]" _n
	}

	file write tex "`bs'hline`bs'hline" _n
	file write tex "`bs'end{tabular}" _n
	file write tex "`bs'par`bs'smallskip`bs'begin{minipage}{0.75`bs'textwidth}" _n
	file write tex "`bs'footnotesize`bs'normalfont`bs'noindent`bs'rightskip=0pt`bs'parfillskip=0pt plus 1fil" _n
	file write tex "`bs'textit{Notes:} Entries are unadjusted sample means, with standard deviations in parentheses and nonmissing sample sizes beneath (in smaller type). Adjacent cohorts combine the last unaffected and first affected September--August school-year cohorts. Each outcome uses available observations, so sample sizes vary." _n
	file write tex "`bs'par`bs'end{minipage}" _n
	file write tex "`bs'end{table}" _n
	file close tex
end



use "${DATA}/analysis_1957.dta", clear
isid pidp

count
tab school_year_run_rosla if inrange(school_year_run_rosla,-1,0)

* Variables displayed in the two manuscript tables.
* The birthplace row is not included in the current Overleaf table.

local characteristics  female doby_fix white mumworked14 dadworked14 ///
                       mumdead14 daddead14 mumaway14 dadaway14 everunemployed

local outcomes         dropAt14 dropAt15 dropAt16 noQual hiqual_gcseplus ///
                       hiqual_alevelplus first_election ///
                       mostlyLabour mostlyConservative mostlyLeft mostlyRight mostlyCentrist ///
                       voted_mostlyLabour voted_mostlyConservative voted_mostlyLeft ///
                       voted_mostlyRight voted_mostlyCentrist noInterestedPolitics


* Preserve the negative-value cleaning used in the archived descriptive analysis.

foreach y of varlist `characteristics' `outcomes' {
	replace `y' = . if `y' < 0
}


* Labels used in the manuscript.

label var female                      "Female"
label var doby_fix                    "Year of birth"
label var white                       "White"
label var mumworked14                 "Mother employed when respondent was 14"
label var dadworked14                 "Father employed when respondent was 14"
label var mumdead14                   "Mother deceased by age 14"
label var daddead14                   "Father deceased by age 14"
label var mumaway14                   "Mother absent at age 14"
label var dadaway14                   "Father absent at age 14"
label var everunemployed              "Ever unemployed"
label var dropAt14                    "Left school at 14"
label var dropAt15                    "Left school at 15"
label var dropAt16                    "Left school at 16"
label var noQual                      "No qualifications"
label var hiqual_gcseplus             "GCSE-equivalent or higher"
label var hiqual_alevelplus           "A-level-equivalent or higher"
label var first_election              "First election"
label var mostlyLabour                "Predominantly Labour"
label var mostlyConservative          "Predominantly Conservative"
label var mostlyLeft                  "Predominantly left-wing"
label var mostlyRight                 "Predominantly right-wing"
label var mostlyCentrist              "Predominantly centrist"
label var voted_mostlyLabour          "Voted predominantly Labour"
label var voted_mostlyConservative    "Voted predominantly Conservative"
label var voted_mostlyLeft            "Voted predominantly left-wing"
label var voted_mostlyRight           "Voted predominantly right-wing"
label var voted_mostlyCentrist        "Voted predominantly centrist"
label var noInterestedPolitics        "Not interested in politics"



* Generate the two tables directly in Stata.

descriptive_table `characteristics', file("${TABLES}/descriptives/descriptives_characteristics.tex") ///
	title("Sample characteristics around the 1972 reform") label("tab:descriptives")

descriptive_table `outcomes', file("${TABLES}/descriptives/descriptives_outcomes.tex") ///
	title("Schooling and political outcomes around the 1972 reform") label("tab:descriptives-outcomes")



**# 2. Persistence and switching in political affiliation.
*===============================================================================
* 0 reproduces the original [_n-1] comparison: previous OBSERVED interview.
* 1 requires wave_t to differ by exactly one (strict adjacent survey waves).

local require_adjacent_wave = 0



* 1 uses England at CURRENT interview; the source's historical filter did so.
* Regions 1-9: North East through South West; 10 Wales, 11 Scotland, 12 NI.

local england_only = 1


capture confirm file "${DATA}/all_waves_compiled.dta"
if _rc {
	display as error "Missing compiled panel. Run 02_compile_data.do first."
	exit 601
}

use "${DATA}/all_waves_compiled.dta", clear
foreach v in pidp wave_t vote4 {
	capture confirm numeric variable `v'
	if _rc {
		display as error "Required numeric variable `v' not found."
		exit 111
	}
}
isid pidp wave_t



* IMPORTANT: do NOT replace negative values or 'None' with party support.
* The exact parties in the previously published table use these codes:
* Conservative=1; Labour=2; Lib Dem=3; Green=6; UKIP=12.
* The source data's vote4 value labels were checked against this mapping.
* We exclude all other parties and nonresponse only AFTER forming the lag.
* This matters: a skipped answer must not silently create a transition.

sort pidp wave_t
generate double prior_wave = wave_t[_n-1] if pidp == pidp[_n-1]
generate double prior_party = vote4[_n-1] if pidp == pidp[_n-1]
generate double current_party = vote4

if `england_only' {
	capture confirm variable gor_dv
	if !_rc {
		keep if inrange(gor_dv, 1, 9)
	}
	else {
		capture confirm variable gor
		if _rc {
			display as error "Neither gor_dv nor gor is present; cannot identify England."
			exit 111
		}
		keep if inrange(gor, 1, 9)
	}
}

if `require_adjacent_wave' {
	keep if wave_t == prior_wave + 1
}

keep if inlist(prior_party,1,2,3,6,12) & inlist(current_party,1,2,3,6,12)
quietly count
local transition_n = r(N)
if `transition_n' == 0 {
	display as error "No eligible transitions remain; inspect vote4 coding."
	exit 2000
}



* Remap the five observed party codes to a contiguous 1,...,5 matrix.

gen byte fromparty = .
gen byte toparty = .
local codes "1 2 3 6 12"
forvalues i = 1/5 {
	local party : word `i' of `codes'
	replace fromparty = `i' if prior_party == `party'
	replace toparty   = `i' if current_party == `party'
}
assert inrange(fromparty,1,5) & inrange(toparty,1,5)



* Aggregate-only export: NO individual-level records are written to disk.

matrix M = J(5,5,0)
forvalues i = 1/5 {
	forvalues j = 1/5 {
		quietly count if fromparty==`i' & toparty==`j'
		matrix M[`i',`j'] = r(N)
	}
}


local party1 "Conservative"
local party2 "Labour"
local party3 "Lib. Dem."
local party4 "Green"
local party5 "UKIP"



* Row totals, column totals and the total number of eligible transitions.

local grand 0
forvalues j = 1/5 {
	local col`j' 0
}
forvalues i = 1/5 {
	local row`i' 0
	forvalues j = 1/5 {
		local nij = el(M,`i',`j')
		local row`i' = `row`i'' + `nij'
		local col`j' = `col`j'' + `nij'
		local grand = `grand' + `nij'
	}
}
assert `grand' == `transition_n'

matrix rownames M = Conservative Labour LibDem Green UKIP
matrix colnames M = Conservative Labour LibDem Green UKIP
matrix list M



* Switching matrix: conditional distribution of DESTINATIONS among transitions
* from each party to a different one OF THE SAME FIVE PARTIES.

matrix S = M
local switched_total 0
forvalues i = 1/5 {
	local diag = el(M,`i',`i')
	matrix S[`i',`i'] = 0
	local switched`i' = `row`i'' - `diag'
	local switched_total = `switched_total' + `switched`i''
}



* --- LaTeX table (requires booktabs) ---------------------------------------

local bs = char(92)
file open tex using "${TABLES}/party_transitions/table_party_transitions_england.tex", write replace text
file write tex "`bs'begin{table}[htbp]" _n
file write tex "`bs'centering" _n
file write tex "`bs'footnotesize" _n
file write tex "`bs'caption{Persistence and switching in reported party support, England}" _n
file write tex "`bs'label{tab:partisan_support_1}" _n
file write tex "`bs'begin{tabular}{lrrrrrr}" _n
file write tex "`bs'toprule" _n
file write tex "Party at previous interview & Conservative & Labour & Lib. Dem. & Green & UKIP & Total `bs'`bs'" _n
file write tex "`bs'midrule" _n
file write tex "`bs'multicolumn{7}{l}{`bs'textit{Panel A. Persistence and transitions (row percentages)}} `bs'`bs'" _n
forvalues i = 1/5 {
	local line "`party`i''"
	local perc ""
	forvalues j = 1/5 {
		local n = el(M,`i',`j')
		local nf = trim(string(`n',"%12.0fc"))
		local p = 100*`n'/`row`i''
		local pf = trim(string(`p',"%6.2f"))
		local line "`line' & `nf'"
		local perc "`perc' & `pf'`bs'%"
	}
	local rownf = trim(string(`row`i'',"%12.0fc"))
	file write tex "`line' & `rownf' `bs'`bs'" _n
	file write tex "`perc' & 100.00`bs'% `bs'`bs'" _n
	if `i' < 5 file write tex "`bs'addlinespace[2pt]" _n
}
file write tex "`bs'midrule" _n
local line "Total"
local perc ""
forvalues j=1/5 {
	local nf = trim(string(`col`j'',"%12.0fc"))
	local p = 100*`col`j''/`grand'
	local pf = trim(string(`p',"%6.2f"))
	local line "`line' & `nf'"
	local perc "`perc' & `pf'`bs'%"
}
local nf = trim(string(`grand',"%12.0fc"))
file write tex "`line' & `nf' `bs'`bs'" _n
file write tex "`perc' & 100.00`bs'% `bs'`bs'" _n
file write tex "`bs'midrule" _n
file write tex "`bs'multicolumn{7}{l}{`bs'textit{Panel B. Destination among switches to another listed party}} `bs'`bs'" _n
forvalues i=1/5 {
	local line "`party`i''"
	local perc ""
	forvalues j=1/5 {
		local n = el(S,`i',`j')
		local nf = trim(string(`n',"%12.0fc"))
		local pf "--"
		if `switched`i'' > 0 {
			local pct = 100*`n'/`switched`i''
			local pf = trim(string(`pct',"%6.2f")) + "`bs'%"
		}
		local line "`line' & `nf'"
		local perc "`perc' & `pf'"
	}
	local nf = trim(string(`switched`i'',"%12.0fc"))
	local totalpct "--"
	if `switched`i'' > 0 local totalpct "100.00`bs'%"
	file write tex "`line' & `nf' `bs'`bs'" _n
	file write tex "`perc' & `totalpct' `bs'`bs'" _n
	if `i' < 5 file write tex "`bs'addlinespace[2pt]" _n
}
file write tex "`bs'bottomrule" _n
file write tex "`bs'end{tabular}" _n
file write tex "`bs'par`bs'vspace{3pt}" _n
file write tex "`bs'begin{minipage}{0.99`bs'linewidth}`bs'footnotesize" _n
file write tex "`bs'emph{Notes:} Support is taken from `bs'texttt{vote4}, which records the party an individual supports or feels closest to. Each observation is paired with that individual's preceding observed interview. Both parties must belong to the five listed categories; other parties, nonpartisanship, and missing responses are excluded. The current interview is in England (government-office regions 1--9). Panel A percentages are conditional on the origin party; Panel B percentages are conditional on switching to another of these five parties. Thus these percentages do not represent switching among all parties. " _n
if `require_adjacent_wave' {
	file write tex "Only successive survey-wave indices are compared." _n
}
else {
	file write tex "Interviews need not occur in adjacent survey waves." _n
}
file write tex "`bs'end{minipage}" _n
file write tex "`bs'end{table}" _n
file close tex

display as result "Included transitions: `transition_n'"
display as result "Switches among the five parties: `switched_total'"



**# 3. School-leaving behaviour around the 1972 threshold.
*===============================================================================

use "${DATA}/analysis_1957.dta", clear

* Plot the actual birth-month means and separate local-linear smoothers.
* Retain the archived figure's window and smoothing bandwidth.

local running month_run_rosla
local width   24
local bw      5

preserve

	keep if inrange(`running',-`width',`width')
	collapse (mean) dropAt15 dropAt16 dropAfter16, by(`running')

	twoway ///
	    (lpoly dropAt15 `running' if `running'<0, ///
	        degree(1) bwidth(`bw') lcolor(gs7) lpattern(dot) lwidth(medthick)) ///
	    (lpoly dropAt15 `running' if `running'>=0, ///
	        degree(1) bwidth(`bw') lcolor(gs7) lpattern(dot) lwidth(medthick)) ///
	    (scatter dropAt15 `running', ///
	        mcolor(gs8) msymbol(Oh) msize(small)) ///
	    (lpoly dropAt16 `running' if `running'<0, ///
	        degree(1) bwidth(`bw') lcolor(black) lpattern(solid) lwidth(medthick)) ///
	    (lpoly dropAt16 `running' if `running'>=0, ///
	        degree(1) bwidth(`bw') lcolor(black) lpattern(solid) lwidth(medthick)) ///
	    (scatter dropAt16 `running', ///
	        mcolor(gs6) msymbol(O) msize(small)) ///
	    (lpoly dropAfter16 `running' if `running'<0, ///
	        degree(1) bwidth(`bw') lcolor(gs3) lpattern(dash) lwidth(medthick)) ///
	    (lpoly dropAfter16 `running' if `running'>=0, ///
	        degree(1) bwidth(`bw') lcolor(gs3) lpattern(dash) lwidth(medthick)) ///
	    (scatter dropAfter16 `running', ///
	        mcolor(gs4) msymbol(Dh) msize(small)), ///
	    xline(-0.5, lcolor(black) lpattern(shortdash) lwidth(thin)) ///
	    xtitle("Months from cutoff (September 1957)", size(medsmall)) ///
	    ytitle("Proportion", size(medsmall)) ///
	    ylabel(0(.2)1, angle(0) format(%3.1f) labsize(small) glcolor(gs14)) ///
	    xscale(range(-`width' `width')) yscale(range(0 1)) ///
	    legend(order(3 "Left at 15" 6 "Left at 16" 9 "Left after 16") ///
	        rows(1) position(6) region(lcolor(none)) size(small)) ///
	    graphregion(color(white)) plotregion(color(white)) ///
	    scheme(s2mono) aspectratio(.65)


	graph export "${FIGURES}/thegap_rosla_month_run_rosla.pdf", replace

restore



**# 4. School-leaving behaviour by quarter of birth.
*===============================================================================
* June--August births are the youngest in their academic cohort.
* The plotted means and separate smoothers reproduce the archived specification.

preserve

	collapse (mean) dropAt15 custom_qtr, by(quarter_run_rosla)

	twoway ///
		(lpoly dropAt15 quarter_run_rosla if inrange(quarter_run_rosla,-50,-1), ///
			lcolor(black) lpattern(solid)) ///
		(lpoly dropAt15 quarter_run_rosla if inrange(quarter_run_rosla,0,50), ///
			lcolor(black) lpattern(solid)) ///
		(scatter dropAt15 quarter_run_rosla if abs(quarter_run_rosla)<=50 & custom_qtr==2, ///
			mcolor(black) msymbol(Oh) msize(big)) ///
		(scatter dropAt15 quarter_run_rosla if abs(quarter_run_rosla)<=50 & custom_qtr!=2, ///
			mcolor(gs8) msymbol(X) msize(big)), ///
		legend(order(3 "Born June-August (circles)" 4 "Born other months (crosses)") ///
			ring(0) pos(1) col(1)) ///
		graphregion(color(white)) plotregion(color(white)) ///
		xtitle("Quarters from 9/1957") ytitle("Proportion dropped at age 15")

	graph export "${FIGURES}/invalidIv.pdf", replace

restore


* End of descriptive analysis.
