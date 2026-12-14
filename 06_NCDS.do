/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 6: The National Child Development Study.

	Run after Parts 2 and 3, from the replication folder.
*/

version 16.0
clear all
set more off

global DATA   "`c(pwd)'/data"
global TABLES "`c(pwd)'/tables"

capture mkdir "${TABLES}"
capture mkdir "${TABLES}/ncds"
foreach folder in background elections attitudes {
	capture mkdir "${TABLES}/ncds/`folder'"
}



**# 1. Functions.
*===============================================================================

* Compare group means using Welch's unequal-variance t-test.
* Group 0: other respondents with observed proxy status.
* Group 1: respondents wishing to leave at 15 and leaving at exactly 16.
* Differences are group 1 minus group 0; samples are outcome-specific.

capture program drop ncds_means
program define ncds_means, rclass
	syntax varlist(numeric), GROUP(varname)

	local n : word count `varlist'
	tempname M
	matrix `M' = J(`n',7,.)

	local i = 1
	foreach y of local varlist {

		quietly count if `group' == 0 & !missing(`y')
		matrix `M'[`i',1] = r(N)

		quietly count if `group' == 1 & !missing(`y')
		matrix `M'[`i',2] = r(N)


		* Use the same unequal-variance test as in the previous replication.

		if `M'[`i',1] > 1 & `M'[`i',2] > 1 {
			quietly ttest `y' if !missing(`group',`y'), by(`group') unequal

			matrix `M'[`i',3] = r(mu_1)
			matrix `M'[`i',4] = r(mu_2)
			matrix `M'[`i',5] = r(mu_2) - r(mu_1)
			matrix `M'[`i',6] = r(se)
			matrix `M'[`i',7] = r(p)
		}

		local ++i
	}

	matrix rownames `M' = `varlist'
	matrix colnames `M' = n0 n1 mean0 mean1 difference se p

	return matrix results = `M'
end



* Export a matrix to LaTeX. Labels and thematic headings are presentation only.
* The program neither estimates models nor modifies the analytical sample.

capture program drop ncds_table
program define ncds_table
	syntax name, FILE(string) TITLE(string) LABEL(string) [ATTITUDES]

	local bs = char(92)
	local dollar = char(36)
	tempname tex

	file open `tex' using "`file'", write replace text
	file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering" _n "`bs'scriptsize" _n
	file write `tex' "`bs'caption{`title'}" _n "`bs'label{`label'}" _n
	file write `tex' "`bs'begin{tabular}{p{0.36`bs'textwidth}rrrrrrr}" _n
	file write `tex' "`bs'hline`bs'hline" _n
	file write `tex' "Outcome & " (char(36)) "N_0" (char(36)) " & " (char(36)) "N_1" (char(36)) " & Mean" (char(36)) "_{0}" (char(36)) " & Mean" (char(36)) "_{1}" (char(36)) " & Difference & SE & " (char(36)) "p" (char(36)) " `bs'`bs'" _n
	file write `tex' "`bs'hline" _n

	local outcomes : rownames `namelist'
	local i = 1
	foreach y of local outcomes {

		if `i' > 1 file write `tex' "`bs'addlinespace[0.5em]" _n

		if "`attitudes'" != "" {
			local heading ""
			if "`y'" == "n509514" local heading "Economic inequality and redistribution"
			if "`y'" == "n509516" local heading "Political representation and alienation"
			if "`y'" == "n509527" local heading "Social values and public policy"
			if "`y'" == "n509528" local heading "Environment"
			if "`y'" == "n509523" local heading "Other attitudes"

			if "`heading'" != "" {
				file write `tex' "`bs'multicolumn{8}{l}{`bs'textbf{`heading'}} `bs'`bs'" _n
				file write `tex' "`bs'addlinespace[0.25em]" _n
			}
		}


		* Format the counts, means, differences, standard errors and p-values.

		local name : variable label `y'
		local name = subinstr("`name'", "&", "`bs'&", .)
		local n0 = strtrim(string(`namelist'[`i',1], "%12.0fc"))
		local n1 = strtrim(string(`namelist'[`i',2], "%12.0fc"))

		file write `tex' "`name' & `n0' & `n1'"

		forvalues j = 3/6 {
			local value = "--"
			if !missing(`namelist'[`i',`j']) local value = strtrim(string(`namelist'[`i',`j'], "%12.3f"))
			file write `tex' " & `value'"
		}

		local p = "--"
		if !missing(`namelist'[`i',7]) {
			local p = strtrim(string(`namelist'[`i',7], "%12.3f"))
			if `namelist'[`i',7] < 0.001 local p "`dollar'<0.001`dollar'"
		}

		file write `tex' " & `p' `bs'`bs'" _n
		local ++i
	}

	file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}" _n
	file write `tex' "`bs'par`bs'smallskip`bs'begin{minipage}{0.75`bs'textwidth}`bs'footnotesize" _n
	file write `tex' "`bs'textit{Notes:} Group 0: other NCDS respondents; group 1: proxy compliers. Differences are descriptive, not causal effects of schooling."
	if "`attitudes'" != "" file write `tex' " Lower numerical attitude responses indicate greater agreement with the statement."
	file write `tex' _n "`bs'end{minipage}" _n "`bs'end{table}" _n
	file close `tex'
end



**# 2. Load the analytical data.
*===============================================================================

use "${DATA}/ncds_derived_audited.dta", clear
isid ncdsid

* Use only the date-based proxy reported in the manuscript.
* Missing proxy status is not classified as group 0.

assert inlist(proxy_left16_date,0,1) if !missing(proxy_left16_date)
tab proxy_left16_date, missing



**# 3. Socioeconomic background.
*===============================================================================

* Labels and ordering follow the manuscript table.

label variable class_I_II                 "Parental occupational class I--II"
label variable class_manual               "Parental manual occupational class"
label variable class_nonmanual            "Parental non-manual occupational class"
label variable dep_prop_observed          "Share of observed deprivation indicators"
label variable ses_deprivation            "Deprivation index (seven indicators, 0--7)"



* Compare the two groups and report the results.

local outcomes  class_I_II                 class_manual               class_nonmanual ///
                dep_prop_observed          ses_deprivation

ncds_means `outcomes', group(proxy_left16_date)
matrix M = r(results)
matrix list M



* Write the manuscript table.

ncds_table M, ///
	file("${TABLES}/ncds/background/proxy_left16_date.tex") ///
	title("Socioeconomic characteristics of proxy compliers and other NCDS respondents.") ///
	label("tab:ncds-proxy-left16-date-background")


**# 4. Electoral participation and party choice.
*===============================================================================

* Labels and ordering follow the manuscript table.

label variable votedConservative79        "Voted Conservative in 1979 (among voters)"
label variable votedConservative87        "Voted Conservative in 1987 (among voters)"
label variable votedConservative97        "Voted Conservative in 1997 (among voters)"
label variable votedConservativeUncond79  "Voted Conservative in 1979 (all respondents)"
label variable votedConservativeUncond87  "Voted Conservative in 1987 (all respondents)"
label variable votedConservativeUncond97  "Voted Conservative in 1997 (all respondents)"
label variable votedIn79                  "Voted in the 1979 general election"
label variable votedIn87                  "Voted in the 1987 general election"
label variable votedIn97                  "Voted in the 1997 general election"
label variable votedLabour79              "Voted Labour in 1979 (among voters)"
label variable votedLabour87              "Voted Labour in 1987 (among voters)"
label variable votedLabour97              "Voted Labour in 1997 (among voters)"
label variable votedLabourUncond79        "Voted Labour in 1979 (all respondents)"
label variable votedLabourUncond87        "Voted Labour in 1987 (all respondents)"
label variable votedLabourUncond97        "Voted Labour in 1997 (all respondents)"



* Compare the two groups and report the results.

local outcomes  votedConservative79        votedConservative87        votedConservative97 ///
                votedConservativeUncond79  votedConservativeUncond87  votedConservativeUncond97 ///
                votedIn79                  votedIn87                  votedIn97 ///
                votedLabour79              votedLabour87              votedLabour97 ///
                votedLabourUncond79        votedLabourUncond87        votedLabourUncond97

ncds_means `outcomes', group(proxy_left16_date)
matrix M = r(results)
matrix list M



* Write the manuscript table.

ncds_table M, ///
	file("${TABLES}/ncds/elections/proxy_left16_date.tex") ///
	title("Electoral participation and party choice among proxy compliers and other NCDS respondents.") ///
	label("tab:ncds-proxy-left16-date-elections")


**# 5. Economic, social and political attitudes.
*===============================================================================

* Labels and ordering follow the manuscript table.

label variable n509514                    "Big business benefits owners at expense of workers"
label variable n509556                    "Ordinary people don't get fair share of nation's wealth"
label variable n509663                    "One law for rich & one for poor"
label variable n509714                    "Govt should redistribute income from better-off"
label variable n509516                    "People like me have no say in what Govt does"
label variable n509562                    "Doesn't make much difference which party in power"
label variable n509667                    "Politicians mainly in politics for own benefit"
label variable n509715                    "No political party would do anything to benefit me"
label variable n509527                    "The law should be obeyed even if wrong"
label variable n509560                    "For some crimes death penalty is most appropriate sentence"
label variable n509563                    "Women should have right to choose abortion"
label variable n509565                    "Everyone should arrange own private health care"
label variable n509670                    "Young don't have enough respect for traditional values"
label variable n509528                    "Environment more important than economic growth"
label variable n509567                    "Preserving environment is most important political issue"
label variable n509523                    "Environment problems not as serious as claimed"
label variable n509569                    "Private schools should be abolished"



* Compare the two groups and report the results.

local outcomes  n509514                    n509556                    n509663 ///
                n509714                    n509516                    n509562 ///
                n509667                    n509715                    n509527 ///
                n509560                    n509563                    n509565 ///
                n509670                    n509528                    n509567 ///
                n509523                    n509569

ncds_means `outcomes', group(proxy_left16_date)
matrix M = r(results)
matrix list M



* Write the manuscript table.

ncds_table M, ///
	file("${TABLES}/ncds/attitudes/proxy_left16_date.tex") ///
	title("Economic, social and political attitudes of proxy compliers and other NCDS respondents.") ///
	label("tab:ncds-proxy-left16-date-attitudes") attitudes
