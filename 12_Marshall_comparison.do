/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 12: Comparing Marshall's data with ours.

	Run after Parts 02, 03, 10 and 11. All results are reduced-form
	discontinuities, not comparisons of different schooling treatments.
*/

version 16.0
clear all
set more off

* Optional number of additional random draws for selection sensitivity.
args draws
if "`draws'"=="" local draws 0
if missing(real("`draws'")) | real("`draws'")!=floor(real("`draws'")) | real("`draws'")<0 {
    display as error "Supply a nonnegative integer number of sensitivity draws."
    exit 198
}
set rng mt64
set seed 25112026

global DATA "`c(pwd)'/data"
global MOUT "`c(pwd)'/section6_new"

capture mkdir "${MOUT}"
capture mkdir "${MOUT}/tables"
capture mkdir "${MOUT}/figures"



**# 1. Functions.
*===============================================================================

* Fixed-bandwidth local linear RD, with HC0 variance as in the original
* R comparison. Repeated interviews are clustered by individual.

capture program drop comparison_rd
program define comparison_rd, rclass
	syntax varlist(min=2 max=2 numeric) [if], H(real) [CLuster(varname) WT(varname)]

	local opts "vce(hc0)"
	if "`cluster'"!="" local opts "vce(cluster `cluster')"
	local weightopt ""
	if "`wt'"!="" local weightopt "weights(`wt')"

	quietly rdrobust `varlist' `if', c(0) p(1) q(2) kernel(triangular) ///
		h(`h') b(`h') masspoints(adjust) `opts' `weightopt'

	matrix R = (e(tau_cl),e(se_tau_cl),e(tau_bc),e(se_tau_rb), ///
	            e(pv_rb),e(N_h_l)+e(N_h_r))
	assert !missing(R[1,1],R[1,2],R[1,3],R[1,4],R[1,5],R[1,6])
	return matrix results = R
end



* Format numeric matrices only; the analysis determines all entries.

capture program drop marshall_table
program define marshall_table
	syntax name, FILE(string) TITLE(string) LABEL(string) ///
		HEADER(string) ROWS(string) FORMATS(string) NOTES(string)

	local bs = char(92)
	local k = colsof(`namelist')
	local spec "l"
	forvalues j=1/`k' {
		local spec "`spec'r"
	}

	tempname tex
	file open `tex' using "${MOUT}/tables/`file'.tex", write text replace
	file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering`bs'footnotesize" _n ///
		"`bs'caption{`title'}`bs'label{`label'}" _n ///
		"`bs'begin{adjustbox}{max width=`bs'linewidth}" _n ///
		"`bs'begin{tabular}{`spec'}" _n "`bs'toprule" _n ///
		"`header' `bs'`bs'" _n "`bs'midrule" _n

	forvalues i=1/`=rowsof(`namelist')' {
		local name : word `i' of `rows'
		file write `tex' "`name'"
		forvalues j=1/`k' {
			local fmt : word `j' of `formats'
			file write `tex' " & " `fmt' (`namelist'[`i',`j'])
		}
		file write `tex' " `bs'`bs'" _n
	}

	file write `tex' "`bs'bottomrule" _n "`bs'end{tabular}" _n ///
		"`bs'end{adjustbox}" _n "`bs'par`bs'smallskip" _n ///
		"`bs'begin{minipage}{.96`bs'linewidth}`bs'footnotesize" _n ///
		"`bs'emph{Notes:} `notes'" _n "`bs'end{minipage}" _n "`bs'end{table}" _n
	file close `tex'
end




**# 2. Prepare the two surveys.
*===============================================================================

local H = 14.736

tempfile bes persons waves A B Bknown originalP originalM pooledA pooledB

use "${DATA}/marshall_vote_choice.dta", clear
keep if abs(running)<`H'
gen double x = running
gen double y = con
gen double female = 1-male
gen long pid = _n
keep y x conpart year age female white pid
save `bes'
save `originalM'



* Use the same calendar-year support, and require observed panel treatment.

use "${DATA}/analysis_1933.dta", clear
keep if !missing(left15,doby_clean) & abs(doby_clean-1933)<`H'
gen double x = doby_clean-1933
keep pidp x female white left15 mostlyConservative voted_mostlyConservative ///
	month_run_reform47 annual_run_reform47
isid pidp
save `persons'

preserve
	keep if !missing(voted_mostlyConservative)
	gen double y = voted_mostlyConservative
	gen double pid = pidp
	save `originalP'
restore



* Join the validated person-level characteristics to the compiled waves.
* Negative survey codes are missing; zero and positive codes are retained,
* as in the previous comparison. Named-party restriction is separate.

use "${DATA}/all_waves_compiled.dta", clear
keep pidp source_survey wave_t istrtdaty age_dv age vote4 vote8
merge m:1 pidp using `persons', keep(match) nogen
rename istrtdaty year
rename age age_old
gen double age = age_dv if age_dv>=0 & !missing(age_dv)
replace age = age_old if missing(age) & age_old>=0 & !missing(age_old)
gen double pid = pidp
* Assign one random priority per interview, before any outcome restrictions.
* Reuse priorities across samples to avoid independent draws for the same exercise.
isid pid source_survey wave_t year, sort
gen double selection_u = runiform()
save `waves'



* Common period: one uniformly random valid interview per person.
* The known-party restriction is applied before selecting the interview.

use `bes', clear
keep if inrange(year,1991,2010) & !missing(y)
save `A'

use `waves', clear
keep if inrange(year,1991,2010) & vote8>=0 & !missing(vote8)
gen double y = vote8==1
bysort pid (selection_u year wave_t source_survey): keep if _n==1
isid pid
save `B'
preserve
	collapse (count) persons=y (mean) conservative_share=y, by(year source_survey)
	export delimited using "${MOUT}/random_interview_selection.csv", replace
restore

use `waves', clear
keep if inrange(year,1991,2010) & vote8>=0 & !missing(vote8) ///
	& !inlist(vote8,95,96,97)
gen double y = vote8==1
bysort pid (selection_u year wave_t source_survey): keep if _n==1
isid pid
save `Bknown'



**# 3. Alternative outcome constructions and statistical precision.
*===============================================================================

matrix O = J(15,5,.)
local rows `""BES voting, full" "BES voting, common period" "BES partisanship, full" "BES partisanship, common period" "Panel predominant affiliation" "Panel predominant voting" "Panel voting interviews, full" "Panel mean voting, full" "Panel voting interviews, common" "Panel mean voting, common" "Panel modal voting, common" "Panel random voting interview, common" "BHPS random voting interview, common" "UKHLS random voting interview, common" "Panel random affiliation interview, common""'

forvalues i=1/15 {

	local cl ""
	if `i'<=4 {
		use `bes', clear
		if inlist(`i',2,4) keep if inrange(year,1991,2010)
		if `i'>=3 replace y = conpart
	}
	else if `i'<=6 {
		use `persons', clear
		if `i'==5 gen double y = mostlyConservative
		if `i'==6 gen double y = voted_mostlyConservative
	}
	else {
		use `waves', clear
		local v vote8
		if `i'==15 local v vote4
		keep if `v'>=0 & !missing(`v')
		gen double y = `v'==1
		if `i'>=9 keep if inrange(year,1991,2010)
		if `i'==13 keep if source_survey=="BHPS"
		if `i'==14 keep if source_survey=="UKHLS"

		if inlist(`i',7,9) local cl "cluster(pid)"
		if inlist(`i',8,10,11) {
			collapse (mean) y (firstnm) x, by(pid)
			if `i'==11 replace y = cond(y==.5,.,y>.5)
		}
		if `i'>=12 {
			bysort pid (selection_u year wave_t source_survey): keep if _n==1
			isid pid
		}
	}

	comparison_rd y x, h(`H') `cl'
	matrix R = r(results)
	matrix O[`i',1] = (100*R[1,1],100*R[1,2],100*R[1,3],100*R[1,4],R[1,6])
}

matrix list O
marshall_table O, file(outcomes) title("Outcome construction and survey comparisons") ///
	label(tab:marshall-outcomes) header("Sample & ITT & SE & RBC ITT & Robust SE & N") ///
	rows(`"`rows'"') formats("%9.2f %9.2f %9.2f %9.2f %9.0f") ///
	notes("Percentage points; interview-level standard errors clustered by person. Random rows select one valid interview per person within the indicated sample. N counts rows within the bandwidth.")



**# 4. Composition and compatibility of estimates.
*===============================================================================

matrix C = J(3,6,.)
forvalues i=1/3 {
	if `i'==1 use `originalM', clear
	if `i'==2 use `A', clear
	if `i'==3 use `B', clear
	quietly count
	matrix C[`i',1] = r(N)
	local j = 2
	foreach v in year age female white y {
		quietly summarize `v', meanonly
		local scale = cond(`j'>=4,100,1)
		matrix C[`i',`j'] = `scale'*r(mean)
		local ++j
	}
}
marshall_table C, file(composition) title("Composition of the original and common-period samples") ///
	label(tab:marshall-composition) header("Sample & Persons & Year & Age & Female & White & Vote") ///
	rows(`""original:BES" "common period: BES" "common period: panel""') ///
	formats("%9.0f %9.1f %9.1f %9.2f %9.2f %9.2f") ///
	notes("Sex, ethnicity and Conservative voting in percent. Means use available observations. Panel common-period sample uses one randomly selected valid interview per person.")



* Independent-samples approximation for the difference in discontinuities.
* Keep both conventional and RBC results visible in the console.

matrix K = J(14,3,.)
forvalues i=1/3 {
	if `i'==1 {
		use `originalM', clear
	}
	else {
		use `A', clear
	}
	comparison_rd y x, h(`H')
	matrix M = r(results)

	if `i'==1 use `originalP', clear
	if `i'==2 use `B', clear
	if `i'==3 use `Bknown', clear
	comparison_rd y x, h(`H')
	matrix P = r(results)

	local d = M[1,3]-P[1,3]
	local se = sqrt(M[1,4]^2+P[1,4]^2)
	matrix K[1,`i'] = 100*M[1,3]
	matrix K[2,`i'] = 100*(M[1,3]-1.96*M[1,4])
	matrix K[3,`i'] = 100*(M[1,3]+1.96*M[1,4])
	matrix K[4,`i'] = 100*P[1,3]
	matrix K[5,`i'] = 100*(P[1,3]-1.96*P[1,4])
	matrix K[6,`i'] = 100*(P[1,3]+1.96*P[1,4])
	matrix K[7,`i'] = 100*`d'
	matrix K[8,`i'] = 100*(`d'-1.96*`se')
	matrix K[9,`i'] = 100*(`d'+1.96*`se')
	matrix K[10,`i'] = 2*normal(-abs(`d'/`se'))
	matrix K[11,`i'] = inrange(K[4,`i'],K[2,`i'],K[3,`i'])
	matrix K[12,`i'] = 100*(M[1,1]-P[1,1])
	matrix K[13,`i'] = 100*sqrt(M[1,2]^2+P[1,2]^2)
	matrix K[14,`i'] = 2*normal(-abs(K[12,`i']/K[13,`i']))
}
matrix list K

local bs = char(92)
tempname tex
file open `tex' using "${MOUT}/tables/table_marshall_compatibility.tex", write text replace
file write `tex' "`bs'begin{table}[htbp]`bs'centering`bs'footnotesize" _n ///
	"`bs'caption{Comparison of reduced-form estimates across datasets}`bs'label{tab:marshall-compatibility}" _n ///
	"`bs'begin{adjustbox}{max width=`bs'linewidth}`bs'begin{tabular}{lccc}" _n ///
	"`bs'toprule" _n " & Original & Common period & Common period, known party `bs'`bs'" _n "`bs'midrule" _n
local labels `""Marshall: ITT" "95% CI" "Our data: ITT" "95% CI" "Difference" "95% CI for difference" "Equality test: p-value" "Our estimate in Marshall CI""'
local j = 0
foreach i in 1 2 4 5 7 8 10 11 {
	local ++j
	local name : word `j' of `labels'
	local name : subinstr local name "%" "`bs'%", all
	file write `tex' "`name'"
	forvalues c=1/3 {
		if inlist(`i',2,5,8) file write `tex' " & [" %9.2f (K[`i',`c']) ", " %9.2f (K[`i'+1,`c']) "]"
		else if `i'==11 {
			local answer = cond(K[`i',`c']==1,"Yes","No")
			file write `tex' " & `answer'"
		}
		else if `i'==10 file write `tex' " & " %6.3f (K[`i',`c'])
		else file write `tex' " & " %9.2f (K[`i',`c'])
	}
	file write `tex' " `bs'`bs'" _n
}
file write `tex' "`bs'bottomrule`bs'end{tabular}`bs'end{adjustbox}" _n ///
	"`bs'par`bs'smallskip Bias-corrected ITT and robust intervals in percentage points. Local linear RD, triangular kernel, calendar birth year and h=b=14.736 years. Common period: 1991--2010; one randomly selected valid panel voting interview per person. Known-party restriction applies to the panel only. Equality tests assume independent samples. Non-rejection does not establish equality." _n "`bs'end{table}" _n
file close `tex'



**# 5. Alignment at the historical bandwidth.
*===============================================================================

matrix L = J(15,4,.)
use "${DATA}/marshall_alignment.dta", clear
local i = 0
foreach spec in mixed_right mixed_left omit_mixed {
	foreach v in con leave {
		local ++i
		local scale = cond("`v'"=="con",100,1)
		local j = 0
		foreach col in conventional rbc se p {
			local ++j
			quietly summarize `col' if abs(h-`H')<1e-8 & specification=="`spec'" & outcome=="`v'", meanonly
			assert r(N)==1
			matrix L[`i',`j'] = r(mean)*cond(`j'==4,1,`scale')
		}
	}
}
use `persons', clear
keep if !missing(month_run_reform47,annual_run_reform47) ///
	& abs(month_run_reform47/12)<`H' & abs(annual_run_reform47)<`H'
gen double month_years = month_run_reform47/12
foreach v in mostlyConservative voted_mostlyConservative left15 {
	foreach run in x month_years annual_run_reform47 {
		local ++i
		comparison_rd `v' `run', h(`H')
		matrix R = r(results)
		matrix L[`i',1] = (100*R[1,1],100*R[1,3],100*R[1,4],R[1,5])
	}
}
local rows `""BES: mixed right, voting" "BES: mixed right, schooling" "BES: mixed left, voting" "BES: mixed left, schooling" "BES: omit mixed, voting" "BES: omit mixed, schooling" "Panel: calendar, affiliation" "Panel: month, affiliation" "Panel: aligned annual, affiliation" "Panel: calendar, voting" "Panel: month, voting" "Panel: aligned annual, voting" "Panel: calendar, first stage" "Panel: month, first stage" "Panel: aligned annual, first stage""'
marshall_table L, file(alignment) title("Alternative cohort definitions at the historical bandwidth") ///
	label(tab:marshall-alignment) header("Sample and outcome & Conv. & RBC & Robust SE & p") ///
	rows(`"`rows'"') formats("%9.2f %9.2f %9.2f %9.3f") ///
	notes("Political outcomes and panel first stage in percentage points; BES schooling in years. Shifting the cutoff changes local weights.")



**# 6. Election-specific comparisons.
* Retain earliest valid interview within each election timing window.
* These are timing proxies, not the common-period random cross-section.
*===============================================================================

matrix E = J(5,5,.)
matrix TESTS = J(54,5,.)
local t = 0

* Comparison codes: 1 original, 2 common period, 3 known party;
* 4 subsequent non-election years, 5 next year, 6 election-year proxy.

* Three principal sample comparisons at all three bandwidths (9 tests).
* The remaining 45 tests compare five elections, three timing proxies
* and three bandwidths. The multiplicity family matches the manuscript.

foreach sample in original common known {
	local code = cond("`sample'"=="original",1,cond("`sample'"=="common",2,3))
	foreach h in 5.01 7.01 14.736 {
		if "`sample'"=="original" {
			use `originalM', clear
		}
		else {
			use `A', clear
		}
		comparison_rd y x, h(`h')
		matrix M = r(results)
		if "`sample'"=="original" use `originalP', clear
		if "`sample'"=="common" use `B', clear
		if "`sample'"=="known" use `Bknown', clear
		comparison_rd y x, h(`h')
		matrix P = r(results)
		local d = M[1,3]-P[1,3]
		local se = sqrt(M[1,4]^2+P[1,4]^2)
		local ++t
		matrix TESTS[`t',1] = (`code',0,`h',2*normal(-abs(`d'/`se')),.)
	}
}

local i = 0
local elections 1992 1997 2001 2005 2010

foreach e of local elections {
	local ++i
	local nxt 2015
	if `i'<5 {
		local j = `i'+1
		local nxt : word `j' of `elections'
	}

	tempfile electionA electionB
	use `bes', clear
	keep if year==`e'
	gen int election = `e'
	save `electionA'
	if `i'>1 append using `pooledA'
	save `pooledA', replace

	foreach mode in post_years next_year election_year_proxy {
		local code = cond("`mode'"=="post_years",4,cond("`mode'"=="next_year",5,6))

		use `waves', clear
		keep if vote8>=0 & !missing(vote8)
		if "`mode'"=="post_years" keep if year>`e' & year<`nxt'
		if "`mode'"=="next_year" keep if year==`e'+1
		if "`mode'"=="election_year_proxy" keep if year==`e'
		gen double y = vote8==1
		bysort pid (year wave_t): keep if _n==1
		gen int election = `e'
		save `electionB', replace
		if "`mode'"=="post_years" {
			if `i'>1 append using `pooledB'
			save `pooledB', replace
		}
		foreach h in 5.01 7.01 14.736 {
			use `electionA', clear
			comparison_rd y x, h(`h')
			matrix M = r(results)
			use `electionB', clear
			comparison_rd y x, h(`h')
			matrix P = r(results)
			local d = M[1,3]-P[1,3]
			local se = sqrt(M[1,4]^2+P[1,4]^2)
			local ++t
			matrix TESTS[`t',1] = (`code',`e',`h',2*normal(-abs(`d'/`se')),.)
			if "`mode'"=="post_years" & `h'==`H' {
				matrix E[`i',1] = (100*M[1,3],100*P[1,3],100*(`d'-1.96*`se'),100*(`d'+1.96*`se'),2*normal(-abs(`d'/`se')))
			}
		}
	}
}
assert `t'==54
local rejected = 0
local adjusted = 0
forvalues j=1/54 {
	assert !missing(TESTS[`j',4])
	matrix TESTS[`j',5] = min(1,54*TESTS[`j',4])
	local rejected = `rejected' + (TESTS[`j',4]<.05)
	local adjusted = `adjusted' + (TESTS[`j',5]<.05)
}
matrix colnames TESTS = comparison election bandwidth p p_bonferroni
matrix list TESTS
display "Unadjusted rejections: `rejected'; Bonferroni rejections: `adjusted'"

marshall_table E, file(elections) title("Election-specific comparisons") ///
	label(tab:marshall-elections) header("Election & BES & Panel & Diff. lower & Diff. upper & p") ///
	rows("1992 1997 2001 2005 2010") formats("%9.2f %9.2f %9.2f %9.2f %9.3f") ///
	notes("RBC estimates and robust intervals for their difference, in percentage points. Independent-samples approximation, historical bandwidth. Panel interviews in subsequent non-election years.")



**# 7. Standardisation on common observable support.
*===============================================================================

* Each cell must occur in both samples. Reweight each survey to the
* other survey's cell counts. Missing demographics are explicit cells.

matrix S = J(9,6,.)
local i = 0
foreach cells in "x" "x female" "x female white" "x year" "x year female" "x year female white" ///
	"x election" "x election female" "x election female white" {
	local ++i
	if `i'<=6 {
		use `A', clear
	}
	else {
		use `pooledA', clear
	}
	gen byte survey = 1
	if `i'<=6 {
		append using `B'
	}
	else {
		append using `pooledB'
	}
	replace survey = 2 if missing(survey)
	foreach v in female white {
		replace `v' = 9 if !inlist(`v',0,1)
	}
	bysort `cells': egen double nA = total(survey==1)
	bysort `cells': egen double nB = total(survey==2)
	keep if nA>0 & nB>0
	gen double wt = cond(survey==1,nB/nA,nA/nB)
	gen double wt2 = wt^2

	foreach side in 1 2 {
		local cl ""
		if `i'>6 & `side'==2 local cl "cluster(pid)"
		comparison_rd y x if survey==`side', h(`H') `cl'
		matrix R = r(results)
		matrix S[`i',2*`side'-1] = 100*R[1,3]
		comparison_rd y x if survey==`side', h(`H') `cl' wt(wt)
		matrix R = r(results)
		matrix S[`i',2*`side'] = 100*R[1,3]
		quietly summarize wt if survey==`side', meanonly
		local total = r(sum)
		quietly summarize wt2 if survey==`side', meanonly
		matrix S[`i',4+`side'] = `total'^2/r(sum)
	}
}
local rows `""cohort" "cohort+female" "cohort+female+white" "cohort+year" "cohort+year+female" "cohort+year+female+white" "pooled: cohort+election" "pooled: cohort+election+female" "pooled: cohort+election+female+white""'
marshall_table S, file(standardisation) title("Common-support and standardised reduced-form estimates") ///
	label(tab:marshall-standardisation) header("Cells & BES match & BES wt. & Panel match & Panel wt. & ESS BES & ESS panel") ///
	rows(`"`rows'"') formats("%9.2f %9.2f %9.2f %9.2f %9.0f %9.0f") ///
	notes("RBC estimates in percentage points, historical bandwidth. ESS is the effective sample size. Matched columns are unweighted common-support estimates; weighted columns use the other sample cell distribution.")



**# 8. Decomposition of the conventional discontinuity.
*===============================================================================

* For each cohort the equivalent weight is the coefficient on its mean
* in the triangular-weighted local linear regression. The discontinuity
* equals the sum of these weights times the corresponding cohort means.

matrix D = J(3,5,.)
local i = 0
foreach h in 5.01 7.01 14.736 {
	local ++i
	tempfile weightsM
	foreach side in M O {
		if "`side'"=="M" {
			use `A', clear
		}
		else {
			use `B', clear
		}
		keep if abs(x)<`h'
		collapse (count) n=y (mean) mu=y, by(x)
		gen double k = n*(1-abs(x)/`h')
		gen double T = x>=0
		gen double Tx = T*x
		gen double one = 1
		gen double l = .

		mata: X = st_data(.,("one","T","x","Tx"))
		mata: k = st_data(.,"k")
		mata: W = invsym(quadcross(X,k,X)) * (X':*k')
		mata: st_store(.,"l",W[2,]')

		keep x mu l
		rename (mu l) (mu`side' l`side')
		if "`side'"=="M" save `weightsM'
		else merge 1:1 x using `weightsM', assert(match) nogen
	}
	gen double difference = lM*muM-lO*muO
	gen double meanM = lM*(muM-muO)
	gen double weightO = (lM-lO)*muO
	gen double meanO = lO*(muM-muO)
	gen double weightM = (lM-lO)*muM
	assert abs(difference-meanM-weightO)<1e-10
	assert abs(difference-meanO-weightM)<1e-10
	local j = 0
	foreach v in difference meanM weightO meanO weightM {
		local ++j
		quietly summarize `v', meanonly
		matrix D[`i',`j'] = 100*r(sum)
	}
}
marshall_table D, file(decomposition) title("Decomposition of differences in conventional ITT estimates") ///
	label(tab:marshall-decomposition) header("h & Difference & Means (M) & Weights (O) & Means (O) & Weights (M)") ///
	rows("5.010 7.010 14.736") formats("%9.2f %9.2f %9.2f %9.2f %9.2f") ///
	notes("Percentage points. M and O denote Marshall and our sample as reference. Common period, one randomly selected valid panel interview per person. Components sum to total before rounding.")



**# 9. Cohort comparison figure.
*===============================================================================

* Each sample contains one observation per individual. Plot raw cohort
* means and one standard error, with offsets to separate the markers.

tempfile plot_original plot_common
local ymin = 100
local ymax = 0

foreach period in original common {
	local paneltitle "A. Original samples"
	if "`period'"=="common" local paneltitle "B. Common observation period, 1991-2010"
	if "`period'"=="original" {
		use `originalM', clear
	}
	else {
		use `A', clear
	}
	gen byte survey = 1
	if "`period'"=="original" {
		append using `originalP'
	}
	else {
		append using `B'
	}
	replace survey = 2 if missing(survey)
	collapse (mean) mu=y (sd) sd=y (count) n=y, by(survey x)
	gen double se = sd/sqrt(n)
	gen double lo = 100*(mu-se)
	gen double hi = 100*(mu+se)
	replace mu = 100*mu
	gen double birthyear = x+1933+cond(survey==1,-.06,.06)

	quietly summarize lo, meanonly
	local ymin = min(`ymin',floor(r(min)/10)*10)
	quietly summarize hi, meanonly
	local ymax = max(`ymax',ceil(r(max)/10)*10)
	save `plot_`period'', replace
}

foreach period in original common {
	use `plot_`period'', clear
	local paneltitle "A. Original samples"
	if "`period'"=="common" local paneltitle "B. Common observation period, 1991-2010"

	* Shade the mixed-eligibility 1933 birth cohort in both panels.
	gen double shade_x = 1933 if _n==1
	gen double shade_lo = `ymin' if _n==1
	gen double shade_hi = `ymax' if _n==1

	twoway (rbar shade_lo shade_hi shade_x, barwidth(1) color(gs14) lcolor(none)) ///
	       (rcap lo hi birthyear if survey==1, lcolor(black)) ///
	       (scatter mu birthyear if survey==1, mcolor(black) msymbol(O)) ///
	       (rcap lo hi birthyear if survey==2, lcolor(gs8)) ///
	       (scatter mu birthyear if survey==2, mcolor(gs8) msymbol(T)), ///
	       xline(1932.5, lpattern(dash)) xtitle("Birth year") ///
	       ytitle("Conservative voting (%)") title("`paneltitle'") ///
	       legend(order(3 "BES" 5 "BHPS-UKHLS") rows(1) position(6)) ///
	       ylabel(`ymin'(10)`ymax') graphregion(color(white)) ///
	       name(g_`period', replace)
}
graph combine g_original g_common, cols(1) ycommon xcommon graphregion(color(white))
graph export "${MOUT}/figures/figure_marshall_cohort_comparison.pdf", replace


**# 10. Optional sensitivity to random interview selection.
*===============================================================================
* Same eligible sample, bandwidth and estimator; only the selected interview varies.
* These draws measure selection sensitivity, not sampling uncertainty.
if `draws'>0 {
    tempfile drawbase drawresults
    use `waves', clear
    keep if inrange(year,1991,2010) & vote8>=0 & !missing(vote8)
    gen double y = vote8==1
    drop selection_u
    save `drawbase'
    tempname posth
    postfile `posth' long draw double itt rbc robust_se n using `drawresults', replace
    set seed 25112027
    forvalues d=1/`draws' {
        use `drawbase', clear
        sort pid source_survey wave_t year
        gen double u = runiform()
        bysort pid (u year wave_t source_survey): keep if _n==1
        isid pid
        comparison_rd y x, h(`H')
        matrix R = r(results)
        post `posth' (`d') (100*R[1,1]) (100*R[1,3]) (100*R[1,4]) (R[1,6])
    }
    postclose `posth'
    use `drawresults', clear
    export delimited using "${MOUT}/random_interview_sensitivity.csv", replace
    summarize rbc, detail
    histogram rbc, percent xtitle("Bias-corrected ITT (percentage points)") ///
        graphregion(color(white))
    graph export "${MOUT}/figures/random_interview_sensitivity.pdf", replace
}
