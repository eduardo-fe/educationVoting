/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 11: Robustness of Marshall (2016)

	Run after 10_Marshall_replication.do, from the project directory.
	All estimates use the original BES vote-choice sample.
*/

version 16.0
clear all
set more off

global DATA "`c(pwd)'/data"
global MOUT "`c(pwd)'/section6_new"

capture mkdir "${MOUT}"
capture mkdir "${MOUT}/tables"
capture mkdir "${MOUT}/figures"

which rdrobust
which rdplot



**# 1. Functions.
*===============================================================================

* Return conventional and bias-corrected estimates, their respective
* standard errors, p-values, confidence intervals and bandwidths.
* The function does not choose the polynomial, kernel or bandwidth rule.

capture program drop marshall_rd
program define marshall_rd, rclass
	syntax varlist(min=2 max=2 numeric) [if], P(integer) KERNEL(string) ///
		[H(real 0) B(real 0) FUZZY(varname) VCE(string)]

	local q = `p'+1
	if "`vce'"=="" local vce hc0
	local bw "bwselect(mserd)"
	if `h'>0 local bw "h(`h') b(`b')"
	local fopt ""
	if "`fuzzy'"!="" local fopt "fuzzy(`fuzzy')"

	quietly rdrobust `varlist' `if', c(0) p(`p') q(`q') kernel(`kernel') ///
		vce(`vce') masspoints(adjust) `bw' `fopt'

	matrix R = (e(tau_cl), e(se_tau_cl), e(pv_cl), ///
	            e(tau_bc), e(se_tau_rb), e(pv_rb), ///
	            e(ci_l_rb), e(ci_r_rb), e(h_l), e(b_l), ///
	            e(N_h_l)+e(N_h_r), e(h_r), e(b_r))

	assert !missing(R[1,1],R[1,2],R[1,3],R[1,4],R[1,5],R[1,6])

	return matrix results = R
end



* Write a numeric matrix to LaTeX. Row labels and formats are supplied
* by the analysis, not determined by this formatting function.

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



**# 2. Replication and modern RD inference.
*===============================================================================

use "${DATA}/estimates_marshall_original.dta", clear

matrix M = J(9,3,.)

foreach target in FS RF IV {
	local i = cond("`target'"=="FS",1,cond("`target'"=="RF",3,5))
	local scale = cond("`target'"=="FS",1,100)
	quietly summarize estimate if estimand=="`target'", meanonly
	matrix M[`i',1] = `scale'*r(mean)
	quietly summarize se if estimand=="`target'", meanonly
	matrix M[`i'+1,1] = `scale'*r(mean)
}
quietly summarize p if estimand=="IV", meanonly
matrix M[7,1] = r(mean)
quietly summarize N if estimand=="IV", meanonly
matrix M[9,1] = r(mean)
matrix M[8,1] = 14.736


use "${DATA}/marshall_vote_choice.dta", clear
assert _N==24439
assert !missing(con,leave,running)

local H = 14.736

* Fixed historical bandwidth and MSE-optimal bandwidth for the fuzzy
* target. Use the same estimation and bias bandwidths for FS and RF.

forvalues j=2/3 {

	local opt "h(`H') b(`H')"
	if `j'==3 local opt ""

	marshall_rd con running, p(1) kernel(triangular) fuzzy(leave) `opt'
	matrix IV = r(results)
	local h = IV[1,9]
	local b = IV[1,10]
	assert abs(IV[1,12]-`h')<1e-8 & abs(IV[1,13]-`b')<1e-8

	marshall_rd leave running, p(1) kernel(triangular) h(`h') b(`b')
	matrix FS = r(results)
	marshall_rd con running, p(1) kernel(triangular) h(`h') b(`b')
	matrix RF = r(results)

	matrix M[1,`j'] = FS[1,4]
	matrix M[2,`j'] = FS[1,5]
	matrix M[3,`j'] = 100*RF[1,4]
	matrix M[4,`j'] = 100*RF[1,5]
	matrix M[5,`j'] = 100*IV[1,4]
	matrix M[6,`j'] = 100*IV[1,5]
	matrix M[7,`j'] = IV[1,6]
	matrix M[8,`j'] = `h'
	matrix M[9,`j'] = IV[1,11]
	local bias`j' = `b'
}

matrix list M


* Nearest-neighbour variance estimates for the existing discussion in
* Section 6.1. The published table continues to use HC0 throughout.

foreach mode in fixed mserd {

	local opt "h(`H') b(`H')"
	if "`mode'"=="mserd" local opt ""

	marshall_rd con running, p(1) kernel(triangular) fuzzy(leave) vce(nn) `opt'
	matrix NN = r(results)
	local h = NN[1,9]
	local b = NN[1,10]
	marshall_rd con running, p(1) kernel(triangular) vce(nn) h(`h') b(`b')
	matrix NN_RF = r(results)
	marshall_rd leave running, p(1) kernel(triangular) vce(nn) h(`h') b(`b')
	matrix NN_FS = r(results)
	display as text "Nearest-neighbour inference: `mode' (FS, RF, IV)"
	matrix list NN_FS
	matrix list NN_RF
	matrix list NN
}


* Preserve the manuscript layout, including parentheses for SEs.

local bs = char(92)
tempname tex
file open `tex' using "${MOUT}/tables/table_marshall_modern.tex", write text replace
file write `tex' "`bs'begin{table}[htbp]`bs'centering`bs'footnotesize" _n ///
	"`bs'caption{Replication and re-estimation of Marshall (2016)}`bs'label{tab:marshall-modern}" _n ///
	"`bs'begin{tabular}{lccc}`bs'toprule" _n ///
	" & Original & RBC: fixed h & RBC: MSE-optimal h `bs'`bs'" _n "`bs'midrule" _n
local labels `" "First stage (years)" "ITT (pp)" "IV (pp/year)" "'
forvalues i=1/3 {
	local row = 2*`i'-1
	local name : word `i' of `labels'
	local fmt "%9.2f"
	if `i'==1 local fmt "%9.3f"
	file write `tex' "`name'"
	forvalues j=1/3 {
		file write `tex' " & " `fmt' (M[`row',`j'])
	}
	file write `tex' " `bs'`bs'" _n
	forvalues j=1/3 {
		file write `tex' " & (" `fmt' (M[`row'+1,`j']) ")"
	}
	file write `tex' " `bs'`bs'" _n
}
file write `tex' "IV p-value & " %9.3f (M[7,1]) " & " %9.3f (M[7,2]) " & " %9.3f (M[7,3]) " `bs'`bs'" _n
file write `tex' "Bandwidth h & " %9.3f (M[8,1]) " & " %9.3f (M[8,2]) " & " %9.3f (M[8,3]) " `bs'`bs'" _n
file write `tex' "Bias bandwidth b & -- & " %9.3f (`bias2') " & " %9.3f (`bias3') " `bs'`bs'" _n
file write `tex' "Observations & " %9.0fc (M[9,1]) " & " %9.0fc (M[9,2]) " & " %9.0fc (M[9,3]) " `bs'`bs'" _n
file write `tex' "`bs'bottomrule`bs'end{tabular}" _n ///
	"`bs'par`bs'smallskip`bs'begin{minipage}{.96`bs'linewidth}`bs'footnotesize" _n ///
	"`bs'emph{Notes:} Local linear RD, triangular kernel, HC0 variance, quadratic bias correction. Original estimates conditional on the historical bandwidth. ITT and IV in percentage points and percentage points per year, respectively." _n ///
	"`bs'end{minipage}`bs'end{table}" _n
file close `tex'



**# 3. Bandwidth sensitivity.
*===============================================================================

* The extra 0.01 ensures positive kernel weight at the integer endpoints.
* Use b=h in every specification. Do not select new bandwidths.

local windows ""
forvalues h=4/24 {
	local width = `h'+.01
	local windows "`windows' `width'"
	if `h'==14 local windows "`windows' 14.736"
}

matrix BW = J(22,10,.)
local rows ""
local i=1

foreach h of local windows {

	marshall_rd con running, p(1) kernel(triangular) h(`h') b(`h')
	matrix RF = r(results)
	marshall_rd leave running, p(1) kernel(triangular) h(`h') b(`h')
	matrix FS = r(results)
	marshall_rd con running, p(1) kernel(triangular) h(`h') b(`h') fuzzy(leave)
	matrix IV = r(results)

	matrix row = (100*RF[1,1],100*RF[1,4],100*RF[1,5], ///
	                    FS[1,1],FS[1,4],FS[1,5], ///
	                    100*IV[1,1],100*IV[1,4],100*IV[1,5],RF[1,11])

	matrix BW[`i',1] = row
	local row : display %6.3f `h'
	local rows "`rows' `row'"
	local ++i
}

matrix list BW
marshall_table BW, file(bandwidth) title("Bandwidth sensitivity: first stage, reduced form and IV") ///
	label(tab:app-marshall-bandwidth) header("h & RF & RBC & SE & FS & RBC & SE & IV & RBC & SE & N") ///
	rows("`rows'") formats("%9.2f %9.2f %9.2f %9.2f %9.2f %9.2f %9.2f %9.2f %9.2f %9.0f") ///
	notes("Conventional estimate, bias-corrected estimate and robust SE in each group. RF and IV in percentage points; FS in years. b=h.")



* Bandwidth sensitivity figure, without the discarded curvature panel.

preserve
	clear
	svmat double BW
	gen double h=.
	local i=1
	foreach width of local windows {
		replace h=`width' in `i'
		local ++i
	}
	gen double lo=BW2-invnormal(.975)*BW3
	gen double hi=BW2+invnormal(.975)*BW3

	twoway (rarea lo hi h, color("100 100 100%40")) ///
	       (connected BW2 h, lcolor(black) mcolor(black) msymbol(O)) ///
	       (line BW1 h, lcolor(black) lpattern(dash)), ///
	       yline(0, lcolor(black) lpattern(shortdash_dot)) xline(14.736, lpattern(dot)) ///
	       xtitle("Bandwidth (years)") ytitle("ITT (percentage points)") ///
	       legend(order(2 "Bias-corrected (95% robust CI)" 3 "Conventional") position(6) ) ///
	       graphregion(color(white))
	graph export "${MOUT}/figures/figure_marshall_sensitivity.pdf", replace
restore



**# 4. Kernel and polynomial order.
*===============================================================================

matrix F = J(9,6,.)
local rows ""
local i=1

foreach kernel in triangular uniform epanechnikov {
	forvalues p=1/3 {
		marshall_rd con running, p(`p') kernel(`kernel') h(`H') b(`H')
		matrix R = r(results)
		matrix row = (`p',100*R[1,1],100*R[1,2],100*R[1,4],100*R[1,5],R[1,6])
		matrix F[`i',1] = row
		local rows "`rows' `kernel'"
		local ++i
	}
}

marshall_table F, file(functional) title("Reduced-form sensitivity to kernel and polynomial order") ///
	label(tab:app-marshall-functional) header("Kernel & p & ITT & SE & RBC ITT & Robust SE & p") ///
	rows("`rows'") formats("%3.0f %9.2f %9.2f %9.2f %9.2f %9.3f") ///
	notes("Effects and SEs in percentage points; fixed h=b=14.736 years. Last column is the RBC p-value.")



**# 5. Donut specifications.
*===============================================================================

* Remove k cohorts on the designated side(s). The first post-reform
* cohort is running=0. The historical bandwidth remains fixed.

matrix D = J(15,7,.)
local rows ""
local i=1

foreach side in pre post symmetric {
	forvalues k=0/4 {

		preserve
			if "`side'"!="post" drop if running<0 & running>=-`k'
			if "`side'"!="pre"  drop if running>=0 & running<`k'

			marshall_rd con running, p(1) kernel(triangular) h(`H') b(`H')
			matrix RF = r(results)
			marshall_rd leave running, p(1) kernel(triangular) h(`H') b(`H')
			matrix FS = r(results)
		restore

		matrix row = (`k',100*RF[1,1],100*RF[1,2],100*RF[1,4],100*RF[1,5],FS[1,1],FS[1,2])

		matrix D[`i',1] = row
		local rows "`rows' `side'"
		local ++i
	}
}

marshall_table D, file(donut) title("Sensitivity to excluding cohorts at the reform threshold") ///
	label(tab:app-marshall-donut) header("Side & k & ITT & SE & RBC ITT & Robust SE & FS & SE") ///
	rows("`rows'") formats("%3.0f %9.2f %9.2f %9.2f %9.2f %9.3f %9.3f") ///
	notes("k cohorts omitted on each indicated side; bandwidth fixed at 14.736. ITT in percentage points; first stage in years.")



**# 6. Alternative calendar-year cutoff.
*===============================================================================

* Keep the historical calendar-year support window before shifting the
* cutoff, as in the previous analysis. These are sensitivity exercises,
* not alternative definitions of true institutional eligibility.
* Part 12 will combine these estimates with the corresponding panel fits.

preserve
	tempfile alignment
	tempname handle
	postfile `handle' str12 specification str8 outcome double h conventional rbc se p ///
		using `alignment', replace

	foreach h in 5.01 7.01 14.736 {
		foreach spec in mixed_right mixed_left omit_mixed {
			use "${DATA}/marshall_vote_choice.dta", clear
			keep if abs(running)<`h'
			if "`spec'"=="omit_mixed" drop if running==0
			gen double x = running-("`spec'"=="mixed_left")

			foreach y in con leave {
				marshall_rd `y' x, p(1) kernel(triangular) h(`h') b(`h')
				matrix R = r(results)
				post `handle' ("`spec'") ("`y'") (`h') (R[1,1]) (R[1,4]) (R[1,5]) (R[1,6])
			}
		}
	}
	postclose `handle'
	use `alignment', clear
	save "${DATA}/marshall_alignment.dta", replace
restore



**# 7. Influence of individual birth cohorts.
*===============================================================================

* Omit one cohort at a time, with h=b unchanged.

preserve
	tempfile influence
	tempname handle
	postfile `handle' int year str2 target double conventional se rbc robustse using `influence', replace

	levelsof running if abs(running)<`H', local(cohorts)
	foreach a of local cohorts {
		foreach target in RF FS IV {
			local y con
			local opt ""
			if "`target'"=="FS" local y leave
			if "`target'"=="IV" local opt "fuzzy(leave)"

			marshall_rd `y' running if running!=`a', p(1) kernel(triangular) h(`H') b(`H') `opt'
			matrix R = r(results)
			post `handle' (`a'+1947) ("`target'") (R[1,1]) (R[1,2]) (R[1,4]) (R[1,5])
		}
	}
	postclose `handle'
	use `influence', clear

	gen double lo = rbc-invnormal(.975)*robustse
	gen double hi = rbc+invnormal(.975)*robustse
	gen double clo = conventional-invnormal(.975)*se
	gen double chi = conventional+invnormal(.975)*se
	gen double year2 = year+.20
	foreach target in FS RF IV {
		twoway (rcap lo hi year if target=="`target'", lcolor(black)) ///
		       (scatter rbc year if target=="`target'", mcolor(black)) ///
		       (rcap clo chi year2 if target=="`target'", lcolor(gs8)) ///
		       (scatter conventional year2 if target=="`target'", mcolor(gs8) msymbol(Oh)), ///
		       yline(0, lpattern(dash)) title("`target'") xtitle("Omitted year aged 14") ///
		       legend(order(2 "RBC" 4 "Conventional") rows(1) position(6) ring(1) size(small)) ///
		       xlabel(1935(5)1960, labsize(small)) graphregion(color(white)) name(g`target', replace)
	}
	graph combine gRF gFS gIV, cols(1) xcommon xsize(7) ysize(9) graphregion(color(white))
	graph export "${MOUT}/figures/cohort_influence.pdf", replace
restore



**# 8. Placebo discontinuities.
*===============================================================================

* Windows must lie entirely on one side of the actual reform threshold
* and within years aged 14 of 1925--1970. Holm adjustment is across both
* bandwidths, separately for conventional and robust inference.

preserve
	tempfile placebo
	tempname handle
	postfile `handle' double h int cutoff byte robust double estimate p actual using `placebo', replace

	foreach h in 5.01 7.01 {
		marshall_rd con running, p(1) kernel(triangular) h(`h') b(`h')
		matrix A = r(results)

		forvalues year=1925/1970 {
			if `year'-`h'<1925 | `year'+`h'>1970 continue
			if !(`year'+`h'<1947 | `year'-`h'>1947) continue

			gen double x = running+1947-`year'
			marshall_rd con x, p(1) kernel(triangular) h(`h') b(`h')
			matrix R = r(results)
			drop x

			post `handle' (`h') (`year') (0) (R[1,1]) (R[1,3]) (A[1,1])
			post `handle' (`h') (`year') (1) (R[1,4]) (R[1,6]) (A[1,4])
		}
	}
	postclose `handle'
	use `placebo', clear
	assert !missing(p,estimate)
	assert _N==76

	bysort robust (p): gen double holm = min(1,(_N-_n+1)*p)
	by robust: replace holm = max(holm,holm[_n-1]) if _n>1
	gen byte extreme = abs(estimate)>=abs(actual)
	gen byte reject = holm<.05

	matrix PL = J(4,6,.)
	local rows `" "5.01 & RBC" "5.01 & conventional" "7.01 & RBC" "7.01 & conventional" "'
	local i=1
	foreach h in 5.01 7.01 {
		foreach robust in 1 0 {
			quietly summarize estimate if abs(h-`h')<1e-8 & robust==`robust', meanonly
			matrix PL[`i',1] = r(N)
			matrix PL[`i',3] = 100*r(min)
			matrix PL[`i',4] = 100*r(max)
			quietly summarize actual if abs(h-`h')<1e-8 & robust==`robust', meanonly
			matrix PL[`i',2] = 100*r(mean)
			quietly count if abs(h-`h')<1e-8 & robust==`robust' & extreme
			matrix PL[`i',5] = r(N)
			quietly count if abs(h-`h')<1e-8 & robust==`robust' & reject
			matrix PL[`i',6] = r(N)
			local ++i
		}
	}
	* Row labels have two cells, so use an explicit writer for this table.
	local bs = char(92)
	tempname tex
	file open `tex' using "${MOUT}/tables/placebo.tex", write text replace
	file write `tex' "`bs'begin{table}[htbp]`bs'centering`bs'footnotesize" _n ///
		"`bs'caption{Placebo discontinuities in Conservative voting}`bs'label{tab:app-marshall-placebo}" _n ///
		"`bs'begin{adjustbox}{max width=`bs'linewidth}`bs'begin{tabular}{llrrrrrr}`bs'toprule" _n ///
		"h & Inference & N & Actual & Min. & Max. & At least as extreme & Holm rej. `bs'`bs'" _n "`bs'midrule" _n
	forvalues i=1/4 {
		local name : word `i' of `rows'
		file write `tex' "`name' & " %4.0f (PL[`i',1]) " & " %9.2f (PL[`i',2]) ///
			" & " %9.2f (PL[`i',3]) " & " %9.2f (PL[`i',4]) ///
			" & " %4.0f (PL[`i',5]) " & " %4.0f (PL[`i',6]) " `bs'`bs'" _n
	}
	file write `tex' "`bs'bottomrule`bs'end{tabular}`bs'end{adjustbox}" _n ///
		"`bs'par`bs'smallskip`bs'begin{minipage}{.96`bs'linewidth}`bs'footnotesize" _n ///
		"`bs'emph{Notes:} Estimates in percentage points. N counts placebo cutoffs. Holm adjustment across both bandwidths within inference type. These are descriptive comparisons, not randomisation tests." _n ///
		"`bs'end{minipage}`bs'end{table}" _n
	file close `tex'
restore



**# 9. Continuous and discontinuous natural cubic splines.
*===============================================================================

* Weighted cohort means; natural spline degrees of freedom 2--5.
* Knots are fixed at equally spaced empirical quantiles of the cohort
* support (R type 7), not recomputed when a cohort is left out.
* The natural-spline basis below spans the same function space as ns().

preserve
	keep if abs(running)<`H'
	collapse (mean) y=con (count) n=con, by(running)
	sort running

	mata:
	    x = st_data(.,"running")
	    y = st_data(.,"y")
	    w = st_data(.,"n")
	    n = rows(x)
	    a = x[1]
	    b = x[n]
	    S = J(4,3,.)

	    for (df=2; df<=5; df++) {
	        X = J(n,1,1), x
	        // Natural cubic spline: subtract the reference truncated cubic.
	        t = 1+(n-1)*(df-1)/df
	        kref = x[floor(t)] + (t-floor(t))*(x[ceil(t)]-x[floor(t)])
	        ref = (rowmax((x:-kref,J(n,1,0))):^3 :- rowmax((x:-b,J(n,1,0))):^3)/(b-kref)
	        for (j=0; j<df-1; j++) {
	            t = 1+(n-1)*j/df
	            k = x[floor(t)] + (t-floor(t))*(x[ceil(t)]-x[floor(t)])
	            d = (rowmax((x:-k,J(n,1,0))):^3 :- rowmax((x:-b,J(n,1,0))):^3)/(b-k)
	            X = X, (d-ref)
	        }
	        for (jump=0; jump<=1; jump++) {
	            W = X
	            if (jump) W = W, (x:>=0)
	            beta = qrsolve(W:*sqrt(w),y:*sqrt(w))
	            cv = J(n,1,.)
	            for (i=1; i<=n; i++) {
	                keep = (1::n):!=i
	                Wi = select(W,keep)
	                wi = select(w,keep)
	                yi = select(y,keep)
	                cv[i] = W[i,.]*qrsolve(Wi:*sqrt(wi),yi:*sqrt(wi))
	            }
	            S[df-1,jump+1] = 100*sqrt(sum(w:*(y-cv):^2)/sum(w))
	            if (jump) S[df-1,3] = 100*beta[rows(beta)]
	        }
	    }
	    st_matrix("S",S)
	end
	matrix list S
restore

marshall_table S, file(splines) title("Predictive comparison of continuous and discontinuous splines") ///
	label(tab:app-marshall-splines) header("Spline df & Continuous RMSE & Jump RMSE & Jump estimate") ///
	rows("2 3 4 5") formats("%9.2f %9.2f %9.2f") ///
	notes("Leave-one-cohort-out prediction errors and discontinuity estimates in percentage points. Descriptive comparisons, not causal tests.")



**# 10. Reduced-form RD plot.
*===============================================================================

* Same sample, bandwidth, local-linear fits and evenly spaced
* mimicking-variance bins as in the previous R implementation.

rdplot con running if abs(running)<`H', c(0) p(1) h(`H' `H') ///
	kernel(triangular) binselect(esmv) masspoints(adjust) ci(95) ///
	graph_options(xtitle("Year aged 14 relative to 1947") ///
	              ytitle("Conservative vote share") graphregion(color(white)))

graph export "${MOUT}/figures/itt_rdplot_fixed.pdf", replace

display as result "Marshall robustness analysis complete."
