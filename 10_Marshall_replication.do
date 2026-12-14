/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 10: Replication of Marshall (2016)

	Reproduce the headline Table 1 estimates using the supplied BES
	replication data and the published bandwidth. The original Stata
	code is preserved separately, without modification.
*/

version 16.0
clear all
set more off

global MARSHALL "`c(pwd)'/Marshall_data"
global DATA     "`c(pwd)'/data"
global TABLES   "`c(pwd)'/tables"

capture mkdir "${DATA}"
capture mkdir "${TABLES}"
capture mkdir "${TABLES}/marshall"



**# 1. The original vote-choice sample.
*===============================================================================

* Marshall's treatment is years of schooling (leave), not a binary
* indicator of remaining in school until age 15.
* The supplied data already contain the original survey harmonisation.

use "${MARSHALL}/UK Election Data Replication.dta", clear

keep if vote_choice_sample == 1
assert _N == 24439
assert yearat14 == birthyear + 14
assert min15 == (yearat14 >= 1947)



* Retain the full vote-choice sample for subsequent robustness analyses.
* Do not restrict it permanently to the original bandwidth.

capture drop running eligible
gen double running  = yearat14 - 1947
gen byte   eligible = running >= 0 if !missing(running)

label variable running  "Years from Marshall's cutoff (calendar 1933)"
label variable eligible "Marshall's calendar-year eligibility indicator"

save "${DATA}/marshall_vote_choice.dta", replace



**# 2. Original local-linear specification.
*===============================================================================

* We condition on Marshall's published Imbens--Kalyanaraman bandwidth.
* We do not reproduce the historical bandwidth selector itself.
* The triangular kernel gives zero weight outside the bandwidth.

local h = 14.736

keep if !missing(con,leave,running)
keep if abs(running) < `h'
assert _N == 11068

gen double weight = 1 - abs(running)/`h'
gen double interaction = eligible*running



* Display the conventional local-linear fits. Stata regress uses an
* HC1 finite-sample adjustment with vce(robust). The calculation below
* reproduces the unadjusted HC0 covariance used in our archived replication.

regress leave eligible running interaction [aw=weight], vce(robust)
regress con   eligible running interaction [aw=weight], vce(robust)



**# 3. First stage, reduced form and fuzzy RD ratio.
*===============================================================================

* Estimate both equations on exactly the same observations and weights.
* A maps outcomes into weighted least-squares coefficients.
* V is the joint HC0 covariance of the two estimated discontinuities.
* The delta method for RF/FS must account for their covariance.

mata:

    X = st_data(., ("eligible", "running", "interaction"))
    X = J(rows(X), 1, 1), X
    Y = st_data(., ("con", "leave"))
    w = st_data(., "weight")

    A = invsym(quadcross(X, w, X)) * (X :* w)'
    B = A * Y
    E = Y - X * B

    S = E :* A[2,.]'
    V = quadcross(S, S)

    rf = B[2,1]
    fs = B[2,2]
    iv = rf/fs

    g = (1/fs \ -rf/fs^2)

    estimate = (fs \ rf \ iv)
    se       = (sqrt(V[2,2]) \ sqrt(V[1,1]) \ sqrt(g' * V * g))

    M = (estimate, se, 2*normal(-abs(estimate:/se)),
         estimate :- 1.96*se, estimate :+ 1.96*se,
         J(3,1,rows(X)))

    st_matrix("M", M)

end

matrix rownames M = FS RF IV
matrix colnames M = estimate se p ci_low ci_high N
matrix list M, format(%12.8f)



* Check against the archived fixed-bandwidth replication.
* These values are validation targets, not inputs to estimation.

assert abs(M[1,1] - .381290849945083) < 1e-6
assert abs(M[2,1] - .044126413898154) < 1e-6
assert abs(M[3,1] - .115729013440814) < 1e-6

assert abs(M[1,2] - .0756371233966795) < 1e-6
assert abs(M[2,2] - .0201484554092847) < 1e-6
assert abs(M[3,2] - .0555268813574497) < 1e-6

display as result "First-stage F (squared robust t): " (M[1,1]/M[1,2])^2



**# 4. Save the estimates for the comparison with modern RD inference.
*===============================================================================

* Part 11 will use these results as the conventional column of the
* manuscript's modern RD comparison table. Do not round the estimates.

clear
svmat double M, names(col)

gen str2 estimand = ""
replace estimand = "FS" in 1
replace estimand = "RF" in 2
replace estimand = "IV" in 3

gen double bandwidth = `h'
order estimand bandwidth estimate se p ci_low ci_high N
isid estimand
save "${DATA}/estimates_marshall_original.dta", replace



**# 5. Replication benchmark table.
*===============================================================================

* This is a standalone verification table, not an additional manuscript
* exhibit. Part 11 will produce the combined original/modern RD table.

local bs = char(92)
tempname tex
file open `tex' using "${TABLES}/marshall/original_replication.tex", write replace text

file write `tex' "`bs'begin{table}[htbp]" _n "`bs'centering" _n
file write `tex' "`bs'caption{Replication of Marshall (2016): conventional local-linear estimates}" _n
file write `tex' "`bs'label{tab:marshall-original-replication}" _n
file write `tex' "`bs'begin{tabular}{lrrrr}" _n "`bs'hline`bs'hline" _n
file write `tex' "Parameter & Estimate & SE & p-value & N `bs'`bs'" _n "`bs'midrule" _n

local labels `" "First stage (years of schooling)" "Reduced form (Conservative voting)" "IV (effect per year of schooling)" "'

forvalues i = 1/3 {

    local name : word `i' of `labels'
    file write `tex' "`name' & " %9.3f (M[`i',1]) " & " %9.3f (M[`i',2]) ///
        " & " %9.3f (M[`i',3]) " & " %9.0f (M[`i',6]) " `bs'`bs'" _n
}

file write `tex' "`bs'hline`bs'hline" _n "`bs'end{tabular}" _n
file write `tex' "`bs'par`bs'smallskip`bs'begin{minipage}{0.9`bs'linewidth}`bs'footnotesize" _n
file write `tex' "`bs'emph{Notes:} Original vote-choice sample; triangular kernel; fixed bandwidth 14.736 years. Conventional local-linear estimates, HC0 standard errors, and delta-method inference for the fuzzy RD ratio. The historical bandwidth selector is not rerun." _n
file write `tex' "`bs'end{minipage}" _n "`bs'end{table}" _n
file close `tex'

display as result "Marshall replication complete."
