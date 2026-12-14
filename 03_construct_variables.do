/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Part 3: Construction of the analytical variables

	Run after 02_compile_data.do, from the replication folder.
	No estimation or table production is carried out here.
	All datasets produced by this file must remain private.

	Source: validated shared/code/01_data_preparation.do and
	01_main_RBC/code/07_ncds_descriptive_audited.do.
*/

version 16.0
clear all
set more off
set seed 25112026

global DATA "`c(pwd)'/data"


**# 0. Functions used in this file.
*===============================================================================

capture program drop standardize_var
program define standardize_var
	// Declare the syntax for the program
	syntax varlist(min=1 max=1) [if] [in], BYVAR(varname) NEWVAR(string)

	// Parse the input

	sum `varlist'
	sum `byvar'
	tempvar y

	gen `y'= .
	sum `y'

	levelsof `byvar', local(levels)
	foreach level of local levels {
		summarize `varlist' if `byvar' == `level'
		local mu = r(mean)
		local sd = r(sd)

		quietly replace `y' = (`varlist' - `mu') / `sd' if `byvar' == `level'

	}

	gen `newvar' = `y'


end
capture program drop make_modal
program define make_modal
	syntax varlist(min=1 max=1) , newname(string) codes(numlist)

	* Turn numlist into a comma-separated string
	local clist : subinstr local codes " " ",", all

	* Indicator = 1 if value is in list, 0 otherwise
	gen byte __tmp = inlist(`varlist', `clist')
	replace __tmp = . if `varlist' < 0 | missing(`varlist')

	* Person-level modal behaviour
	bysort pidp: egen `newname' = mode(__tmp)
	replace `newname' = . if missing(`newname')

	drop __tmp
end



capture program drop make_mean
program define make_mean
	syntax varlist(min=1 max=1) , newname(string) codes(numlist)

	* Turn numlist into a comma-separated string
	local clist : subinstr local codes " " ",", all

	* Indicator = 1 if value is in list, 0 otherwise
	gen byte __tmp = inlist(`varlist', `clist')
	replace __tmp = . if `varlist' < 0 | missing(`varlist')

	* Person-level mean behaviour
	bysort pidp: egen `newname' = mean(__tmp)
	replace `newname' = . if missing(`newname')

	drop __tmp
end
* Recover the earliest valid respondent-level parental history across waves.
* Valid: 1 working, 2 not working, 3 deceased, 4 absent/unknown.
* Negative BHPS/UKHLS survey codes are missing, NOT zero.
* Chronology: BHPS 1-18 followed by UKHLS 1-12 (wave_t 19+).
* Conflicting valid reports are audited; earliest valid report takes priority.
capture program drop recover_parental_history
program define recover_parental_history
	version 16.0
	foreach item in maju paju {
		confirm numeric variable `item'
		tempvar valid_wave first_wave chosen person_code lo hi tag
		gen int `valid_wave' = wave_t if inrange(`item',1,4)
		bysort pidp: egen int `first_wave' = min(`valid_wave')
		gen byte `chosen' = `item' if wave_t==`first_wave' & !missing(`first_wave')
		bysort pidp: egen byte `person_code' = max(`chosen')
		bysort pidp: egen byte `lo' = min(cond(inrange(`item',1,4),`item',.))
		bysort pidp: egen byte `hi' = max(cond(inrange(`item',1,4),`item',.))
		egen byte `tag' = tag(pidp)
		quietly count if `tag' & !missing(`person_code')
		display as text "Parental history `item': persons with valid response = " as result r(N)
		quietly count if `tag' & !missing(`lo',`hi') & `lo'!=`hi'
		display as text "Parental history `item': persons with discordant valid responses = " as result r(N)
		replace `item' = `person_code'
	}
end


**# 1. Political affiliation, voting and interest in politics.
*===============================================================================

use "${DATA}/all_waves_compiled.dta", clear
isid pidp wave_t
xtset pidp wave_t

* Modal behaviour: negative codes and missing responses excluded; ties missing.
make_modal vote6, newname(noInterestedPolitics) codes(3 4)
make_modal vote4, newname(mostlyLabour) codes(2)
make_modal vote4, newname(mostlyConservative) codes(1)
make_modal vote4, newname(mostlyLeft) codes(2 4 5 6 8 11)
make_modal vote4, newname(mostlyRight) codes(1 7 10 12 13 14)
make_modal vote4, newname(mostlyCentrist) codes(3 9)

make_modal vote8, newname(voted_mostlyLabour) codes(2)
make_modal vote8, newname(voted_mostlyConservative) codes(1)
make_modal vote8, newname(voted_mostlyLeft) codes(2 4 5 6 8 11)
make_modal vote8, newname(voted_mostlyRight) codes(1 7 10 12 13 14)
make_modal vote8, newname(voted_mostlyCentrist) codes(3 9)


make_mean vote4, newname(onAverageLeft) codes(2 4 5 6 8 11)
make_mean vote4, newname(onAverageRight) codes(1 7 10 12 13 14)


**# 2. Individual characteristics and school-leaving behaviour.
*===============================================================================

* Fix doby (sometimes missing)
capture confirm variable doby_dv
if _rc {
	di as error "doby_dv unavailable: birth-year harmonisation failed"
	exit 111
}
replace doby_dv = . if doby_dv < 0
bysort pidp: egen doby_fix = max(doby_dv)

* Fix sex
bysort pidp: egen sex_fix = max(sex)

gen female = sex_fix == 2
replace female = . if sex_fix <0

* Leaving age (no instrument)

bysort pidp: egen schleavingage = max(scend)
replace schleavingage = . if schleavingage <0

gen dropAt14 = schleavingage == 14
replace dropAt14 =. if schleavingage ==.

gen dropAt15 = schleavingage == 15
replace dropAt15 =. if schleavingage ==.

gen dropAt16 = schleavingage == 16
replace dropAt16 =. if schleavingage ==.

gen dropAfter16 = schleavingage >16
replace dropAfter16 =. if schleavingage ==.
* Instruments

gen left15=schleavingage >=15
replace left15 =. if schleavingage ==.

gen left16=schleavingage >=16
replace left16 =. if schleavingage ==.


* Unemployed

gen unemployed = (jbstat == 3)
replace unemployed = . if jbstat <0 | jbstat == 97
bysort pidp: egen everunemployed = max(unemployed)

* Ethnicity

bysort pidp: egen ethg = max(race)
bysort pidp: egen ethg2 = max(ethn_dv)
gen ethg3 = max(ethg2, ethg)
bysort pidp: egen aux = max(ethg3)
gen byte white = (aux==1) if !missing(aux)
drop aux

* Place born
gen byte aux = (plbornc>0) if !missing(plbornc) & plbornc>=0
bysort pidp: egen nouk = max(aux)
drop aux

* Parental background: fixed person-level age-14 history.
recover_parental_history
foreach parent in mum dad {
	if "`parent'" == "mum" local v maju
	else local v paju
	* Employment is observed only for living, present parents with a
	* definite working/not-working response (codes 1 and 2).
	* Deceased (3) and absent/unknown (4) are NOT coded as not working.
	gen byte `parent'worked14 = (`v'==1) if inlist(`v',1,2)

	* Death and absence are separately observed among all valid categories.
	* Code 4 means parent not living with respondent, employment unknown.
	gen byte `parent'dead14 = (`v'==3) if inrange(`v',1,4)
	gen byte `parent'away14 = (`v'==4) if inrange(`v',1,4)
}


**# 3. Cognitive outcomes and first eligible election.
*===============================================================================

* Cognition and personality
egen agecat =cut(age_dv), group(10)

gen cgnumability = cgna_dv
replace cgnumability = . if cgnumability<0

gen cgverbfluency = cgvfc_dv
replace cgverbfluency = . if cgverbfluency < 0

egen cgmemory = rowmean(cgwri_dv cgwrd_dv)
replace cgmemory = . if cgmemory <0

standardize_var cgnumability, byvar(agecat) newvar(numability_sd)
standardize_var cgmemory, byvar(agecat) newvar(memory_sd)
standardize_var cgverbfluency, byvar(agecat) newvar(verbfluency_sd)

bysort pidp: egen cg_num = mean(numability_sd)
bysort pidp: egen cg_vrb = mean(verbfluency_sd)
bysort pidp: egen cg_mem = mean(memory_sd)

gen cg_num_dis = cg_num >0 & cg_num !=.
replace cg_num_dis=. if cg_num ==.

gen cg_vrb_dis = cg_vrb >0 & cg_vrb !=.
replace cg_vrb_dis = . if cg_vrb==.

gen cg_mem_dis = cg_mem >0 & cg_mem !=.
replace cg_mem_dis =. if cg_mem ==.

* Income block removed: income is not an outcome in this paper.

* Create variable to store first eligible election
gen first_election = .

* Step 2: Assign first general election based on year of birth and voting age rules
replace first_election = 1900 if missing(first_election) & doby_fix <= 1879  // age 21 by 1900
replace first_election = 1906 if missing(first_election) & doby_fix <= 1885
replace first_election = 1910 if missing(first_election) & doby_fix <= 1889
replace first_election = 1918 if missing(first_election) & doby_fix <= 1897  // men 21, women 30+
replace first_election = 1922 if missing(first_election) & doby_fix <= 1901
replace first_election = 1923 if missing(first_election) & doby_fix <= 1902
replace first_election = 1924 if missing(first_election) & doby_fix <= 1903
replace first_election = 1929 if missing(first_election) & doby_fix <= 1908  // men & women 21+
replace first_election = 1931 if missing(first_election) & doby_fix <= 1910
replace first_election = 1935 if missing(first_election) & doby_fix <= 1914
replace first_election = 1945 if missing(first_election) & doby_fix <= 1924
replace first_election = 1950 if missing(first_election) & doby_fix <= 1929
replace first_election = 1951 if missing(first_election) & doby_fix <= 1930
replace first_election = 1955 if missing(first_election) & doby_fix <= 1934
replace first_election = 1959 if missing(first_election) & doby_fix <= 1938
replace first_election = 1964 if missing(first_election) & doby_fix <= 1943
replace first_election = 1966 if missing(first_election) & doby_fix <= 1945
replace first_election = 1970 if missing(first_election) & doby_fix <= 1952  // voting age lowered to 18
replace first_election = 1974 if missing(first_election) & doby_fix <= 1956
replace first_election = 1979 if missing(first_election) & doby_fix <= 1961
replace first_election = 1983 if missing(first_election) & doby_fix <= 1965
replace first_election = 1987 if missing(first_election) & doby_fix <= 1969
replace first_election = 1992 if missing(first_election) & doby_fix <= 1974
replace first_election = 1997 if missing(first_election) & doby_fix <= 1979


**# 4. Date of birth.
*===============================================================================

xtset pidp wave_t

replace dobm_dv = . if !inrange(dobm_dv,1,12)
replace dobm = . if !inrange(dobm,1,12)
replace dobm_dv = dobm if missing(dobm_dv) & !missing(dobm)

bysort pidp: gen doby_fwd = doby_fix[1] if !missing(doby_fix[1])
bysort pidp: replace doby_fwd = doby_fix if missing(doby_fwd) & !missing(doby_fix)

bysort pidp: gen dobm_fwd = dobm_dv[1] if !missing(dobm_dv[1])
bysort pidp: replace dobm_fwd = dobm_dv if missing(dobm_fwd) & !missing(dobm_dv)

by pidp (wave_t): gen doby_bwd = doby_fix[_N] if !missing(doby_fix[_N])
by pidp (wave_t): replace doby_bwd = doby_fix if missing(doby_bwd) & !missing(doby_fix)

by pidp (wave_t): gen dobm_bwd = dobm_dv[_N] if !missing(dobm_dv[_N])
by pidp (wave_t): replace dobm_bwd = dobm_dv if missing(dobm_bwd) & !missing(dobm_dv)

gen doby_clean = doby_fix
replace doby_clean = doby_fwd if missing(doby_clean) & !missing(doby_fwd)
replace doby_clean = doby_bwd if missing(doby_clean) & !missing(doby_bwd)
gen dobm_clean = dobm_dv
replace dobm_clean = dobm_fwd if missing(dobm_clean) & !missing(dobm_fwd)
replace dobm_clean = dobm_bwd if missing(dobm_clean) & !missing(dobm_bwd)
drop doby_fwd doby_bwd dobm_fwd dobm_bwd

* Validate date-of-birth components BEFORE collapsing person-waves.
* Negative UKDA codes (-1, -2, -9, etc.) are not calendar months.
* Never use the mean of conflicting birth months: it creates fictitious dates.
quietly count if !missing(dobm_clean) & !inrange(dobm_clean,1,12)
display as text "Invalid birth-month records (person-waves): " as result r(N)
replace dobm_clean = . if !inrange(dobm_clean,1,12) | dobm_clean != floor(dobm_clean)

* Use an observed valid month when all valid reports agree; otherwise leave
* unresolved and exclude from month-based RD rather than arbitrarily assigning.
bysort pidp: egen double __minmonth = min(dobm_clean)
bysort pidp: egen double __maxmonth = max(dobm_clean)
bysort pidp: egen double __minyear  = min(doby_clean)
bysort pidp: egen double __maxyear  = max(doby_clean)
egen byte __oneperson = tag(pidp)
quietly count if __oneperson & !missing(__minmonth,__maxmonth) & __minmonth != __maxmonth
display as text "People with conflicting valid birth months: " as result r(N)
quietly count if __oneperson & !missing(__minyear,__maxyear) & __minyear != __maxyear
display as text "People with conflicting birth years: " as result r(N)
replace dobm_clean = __minmonth if __minmonth == __maxmonth
replace dobm_clean = . if __minmonth != __maxmonth
replace doby_clean = __minyear if __minyear == __maxyear
replace doby_clean = . if __minyear != __maxyear
* Diagnostic: number with no unambiguous month or year.
quietly count if __oneperson & missing(dobm_clean)
display as text "People with no unambiguous birth month: " as result r(N)
drop __minmonth __maxmonth __minyear __maxyear __oneperson


**# 5. Economic and social attitudes.
*===============================================================================

egen byte __parent_answered = rownonmiss(dadworked14 mumdead14 daddead14 mumaway14 dadaway14 mumworked14)
gen byte vulnerable = (dadworked14==0 | mumdead14==1 | daddead14==1 | ///
	mumaway14==1 | dadaway14==1 | mumworked14==0) if __parent_answered>0
drop __parent_answered


* Canonical attitude outcomes: majority agreement on audited five-point scales.
* Valid responses 1--5; 1--2 agreement, 3--5 non-agreement; ties missing.
local items shareWealth oneLaw privateEnterprise stateOwned provideJobs strongUnions ///
	britishValues censorship protestAllowed tolerantLives deathPenalty stiffSentences
local raw opsoca opsocb opsocc opsocd opsoce opsocf ///
	opsock opsocl opsocm opsocn opsoco opsocp
local j=0
foreach item of local items {
	local ++j
	local v : word `j' of `raw'
	tempvar valid agrees nv na
	gen byte `valid'=inrange(`v',1,5)
	gen byte `agrees'=inlist(`v',1,2) if `valid'
	bysort pidp: egen int `nv'=total(`valid')
	bysort pidp: egen int `na'=total(`agrees')
	gen byte `item'=(`na'>`nv'/2) if `nv'>0 & `na'!=`nv'/2
	label var `item' "Majority agreement across valid waves; ties missing"
	drop `valid' `agrees' `nv' `na'
}


**# 6. Educational qualifications.
*===============================================================================

* ===========================================================================
* QUALIFICATIONS: historically specific BHPS indicators + harmonised hiqual_dv
* The official dictionaries show detailed qfed* items coded 0=not mentioned,
* 1=qualification mentioned, negative=missing/not administered.
* hiqual_dv codes: 1 degree; 2 other higher; 3 A-level etc;
* 4 GCSE etc; 5 other qualification; 9 no qualification.
* UKHLS has no directly equivalent detailed qfed* items.
* Treat detailed outcomes as BHPS-measured, never assume UKHLS=0.
* ===========================================================================
replace hiqual_dv = . if !inlist(hiqual_dv,1,2,3,4,5,9)
quietly count if source_survey=="UKHLS" & !missing(hiqual_dv)
display as text "UKHLS valid hiqual_dv person-waves: " as result r(N)
if r(N)==0 {
	display as error "FATAL: No UKHLS valid hiqual_dv responses; inspect extraction and labels"
	exit 459
}
bysort pidp: egen double __last_hi_wave = max(cond(!missing(hiqual_dv),wave_t,.))
bysort pidp: egen byte hiqual_person = max(cond(wave_t==__last_hi_wave,hiqual_dv,.))
drop __last_hi_wave

* Common-survey derived classification, using documented category codes.
gen byte noQual = hiqual_person==9 if !missing(hiqual_person)
gen byte hiqual_gcseplus = inlist(hiqual_person,1,2,3,4) if !missing(hiqual_person)
gen byte hiqual_alevelplus = inlist(hiqual_person,1,2,3) if !missing(hiqual_person)
gen byte uniDegree = hiqual_person==1 if !missing(hiqual_person)
label var noQual "No qualifications (harmonised hiqual_dv)"
label var hiqual_gcseplus "Highest qualification GCSE-equivalent or above"
label var hiqual_alevelplus "Highest qualification A-level-equivalent or above"

* Audit of the THREE primary comparable educational outcomes (BHPS + UKHLS).
* Highest-qualification categories are ordered: 1 degree, 2 other higher,
* 3 A-level, 4 GCSE, 5 other, 9 none. Detailed qfed* indicators below
* are retained only as historical BHPS-specific supplementary measures.
assert inlist(hiqual_gcseplus,0,1) if !missing(hiqual_gcseplus)
assert inlist(hiqual_alevelplus,0,1) if !missing(hiqual_alevelplus)
assert hiqual_alevelplus <= hiqual_gcseplus if !missing(hiqual_alevelplus,hiqual_gcseplus)


* Each individual school-qualification item is only measured by BHPS.
* A 1 in any observed wave => ever reported; 0 only with a valid response.
foreach q in qfeda qfedb qfedc qfedf qfedg qfedh {
	replace `q' = . if !inlist(`q',0,1)
	bysort pidp: egen byte ever_`q' = max(`q')
}
gen byte schoolCert47 = ever_qfeda
label var schoolCert47 "Ever reported School Certificate/matriculation (BHPS)"

gen byte gceGrade25 = ever_qfedb
label var gceGrade25 "Any CSE grades 2-5 ever reported (BHPS)"

egen byte __anycse_n = rownonmiss(ever_qfedb ever_qfedc)
gen byte anyCSE = (ever_qfedb==1 | ever_qfedc==1) if __anycse_n>0

egen byte __anyo_n = rownonmiss(ever_qfedf ever_qfedg ever_qfedh)
gen byte gceOlevel = (ever_qfedf==1 | ever_qfedg==1 | ever_qfedh==1) if __anyo_n>0
label var gceOlevel "Any O-level ever reported (BHPS)"

egen byte __anycert_n = rownonmiss(anyCSE gceOlevel)
gen byte anyCSEorOLevel = (anyCSE==1 | gceOlevel==1) if __anycert_n>0
label var anyCSEorOLevel "Any CSE or O-level ever reported (BHPS)"

egen byte __schoolcert_n = rownonmiss(schoolCert47 anyCSE gceOlevel)
gen byte anyHistoricSchoolCert = ///
	(schoolCert47==1 | anyCSE==1 | gceOlevel==1) if __schoolcert_n>0
label var anyHistoricSchoolCert "School Certificate/CSE/O-level ever reported (BHPS)"
drop __anycse_n __anyo_n __anycert_n __schoolcert_n

* Compatibility aliases used in existing published/descriptive code.
gen byte gce25 = gceGrade25
gen byte gceO  = gceOlevel

* Do not use qfedhi or qfhigh as a proxy for possession of an individual
* certificate. They refer to a highest qualification, not all certificates.


**# 7. Person-level data and running variables: 1972.
*===============================================================================

collapse (mean) cg_num cg_vrb cg_mem cg_*_dis female dropAt14 dropAt16 dropAt15 dropAfter16 noInterestedPolitics mostly* left15 left16 nouk white mumworked14 dadworked14 mumdead14 daddead14 mumaway14 dadaway14 everunemployed voted_* vulnerable shareWealth oneLaw privateEnterprise stateOwned provideJobs strongUnions britishValues censorship protestAllowed tolerantLives deathPenalty stiffSentences onAverageLeft onAverageRight ///
	(max) doby_fix first_election noQual gceGrade25 gceOlevel gce25 gceO uniDegree ///
	hiqual_person hiqual_gcseplus hiqual_alevelplus ///
	schoolCert47 anyCSE anyCSEorOLevel anyHistoricSchoolCert ///
	(mean) dobm_clean doby_clean, by(pidp)

* Diagnostics: certification availability in the complete birth-cohort sample.
preserve
	gen byte obs_noqual = !missing(noQual)
	gen byte obs_cse = !missing(gceGrade25)
	gen byte obs_olevel = !missing(gceOlevel)
	gen byte obs_schoolcert = !missing(schoolCert47)
	collapse (count) people=pidp (sum) obs_noqual obs_cse obs_olevel obs_schoolcert
	list, noobs
restore

* Birth months/years are made person-constant before collapse.
* Year-only observations are retained for the calendar-year sensitivity specification.
drop if missing(doby_clean)
assert inrange(dobm_clean,1,12) if !missing(dobm_clean)
assert dobm_clean == floor(dobm_clean) if !missing(dobm_clean)
assert doby_clean == floor(doby_clean)
gen byte birth_month_available = !missing(dobm_clean)
label var birth_month_available "Unambiguous valid month of birth"


* ROSLA (1972): first affected birth month September 1957.
* Three separate measurement resolutions; zero is the first treated cell
* for monthly and school-year specifications. Year-of-birth 1957 is mixed.
* Missing birth month is retained for calendar-year analysis.
gen double month_run_rosla = 12*(doby_clean-1957) + dobm_clean-9 if !missing(doby_clean,dobm_clean)
gen double school_year_run_rosla = doby_clean-1957 - (dobm_clean<9) if !missing(doby_clean,dobm_clean)
* Original manuscript: calendar year 1958 is the first treated-side cell.
* Year 1957 is mixed (Jan-Aug untreated; Sep-Dec treated), classified below zero.
gen double yob_run_rosla = doby_clean-1958 if !missing(doby_clean)
* Alternative convention for sensitivity: mixed 1957 cohort above zero.
gen double yob_run_rosla_1957 = doby_clean-1957 if !missing(doby_clean)
* Additional temporal resolutions, retained for supplementary analysis.
gen double bim_run_rosla = floor(month_run_rosla/2) if !missing(month_run_rosla)
gen double quarter_run_rosla = floor(month_run_rosla/3) if !missing(month_run_rosla)
* Distinguish the real monthly assignment from school-year and birth-year proxies.
gen byte eligible_rosla = month_run_rosla>=0 if !missing(month_run_rosla)
label var month_run_rosla "Months relative to September 1957 (ROSLA)"
label var school_year_run_rosla "September-August school years relative to 1957-58"
label var yob_run_rosla "Calendar birth years relative to 1958 (mixed 1957 below cutoff)"
label var yob_run_rosla_1957 "Alternative calendar coding: 1957 mixed cohort above cutoff"
label var eligible_rosla "ROSLA eligibility by exact birth month"
assert month_run_rosla==0 if doby_clean==1957 & dobm_clean==9
assert month_run_rosla==-1 if doby_clean==1957 & dobm_clean==8
assert school_year_run_rosla==0 if doby_clean==1957 & inrange(dobm_clean,9,12)
assert school_year_run_rosla==-1 if doby_clean==1957 & inrange(dobm_clean,1,8)
assert yob_run_rosla==-1 if doby_clean==1957
assert yob_run_rosla==0 if doby_clean==1958
assert yob_run_rosla_1957==0 if doby_clean==1957
assert yob_run_rosla_1957==yob_run_rosla+1 if !missing(yob_run_rosla)
* Keep previous calendar-season grouping solely for ancillary diagnostics.
gen byte custom_qtr = .
replace custom_qtr = 0 if inlist(dobm_clean,12,1,2)
replace custom_qtr = 1 if inlist(dobm_clean,3,4,5)
replace custom_qtr = 2 if inlist(dobm_clean,6,7,8)
replace custom_qtr = 3 if inlist(dobm_clean,9,10,11)

* Calendar-year compatibility alias.

gen wrong_run = doby_fix - 1958
assert wrong_run==yob_run_rosla if !missing(wrong_run,yob_run_rosla)

char _dta[attitude_definition] "majority_1_5_v2"
isid pidp
save "${DATA}/analysis_1957.dta", replace


**# 8. Running variables: 1947.
*===============================================================================

* Both reforms use the SAME already-collapsed person-level outcomes and
* background characteristics. Never reconstruct the whole panel twice.
* The 1947 running variables are calculated directly from that shared file.
use "${DATA}/analysis_1957.dta", clear

* 1947 school-leaving-age reform: first affected birth month April 1933.
* 1947 school-year and calendar-year cells do NOT have a sharp eligibility
* discontinuity at zero: Sep 1932-Aug 1933 school year and calendar year
* 1933 each contain both eligible and ineligible births. Such estimators
* are aggregation diagnostics, NOT correctly specified sharp/fuzzy RDs.
gen double month_run_reform47 = 12*(doby_clean-1933) + dobm_clean-4 if !missing(doby_clean,dobm_clean)
* School year zero denotes Sep 1932-Aug 1933 (the MIXED school year).
gen double school_year_run_reform47 = doby_clean-1932 - (dobm_clean<9) if !missing(doby_clean,dobm_clean)
* Calendar year zero denotes 1933 (the MIXED calendar birth year).
gen double yob_run_reform47 = doby_clean-1933 if !missing(doby_clean)
* For technical comparisons only: twelve-month bins ANCHORED at April.
gen double annual_run_reform47 = floor(month_run_reform47/12) if !missing(month_run_reform47)
gen double quarter_run_reform47 = floor(month_run_reform47/3) if !missing(month_run_reform47)
gen byte eligible_reform47 = month_run_reform47>=0 if !missing(month_run_reform47)
label var month_run_reform47 "Months relative to April 1933 (1947 reform)"
label var school_year_run_reform47 "School year: zero Sep 1932-Aug 1933, MIXED exposure"
label var yob_run_reform47 "Calendar birth year relative to 1933, MIXED exposure"
label var annual_run_reform47 "April-March annual birth cohorts centred on 1947 reform"
label var eligible_reform47 "1947 reform eligibility by exact birth month"
assert month_run_reform47==0 if doby_clean==1933 & dobm_clean==4
assert month_run_reform47==-1 if doby_clean==1933 & dobm_clean==3
assert school_year_run_reform47==0 if doby_clean==1933 & inrange(dobm_clean,1,8)
assert school_year_run_reform47==1 if doby_clean==1933 & inrange(dobm_clean,9,12)
assert yob_run_reform47==0 if doby_clean==1933
* Check correctly centred annual cohorts on either side of the reform.
assert annual_run_reform47==-1 if doby_clean==1933 & dobm_clean==3
assert annual_run_reform47==0 if doby_clean==1933 & inrange(dobm_clean,4,12)
assert annual_run_reform47==0 if doby_clean==1934 & inrange(dobm_clean,1,3)
assert annual_run_reform47==1 if doby_clean==1934 & dobm_clean==4
assert (annual_run_reform47>=0)==eligible_reform47 if !missing(annual_run_reform47,eligible_reform47)

char _dta[attitude_definition] "majority_1_5_v2"
isid pidp
save "${DATA}/analysis_1933.dta", replace


**# 9. NCDS: socioeconomic background.
*===============================================================================

use "${DATA}/ncds_compiled.dta", clear
isid ncdsid

* Check expected age-16 source variables exist before deriving indicators.
foreach v in n2384 n2393 n2396 n2397 n2471 n1734 n1735 n1736 n2440 n2441 n2741 n2729 {
	confirm numeric variable `v'
}

* ---------------------------------------------------------------------
* 1. SOURCE-CORRECT AGE-16 SES COMPONENTS (binary 1=deprivation)
* ---------------------------------------------------------------------
* Social class: 1=I,2=II,3=III NM,4=III manual,
*               5=IV NM,6=IV manual,7=V,8=unclassified
* Use mother's class only when father's class unavailable; document.
gen byte parent_sc = n2384 if inrange(n2384,1,7)
replace parent_sc = n2393 if missing(parent_sc) & inrange(n2393,1,7)
label var parent_sc "Father/male-head class; mother's if unavailable"

gen byte dep_manual = inlist(parent_sc,4,6,7) if !missing(parent_sc)
label var dep_manual "Manual parental social class (III M, IV M, V)"

* Parent education: n2396/97 are ORDERED CATEGORIES, not ages.
* Categories 1-3 correspond to leaving at/before age 15;
* 4 spans 15-16, therefore ambiguous: classify neither low nor high
* unless the other parent is unambiguously high (>=5).
gen byte fed_cat = n2396 if inrange(n2396,1,10)
gen byte med_cat = n2397 if inrange(n2397,1,10)
egen byte highest_par_educ = rowmax(fed_cat med_cat)
* A higher category from either known parent rules out low parental education.
* Both parents must be observed to classify as low (no missing-to-low).
gen byte dep_lowedu = .
replace dep_lowedu = 0 if highest_par_educ>=5 & !missing(highest_par_educ)
replace dep_lowedu = 1 if fed_cat<=3 & med_cat<=3 & !missing(fed_cat,med_cat)
label var dep_lowedu "Parental education low: both <=15; either high => not low"

* n2471: tenure (1 owner,2 council,3-4 private,5 tied,6 other)
gen byte dep_nonowner = (n2471!=1) if inrange(n2471,1,6)
label var dep_nonowner "Non-owner housing tenure 1974"

* n1734/35 already categorical: 1<=1 person/room,2 >1-1.5,3 >1.5-2,4>2
* Version B fallback only if version A invalid.
gen byte crowd_cat = n1734 if inrange(n1734,1,4)
replace crowd_cat = n1735 if missing(crowd_cat) & inrange(n1735,1,4)
gen byte dep_crowd = (crowd_cat>=2) if !missing(crowd_cat)
label var dep_crowd "Over 1 person per room"

* n1736: 1 sole use of 3; 2 sole use 2; 3 use1/share1; 4 shared/no use
gen byte dep_amen = (n1736>=2) if inrange(n1736,1,4)
label var dep_amen "Fewer than 3 amenities in sole use"

* n2440: 1 yes,2 no,3 don't know,4 other
gen byte dep_fsm = (n2440==1) if inlist(n2440,1,2)
label var dep_fsm "Free school meals in household"

* n2441: 1 yes,2 no,3 uncertain,4 don't know,5 other
gen byte dep_hardship = (n2441==1) if inlist(n2441,1,2)
label var dep_hardship "Serious financial trouble in past year"

local components dep_manual dep_lowedu dep_nonowner dep_crowd dep_amen dep_fsm dep_hardship
* DO NOT interpret a missing component as zero.
egen byte dep_nobs = rownonmiss(`components')
egen byte dep_total_observed = rowtotal(`components')
gen byte ses_deprivation = dep_total_observed if dep_nobs==7
label var ses_deprivation "Seven-item deprivation count; complete cases only (0-7)"
gen double dep_prop_observed = dep_total_observed/dep_nobs if dep_nobs>=5
label var dep_prop_observed "Share of observed deprivation flags, if >=5 observed"

* Explicitly researcher-defined, NOT a standard NCDS class scheme.
gen byte social_class_3 = .
replace social_class_3 = 1 if inlist(parent_sc,1,2)
replace social_class_3 = 2 if inlist(parent_sc,3,5)
replace social_class_3 = 3 if inlist(parent_sc,4,6,7)
label define cls3 1 "I-II" 2 "III/IV nonmanual" 3 "III/IV manual or V"
label values social_class_3 cls3
label var social_class_3 "Researcher grouping of parental RG class"


**# 10. NCDS: proxy for compliers.
*===============================================================================

* n2741 1 yes, 2 no, 3 uncertain, negatives nonresponse
* n2729 1 likely leave at 16, 2 at17, 3 at18+, 4 uncertain
* agelsch 1 left at <=16, 2 at17, 3 at18+
* Restrict denominator to unambiguous yes/no answers and valid leaving.
gen byte proxy_expected = .
replace proxy_expected = (n2741==1 & n2729==1) ///
	if inlist(n2741,1,2) & inrange(n2729,1,3)
label var proxy_expected "Wished leave at 15 and expected leave at 16 (age16)"

gen byte proxy_left_le16 = .
replace proxy_left_le16 = (n2741==1 & agelsch==1) ///
	if inlist(n2741,1,2) & inrange(agelsch,1,3)
label var proxy_left_le16 "Wished leave at 15 and left at <=16 (later report)"

* More precise date-based proxy: children born 3-9 March 1958.
* March 1974 and March 1975 cannot identify exact age without a
* departure day; exclude them from the date-based measure.
* A 1974 Apr-Dec or 1975 Jan-Feb departure implies age exactly 16.
* n4653 is coded as two-digit calendar years (74=1974).
gen byte left_exact16_date = .
replace left_exact16_date = 1 if ///
	(n4653==74 & inrange(n4651,4,12)) | ///
	(n4653==75 & inrange(n4651,1,2))
replace left_exact16_date = 0 if inrange(n4651,1,12) & ( ///
	inrange(n4653,68,73) | ///
	(n4653==74 & inrange(n4651,1,2)) | ///
	(n4653==75 & inrange(n4651,4,12)) | ///
	inrange(n4653,76,79))
label var left_exact16_date "Left school age 16 based on month/year (March excluded)"
gen byte proxy_left16_date = (n2741==1 & left_exact16_date==1) ///
	if inlist(n2741,1,2) & !missing(left_exact16_date)
label var proxy_left16_date "Wished to leave at 15 and left aged 16 (date based)"
noi tab left_exact16_date agelsch, missing

* Distinguish the two proxy groups from actual principal-stratum compliers.
noi tab proxy_expected proxy_left_le16, missing
noi tab proxy_left16_date proxy_left_le16, missing
noi tab dep_nobs, missing
noi tab ses_deprivation, missing
noi tab parent_sc, missing


**# 11. NCDS: political outcomes.
*===============================================================================

gen byte votedIn79 = (n5959==1) if inlist(n5959,1,2)
* Party conditional on having voted, with known party code; 11=Other valid.
gen byte votedLabour79 = (n5960==2) if inrange(n5960,1,11) & votedIn79==1
gen byte votedConservative79 = (n5960==1) if inrange(n5960,1,11) & votedIn79==1

gen byte votedIn87 = (n504635==1) if inlist(n504635,1,2)
gen byte votedLabour87 = (n504636==2) if inrange(n504636,1,8) & votedIn87==1
gen byte votedConservative87 = (n504636==1) if inrange(n504636,1,8) & votedIn87==1

gen byte votedIn97 = (vote97==1) if inlist(vote97,1,2)
gen byte votedLabour97 = (votewho==2) if inrange(votewho,1,8) & votedIn97==1
gen byte votedConservative97 = (votewho==1) if inrange(votewho,1,8) & votedIn97==1

* Also unconditional party turnout indicators (0 for known nonvoters).
foreach yr in 79 87 97 {
	foreach party in Labour Conservative {
		gen byte voted`party'Uncond`yr' = .
		replace voted`party'Uncond`yr' = 0 if votedIn`yr'==0
		replace voted`party'Uncond`yr' = voted`party'`yr' if votedIn`yr'==1
	}
}

* 1991 WDYT Likert responses: exactly 1..5; preserve direction (low=agree)
local attitudes n509514 n509516 n509523 n509527 n509528 n509556 ///
	n509560 n509562 n509563 n509565 n509567 n509569 ///
	n509663 n509667 n509670 n509714 n509715
foreach x of local attitudes {
	replace `x' = . if !inrange(`x',1,5)
}

gen byte class_I_II = inlist(social_class_3,1) if !missing(social_class_3)
gen byte class_nonmanual = inlist(social_class_3,2) if !missing(social_class_3)
gen byte class_manual = inlist(social_class_3,3) if !missing(social_class_3)

isid ncdsid
save "${DATA}/ncds_derived_audited.dta", replace
