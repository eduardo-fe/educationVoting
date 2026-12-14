/*
	Compulsory Schooling and Long-Run Political Preferences
	Eduardo Fé
	University of Manchester

	Master do-file.
	Run from the root of the replication folder.
	Set the two raw-data paths in 02_compile_data.do before a full run.
	The Monte Carlo experiment is run separately in R.
*/

version 16.0
clear all
set more off

args scope

if !inlist("`scope'", "", "analysis") {
	display as error "Use do 00_main.do or do 00_main.do analysis"
	exit 198
}



**# 1. Compile the surveys and construct the analytical datasets.
*===============================================================================

* The analysis option reuses existing analytical datasets.
* Use it only when the data construction has not changed.

if "`scope'" != "analysis" {
	do 02_compile_data.do
	do 03_construct_variables.do
}



**# 2. Descriptive statistics and the two schooling reforms.
*===============================================================================

do 04_descriptive_statistics.do
do 05_ROSLA1972.do
do 06_NCDS.do
do 08_exclusion_restriction.do
do 09_reform1947.do

* Power calculations depend on estimates from both reforms.

do 07_power.do



**# 3. Marshall (2016).
*===============================================================================

do 10_Marshall_replication.do
do 11_Marshall_robustness.do
do 12_Marshall_comparison.do



**# 4. Monte Carlo experiment (R).
*===============================================================================

* Run separately from the same project directory:
* Rscript 13_Monte_Carlo.R
* This is deliberately not called through Stata's shell, so R's exit
* status is visible directly and an existing simulation need not be rerun.

display as result "All Stata do-files returned successfully."
display as text   "Monte Carlo: run separately in R if results need rebuilding."
display as text   "Inspect estimates, tables and figures before publication."
