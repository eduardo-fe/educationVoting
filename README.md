# Compulsory Schooling and Long-Run Political Preferences

Eduardo Fé — University of Manchester

## Replication instructions

The empirical analysis is written in Stata; the linear Monte Carlo experiment is written in R. Run all commands from the directory containing `00_main.do`. The individual scripts can also be run separately, provided their input files have already been generated.

### 1. Software

The working environment used for the final author-side runs was Stata 19 (Stata/SE) and R 4.6.1. The Stata scripts declare `version 16.0`; compatibility with older installations has not been tested. The required community-contributed Stata commands are `rdrobust` (including `rdplot`) and `rddensity`.

If not already installed, in Stata:

```stata
ssc install rdrobust
ssc install rddensity
```

In R, if needed:

```r
install.packages("rdrobust")
```

The archived simulation used R package `rdrobust` 4.0.0; the final simplified run used 4.1.2 and reproduced the reported simulation benchmarks. The simulation saves its session information. The validated Stata command versions are `rdrobust` 11.1.1 (1 October 2026), `rdplot` 11.1.1 (1 October 2026), and `rddensity` 2.3 (28 February 2021). No Python scripts or external table builders are required.

### 2. Data availability and local setup

This repository contains analysis code only. No raw survey records, derived datasets, simulation results, logs or generated tables and figures are distributed. Obtain the data independently under the applicable access conditions. Do not upload any restricted data or derived records to GitHub, including private repositories or Git LFS unless explicitly permitted by the licence.

#### BHPS and Understanding Society

Register with the [UK Data Service](https://ukdataservice.ac.uk/) and apply for access to [study 6931: Understanding Society and Harmonised BHPS, Special Licence Access](https://datacatalogue.ukdataservice.ac.uk/studies/study/6931). Follow the [data access and licensing instructions](https://ukdataservice.ac.uk/help/access-policy/types-of-data-access/). The Special Licence release is required; do not substitute the standard End User Licence release. The code uses BHPS waves a–r and UKHLS waves a–l only. Download the Stata format, extract it in an authorised local data directory outside the repository and preserve the directory structure. Expected examples:

```text
UKDA-6931-stata_SL/stata/stata13_se/
    bhps/ba_indresp_protect.dta ... br_indresp_protect.dta
    ukhls/a_indresp_protect.dta ... l_indresp_protect.dta
```

#### National Child Development Study (1958 cohort)

Obtain the following four studies separately from the UK Data Service, under their applicable access terms:

| Study | Sweep | Catalogue |
|---|---|---|
| 5565 | Birth to age 16, sweeps 0–3 | [Study 5565](https://datacatalogue.ukdataservice.ac.uk/studies/study/5565) |
| 5566 | Age 23, sweep 4 | [Study 5566](https://datacatalogue.ukdataservice.ac.uk/studies/study/5566?id=5566) |
| 5567 | Age 33, sweep 5 | [Study 5567](https://datacatalogue.ukdataservice.ac.uk/studies/study/5567) |
| 5578 | Age 42, sweep 6 | [Study 5578](https://datacatalogue.ukdataservice.ac.uk/studies/study/5578) |

The [NCDS series catalogue](https://datacatalogue.ukdataservice.ac.uk/series/series/2000032) provides an alternative route to these studies. Extract the four Stata downloads into a common parent directory, e.g. `NCDS1958`. The exact paths relative to this directory expected by the current code are:

```text
UKDA-5565-stata/stata/stata13/ncds0123.dta
UKDA-5566-stata/stata/stata13/ncds4.dta
UKDA-5567-stata/stata/stata13_se/ncds5cmi.dta
UKDA-5578-stata/stata/stata13_se/ncds6_v2.dta
```

#### Marshall (2016)

John Marshall (2016), “Education and Voting Conservative: Evidence from a Major Schooling Reform in Great Britain”, *Journal of Politics*, 78(2), 382–395. [Article DOI](https://doi.org/10.1086/683848). Obtain the original replication material from [Harvard Dataverse](https://doi.org/10.7910/DVN/YJMGPP), linked from [Marshall's research page](https://john-l-marshall.github.io/research/).

Create `Marshall_data/` in the repository root and place `UK Election Data Replication.dta` inside it. If Dataverse offers a tabular conversion, choose the original Stata file. Keep the filename exactly as shown. The original replication do-file and LFS dataset are not needed by our retained analyses and are not redistributed. Our code reproduces the headline BES estimates conditional on the historical bandwidth, not every analysis in Marshall's paper.

#### Edit local paths

Edit only the two raw-data globals near the beginning of `02_compile_data.do`:

```stata
global RAW_ROOT "/path/to/UKDA-6931-stata_SL/stata/stata13_se"
global NCDS_ROOT "/path/to/NCDS1958"
```

For Windows use your actual drive and folder names (forward slashes are convenient in Stata). Keep paths quoted. Do not commit your local path changes. All other active Stata scripts use the current working directory as the project root. No other path changes are needed for the documented layout.

The exact UKDS edition identifiers used in the author-side runs are not recorded in this archive. Later releases can change variable names, files or records; use the corresponding historical releases if available and record the edition and download date for each study. If the extracted directory or file names differ, adjust the relevant input paths in `02_compile_data.do` after checking the release documentation. Do not silently substitute a different dataset. The direct catalogue entry for study 5567 and the Dataverse download contents could not be independently opened during preparation of this README; the study number is taken from the compilation code and the Dataverse DOI from Marshall's own research page.

### 3. Execution

In Stata, after setting the working directory to the replication folder:

```stata
do 00_main.do
```

This compiles the raw surveys, constructs the analytical datasets and executes the empirical analyses. Errors stop execution. Run only on a machine and in a location authorised for the data. From a macOS/Linux terminal, an alternative is `stata-se -b do 00_main.do` after changing to the repository directory (adjust the executable name for your installation). The scripts create their output directories automatically. To repeat only the analyses using unchanged, previously constructed datasets:

```stata
do 00_main.do analysis
```

This option requires `data/all_waves_compiled.dta`, `data/analysis_1957.dta`, `data/analysis_1933.dta` and `data/ncds_derived_audited.dta` from the data preparation scripts. It does not validate raw-data compilation.

Run the Monte Carlo separately in Terminal, from the same directory:

```bash
Rscript 13_Monte_Carlo.R
```

An optional smoke test (`Rscript 13_Monte_Carlo.R --test`) uses two replications per design cell and writes to `simulation_test/`, without replacing publication outputs. The full run uses 2,000 replications in each of 48 cells (96,000 estimations). The seed is 20261118. There is no need to rerun the simulation when only the empirical analyses change.

### 4. Files and execution order

| Script | Purpose |
|---|---|
| `00_main.do` | Executes the Stata files in dependency order. |
| `02_compile_data.do` | Extracts and combines the BHPS, UKHLS and NCDS source files. |
| `03_construct_variables.do` | Constructs person-level outcomes, covariates, reform running variables and the NCDS analytical data. |
| `04_descriptive_statistics.do` | Descriptive tables, party transitions and main illustrations. |
| `05_ROSLA1972.do` | 1972 reform estimates, covariate balance and density tests. |
| `06_NCDS.do` | NCDS descriptive comparisons using the school-leaving proxy. |
| `08_exclusion_restriction.do` | Pre-ROSLA relative-age regressions and fixed-bandwidth sensitivity to direct effects. |
| `09_reform1947.do` | 1947 reform estimates and calendar-year alignment comparisons, including five- and seven-year common samples. |
| `07_power.do` | Minimum detectable effects and published-study power comparison; runs after both reform analyses. |
| `10_Marshall_replication.do` | Replicates Marshall's headline estimates at his original bandwidth. |
| `11_Marshall_robustness.do` | Reassesses his findings under alternative specifications and inference methods. |
| `12_Marshall_comparison.do` | Compares BES and BHPS–UKHLS estimates, samples, precision and cohort contributions. |
| `13_Monte_Carlo.R` | Linear simulation comparing aligned and misaligned running variables. |

The numbering is intentional; there is no `01_functions.do`. Functions are defined in the scripts that use them.

### 5. Outputs

- `data/`: compiled surveys, separate 1957 and 1933 analytical datasets, NCDS data, intermediate estimates and the Marshall analytical sample. The compilation script also records absent requested variables in `absent_requested_variables.csv`.
- `tables/`, `figures/`: empirical LaTeX tables, simulation tables and main PDF figures.
- `section6_new/tables/`, `section6_new/figures/`: Marshall reassessment and comparison outputs.
- `data/simulation/linear_results.rds`: individual simulation results, summaries, design parameters and R session information.

The current comparison script also creates `section6_new/random_interview_selection.csv`, `section6_new/random_interview_sensitivity.csv` and a random-interview sensitivity figure. All outputs are local and ignored by Git. Outputs are overwritten on rerun; use a clean output directory to avoid retaining obsolete files.

### 6. Validation and scope

The integrated Stata analysis ran successfully on the author's machine. The final output archive reproduces the preceding validated numerical table entries at their reported precision. The linear Monte Carlo run returned 96,000 valid estimations with no recorded failures. These checks do not establish bit-for-bit equality of all underlying estimates. The final raw-data execution should be documented with a Stata log for the public release; the output archive alone cannot establish which execution mode was used.

The pre-ROSLA cognitive regressions use continuous age-standardised scores, rather than the binary indicators inadvertently used in the historical tables. This is an intentional correction. The simplified package omits Honest RD, randomisation inference, exponential and conditional Monte Carlo exercises. The remaining empirical specifications are retained. This code-only export preserves the active analysis scripts apart from the two local path placeholders. It has not been rerun without the data. The author-side validation statements above describe earlier runs, not a new independent replication.

### 7. Repository safety

The supplied `.gitignore` excludes input and output directories, common data formats, archives, logs and local metadata. It does not remove files already tracked by Git. Start with a new repository using this code-only distribution, inspect `git status --short` and `git diff --cached --stat` before committing, and never force-add restricted files. Review licence and disclosure requirements before sharing any generated tables or figures separately. Do not upload a zip of your working directory.

The older `12_Marshall_comparison_firstInterview.do` is not called by `00_main.do` and is omitted from this distribution; the current `12_Marshall_comparison.do` is retained unchanged. The two copies of Marshall's original do-file are omitted in favour of the original distribution link.
