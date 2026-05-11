# Weighted Casebase Reproducibility Repository

This repository contains the code needed to reproduce the simulation studies for the weighted casebase paper. It is set up so that a new user can clone the repository, install the required R packages, run the driver scripts, and regenerate the simulation outputs from scratch. Generated results are not stored in the repository and are intentionally recreated locally when you run the scripts.

## What is in this repository

- `R/`: helper functions used by the simulation and summary scripts
- `config/`: scenario definition files for the primary and sensitivity simulations
- `scripts/`: driver scripts that run simulations, summarize results, and export manuscript-ready tables
- `tests/`: validation scripts for key data structures and targeted regression checks
- `results/`: output folder created for local regenerated results; this folder is intentionally empty in Git
- `run_all.R`: convenience script that runs the main simulation pipeline in sequence

## What is not in this repository

- No simulation results
- No generated tables or figures
- No cached `.rds` outputs
- No manuscript build artifacts
- No private application data
- No application-analysis code

This is intentional. The repository is designed so that outputs are created locally after you run the scripts.

## Before you start

You will need:

1. R installed on your computer
2. An internet connection the first time you install packages
3. Enough disk space for simulation outputs
4. Patience: the full simulation runs can take a long time

If you normally use RStudio, that is fine. If you prefer the Terminal, that is also fine.

## Required R packages

The main scripts require these packages:

- `survival`
- `casebase`
- `casebaseweights`
- `splines`

You can install them from R with:

```r
install.packages(c("survival", "splines"))
install.packages("casebase")
install.packages("remotes")
remotes::install_github("karinakwan/casebaseweights")
```

If you already have some of these packages installed, R will simply skip or update as needed.

## The simple version: how to run everything

If you want the shortest possible path:

1. Download or clone this repository.
2. Open R or RStudio.
3. Set your working directory to the repository folder.
4. Run:

```r
source("run_all.R")
```

That script runs the main setup, primary simulations, primary summaries, sensitivity simulations, sensitivity summaries, and self-contained manuscript-table export steps in sequence.

## The careful version: step-by-step

If you want to run the project piece by piece, use this order.

### Step 1: Open the repository folder

In RStudio:

1. Open RStudio
2. Click `File`
3. Click `Open Project...` if you make an R project later, or `Open File...` if you prefer
4. Navigate to this repository folder

In plain R:

```r
setwd("path/to/weighted-casebase-repro")
```

### Step 2: Create the empty output folders

```r
source("scripts/00_setup.R")
source("scripts/10_setup_sensitivity_sims.R")
```

These scripts create the results folders inside the repository.

### Step 3: Run the primary simulations

```r
source("scripts/01_run_primary_sims.R")
```

This runs the main primary simulation scenarios.

### Step 4: Summarize the primary simulations

```r
source("scripts/02_summarize_primary_sims.R")
source("scripts/04_write_primary_manifest.R")
source("scripts/05_build_primary_manuscript_tables.R")
```

These scripts turn the replicate-level simulation outputs into summary tables and manuscript-ready exports.

### Step 5: Run the sensitivity simulations

```r
source("scripts/11_run_multivar_sensitivity.R")
source("scripts/13_run_misspec_sensitivity.R")
source("scripts/15_run_censor_sensitivity.R")
source("scripts/21_run_estweights_sensitivity.R")
```

### Step 6: Summarize the sensitivity simulations

```r
source("scripts/12_summarize_multivar_sensitivity.R")
source("scripts/14_summarize_misspec_sensitivity.R")
source("scripts/16_summarize_censor_sensitivity.R")
source("scripts/22_summarize_estweights_sensitivity.R")
```

### Step 7: Optional validation checks

If you want to run checks after the simulations:

```r
source("scripts/18_validate_weighted_casebase_se_equivalence.R")
source("tests/validate_primary_structure.R")
source("tests/validate_sensitivity_multivariable_structure.R")
source("tests/validate_sensitivity_misspec_structure.R")
source("tests/validate_sensitivity_censor_structure.R")
source("tests/validate_sensitivity_estweights_regression.R")
```

## Where the outputs go

All generated outputs are written inside:

- `results/primary_sims/`
- `results/sensitivity_sims/`

These folders are empty in the repository on purpose. They are ignored by Git so that your local regenerated outputs do not get committed by accident.

## Runtime warning

The full simulation workflow is computationally heavy. Depending on your computer and how many CPU cores you use, the full run may take a long time. It is normal for the main simulation scripts to run for quite a while.

Several scripts read environment variables such as:

- `PRIMARY_SIM_REPLICATES`
- `PRIMARY_SIM_CORES`
- `SENS_MULTIVAR_REPLICATES`
- `SENS_MULTIVAR_CORES`
- `SENS_MISSPEC_REPLICATES`
- `SENS_MISSPEC_CORES`
- `SENS_CENSOR_REPLICATES`
- `SENS_CENSOR_CORES`
- `SENS_ESTWEIGHTS_REPLICATES`
- `SENS_ESTWEIGHTS_CORES`

If you do not set these, the scripts use their built-in defaults.

## Important notes

- Do not expect any results to appear in the repository before you run the scripts.
- Do not be concerned that `results/` looks empty when you first clone the repository.
- The repository does not include any application-data analysis.
- The repository is designed to run from the repository root using project-relative paths.
- A few legacy helper scripts are included for provenance, but scripts `06`, `07`, and `08` expect a separate manuscript source tree and are not part of the clean-clone workflow described here.

## Citation / contact

Please update this section before making the repository public.

- Citation: add paper citation here
- Contact: add maintainer email here
