# nma-motivated-trial

Code and data for **"Making the most of existing evidence: valid analysis of a new trial motivated by a pairwise or network meta-analysis"** (McKeen, Wang and O'Connor; under review at *Frontiers in Epidemiology*, manuscript 2046815).

When a new two-arm trial is conducted *because* an existing pairwise or network meta-analysis (NMA) gave a "promising" result, analyzing the new trial together with that evidence inflates the type one error. This repository implements two corrections:

- **Method 1** (selection rule known): conditions on the selection event.
- **Method 2** (selection rule unknown): conditions on the observed result of the existing meta-analysis.

Both are provided as the resampling procedures described in the paper and as exact closed forms (Section 2.3.3 of the paper). A pairwise meta-analysis is the special case of a network with two treatments: the closed forms only need the existing z-statistic and its variance. The repository also includes the theoretical quantities in Section 2.3.4 (critical values of Method 1, the type one error of the unadjusted analysis, i.e. the new trial added to the meta-analysis with the selection ignored, `naive_type1()`, and conditional power and sample size for planning the new trial) and the survey of trials published in 2024 that cite meta-analyses (Sections 2.1 and 3.1).

The R code uses base R only (no packages needed); the survey scripts use Python 3. Run R scripts from the repository root. The revision simulations in `Reproducibility/` use Node.js 18 or newer (no packages needed) and are run from that folder.

## Contents

| File | Purpose | Manuscript |
|---|---|---|
| `R/nma_fe.R` | Fixed-effect contrast-based NMA for arm-level binary data | |
| `R/closed_form.R` | `nma_update_test()` (closed-form p-values), `crit_value()` (Method 1 critical value), `crit_value_m2()`, `naive_type1()`, `cond_power()` (conditional power, Method 2 exact), `n_for_power()` (sample size) | Sections 2.3.3–2.3.4 |
| `R/resampling.R` | Resampling versions of Methods 1 and 2 | Sections 2.3.1–2.3.2 |
| `data/BRD_Arm_Network.csv` | Bovine respiratory disease antibiotic network (O'Connor et al. 2013, *Prev Vet Med* 110:77–87; updated O'Connor et al. 2016, *Prev Vet Med* 132:130–139) | |
| `survey/` | Survey of randomized trials that cite meta-analyses: searches, samples, codebook, codes, analysis (see `survey/README.md`) | Table 1 |
| `analysis/02_simulation_closed_form.R` → `results/sim_nma_*_closed_form.csv` | Network simulation with the closed forms (about 3 min) | Tables 4–5 |
| `analysis/05_pairwise_special_case.R` → `results/sim_pairwise_*.csv` | Pairwise meta-analysis simulation, gamithromycin vs florfenicol (about 1 min) | Table 6 |
| `analysis/01_example.R` → `results/example_cefth_trim.csv` | Illustrative example (about 1.5 min) | Table 7 |
| `analysis/03_theory_tables.R` → `results/critical_values.csv`, `results/sample_size.csv` | Critical values, type one error of the unadjusted analysis, sample sizes (seconds) | Tables 8–9 |
| `analysis/04_check_resampling.R` → `results/check_resampling_vs_closed_form.csv` | Resampling vs closed form on simulated data sets (about 9 min) | Section 3.2 |
| `Reproducibility/revision.cjs` → `Reproducibility/tables23.csv` | Seeded run of the resampling simulation of Methods 1 and 2, the new trial alone, the unadjusted analysis and the sequential analysis (about 3 min per setting on one core) | Seeded run of the Tables 2–3 simulations |
| `Reproducibility/random_effects.cjs` → `Reproducibility/table10-calibration.json`, `Reproducibility/table10-counts.json` | Random-effects simulation on the BRD network with p-values calibrated by simulated null data (about 1 min with the saved calibration; about 45 min to recompute the calibration) | Table 10 |
| `Reproducibility/selection_rules.cjs` → `Reproducibility/table11.csv` | Type one error under seven selection rules, none of which is given to Method 2 (about 3 min per rule; `quick` skips the Method 1 column and takes under a minute) | Table 11 |
| `Figure_sources/figure3.py` | Null reference distributions of the unadjusted analysis, Method 1 and Method 2 in the illustrative example, from the closed forms (Python with numpy, matplotlib and Pillow) | Figure 3 |

Tables 2–3 of the manuscript are the original 5,000-run results from McKeen's thesis work, produced with the selection rule applied to the existing network. `Reproducibility/revision.cjs` is a seeded implementation of the same simulations, in which Method 1 applies the selection rule to the resampled existing network alone; its counts are in `Reproducibility/tables23.csv` and differ from Tables 2–3 by Monte Carlo variation (at most 0.76 percentage points in type one error and 3.1 in power). `Reproducibility/README.txt` gives the commands and the layout of the output. `analysis/04_simulation_methods12.R` is the slower R reference implementation of the same procedures.

## Seeds

Every script that uses random numbers sets its seed, so each result file is reproduced exactly by rerunning its script (checked with R 4.3.3 and Node.js 22): `analysis/01_example.R` (seed 1), `analysis/02_simulation_closed_form.R` (20261028), `analysis/04_check_resampling.R` (42), `analysis/04_simulation_methods12.R` (20261029), `analysis/05_pairwise_special_case.R` (20261029), `survey/search_and_sample.py` (2024 and 2025), and `Reproducibility/revision.cjs`, `Reproducibility/random_effects.cjs` and `Reproducibility/selection_rules.cjs` (fixed seeds written in the scripts). `analysis/03_theory_tables.R` and `Figure_sources/figure3.py` use no random numbers. The original Tables 2–3 predate this repository and have no archived seed; the seeded run is their reproducible counterpart.

## Quick use

```r
source("R/nma_fe.R"); source("R/closed_form.R")
d   <- read_brd("data/BRD_Arm_Network.csv")
old <- nma_fe(d)                                # existing network: CEFTH vs TRIM
y_new <- log(.4/.6) - log(.72/.28)              # new trial: 10/25 vs 18/25 affected
v_new <- 1/(25*.4*.6) + 1/(25*.72*.28)
nma_update_test(old$z, old$se^2, y_new, v_new, criterion = "lt")   # rule: existing p < .1
# pairwise meta-analysis: pass the pooled z-statistic and its variance as the first two arguments
```

## Relation to github.com/lamckeen/Error-Control-NMA

That repository holds an earlier version of the code from McKeen's thesis work; this repository is the version that accompanies the paper. Differences:

1. **Method 1 selection rule.** As in the paper (Section 2.3.1, step 6) and in the later version of the resampling code in McKeen's notes, a resampled data set is kept when the A–B p-value of the *existing* network (the resampled network with the new trial removed) meets the selection rule. The scripts in the earlier repository applied the rule to the network including the new trial.
2. The pooled null risk for treatments A and B is computed from the data rather than from hard-coded arm totals.
3. Closed forms, theoretical quantities, planning functions, the pairwise case and the survey are added.
4. Only base R is used for the statistical code.

## License

MIT
