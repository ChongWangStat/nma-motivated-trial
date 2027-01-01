Simulation code for manuscript 2046815
McKeen, Wang and O'Connor

Run from this directory in Node.js 18 or newer. No external packages are needed.

    node revision.cjs test
    node revision.cjs 002
    node revision.cjs
    node random_effects.cjs
    node selection_rules.cjs

The test checks agreement of the accelerated network calculation and the direct fit. "002" runs the Table 2 setting for the first rule and n = 100. The third command runs all settings, which is computationally intensive (about 3 minutes per setting on one core). random_effects.cjs runs Table 10: it uses the saved calibration table10-calibration.json (about 1 minute) or, if that file is absent, computes it first (about 45 minutes on one core). The last command runs Table 11 (about 3 minutes per rule; "node selection_rules.cjs quick" skips the Method 1 column and takes under a minute). Capture console output as JSON lines to retain all results.

Data in data/BRD_Arm_Network.csv are from the authors' companion project at https://github.com/ChongWangStat/nma-motivated-trial . Study 2 arm 2 receives the continuity correction used by the existing network fit. The trial data are simulated. Trial selection always uses the existing network only. Method 1 applies the rule to the resampled existing network. Method 2 holds the observed network fixed.

Seeded run of the Tables 2 and 3 simulations
Tables 2 and 3 of the manuscript are the original 5,000-run results, obtained with the selection rule applied to the existing network. revision.cjs is a seeded implementation of the same simulations, and tables23.csv holds the counts from its run; rerunning revision.cjs reproduces tables23.csv exactly. Its rates differ from Tables 2 and 3 by Monte Carlo variation (at most 0.76 percentage points in type one error and 3.1 in power). Read the first column of tables23.csv as text, retaining leading zeros. First digit 0 denotes the null and 1 denotes the alternative. Second digit 0 means p < 0.10 and 1 means 0.05 < p < 0.10. Last digit 0 through 4 corresponds to a total sample size of 30, 50, 100, 150 or 200. Each row reports counts from 5,000 selected networks. Divide the counts by 50 to obtain percentages. In the program's rejections array the order is Method 1, Method 2, new trial alone, pooled without adjustment, sequential. Each selected data set uses 10,000 draws for Method 1 and 1,000 for Method 2.

Table 10
random_effects.cjs gives the random-effects results with calibrated p-values (Section 2.3.5). table10.md gives the reported percentages, table10-counts.json the counts and table10-calibration.json the calibrated levels. For each tau there are 1,000,000 networks, each evaluated under the null and with a mean A-B log odds ratio of -0.8. In table10-counts.json the rows are null rule I, null rule II, alternative rule I, alternative rule II; each row contains the selected count and the rejection counts of Method 1, Method 2 and the unadjusted pooled analysis. Divide by the selected count and multiply by 100. The within-study covariances are study-specific. Gaussian sufficient statistics are simulated after projection. Each network is analysed with the REML estimate of tau (grid spacing 0.01), and both rules are applied to its earlier p-value.

Calibration. For each grid value of the estimate (0, 0.01, ..., 1.00), null data sets are simulated with tau set to that value and analysed in the same way, including the estimation of tau. For Method 1 (1,000,000 data sets per value) the calibrated level is the 5% point of the p-value of equation (3) among the simulated data sets that meet the rule. For Method 2 (60,000 networks per value) it is the level at which the p-value of equation (5) rejects 5% of the simulated data sets whose existing z-statistic equals a given value: given the residual part of a simulated network its z-statistic is normal, so each simulated network is weighted by the density of its z-statistic at that value and the rejection probability over the new trial is computed in closed form. The levels are tabulated for |z| = 0, 0.1, ..., 4.5 and interpolated linearly. No selection rule is used for Method 2. A test rejects at the 5% level when its p-value is at most the calibrated level, which is the same as its calibrated p-value being at most 0.05.

"node random_effects.cjs calibrate" recomputes table10-calibration.json. "node random_effects.cjs calibrate 0 50" and "node random_effects.cjs calibrate 51 100" can be run in parallel; "node random_effects.cjs table" then merges the two parts and produces the table.

Table 11
selection_rules.cjs loads the functions of revision.cjs and repeats the type one error simulation under seven selection rules: no selection; existing two-sided p < .10; .05 < p < .10; p < .05; p < .20; one-sided p < .05 favoring A (existing z below -1.645); and a probabilistic rule (trial conducted with probability min(1, .05/p)). Every rule uses the existing network only. For each rule 5,000 selected networks are kept. Method 2 (1,000 new-trial resamples), the new trial alone and the unadjusted analysis are applied at each total sample size; none of them is given the rule. At n = 100 Method 1 is run assuming the rule p < .10 under every rule (10,000 resamples). The rows for p < .10 and .05 < p < .10 reuse the selected networks and seeds of revision.cjs, so their counts equal those in tables23.csv. table11.csv gives the counts out of 5,000 for every rule and size, with the number of networks simulated to obtain 5,000 selected ones. table11-output.jsonl is the program output.

Seeds
All random numbers come from generators with fixed seeds written in the scripts, so every count in tables23.csv, table10-counts.json and table11.csv and every level in table10-calibration.json is reproduced exactly by rerunning the commands above.
