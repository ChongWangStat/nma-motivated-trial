Simulation supplement for manuscript 2046815
McKeen, Wang and O'Connor

Run from this directory in Node.js 18 or newer. No external packages are needed.

    node revision.cjs test
    node revision.cjs re
    node revision.cjs 002
    node revision.cjs
    node selection_rules.cjs

The test checks agreement of the accelerated network calculation and the direct fit. "re" runs Table 10. "002" runs the Table 2 setting for the first rule and n = 100. The fourth command runs all settings, which is computationally intensive (about 3 minutes per setting on one core). The last command runs Table 11 (about 3 minutes per rule; "node selection_rules.cjs quick" skips the Method 1 column and takes under a minute). Capture console output as JSON lines to retain all results.

Data in data/BRD_Arm_Network.csv are from the authors' companion project at https://github.com/ChongWangStat/nma-motivated-trial . Study 2 arm 2 receives the continuity correction used by the existing network fit. The trial data are simulated. Trial selection always uses the existing network only. Method 1 applies the rule to the resampled existing network. Method 2 holds the observed network fixed.

Seeded run of the Tables 2 and 3 simulations
Tables 2 and 3 of the manuscript are the original 5,000-run results, obtained with the selection rule applied to the existing network. revision.cjs is a seeded implementation of the same simulations, and tables23.csv holds the counts from its run; rerunning revision.cjs reproduces tables23.csv exactly. Its rates differ from Tables 2 and 3 by Monte Carlo variation (at most 0.76 percentage points in type one error and 3.1 in power). Read the first column of tables23.csv as text, retaining leading zeros. First digit 0 denotes the null and 1 denotes the alternative. Second digit 0 means p < 0.10 and 1 means 0.05 < p < 0.10. Last digit 0 through 4 corresponds to a total sample size of 30, 50, 100, 150 or 200. Each row reports counts from 5,000 selected networks. Divide the counts by 50 to obtain percentages. In the program's rejections array the order is Method 1, Method 2, new trial alone, pooled without adjustment, sequential. Each selected data set uses 10,000 draws for Method 1 and 1,000 for Method 2.

Table 10
table10.md gives reported percentages. table10-counts.json contains rerun output. For each tau there are 100,000 networks per hypothesis. Read the four null rows first, then the four alternative rows. Within each group the order is known tau rule I, known tau rule II, REML rule I, REML rule II. Each row contains the selected count, Method 1, Method 2, new trial alone and unadjusted pooled rejection counts. Divide by the selected count and multiply by 100. The within-study covariances are study-specific. Gaussian sufficient statistics are simulated after projection. Known and estimated heterogeneity analyses use common draws.

Table 11
selection_rules.cjs loads the functions of revision.cjs and repeats the type one error simulation under seven selection rules: no selection; existing two-sided p < .10; .05 < p < .10; p < .05; p < .20; one-sided p < .05 favoring A (existing z below -1.645); and a probabilistic rule (trial conducted with probability min(1, .05/p)). Every rule uses the existing network only. For each rule 5,000 selected networks are kept. Method 2 (1,000 new-trial resamples), the new trial alone and the unadjusted analysis are applied at each total sample size; none of them is given the rule. At n = 100 Method 1 is run assuming the rule p < .10 under every rule (10,000 resamples). The rows for p < .10 and .05 < p < .10 reuse the selected networks and seeds of revision.cjs, so their counts equal those in tables23.csv. table11.csv gives the counts out of 5,000 for every rule and size, with the number of networks simulated to obtain 5,000 selected ones. table11-output.jsonl is the program output.

Seeds
All random numbers come from generators with fixed seeds written in the two scripts, so every count in tables23.csv, table10-counts.json and table11.csv is reproduced exactly by rerunning the commands above.
