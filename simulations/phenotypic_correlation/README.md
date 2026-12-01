# Phenotypic correlation pilot on Windows

This study runs the installed simACE stage functions and passes each synthetic cohort to the reviewed Nordic `estimate_rp()`. Ten seeds produce 60 phenotype datasets and 1,560 method results. The standalone report gives the scientific design, results, cloud comparison and regression-test limitations. [Windows pilot report](windows_pilot_report.md)

## Run in the prepared workspace

From PowerShell in `C:\Users\jacber\epimight-simulations`, use the installed simACE Python executable to start the native R environment. These commands use the sibling `nordic-geno-epimight`, `simACE` and `simace-win` checkouts in their prepared locations.

```powershell
$pilotPython = '.\simace-win\.pixi\envs\default\python.exe'
$pilotRunner = '.\nordic-geno-epimight\simulations\phenotypic_correlation\run_windows.py'
& $pilotPython -B $pilotRunner smoke
& $pilotPython -B $pilotRunner pilot
& $pilotPython -B $pilotRunner summarize
& $pilotPython -B $pilotRunner validate
```

`smoke` checks the seed-42 counts and liability correlation and fits the three methods under complete and early-loss observation. `pilot` defaults to seeds 1 through 10. To run just replicate 2, use `& $pilotPython -B $pilotRunner pilot 2`. Disjoint replicate lists can run in separate PowerShell sessions. `summarize` and `validate` require all ten complete replicate bundles. The first writes the scientific tables and figures. The second regenerates one fit cell and writes aggregate validation records, including the independent loss-redraw check.

Run the existing Nordic unit tests and synthetic self-test with the same environment and a fresh output directory. Both checks run even when one fails. Their individual exit codes and log paths appear in the terminal. The test runner returns a failure exit code if either check fails. The sandbox results are in the report.

```powershell
& $pilotPython -B $pilotRunner regression
```

The launcher sets each child process's DLL paths, R library, temporary directories and Numba cache. It uses Python's `subprocess` and the installed `Rscript.exe`. R switches the child search path and environment prefix for the simACE adapter. All inputs to the workflow originate in the synthetic simulation.

## Scripts and outputs

| File | Role |
|---|---|
| `config/pilot.yaml`, `01_configure_simulations.R` | Define the six phenotype configurations, seed schedules, loss laws and fit grid. Recover Weibull parameters from the age-10/20 marginal calibration. |
| `02_run_simace.R`, `simace_adapter.py` | Generate pedigrees, liabilities and phenotypes, normalize the two Parquet stage boundaries, transfer fields to R and match IDs. |
| `03_compute_reference_parameters.R` | Integrate fixed complete and recorded marginal and joint risks, then invert them with Nordic's tetrachoric function. |
| `04_apply_censoring.R`, `05_prepare_epimight_inputs.R` | Generate paired shared-loss days, build dated histories and the one-generation analysis population, and calculate the finite complete reference. |
| `06_estimate_rp.R` | Call the installed estimator and retain all three points, sandwich outputs and diagnostics. |
| `07_summarize_simulations.R`, `compare_cloud.R`, `08_plot_results.R` | Summarize independent replicates, transcribe and compare the reported cloud benchmarks, and draw the pilot figures. |
| `validate_pilot.R`, `validate_native.py` | Check dates, eligibility, support, transfer fidelity, repeatability, aggregate table inversions, software metadata and source revisions. |
| `run_pilot.R`, `run_windows.py`, `run_regression.R` | Dispatch the native workflow and the repository's existing tests. |

`windows-pilot-work` in the workspace root holds temp files, Numba caches, synthetic Parquet and binary transfers, resolved generation configurations and full-precision aggregate checkpoints. `smoke` and `pilot` have separate directories keyed by the fit-stage sources, scenario configuration and two environment lockfiles. The identifier selects the inputs for the run. Each completed replicate publishes its bundle by renaming a file in the same directory. Repeating the command verifies and reuses matching bundles. Summarization reads aggregate checkpoints. Transfer validation additionally reads the native and transferred synthetic files.

An interrupted replicate can be rerun. If an interruption leaves an empty `replicate_NNN.rds.lock` directory, first establish that its worker has exited, then remove that specific empty directory inside the named run. Concurrent workers use distinct replicate numbers. Production scheduling and target-size benchmarks are outside this pilot.

The committed `results` directory contains TSVs. `replicate_estimates.tsv` has one row per method call, `replicate_references.tsv` has one row per replicate, phenotype, generation and age, and `fit_grid.tsv` gives the 52 fit cells per replicate. `performance.tsv` gives both fixed-target and paired errors, their Monte Carlo SEs and both coverage denominators. `incidence.tsv` gives the fitted cells' marginal and joint counts. `mechanism_incidence.tsv` includes the age-10/15 counts under both observation regimes. `population_targets.tsv` contains the separate complete and recorded population risks and correlations. Validation reads the in-memory doubles from the aggregate checkpoints, before decimal TSV rendering. [Performance](results/performance.tsv) · [Incidence](results/incidence.tsv) · [Cloud comparison](results/cloud_comparison.tsv)

## Estimands and data conventions

For centered, standardized liabilities the continuous correlation is the sum of each component correlation times the geometric mean of its two trait variances, divided by the product of the total standard deviations. The finite realized reference is the within-cohort Pearson correlation. Adult LTM and cure-frailty also have a lifetime susceptibility indicator. Each finite age has its own complete diagnostic table. The `paired_error` column subtracts that table's tetrachoric estimate from the observed estimate in the **same people**.

For the fixed population reference, R integrates Gaussian liabilities with the configured correlation. Adult LTM diagnosis before a given time corresponds to crossing a moving Gaussian threshold with marginal probability `K * plogis(slope * (t - midpoint))`, after simACE's minimum onset age. Given standardized liability `z`, Weibull diagnosis has probability `1 - exp(-(t/scale)^shape * exp(beta*z))`. The two stochastic onsets are conditionally independent given their liabilities. Cure-frailty also restricts each integral to `z > qnorm(1-K)`. Pure frailty's lifetime margins equal one.

The Gaussian integrals use Gauss–Legendre quadrature with the univariate and bivariate normal densities. The integration endpoints for stochastic liabilities are ten standard deviations, or the susceptibility threshold at the lower end. Deterministic joint risks integrate the bivariate normal density with respect to correlation from independence. The code checks the resulting complete LTM correlation against the theoretical ACE correlation.

For recorded risk, R sums over the exact probability masses of the **shared** rounded loss day, plus the surviving mass at the strict diagnostic horizon. Each day cutoff incorporates float32 onset storage and round-to-even day ties. The code averages joint and marginal risks before tetrachoric inversion. This preserves the dependence created by a shared observation time. Independent 64- and 96-node resolutions give the numerical sensitivity column.

For ordinary coverage, prevalence uses its recorded population target and the adjusted methods use the complete population target. The table additionally evaluates every method against the fixed complete target. Conditional coverage counts available intervals. All-attempt coverage counts an unavailable interval as an uncovered attempt. Paired RMSE uses within-replicate errors. Monte Carlo SEs of means use the replicate SD divided by the square root of the number available. RMSE uses the delta method on squared errors, empirical SD uses a delete-one-replicate jackknife, and proportions use the binomial plug-in MCSE. Extreme proportions can have a zero plug-in MCSE with only ten attempts.
