# Native Windows pilot of within-person phenotypic correlation

Ten independent synthetic populations per design produced **1,560 Nordic method results and 1,554 sandwich intervals**. At age 20, moving 50% independent loss from late to early increased the conventional estimator's mean deviation from complete observation from **+0.0157 to +0.0524**. The cloud values were +0.0127 and +0.0554. With complete follow-up at age five, the same ADHD–autism liabilities produced mean diagnostic correlations of **0.5625, 0.3304 and 0.0965** under deterministic LTM, cure-frailty and pure frailty. All three agree with the reported cloud values at their printed precision.

One autism–ID replicate had zero joint diagnoses at age five. All six affected method results remain in the analysis with point estimate −1 and unavailable intervals. The study-specific validation passed. The repository regression suite and synthetic self-test encountered two separate runtime-discovery problems in the restricted environment. [Validation](results/validation.tsv) · [Software](results/software.tsv)

## Study design

Replicates 1 through 10 used simACE seeds 210000 through 300000 in increments of 10000. Every population had 10,000 people per generation, six simulated generations, four recorded pedigree generations and three phenotyped generations. One generation contributed 10,000 probands to each fit. All 40,000 recorded pedigree members and their parent links were available to Nordic's degree-three pedigree sandwich calculation. The first recorded generation contributed genealogy only.

| Design | Within-replicate comparison | Fit cells per replicate |
|---|---|---:|
| Independent censoring | Youngest cohort, deterministic adult LTM, age 20, six loss regimes | 6 |
| ADHD–autism onset mechanisms | Three models, ages 5, 20 and 30, complete and 20% uniform loss | 18 |
| Administrative cohorts | Constant and increasing susceptibility, three cohorts, two loss regimes | 12 |
| Automatic age | Both susceptibility settings and three cohorts under complete observation | 6 |
| Youngest cohort with extended observation | Constant LTM, observation through 35, evaluations at 4, 20 and 35, two loss regimes | 6 |
| Autism–ID | Cure-frailty, ages 5 and 20, two loss regimes | 4 |

Each of the 52 cells calls the installed `estimate_rp()` for `prevalence`, `holst_ipcw` and `dual_cif`. The two cohort comparisons reuse the ADHD–autism LTM population. Within a replicate, the four ADHD–autism phenotype settings share one actual pedigree and liability object. Across the pilot this gives 30 distinct native pedigree runs and 60 phenotype datasets. The age-10/15 mechanism comparisons have counts and complete references. The fit grid covers the ages reported in the cloud pilot. ADHD–ID remains a future study arm. [Fit grid](results/fit_grid.tsv) · [Scenario configuration](config/pilot.yaml) · [Pedigree hashes](results/transfers.tsv)

### Generating parameters

| Trait | A / C / E | Lifetime susceptibility | Logistic midpoint / slope | Cure Weibull scale / shape | Pure Weibull scale / shape |
|---|---|---:|---|---|---|
| ADHD | 0.78 / 0 / 0.22 | 0.10 | 8 / 0.40 | 19.93935 / 2.26853 | 1999.76249 / 0.58158 |
| Autism | 0.75 / 0.05 / 0.20 | 0.04 | 10 / 0.30 | 29.97739 / 2.30477 | 941.40206 / 0.96485 |
| Intellectual disability (ID) | 0.75 / 0.10 / 0.15 | 0.015 | 3 / 0.50 | 23.25646 / 1.37864 | — |

The ADHD–autism and autism–ID genetic correlations were 0.75 and 0.50. The proposed ADHD–ID cure-frailty arm uses the ADHD and ID rows above with genetic correlation 0.35. Experiment 1 used A/C/E of 0.75/0/0.25 for both traits and genetic correlation 0.40. Environmental cross-correlations, assortative mating, vertical shared-environment coefficients and sex effects were zero. The simulation used the standard mating model, mating lambda 0.5, MZ twin probability 0.004, liability coefficient one and within-generation standardization. Lifetime susceptibility applies to LTM and cure-frailty. R recovered the Weibull scales and shapes from the two marginal calibration equations at ages 10 and 20. All five parameter pairs round to the cloud report's values. [Resolved calibration](results/weibull_calibration.tsv)

### Observation and reference parameters

R assigned each eligible person one loss day shared across both traits. One pair of independent uniforms per ID controlled assignment and timing across regimes, models and ages. For assigned loss, the age was 20U, 20U² or 20√U. Follow-up began at birth and ended at loss or the administrative horizon. Death, delayed entry, enrichment and trait-specific windows were outside the design.

Onset and loss ages were rounded to days using 365.25 days per year. A diagnosis on the loss day won the tie. A diagnosis contributed to an age-specific table only when its day divided by 365.25 was strictly below that age. The administrative endpoint used the first whole day reaching the specified age. Nordic received the day-derived ages. Its Holst weights use the resulting event times, and its CIF routines apply the reviewed integer-year grouping.

The analysis retained four quantities separately.

1. The continuous liability reference is the theoretical ACE correlation, with a realized within-cohort Pearson correlation for each replicate.
2. Lifetime susceptibility is a threshold on standardized liability for LTM and cure-frailty. Pure frailty has degenerate theoretical lifetime margins.
3. The finite complete reference is the Nordic tetrachoric inversion of both traits' complete statuses among the same people at the same age. Subtracting realized liability correlation measures the change associated with expressing liability as diagnosis.
4. Subtracting the finite complete reference from each fitted point gives a paired observation error. Bias, RMSE and ordinary interval coverage also use fixed Gaussian population parameters. Prevalence has a separate fixed recorded-diagnosis target. The adjusted methods use the fixed complete diagnostic target.

For the population references, R integrated the configured joint Gaussian liabilities and conditional onset probabilities. For cure-frailty the integration domain starts at each susceptibility threshold. For pure frailty it spans the Gaussian support up to a ten-SD tail truncation. For recorded risks, the integration sums over the shared loss-day distribution, respects float32 and day rounding, and averages marginal and joint risks before Nordic tetrachoric inversion. Increasing the quadrature resolution from 64 to 96 changed correlations by at most **1.30 × 10⁻¹⁴**. Deterministic complete targets agreed with the ACE correlation within 10⁻¹¹. Finite pedigrees and empirical standardization allow realized correlations to differ from these population limits. [Population targets](results/population_targets.tsv) · [Calculation details](README.md#estimands-and-data-conventions)

## Independent censoring

The complete age-20 correlation averaged **0.29856**, the realized liability correlation **0.29530** and the fixed complete target **0.30000**. Each table entry gives the Windows and cloud mean paired errors, in that order.

| Assigned loss | Recorded prevalence, Windows / cloud | Holst IPCW, Windows / cloud | Dual CIF, Windows / cloud |
|---|---:|---:|---:|
| Complete | 0.0000 / 0.0000 | 0.0000 / 0.0000 | 0.0000 / 0.0000 |
| 5% uniform | −0.0004 / +0.0050 | −0.0046 / +0.0018 | −0.0034 / +0.0021 |
| 20% uniform | +0.0101 / +0.0142 | −0.0057 / +0.0008 | −0.0018 / +0.0027 |
| 50% uniform | +0.0334 / +0.0343 | −0.0038 / −0.0002 | +0.0069 / +0.0072 |
| 50% early | +0.0524 / +0.0554 | −0.0056 / +0.0003 | +0.0024 / +0.0064 |
| 50% late | +0.0157 / +0.0127 | −0.0036 / −0.0037 | +0.0066 / +0.0036 |

With 50% early loss, complete ADHD/autism/joint risks were **9.926% / 3.838% / 0.975%** on both platforms at reported precision. Recorded risks were **6.991% / 2.600% / 0.631%** locally and **6.978% / 2.585% / 0.634%** in the cloud. The local unresolved fraction was 49.741% and the mean Holst effective sample size was 5,022. The cloud reported 49.83% and 5,014.

| Age 20, 50% early loss | Mean estimate | Fixed method target | Paired RMSE, Windows / cloud | Paired-error MCSE, Windows / cloud | Mean sandwich SE, Windows / cloud | Covered fixed complete target, Windows / cloud |
|---|---:|---:|---:|---:|---:|---:|
| Recorded prevalence | 0.35098 | 0.35379 | 0.0544 / 0.0583 | 0.0048 / 0.0060 | 0.0383 / 0.0382 | 6/10 / 7/10 |
| Holst IPCW | 0.29295 | 0.30000 | 0.0213 / 0.0304 | 0.0069 / 0.0101 | 0.0431 / 0.0425 | 10/10 / 8/10 |
| Dual CIF | 0.30097 | 0.30000 | 0.0159 / 0.0243 | 0.0052 / 0.0078 | 0.0423 / 0.0419 | 10/10 / 9/10 |

The conventional mean was 0.00281 below its own fixed target and 0.05098 above the fixed complete target. Its intervals covered the recorded target in 10/10 replicates, compared with 9/10 in the cloud. Each replicate changes the all-attempt coverage estimate by ten percentage points. [Performance and Monte Carlo SEs](results/performance.tsv) · [Counts and risks](results/incidence.tsv)

![Paired observation error across the six censoring regimes](figures/censoring.png)

The bars show approximate 95% Monte Carlo intervals for the mean paired error, using the replicate SD and a t critical value with nine degrees of freedom.

### Investigation of the 5% loss difference

The three Windows paired errors were 0.0054, 0.0064 and 0.0055 below their cloud counterparts. These differences exceed three Windows paired-error MCSEs. The cloud report gives neither the loss seed nor cell-specific MCSEs for this regime. The Windows fixed recorded target was 0.30318 against a complete target of 0.30000.

Holding all ten complete E1 populations fixed, 128 fresh assignments of 5% loss produced a mean conventional paired error of +0.00290. The central 95% of the ten-cohort means ranged from **−0.00100 to +0.00637** and included both published and reconstructed errors. The degree of correction relative to recorded prevalence was similar across platforms. The Holst correction was −0.0042 locally and −0.0032 in the cloud. The dual correction was −0.0031 and −0.0029. Reassignment can account for the size of the observed shift. The unavailable original loss draws preclude attributing the difference exactly. These redraws are conditional diagnostics. All study performance summaries use ten independent replicates. [Loss-redraw distribution](results/loss_sensitivity.tsv) · [Cloud comparison](results/cloud_comparison.tsv)

## Phenotype mechanism and age

The ADHD–autism cohorts had mean realized liability correlation **0.56955** against theoretical **0.57364**. Mean lifetime tetrachoric correlation was **0.57537** for both LTM and cure-frailty. All complete values below agree with the cloud report at its three-decimal precision. The last three columns use 20% uniform loss.

| Model | Age | Complete, Windows | Recorded prevalence | Holst IPCW | Dual CIF |
|---|---:|---:|---:|---:|---:|
| LTM | 5 | 0.5625 | 0.5645 | 0.5605 | 0.5636 |
| LTM | 20 | 0.5745 | 0.5847 | 0.5721 | 0.5774 |
| LTM | 30 | 0.5748 | 0.5852 | 0.5725 | 0.5776 |
| Cure-frailty | 5 | 0.3304 | 0.3345 | 0.3300 | 0.3320 |
| Cure-frailty | 20 | 0.5702 | 0.5769 | 0.5698 | 0.5726 |
| Cure-frailty | 30 | 0.5753 | 0.5808 | 0.5739 | 0.5766 |
| Pure frailty | 5 | 0.0965 | 0.0914 | 0.0881 | 0.0901 |
| Pure frailty | 20 | 0.1429 | 0.1531 | 0.1409 | 0.1443 |
| Pure frailty | 30 | 0.1470 | 0.1621 | 0.1433 | 0.1464 |

At age five, pure frailty minus LTM gave a paired complete-correlation difference of **−0.46596**, MCSE **0.02785**, before observation loss. For pure frailty at age five the cloud's censored estimates were 0.102, 0.102 and 0.101. Each local difference is smaller than its local mean-estimate MCSE of approximately 0.026. The original seed-level differences are unavailable.

| Model | Age-10 complete ADHD / autism / joint risk (%) | Age-20 complete ADHD / autism / joint risk (%) |
|---|---|---|
| LTM | 6.958 / 2.015 / 0.900 | 9.990 / 3.822 / 1.846 |
| Cure-frailty | 6.973 / 2.012 / 0.761 | 9.990 / 3.833 / 1.833 |
| Pure frailty | 6.908 / 2.018 / 0.237 | 9.900 / 3.936 / 0.640 |

All 18 marginal and joint risk comparisons agree with the cloud report to 0.001 percentage point. At age 30, complete ADHD risk reached 12.206% with pure frailty and 10.066% with LTM. Matching two calibration margins leaves room for different joint risks and later trajectories. [Five-age incidence](results/mechanism_incidence.tsv) · [Complete trajectories](results/trajectories.tsv) · [Paired contrasts](results/paired_contrasts.tsv)

![Complete diagnostic correlation across five attained ages and estimates under 20% loss at the three fitted ages](figures/mechanisms.png)

## Administrative follow-up and rare comorbidity

| Cohort | Administrative age | Constant LTM, complete | Rising susceptibility, complete | Rising, recorded / Holst / dual with 20% loss |
|---|---:|---:|---:|---|
| Oldest | 35 | 0.5628 | 0.5739 | 0.5770 / 0.5727 / 0.5702 |
| Middle | 20 | 0.5769 | 0.5739 | 0.5862 / 0.5772 / 0.5796 |
| Youngest | 4 | 0.5597 | 0.5597 | 0.5640 / 0.5608 / 0.5637 |

Rising susceptibility used 65%, 80% and 100% of each trait's baseline lifetime prevalence. Its complete oldest-to-youngest change was **−0.01426**, paired MCSE **0.02648**. Complete joint risk declined from 1.075% to 0.156%. The cloud reported censored means of 0.583/0.575/0.577 in the oldest and 0.557/0.555/0.556 in the youngest. All six complete cohort means agree at the cloud's printed precision. Extending observation of the **same youngest people and the same onsets** gave complete age-4/20/35 correlations of 0.5597/0.5745/0.5753. The four-year administrative analysis supports the four-year parameter. The age-20 and age-35 values require the extended histories.

![Cohort-specific complete references and estimates under 20% uniform loss](figures/cohorts.png)

| Autism–ID with 20% loss | Autism cases, Windows / cloud | ID cases, Windows / cloud | Joint cases, Windows / cloud |
|---|---:|---:|---:|
| Age 5 | 50.6 / 50.6 | 114.1 / 113.0 | 3.0 / 3.3 |
| Age 20 | 347.1 / 348.2 | 147.6 / 145.9 | 25.5 / 25.2 |

Counts are means per 10,000 people. Median recorded age-five comorbidity was 2.5 in Windows and two in the cloud. Replicate 9 had zero complete age-five joint cases. Nordic returned −1 under complete and 20% loss for all three methods. The independent simACE table check returned −0.82306 for the complete table. For each of the six method/regime combinations, 8/9 available intervals covered the fixed complete target **0.28636**, or 8/10 attempts. All ten point estimates, including the boundary, enter the means and RMSEs. [Replicate estimates](results/replicate_estimates.tsv) · [Interval diagnostics](results/diagnostics.tsv)

![Complete and recorded autism–ID joint counts in each independent replicate](figures/rare_joint_counts.png)

## Reproduction and validation

Two full Windows runs regenerated the ten seeds. Every aggregate fit column matched exactly in all 1,560 rows, including point estimates, sandwich SEs, interval endpoints, counts and statuses. The complete-trajectory columns and all transfer digests also matched across the two runs.

- **Exact local checks.** The seed-42 smoke run reproduced 3,000 pedigree records, 1,000 phenotyped people, liability correlation 0.25524062423767235 and 107/37 cases. The final pilot transferred float32 ACE components and onsets, float64 liabilities, integer IDs and complete parent links. A separate PyArrow reader matched the R values, field order and null masks in all 90 normalized files, covering 23,400,000 values. A transfer fixture included nulls, the finite cap and an onset that rounded to day 101 in float64. After simACE's float32 normalization, R correctly recorded day 100. Regenerating replicate 2's E1 early-loss cell with reversed phenotype row order reproduced the pedigree hash, counts, points, SEs and interval endpoints exactly.
- **Eligibility and no onset.** Matching used person IDs, including founder ID zero. Each non-founder parent mapped to the preceding generation. No native pilot onset was null. Missing onsets and the finite 1,000,000-year cap contribute no diagnosis at the evaluated horizons. For LTM and cure-frailty, observed lifetime indicators agreed with simACE's strict per-generation standardized liability thresholds. Pure frailty produced 328 capped ADHD ages among 300,000 phenotyped records. These represent very late event times under its generating law. The validation fixture exercised missing onset, day ties, a diagnosis exactly at the horizon, a valid age-zero diagnosis and an unsupported age. [No-onset counts](results/no_onset.tsv)
- **Numerical agreement.** The maximum complete-fit deviation from its finite reference was 4.45 × 10⁻¹⁶ or less. All 180 automatic/explicit comparisons matched exactly in age, point and sandwich SE. Independent Nordic and simACE table inversions agreed within 1.81 × 10⁻¹³ for 189 complete and 518 recorded interior tables. Every unavailable pilot interval corresponded to a retained boundary point. [Table checks](results/table_validation.tsv) · [Pilot validation](results/validation.tsv)
- **Limits of cloud matching.** The local workspace contained the narrative cloud report. Its linked pilot artifacts, resolved parameter YAML, original scripts and seed-level outputs were unavailable. The cloud workflow commit `b783d02cafd3103fe7b34830e449eab31698db54` was absent from the local object database. We used the rounded calibrations to verify the two-equation solution, the youngest eligible generation for E1/E2/rare, and the explicit grid above. The report's 180 automatic comparisons and total fit count constrain the cohort grid, but cannot identify its exact rows. We chose complete follow-up for the automatic comparison in both threshold settings and both loss settings for the extended youngest-cohort comparison. [Original cloud report in the workspace](../../../pilot_report.md)
- **Paired loss reconstruction.** The original R loss seed, RNG row order and stream offsets were unavailable. Windows used R Mersenne-Twister seed `simACE_seed + 700001`, sorted numeric IDs across all phenotyped generations, one vector of assignment uniforms followed by one vector of timing uniforms. Complete risks, liabilities, age-specific correlations and several contrasts match the published precision. Censored histories have a different randomization. Reported cross-platform comparisons establish precision or Monte Carlo agreement only where the corresponding evidence exists. [Side-by-side cloud comparisons](results/cloud_comparison.tsv)

## Native environment and execution limits

The Nordic repository began at Phase 4 `291f44ec318a758235b80b082993412033be7084`. Its installed kit is 0.2.0 at that commit, with R 4.5.3, EPIMIGHT 2.2.0 at `779c568b59862df1e73617e73c2b396d05c3fa39` and pedigreegraph 0.16.0 at `07c84e765ef183ead99191b334b9b51672a92d89`. simACE 0.3.0 is at `b623cffa54de014e425fb1f9a3aaa92e3b3c3a2b` and used Python 3.14.8. Both win-64 installation records identify Pixi 0.84.1. The installed conda records matched all 191 Nordic and 96 simACE Windows locked builds. The software table records the requested Python dependency versions, the R source pins and the three lockfile SHA-256 values. All workflow changes are under `simulations/phenotypic_correlation/`. [Verified software](results/software.tsv)

| Operation in the restricted session | Observed result and effect |
|---|---|
| `pixi --version` | `The term 'pixi' is not recognized as the name of a cmdlet, function, script file, or operable program.` Pixi's local installation metadata supplied its version. The installed interpreters ran directly. |
| Launching `.\run_windows.ps1 -Mode smoke` | `cannot be loaded because running scripts is disabled on this system.` A trial `.\run_windows.cmd smoke` returned `Access is denied.` The delivered Python launcher invokes the native interpreters directly and completed every pilot stage. |
| Starting PowerShell | The shell emitted `Attempting to perform the InitializeDefaultDrives operation on the 'FileSystem' provider failed.` Workspace reads, Git operations and the two installed statistical environments were available. |
| Python 3.14 signature inspection | An optional `inspect.signature(run_simulation)` probe raised `NameError: name 'Any' is not defined` while evaluating a type annotation. The adapter calls the installed stage functions using their declared arguments. |
| Local Git identity | `git var GIT_AUTHOR_IDENT` reported `Author identity unknown`. The workflow commit uses the per-command identity `Codex <codex@localhost>`. |
| Nordic unit suite | **514 expectations passed, one failed**, with zero test warnings or skips. The failure in `test-bivariate-workflow.R` was `pandoc version 2.8 or higher is required and was not found`. The installed executable reported 3.14. R Markdown returned unavailable even with its search directory set to the installed binary's directory. The rp, rp-sandwich and tetrachoric test contexts passed. |
| Nordic synthetic self-test | **Two checks failed and six negative-input checks passed** before the full set of downstream checks could run. The toy workflow reported `STOP pins_mismatch` and `epimight: installed NA (NA), pinned 2.2.0 (779c568b59862df1e73617e73c2b396d05c3fa39)`. The cohort-rule check also stopped on `pins_mismatch`. R's read-access probe returned −1 and `packageVersion("epimight")` reported `there is no package called 'epimight'`. Reading the installed DESCRIPTION directly verified its version and commit. The namespace, compiled pedigree engine and sandwich calculations ran successfully. |

The pilot validation and the repository regression checks have separate exit statuses. The tests above do not reproduce the cloud's 541 passed expectations and 18 successful self-test checks in this sandbox. The ordinary researcher Windows installation can rerun both via the `regression` command. The ten-replicate pilot leaves substantial uncertainty in coverage and rare-age comparisons. Production sizing, parallel scheduling and benchmarking remain deferred for researcher review. [Native execution instructions](README.md#run-in-the-prepared-workspace)
