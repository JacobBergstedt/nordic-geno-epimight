# Nordic EPIMIGHT Phase 4 implementation report

## Result and revision

The development branch now estimates genetic covariance, residual covariance and bivariate heritability for each requested birth cohort, genetic direction, family relationship and phenotypic method. Each supported estimate has a pedigree-aware sandwich standard error (SE) and a 95% confidence interval (CI). The genetic and phenotypic estimates share people and families. Their estimated sampling covariance enters both derived SEs.

| Revision or dependency | Value |
|---|---|
| Development branch | `phenotypic-correlation` |
| Current Git commit SHA, including this report | `$Format:%H$` |
| Phase 4 implementation, examples and tests | `012587c593a806861e5d23fd26ac1f9562067eb7` |
| Phase 3 branch tip used for regression | `64dcdb69623fe10f338ce544521d31686c3f8db2` |
| Native EPIMIGHT | 2.2.0, `779c568b59862df1e73617e73c2b396d05c3fa39` |
| pedigreegraph | 0.16.0, `07c84e765ef183ead99191b334b9b51672a92d89` |
| Tested runtime | Linux x86-64, R 4.5.3, locked Pixi environment, pedsum v0.18.0 |

The downloadable Markdown carries the exact branch-tip SHA. Git substitutes that value during `git archive`. In a raw checkout the field is an archive placeholder and `git rev-parse HEAD` gives the checkout revision. The supplied Git bundle contains the branch with its history and can be cloned independently. The changes were committed locally. All examples, comparisons and validation used synthetic data.

## 1. Parameters and component estimators

Within a stratum, let $A=\widehat r_{hh}$ be the native directional liability-scale genetic covariance, and let $P=\widehat r_p$ be the unordered within-person phenotypic correlation for the selected method and age. Phase 4 reports

$$
\widehat E=P-A, \qquad \widehat H_{\rm biv}=\frac{A}{P}\quad(P\ne0).
$$

$E$ is the residual covariance under the genetic model. An exclusively environmental interpretation would require the additive genetic model and trait measurement to be adequate and other sources of covariance to be negligible. Nonadditive effects, gene–environment dependence, selection, or differing age-specific targets can contribute to the residual. $H_{\rm biv}$ is a ratio of signed covariances. An opposing residual can yield values above one or below zero. Points and intervals are on their original scales.

### Phenotypic correlation

At age $h$, define $D_j$ as diagnosis of trait $j$ strictly before $h$. The three methods produce two marginal risks $K_1,K_2$ and a joint risk $K_{12}$. With $q_j=\Phi^{-1}(K_j)$, the within-person liability correlation solves $\Phi_2(q_1,q_2;P)=K_{12}$. This is equivalent to using upper-tail liability thresholds. Incompatible risks and constant margins have explicit diagnostics. A Fréchet boundary with nonconstant margins yields a point at $-1$ or $+1$.

| Method | How the three risks are estimated | Treatment of incomplete observation |
|---|---|---|
| `prevalence` | Means of the recorded indicators $D_1,D_2,D_1D_2$ over the common eligible people | An earlier recorded diagnosis counts. Subsequent unobserved diagnoses do not enter. Under loss the estimand is the correlation of recorded statuses. |
| `holst_ipcw` | Normalized inverse-probability-weighted means of the same indicators over resolved pairs | For resolution at time $B_i$, the weight is $1/\widehat G(B_i-)$ from the shared reverse Kaplan–Meier loss process. Unresolved pairs contribute zero weight. The influence calculation includes estimation of $G$. |
| `dual_cif` | Native cumulative incidence functions (CIFs) for each marginal diagnosis and for both diagnoses, all at $h-$ | A dual diagnosis occurs at the later diagnosis time. Death before both diagnoses competes, and ordinary loss censors. The method uses the three native CIF influence contributions. |

The fit intersects eligible IDs after the kit's existing trait rules. The automatic horizon is the integer part of the smaller of the two maximum observed endpoint ages among those people. A requested integer age uses the same left-limit convention and must have support. Both adjusted methods require explicit confirmation of shared observation from birth and pass the Phase 2 consistency checks. The required observation and censoring assumptions apply independently of the sandwich calculation. The plan can select any combination of the three methods.

### Genetic covariance

The native `rhh` is the intermediate covariance from the stratum calculation behind EPIMIGHT's `run_rg`. In supported native rows it is also $r_g\sqrt{h_1^2h_2^2}$. The Phase 3 adapter obtains the original point, relatedness and source CIFs from the fitted native analysis. Let $K_c$ and $K_{rc}$ denote the index population and cross-trait family-history CIFs at `age_kc`, and $K_f$ the relatives’ trait population CIF at `age_kf`. With $t_j=\Phi^{-1}(1-K_j)$, $I=\phi(t_f)/K_f$ and relationship coefficient $c$, the native calculation is

$$
A=\frac{t_c-t_{rc}\sqrt{1-(1-t_f/I)(t_c^2-t_{rc}^2)}}
        {c\{I+(I-t_f)t_{rc}^2\}}.
$$

Direction, familial weights, the two native heritability eligibility checks and their selected ages (`age_h2_t1` and `age_h2_t2`) are inherited from EPIMIGHT. The native analytical SE (`rhh_se_native`) and the Phase 3 sandwich SE (`se_sandwich` in `rhh.tsv`) have separate columns. The derived SEs use the sandwich contributions.

## 2. Joint influence calculation

For each person $i$, let $a_i$ and $p_i$ denote the Phase 3 case-multiplier contributions for $A$ and $P$. For $P$, the gradient of the tetrachoric inverse maps the three risk influences to one signed score. For $A$, the native numerical Jacobian in the three CIFs multiplies the weighted CIF influences at the actual native ages. Scores carry their original component-specific sample-size or weight normalization.

The code joins scores by **text person ID** over the union of both estimators’ IDs and aligns them to the pedigree graph. A person absent from one estimator receives zero for that component. Relatives and ancestors with zero scores can connect people in the graph. If $\mathcal P_d$ contains each unordered qualifying pair through the configured degree $d$, the existing quadratic form and its cross-product are

$$
V(u)=\sum_i u_i^2+2\sum_{\{i,j\}\in\mathcal P_d}u_i u_j ,
$$

$$
C(a,p)=\sum_i a_i p_i+\sum_{\{i,j\}\in\mathcal P_d}(a_i p_j+a_j p_i).
$$

Both relative-pair orientations contribute, including when two relatives contribute to different estimators. The pair kernel uses the existing unit-per-qualifying-pair convention. The coefficient $c$ in the genetic point formula has a different role. The implementation uses `pedigree_variance` and its native relationship moments. It needs neither individual-by-individual matrices nor an additional division by sample size.

For regular positive component variances $v_A$ and $v_P$, set $s_A=\sqrt{v_A}$ and $s_P=\sqrt{v_P}$. Standardized polarization estimates the signed cross-covariance without subtracting marginal variances of very different magnitudes,

$$
\widehat C=s_A s_P\{1-\tfrac12 V(p/s_P-a/s_A)\}.
$$

The primary calculation for the derived variances passes the combined scores through the same pedigree sum,

$$
e_i=p_i-a_i,\qquad h_i=\frac{a_i}{P}-\frac{A p_i}{P^2}
                       =\frac{a_i-(A/P)p_i}{P}.
$$

The code verifies the direct results against

$$
V(e)=v_P+v_A-2\widehat C,\qquad
V(h)=v_A/P^2+A^2 v_P/P^4-2A\widehat C/P^3.
$$

The implied correlation must be finite and within $1+\sqrt{\epsilon}$ in absolute value, where $\epsilon$ is double-precision machine epsilon. The direct/delta agreement check rescales by the largest component SE term or square root of the absolute direct variance and uses tolerance $4\sqrt{\epsilon}$ on that scale. These tolerances diagnose numerical inconsistency. An unsupported joint result gets a named status and missing interval. The fitted cross-covariance and available raw variance diagnostics remain inspectable. For supported positive variance the ordinary interval is the point $\pm 1.96$ SE.

## 3. Eligibility, age and numerical decisions

| Situation | What the local result records |
|---|---|
| Different phenotypic and genetic horizons | All five selected ages, the requested phenotypic age, `cif_ages_differ` and `h2_ages_differ`. A compatible age-mismatched row can have a point and interval. |
| Unequal eligible samples | `rp_n`, `n_genetic` (unique union of the three native cohorts), `n_overlap` (paired people in that union), `n_common_margins` (paired people in both native population margins) and `n_cross` (native cross-cohort rows). Compatible partial overlap uses zero-padded scores. |
| Substantive mismatch | On shared IDs the native population endpoints must agree with the corresponding checked trait status and integer age. Contradictory common observation histories up to $h$, a zero three-way marginal overlap, or a declared `compatible=FALSE` blocks the derived points. `compatibility` and `n_history_conflicts` record the reason or count. The individual component tables remain available. |
| Missing or unidentified component | `missing_rp` or `missing_rhh` with the separate component statuses. These include `constant_margin`, unsupported ages and `no_native_point`. If both are missing the joint label is `missing_rp` and both component columns give their own cause. |
| Boundary or unsupported variance | Keep finite, compatible point estimates. A boundary, failed influence evaluation or invalid component variance suppresses joint uncertainty. A negative direct pedigree sum remains visible. A zero direct variance has SE zero and missing Wald bounds. |
| Exact zero denominator | The ratio is undefined. The code recognizes $P=0$ and the exact fitted independence equation $K_{12}=K_1K_2$, which can leave a last-bit root residual. There is no denominator offset. A compatible residual can still be estimated. |
| Weak nonzero denominator | When the supported 95% CI for $P$ includes zero, retain the finite ratio, flag `weak_denominator` and report a supported linearized SE. Withhold both ordinary ratio limits. If component uncertainty is unavailable the component diagnostic propagates. |
| Ratio outside the unit interval | Retain the estimate and any supported untruncated limits. `ratio_outside_unit` records the result. A finite negative ratio is covered by the tests. |
| Incompatible joint moments | `incompatible_joint_covariance` reports a failed covariance bound or direct/delta disagreement, with the reason in `joint_note`. Joint-score evaluation errors receive `joint_variance_failed`. |

A fixed phenotypic horizon can therefore be compared with the automatic fit while using the same native genetic point. Unequal ages can change the scientific interpretation even when all numerical checks pass. Agreement of dates, statuses and overlap certifies only what the input records can demonstrate. Substantive target compatibility remains a site decision.

## 4. Workflow, outputs and disclosure

A plan can add `bivariate_analyses: bivariate.tsv`. The existing pedigree, trait files, legacy analyses table and stratification continue to drive the study. The optional TSV takes `trait`, `relatives_trait` and a comma-separated `parameters` selection from `rp`, `rhh`, `residual_covariance` and `bivariate_heritability`. Optional columns are `relationship`, `methods`, `age`, `shared_observation` and `compatible`. A relationship code is required for genetic or derived parameters. A blank age selects the Phase 2 rule. Blank methods select all three. `shared_observation` defaults to false. `compatible` defaults to true for these common checked inputs and can be set to false for a known mismatch. A new-only study can use a header-only legacy analyses TSV.

| Stage | Phase 4 behaviour |
|---|---|
| `check` | Parse and validate selections, relationship degree, ages and declarations. Include the optional table in the plan checksum and changed-input detection. |
| `cohort` | Reuse `build_cohort`, trait rules, index population and relative pairs. Include cohorts needed by new genetic directions. A phenotypic-only study can run without family-history rows. Build the legacy cohort summary on its original traits and relationships. |
| `epimight` | One phenotypic job per unordered pair and requested horizon bundles its distinct methods and all strata. One `rhh` job per ordered pair and relationship serves every method and horizon. Derived jobs join the saved full-precision points. The current pair’s histories and direction’s native time-to-event tables are reused in memory. Named scores are regenerated on demand. Calls, parameters, warnings, errors and timing use the existing job record. |
| `tables` | Write requested component and derived tables to the site output root. Derived requests include their components. `rp.tsv` is unordered, `rhh.tsv` is directional and `biv.tsv` joins the two and adds the signed covariance, derived estimates, variances, SEs, intervals and diagnostic flags. The Step 3 and Step 4 RDS objects retain full precision. TSVs use the existing six-significant-digit convention. |
| `report` | Extend the existing local R Markdown report with cohort tables and forest plots for the requested parameters. A supported point can be displayed without an interval. Cohort estimates remain separate. |
| `export` | Use the original allowlist of `h2.tsv`, `rg.tsv`, `cif.tsv` and `cohort_summary.tsv`, the sanitized run record, and an HTML report rendered separately from these files. The optional result block, tables and plots stay site-local. Earlier-stage reruns invalidate stale later outputs. |

Individual records, histories, weights and influence vectors are excluded from the new aggregate outputs. The local tables themselves require disclosure review. In particular, joint risks and ratios, multiple estimation methods, reverse directions, ages and overlapping cohorts can reveal counts by deduction. The downloadable example contains fabricated aggregate outputs for methodological review. It does not establish an export rule for empirical sites.

## 5. Worked synthetic study

The example uses seed 41011 and 300 independent two-child families, with 600 children having trait records and 600 synthetic founders providing pedigree links. The annual cohorts contain 294 children in 1990, 296 in 1991 and 10 in 1992. The generator uses shared family and person liabilities, a common administrative end at 20 years, per-person shared observation loss (18% assigned) and mortality (8% assigned). Intellectual disability (ID) has no diagnoses in the smallest cohort by design. ADHD, autism and ID are illustrative labels.

The study requested full siblings, both ADHD–autism genetic directions, all three methods, and an additional age-15 `holst_ipcw` sensitivity fit for ADHD on relatives with autism. All six stages completed. All 24 jobs ran successfully (11 legacy, four phenotypic, four genetic and five derived). The local run produced 30 phenotypic, 12 genetic and 39 derived rows. Of the 39 derived rows, 26 had supported points and intervals for both quantities, seven carried `missing_rp` and six `missing_rhh`. Twenty-two supported ratios exceeded one. Two supported rows used different phenotypic and genetic CIF ages. The sparse cohort triggered three expected few-case input warnings. Six rows had a phenotypic CI spanning zero and a missing genetic point. A separate test exercises a finite weak-denominator ratio.

For the **1990 ADHD index / autism in full siblings** stratum, all four native ages were 20. The two marginal genetic populations and the phenotypic analysis had 294 common children, and 67 children contributed to the cross-trait family-history cohort. The native genetic estimate was $A=0.7457905$ (sandwich SE 0.236180).

| Phenotypic method | $h$ | $P$ (SE) | $\widehat C(A,P)$ | $E=P-A$ (SE) | 95% CI for $E$ | $H_{\rm biv}=A/P$ (SE) | 95% CI for $H_{\rm biv}$ |
|---|---:|---:|---:|---:|---|---:|---|
| `prevalence` | 20 | 0.640009 (0.071872) | 0.00883377 | −0.105782 (0.208036) | [−0.513532, 0.301968] | 1.165282 (0.321002) | [0.536118, 1.794446] |
| `holst_ipcw` | 20 | 0.626283 (0.079791) | 0.00939500 | −0.119508 (0.208224) | [−0.527627, 0.288612] | 1.190821 (0.328915) | [0.546148, 1.835494] |
| `dual_cif` | 20 | 0.615725 (0.079777) | 0.00969390 | −0.130065 (0.206779) | [−0.535351, 0.275220] | 1.211239 (0.331391) | [0.561713, 1.860766] |
| `holst_ipcw`, fixed age | 15 | 0.662808 (0.094017) | 0.00866272 | −0.082982 (0.217473) | [−0.509230, 0.343265] | 1.125198 (0.328742) | [0.480864, 1.769532] |

With autism as the index trait and ADHD in the relative, the same 1990 prevalence estimate $P=0.640009$ was reused. The native directional $A$ was 0.700487 and the resulting ratio was 1.094496. These synthetic numbers illustrate the estimands and their uncertainties. They carry no empirical interpretation for the named conditions.

## 6. Joint-moment and regression validation

| Check | Result |
|---|---|
| Explicit cross-products on a small pedigree | Three independent full-sib pairs, shuffled and partially overlapping score lists, with `001`, `1` and `1.0` as distinct IDs. Summing family products gives $v_A=0.000872$, $v_P=0.000258$, $C=0.000222$ and $V(E)=0.000686$. At $A=0.53,P=0.37$, $V(A/P)=0.00559080$. Both direct sums agreed with the explicit delta expressions. |
| Independent derivative check | A central perturbation of the two fitted scalars along each pair of person scores (step $10^{-5}$) reproduced the ratio influence with maximum absolute error below $10^{-9}$. Injected inconsistent marginal variances triggered both the covariance-bound and the delta-disagreement checks. |
| Different fitted populations | With 294 native genetic participants, every fourth person in the ordered paired histories was omitted from the phenotypic fit, leaving 221. All 221 overlapped both genetic margins. The signed covariance was 0.00728249025891548 from independently summed sibship products. The production result differed by $3.66\times10^{-16}$. Absolute variance differences were $4.86\times10^{-17}$ for the residual and $5.97\times10^{-16}$ for the ratio. |
| Full example | Across 26 supported derived rows the maximum absolute difference between direct pedigree variance and the unscaled delta expression was $4.02\times10^{-15}$ for $E$ and $1.27\times10^{-14}$ for $A/P$. |
| Numerical and eligibility controls | Passed for finite negative/out-of-range ratios, exact zero and last-bit independence, finite weak denominator with SE and suppressed CI, boundaries, missing components, inconsistent definitions, disjoint targets, plan-declared incompatibility and differing ages. An added parent–offspring request had a reusable $P$ and an unavailable native $A$. |
| Phase 3 direct component regression | A separate installation of the Phase 3 commit refitted the full example. All 30 phenotypic rows matched in all 36 original fields plus the requested-age comparison key. All 12 genetic rows matched in all 24 fields, including the native and sandwich uncertainties. The maximum numerical difference was zero. |
| Phase 2 point regression | Reran the original eight-scenario, 60-replicate, 2,500-person simulation. Its complete summary TSV matched the reviewed Phase 2 file byte for byte (SHA-256 `7478793a0ee4fd6f2bc31e1b9a05252e31d5ac3a709711263b1492c45371c3a5`). |
| Legacy synthetic self-test | All 18 checks passed. The 42 jobs had 39 successes and three expected native stops with missing estimates. All 42 raw result tables or expected empty results matched Phase 3. Full-precision `h2` (28 rows), `rg` (24) and `cif` (3,684) matched exactly. The three TSVs and `cohort_summary.tsv` were byte-identical. The rule-coverage fixture matched on all 444,848 rows across 13 traits and eight relationships. |
| Legacy results with the optional plan enabled | Compared the same synthetic example against the previous kit with the option absent. All 11 raw legacy job outputs, four `h2` rows, four `rg` rows and 204 `cif` rows matched exactly. All four legacy summary TSVs were byte-identical. |
| Stage reruns and disclosure | The workflow test repeated `tables` and `epimight`, verified invalidation and regenerated the same TSV checksums. Changing the optional plan required a fresh `check`. The local HTML included the new tables/plots. The exported HTML and run record excluded them, and the export summary excluded the optional-only ID groups. Separate new-only phenotypic and genetic plans each completed all six stages. |
| Tests, lint and installation | 541 test expectations passed, with 0 failures, 0 test warnings and 0 skips. The configured package, setup and fixture-script lint checks returned zero findings. The Linux locked Pixi environment and `setup` succeeded with both dependency pins verified. |

Three existing upstream package-load warnings about `first`, `between` and `last` appeared when loading EPIMIGHT. These were outside the testthat counts. During development two test expectations initially failed (a malformed test boolean was coerced to missing before being written, and a rerun assertion expected different diagnostic text). The fixtures/assertions were corrected and rerun. An initial enabled-versus-disabled comparison found that re-reading the summary changed the TSV quoting of birth years. The final implementation selects the legacy grid before writing the original typed summary, and the comparison now passes byte for byte. Lint indentation findings were fixed. Pixi initially encountered a read-only default cache. Selecting the workspace cache allowed the same locked environment installation and setup to finish. The requested Linux checks were executed. The full earlier Phase 3 multi-regime Monte Carlo study, Windows builds, container builds, production-scale performance and empirical-site deployment were unexecuted in this phase.

## 7. Focused full-sibling follow-up

The single additional simulation repeats the Phase 3 **complete-follow-up** sibling design with seed **41023** and **400 independent replicates**. Each replicate has 800 independent sibling pairs (1,600 people) in one stratum, true within-person liability correlation 0.45, nominal risks 0.20 and 0.10, and fixed age 20. Each of two independent Gaussian coordinates combines a shared family draw and an individual draw divided by $\sqrt 2$, giving a same-coordinate sibling correlation of 0.5. The second trait is then formed using the within-person correlation. The Phase 2 generator converts liabilities to dated diagnoses. There is administrative follow-up to 20 without earlier loss or mortality. All methods use the same simulated people within a replicate.

| Method | Finite / attempted | Mean $P$ | Empirical SD | Mean sandwich SE | SE / SD | 95% coverage of 0.45 | Max absolute variance difference from explicit sibship sum |
|---|---:|---:|---:|---:|---:|---:|---:|
| `prevalence` | 400 / 400 | 0.449493 | 0.051292 | 0.050051 | 0.975796 | 377/400 (94.25%) | $1.440\times10^{-16}$ |
| `holst_ipcw` | 400 / 400 | 0.449493 | 0.051292 | 0.050051 | 0.975796 | 377/400 (94.25%) | $1.440\times10^{-16}$ |
| `dual_cif` | 400 / 400 | 0.449493 | 0.051292 | 0.050051 | 0.975796 | 377/400 (94.25%) | $1.445\times10^{-16}$ |

For each replicate the independent calculation formed the three centered complete-data indicators, multiplied by the tetrachoric gradient, divided by $n$, then squared and summed family totals. The maximum absolute discrepancy with the native pedigree variance was below $1.45\times10^{-16}$. The results TSV was also identical when the simulation was run against the separate Phase 3 installation.

In the original 100-replicate complete-sibling run (seed 30711), the empirical SD was 0.055230, mean SE was 0.050101, SE/SD was 0.9071 and coverage was 90/100. The original gap of roughly 9% in complete follow-up fell to **2.42%** on the new seed. The relative Monte Carlo uncertainty of the new empirical SD is approximately $1/\sqrt{2(400-1)}=3.54\%$ under approximate normality. The estimated coverage Monte Carlo SE is 1.16 percentage points. Mean SE was close across the two seeds while empirical SD varied. This check found no implementation discrepancy in the complete-sibling pedigree sum. Its design does not answer the earlier question under censoring or more complex kinship. The implementation applies the existing variance scale throughout.

## 8. Changed files and reused functionality

All `R/`, `inst/`, `man/` and `tests/` paths in this table are relative to `kit/nordicepimight/`.

| Files | Main functions or change |
|---|---|
| `R/bivariate.R` | New `align_biv_scores`, `biv_cross`, `biv_delta_agrees`, `biv_intervals`, `biv_population`, `biv_stratum` and `biv_direction` implement joint inference, diagnostic handling and matching. |
| `R/bivariate_plan.R` | New `read_biv_plan`, `biv_pair_id`, `cohort_requests`, `biv_jobs` and `run_biv_job` validate and schedule optional requests and reuse components. |
| `R/study.R`, `R/check.R`, `R/cohort.R` | `read_study`, `check_inputs`, `plan_files`, `build_cohort` and `run_cohort` attach the optional table, build required native inputs and preserve the legacy summary. |
| `R/epimight.R`, `R/rp.R`, `R/rhh.R`, `man/estimate_rhh.Rd` | `run_job` and `run_epimight` track the new jobs through the existing mechanism. `rp_estimates` and `rhh_estimates` let the public `estimate_rp` and `estimate_rhh` use the same calculations as the pipeline. The genetic adapter can accept its existing pipeline and reuse its native TTEs. |
| `R/tables.R`, `R/steps.R`, `R/export.R`, `inst/report.Rmd` | Extend `build_tables`, `run_record`, output invalidation, local rendering and `export_record`. Keep legacy TSV rounding and the external allowlist. |
| `inst/validation/bivariate-plan/`, `inst/validation/bivariate_example.R` | Example `plan.yaml`, `traits.tsv`, `analyses.tsv`, `bivariate.tsv` and reproducible `write_bivariate_example` generator. |
| `inst/validation/sibling_followup.R`, `inst/validation/sibling-followup-results.tsv` | Reproducible simulation and the three aggregate result rows. |
| `tests/testthat/test-bivariate.R`, `test-bivariate-plan.R`, `test-bivariate-workflow.R` | Focused mathematical, parsing, partial-overlap, job reuse, disclosure and stage-rerun tests. All three files are in `tests/testthat/`. |
| Repository `README.md`, `plan/README.md`, `docs/bivariate.md`, `phase_4_report.md`, `.gitattributes` | Usage and plan documentation, methodological report and commit-stamped archive export. |

The implementation reuses the kit’s `apply_rules`, `rp_pair`, `rp_observation`, `rp_cached_margin`, `rp_person_influence`, `rg_args`, `rhh_cohorts`, `rhh_person_influence`, `sandwich_pedigree`, `pedigree_variance`, `sandwich_summary`, table writers and `plot_forest`. Native EPIMIGHT supplies `Pipeline`, cached CIF/TTE access, `CumulativeIncidenceAnalysis`, `GeneticCorrelationAnalysis` and the degree-limited pedigree moment implementation. The branch keeps the existing native packages, dependency lock, input schemas, genetic point methods and legacy synthetic fixtures.

## 9. Installation and reproduction

Clone the supplied full-history bundle into a fresh directory. Confirm the printed SHA against the revision table. A first-time Pixi setup needs access to the locked dependencies. The bundle contains the source history. For an offline site, prepare this exact revision through the kit’s existing image-build procedure in an authorized build environment.

```sh
git clone --branch phenotypic-correlation /path/to/nordic-epimight-phase-4.bundle nordic-phase4
cd nordic-phase4
git rev-parse HEAD
pixi install --locked
pixi run setup
pixi run test
pixi run lint
pixi run selftest synthetic-selftest
```

Run the installed example from the repository root using fresh directories. The generation command writes entirely new synthetic site files.

```sh
pixi run Rscript -e 'source(system.file("validation","bivariate_example.R",package="nordicepimight")); write_bivariate_example("synthetic-site")'
pixi run study synthetic-site/site.yaml synthetic-out
```

The local output root contains `rp.tsv`, `rhh.tsv`, `biv.tsv` and `report.html`. The file `4_tables/tables.rds` contains the full-precision summaries. A separate `6_export/` is created under the established site export rules. A second download packages the three fabricated result tables, the synthetic local HTML report and the sibling simulation summary.

To rerun just the later stages or the simulation from the same checkout,

```sh
pixi run tables synthetic-site/site.yaml synthetic-out
pixi run report synthetic-site/site.yaml synthetic-out
pixi run export synthetic-site/site.yaml synthetic-out
pixi run Rscript kit/nordicepimight/inst/validation/sibling_followup.R > sibling-recheck.tsv
```

## 10. Decisions before empirical analysis

1. Sites need to establish common observation from birth, shared exit/death definitions, trait eligibility and substantive target compatibility. A common person identifier establishes linkage only. Informative loss, poor weight support and incompatible definitions can change the component estimands.
2. Each cohort result should be reviewed with all selected ages, eligible overlaps, adjustment diagnostics and native genetic availability. Fixed phenotypic ages provide a sensitivity analysis. Distinct native ages and relationship-specific or directional estimates retain their original interpretations.
3. The sandwich is first-order and conditional on the selected horizons, available pedigree, degree cutoff and native familial weights. The three methods agree under complete follow-up. The focused sibling result gives limited information about censoring, extended pedigrees and sparse empirical strata. Genetic estimator bias/coverage, derived ratio coverage and country pooling were outside this validation.
4. A finite ratio with a denominator CI spanning zero has a diagnostic SE and missing ordinary CI. Sparse margins, boundary fits and failed covariance checks warrant inspection of the component rows. The choice of any alternative ratio interval or a primary phenotypic estimator remains open.
5. Site disclosure authorities need a joint release rule covering inferred comorbidity counts and comparisons across cohorts, methods, directions and sensitivity ages before the new summaries can enter an external export. Production-scale resource checks and the authorized site installation are separate from this synthetic validation.
