# Phase 3 implementation report

## Findings

Nordic EPIMIGHT now returns pedigree-aware sandwich standard errors and 95% intervals for all three within-person phenotypic correlations (`rp`) and for the existing directional, stratum-specific genetic covariance (`rhh`). Phase 3 uses the same point estimates, age selections and dependency pins as Phase 2. All development and validation used synthetic data. Selection of a primary phenotypic estimator remains open.

The unit suite passed 459 expectations, lint returned zero findings and all 18 legacy self-test checks passed. In 100 replicates of 1,600 independent people per regime, coverage of each method’s stated target was 93–98%. In 800 full-sibling pairs per replicate it was 90–94%. Under heavy early loss, conventional intervals covered the complete-observation correlation in 47% and 45% of replicates respectively. The Holst and dual-CIF intervals covered that target in 96% and 98% of independent-person replicates and 91% and 93% of sibling replicates.

| Revision or software | Value |
|---|---|
| Local branch | `phenotypic-correlation` |
| Current Git commit SHA, including this report | `$Format:%H$` |
| Phase 3 implementation and validation commit | `68ad2fdd641cb17b1ccde236a612d42369421dab` |
| Reviewed Phase 2 parent | `fa25c874ff8f84437e918f8aeacc023fcc659d12` |
| Validation environment | R 4.5.3, nordicepimight 0.2.0, data.table 1.18.6.1 |
| EPIMIGHT | 2.2.0 at `779c568b59862df1e73617e73c2b396d05c3fa39` |
| pedigreegraph | 0.16.0 at `07c84e765ef183ead99191b334b9b51672a92d89` |

## Phenotypic parameter and delta method

Each stratum uses the intersection of the two traits’ eligible probands after the existing follow-up and hierarchy rules. Every eligible person contributes once, including people without known relatives. Two status records supply effective ages $t_{i1},t_{i2}$ and codes 0 for censoring, 1 for diagnosis and 2 for competing death under the shared-observation definition. The default horizon $h$ is the smaller of the two largest observed integer endpoint ages in the stratum. A supported integer age can also be specified. Diagnosis strictly before $h$ counts. All derivatives condition on the realized horizon and eligibility rules.

Let $X_i=(X_{i1},X_{i2},X_{i1}X_{i2})$, where each indicator records a diagnosis of its trait before $h$, and let $K=(K_1,K_2,K_{12})$ be the three probabilities supplied by a method. The tetrachoric correlation solves $\Phi_2(a,b;r_p)=K_{12}$, with $a=\Phi^{-1}(K_1)$ and $b=\Phi^{-1}(K_2)$. In the interior, write $s=\sqrt{1-r_p^2}$ and $f=\phi_2(a,b;r_p)$. Phase 3 uses the existing analytical gradient

$$
g=\frac{1}{f}\left(-\Phi\left(\frac{b-r_pa}{s}\right),\,
                    -\Phi\left(\frac{a-r_pb}{s}\right),\,1\right)^\top .
$$

Give person $i$ a multiplier $1+\epsilon$ on every occurrence of that person. Let $\phi_i$ be the three derivatives of the fitted probabilities at $\epsilon=0$. Their units already include the sample-size normalization. The person’s correlation contribution is $\psi_i=g^\top\phi_i$. Combining all three components within person carries both marginal–joint and marginal–marginal sampling covariance into the variance.

### Conventional recorded prevalence

The fit uses $\widehat K=n^{-1}\sum_i X_i$ and $\phi_i=(X_i-\widehat K)/n$. People lost before $h$ retain diagnoses already observed. The population target under censoring is the correlation of the **recorded** statuses. The simulation reports coverage of this target and of the complete-observation correlation separately.

### Holst inverse probability of censoring weighting

The existing point fit uses one pair-resolution record per person, with $L_i=\min\{\max(t_{i1},t_{i2}),h\}$. Write $R_i=1$ when both statuses are resolved. Both diagnoses, death with known prior history, or follow-up through $h$ resolve the pair. An earlier shared loss while either status is unresolved gives $R_i=0$. The method uses exact date-derived effective ages for censoring ties. Shared ascertainment from birth, independent loss within stratum and positive observation probability at required resolution times are assumptions of this analysis.

At distinct time $u$, let $d_u$ count unresolved losses and let $M_u=\#\{i:L_i>u\}$. Same-time clinical and horizon completions leave before censoring, giving $Y^*_u=M_u+d_u$ and $\lambda_u=d_u/Y^*_u$ where the denominator is positive. A time without a censoring risk set contributes no jump. The left limit and normalized estimator are

$$
\widehat G(L_i^-)=\prod_{u<L_i}(1-\lambda_u),\qquad
w_i=R_i/\widehat G(L_i^-),\qquad
\widehat K=\frac{\sum_i w_i X_i}{\sum_i w_i}.
$$

Unresolved people receive zero direct weight. Define the three-vector $z_i=w_i(X_i-\widehat K)/\sum_j w_j$ and $H_u=\sum_{i:L_i>u}z_i/M_u$ when $M_u>0$, with $H_u=0$ otherwise. Differentiating both the normalized fit and the fitted loss survival gives

$$
\phi_i=z_i-\sum_{u<L_i}\lambda_uH_u
          +(1-R_i)(1-\lambda_{L_i})H_{L_i}.
$$

For a person still followed after $u$, their multiplier increases the censoring risk set. For someone lost at $u$, it increases both its loss count and risk set. A completion at $u$ affects neither its own inverse-survival factor nor the same-time censor hazard. These three cases yield the signs and tie convention in the expression. Grouped sums by observed time, a reverse cumulative sum of $z$, and a forward cumulative sum of $\lambda H$ give all derivatives in linear work after time ordering. A synthetic two-jump test gave unresolved-person correlation contributions of −0.029739 and +0.017280. The fitted-weight variance was 0.273196, compared with 0.274412 when the weights were held fixed in the test.

### Dual cumulative incidence

The three endpoints are diagnosis 1, diagnosis 2 and the second diagnosis in either order. For the dual endpoint, both diagnoses on the same day count, death before the second diagnosis is competing, and earlier shared loss censors the outcome. Each endpoint uses the pinned Aalen–Johansen cumulative incidence function (CIF) at $F(h^-)$. All three use the same probands. A supported cached population CIF can still supply its Phase 2 point.

At integer event bin $u$ let $\lambda_1(u)=d_1(u)/Y(u)$ and $\lambda_\bullet(u)=(d_1(u)+d_2(u))/Y(u)$ use the weighted risk set and respective event counts. The incidence is $\sum_{u<h}S(u^-)\lambda_1(u)$, with $S(u)=S(u^-)(1-\lambda_\bullet(u))$. For an endpoint with weight $v_i$, the case derivative of either hazard is

$$
\dot\lambda_{a,i}(u)=\frac{v_i}{Y(u)}
  \left[\mathbf{1}\{T_i=u,\delta_i\in a\}
  -\mathbf{1}\{T_i\ge u\}\lambda_a(u)\right].
$$

Differentiating the survival product and each incidence increment gives the CIF contribution. The implementation calls `SandwichAnalysis$calculate_cif_influence` on the same integer ages at the same left limit, with unit weights for `rp`. Follow-up can be capped at $h$ because only earlier bins enter. Each of the three influence plug-ins must agree with its actual point CIF within $10^{-10}$. A mismatch produces a variance diagnostic. The competing-risk model, event ordering and CIF point engine remain those of EPIMIGHT.

## Genetic covariance

The pinned public `Pipeline$run_rg` exposes the genetic correlation and its sandwich SE. The underlying `GeneticCorrelationAnalysis$calculate_rg` returns the genetic covariance `rhh` and an **analytical** `rhh_se`. The new `estimate_rhh()` adapter reads the exact intermediate stratum row used by this pipeline. The Nordic table also represents this point as $r_g\sqrt{h^2_1h^2_2}$. Both representations were checked on the synthetic legacy study.

For the requested index trait, relatives’ trait and relationship coefficient $c$, let $K_c$ be the index population CIF, $K_{rc}$ its cross-trait family-history CIF and $K_f$ the relatives’ trait population CIF. The first two enter at `age_kc`, their native last shared age. The third enters at its own `age_kf`. Both native positive-heritability eligibility gates and their separate selected ages (`age_h2_t1`, `age_h2_t2`) are retained. Reversing trait direction can change cohort membership, weights, ages and the estimate.

Writing $t_j=\Phi^{-1}(1-K_j)$ for $j=c,rc,f$ and $I=\phi(t_f)/K_f$, the existing point calculation is

$$
r_{hh}=\frac{t_c-t_{rc}\sqrt{1-(1-t_f/I)(t_c^2-t_{rc}^2)}}
                {c\{I+(I-t_f)t_{rc}^2\}}.
$$

The native central-difference Jacobian evaluates this same calculator in its three CIF arguments with step $\min(10^{-6},10^{-3}|K_j|)$ per coordinate. Case counts and the two heritability arguments are set to one during differentiation because they do not enter this expression. The returned point always comes from the original native fit with its actual inputs.

`Pipeline$get_tte` supplies the native members and weights of each cohort. Population weights are one. The familial cross cohort uses its existing affected-to-observed-relative fraction. Let $b_j$ be the three partials and $\phi_{ij}$ the weighted, age-specific CIF contributions. The adapter uses native `assemble_influence` to form $\eta_i=\sum_j b_j\phi_{ij}$ over the union of person IDs, with zero for absence from a cohort. This retains overlap among all three CIFs and checks their plug-in values against the point row. Familial weights and classifications are treated as fixed, as they are in the pinned genetic sandwich.

## Pedigree aggregation and reported diagnostics

For either signed vector $u_i=\psi_i$ or $u_i=\eta_i$, the reported variance is

$$
\widehat V=\sum_i u_i^2+2\!\sum_{\{i,j\}\in\mathcal P_d}u_i u_j .
$$

$\mathcal P_d$ contains each unordered qualifying pedigree pair once through the study’s configured `max_degree` (the kit default is 3). The engine uses the Nordic text IDs and mother/father representation. It trims to probands and the ancestors needed to connect them, retaining external-parent links. Ancestors outside the analysis have zero contributions. The kernel gives each qualifying pair weight one. The person contributions already contain the denominator scaling, so the result requires no second division by sample size.

The calculation sends one graph-aligned column at a time to EPIMIGHT’s `calculate_pair_variances`. Its `relationship_moments` and `moments_sum` calls obtain canonical cross-products without listing all pairs or building a person-by-person matrix. The three phenotypic methods reuse a stratum graph. Production results retain aggregate estimates and diagnostics. Internal helpers regenerate named contributions for a specified point and cohort when needed.

| Output | Meaning |
|---|---|
| `variance_sandwich`, `se_sandwich` | Signed pair sum and its supported square root |
| `l95_sandwich`, `u95_sandwich` | Point ± 1.96 sandwich SE on the original scale. Limits can extend beyond ±1. |
| `status`, `note` | Point availability. Phenotypic boundaries retain ±1 and constant margins remain unidentified. Genetic strata without a native point carry `no_native_point`. |
| `variance_status`, `variance_note` | `ok` for a supported interval. Ineligible histories, an unsupported age, invalid risks or a boundary propagate their point diagnostic. Failed alignment, a nonfinite gradient or a CIF disagreement gives `variance_failed` with the cause. |
| Nonpositive or nonfinite sums | `negative_variance` retains the signed value with missing SE and limits. `zero_variance` gives SE zero and missing limits. `nonfinite_variance` gives missing SE and limits. |
| `rhh_se_native` | Original analytical SE of `rhh`, kept alongside the separately calculated sandwich result. Existing `rg.tsv` columns keep their original meaning. |

## Synthetic validation

### Direct perturbations and reference calculations

Each case-weight refit used multipliers $1\pm10^{-5}$ simultaneously on every appearance of the person. The 11-person phenotypic fixture included tied completions and unresolved losses at two times, a competing death, diagnoses in both orders and a diagnosis at the selected horizon. The reference Holst refit rebuilt each risk set from individual records. The dual-CIF check reran the pinned weighted point engine for all three endpoints.

| Quantity checked | Maximum absolute discrepancy |
|---|---:|
| Prevalence, three risk derivatives / final `rp` derivative | $4.07\times10^{-12}$ / $1.75\times10^{-11}$ |
| Holst IPCW, three risk derivatives / final `rp` derivative | $4.27\times10^{-12}$ / $4.70\times10^{-11}$ |
| Dual CIF, three risk derivatives / final `rp` derivative | $4.28\times10^{-12}$ / $2.30\times10^{-11}$ |
| Independent multinomial delta variance versus all three complete-history estimates | 0 at printed machine precision, reference variance 0.115659426575 |
| Three `rhh` partials versus an independently differentiated closed form | $9.51\times10^{-7}$ across three triples, including a population risk of 0.008. The other two maxima were $1.11\times10^{-9}$ and $6.98\times10^{-10}$. |
| Full `rhh` person derivative versus case refits of three weighted CIFs | $6.59\times10^{-11}$ across 48 people in one stratum |
| `rhh` pedigree variance versus explicit sum of squared sibship totals | $1.09\times10^{-14}$ |

The multinomial reference used the full four-cell matrix $(\operatorname{diag}(p)-pp^\top)/n$ mapped to the three risks. Separate tests checked the signed products directly for siblings and first cousins at degree cutoffs 1 and 3, and for each phenotypic estimator in sibling groups. The genetic fixture exercised two strata, both trait directions, weighted cross cohorts, differing row order, overlapping memberships, competing death and distinct CIF ages 12 and 17.

**Numerical limitation found during testing.** An initial near-equal-margin perturbation failed when the Phase 2 root solver itself served as the numerical reference. In a table with both baseline margins $4/11$, the native and independently integrated roots agreed within $1.7\times10^{-14}$ at baseline. One perturbed root differed by $2.94\times10^{-6}$, which amplified to 0.1471 in a central derivative at step $10^{-5}$. Independent conditional-normal integration across the same perturbations agreed with the analytical sandwich derivative within $1.32\times10^{-11}$. The final suite tests ordinary native refits and this equal-margin reference separately. The Phase 2 point solver is preserved. Very small perturbations of nearly equal margins can still make numerical derivatives of that solver unreliable.

### Simulation design

The committed validation reuses the Phase 2 Gaussian-liability and event-date generator. There were 100 replicates, 1,600 people per design, one stratum, fixed $h=20$, nominal complete-observation risks 0.20 and 0.10, and within-person liability correlation 0.45. The seed was 30711. For trait $j$ the diagnosis day is the rounded value of $D\sqrt{\log\Phi(Z_j)/\log(1-p_j)}$, with $D=7305$ days. Dates produce the same effective ages and whole-year CIF bins as the kit. The Monte Carlo study used administrative end and shared loss. Competing deaths were covered in the numerical and regression fixtures.

One design sampled unrelated people. The other generated 800 independent full-sibling pairs. Each of the two independent Gaussian coordinates was the sum of a person innovation and a family innovation divided by $\sqrt{2}$ before the within-person trait correlation was applied. This gives same-coordinate sibling correlation 0.5. Both siblings share parent IDs. Loss is independent of the liabilities and drawn per person, with one exit date for both traits. The three regimes were complete follow-up, loss assigned to 35% at a uniformly sampled day fraction $U$, and loss assigned to 65% with earlier day fraction $U^2$. Designs and regimes share random draws within each replicate. Independent Monte Carlo units are the replicates.

The complete-observation target for both adjusted methods is 0.45. It is also useful for assessing the effect of loss on conventional inference. To compute the conventional method’s own target, condition on $m$, the last observable diagnosis day, capped at $D-1$. Conditional marginal probabilities are $p_j(m)=1-(1-p_j)^{((m+0.5)/D)^2}$. The validation averages both margins and their bivariate-normal joint probability over the exact rounded exit-day distribution, including administrative follow-up, then applies the same tetrachoric transform. The resulting recorded-status targets were 0.45000, 0.49669 and 0.56804.

### Simulation results

SD is the empirical standard deviation of the 100 points. Mean SE is the average reported sandwich SE. Coverage is the percentage of raw-scale 95% intervals containing the specified target. All 1,800 method-by-replicate results had finite interior points and supported intervals. The versioned `sandwich-results.tsv` contains full-precision summaries and denominators.

#### Independent people

| Regime | Method | Target | Mean rp | Empirical SD | Mean SE | Cover target (%) | Cover 0.45 (%) |
|---|---|---:|---:|---:|---:|---:|---:|
| Complete | Prevalence | 0.4500 | 0.4521 | 0.0471 | 0.0483 | 96 | 96 |
| Complete | Holst IPCW | 0.4500 | 0.4521 | 0.0471 | 0.0483 | 96 | 96 |
| Complete | Dual CIF | 0.4500 | 0.4521 | 0.0471 | 0.0483 | 96 | 96 |
| 35% uniform loss | Prevalence | 0.4967 | 0.4976 | 0.0525 | 0.0513 | 94 | 80 |
| 35% uniform loss | Holst IPCW | 0.4500 | 0.4492 | 0.0599 | 0.0580 | 94 | 94 |
| 35% uniform loss | Dual CIF | 0.4500 | 0.4543 | 0.0589 | 0.0578 | 93 | 93 |
| 65% early loss | Prevalence | 0.5680 | 0.5657 | 0.0545 | 0.0577 | 97 | 47 |
| 65% early loss | Holst IPCW | 0.4500 | 0.4455 | 0.0762 | 0.0772 | 96 | 96 |
| 65% early loss | Dual CIF | 0.4500 | 0.4538 | 0.0714 | 0.0770 | 98 | 98 |

#### Full-sibling pairs

| Regime | Method | Target | Mean rp | Empirical SD | Mean SE | Cover target (%) | Cover 0.45 (%) |
|---|---|---:|---:|---:|---:|---:|---:|
| Complete | Prevalence | 0.4500 | 0.4491 | 0.0552 | 0.0501 | 90 | 90 |
| Complete | Holst IPCW | 0.4500 | 0.4491 | 0.0552 | 0.0501 | 90 | 90 |
| Complete | Dual CIF | 0.4500 | 0.4491 | 0.0552 | 0.0501 | 90 | 90 |
| 35% uniform loss | Prevalence | 0.4967 | 0.4925 | 0.0593 | 0.0530 | 92 | 82 |
| 35% uniform loss | Holst IPCW | 0.4500 | 0.4457 | 0.0662 | 0.0597 | 94 | 94 |
| 35% uniform loss | Dual CIF | 0.4500 | 0.4483 | 0.0657 | 0.0594 | 92 | 92 |
| 65% early loss | Prevalence | 0.5680 | 0.5674 | 0.0642 | 0.0582 | 93 | 45 |
| 65% early loss | Holst IPCW | 0.4500 | 0.4555 | 0.0872 | 0.0775 | 91 | 91 |
| 65% early loss | Dual CIF | 0.4500 | 0.4552 | 0.0859 | 0.0771 | 93 | 93 |

Within the independent-person design, mean SE divided by empirical SD ranged from 0.97 to 1.08. In the sibling design it ranged from 0.89 to 0.91. In particular, complete-follow-up sibling intervals covered 90 of 100 times even though the pedigree formula reproduced explicit sibling sums. The small study leaves uncertainty about how much of this shortfall persists in larger samples or different pedigrees. At true coverage 95%, a proportion based on 100 replicates has Monte Carlo SE about 2.2 percentage points. The empirical SD itself has roughly 7% relative Monte Carlo error under approximate normality. Shared draws make comparisons between rows correlated.

### Regression and execution record

| Check | Result |
|---|---|
| Full R unit suite | 459 expectations passed, 0 failed, 0 test warnings, 0 skipped. New contexts contributed 47 phenotypic and 29 genetic/pedigree expectations. |
| Package and scripts lint | Zero findings across the package, `kit/setup.R` and `kit/selftest/build`. Two initial line-length findings were corrected. |
| Legacy synthetic self-test | 18/18 items passed. Its 42 EPIMIGHT jobs comprised 39 successful results and three expected empty-family-history jobs. The corresponding missing estimates and notes passed their checks. |
| Legacy result parity against the Phase 2 run | All 42 raw job payloads, including the three empty results, and all three unrounded final analysis tables were identical. Exported `h2.tsv` (28 rows), `rg.tsv` (24), `cif.tsv` (3,684), `cohort_summary.tsv` (27) and the Step 2 cohort (40,500) were byte-identical. The legacy rule fixture also matched all 444,848 reference cohort rows. |
| Genetic point and age parity | Six directional analyses across PO, FS and HS produced 18 stratum rows. All 16 native points had supported sandwich intervals. Two strata lacked a native point. Maximum difference from the unrounded Nordic `rhh` was $5.56\times10^{-17}$; the four selected ages were also checked against the public pipeline in both fixture directions. The default rebuilt cohort and supplied Step 2 cohort gave identical PO points and SEs. |
| Phase 2 phenotypic parity | All 30 pre-existing result columns were identical across 33 rows from eight checks, including multiple strata, missing shared-observation confirmation and unsupported ages. The full eight-regime Phase 2 simulation (60 replicates × 2,500 people) reproduced its 24 summary rows byte for byte. |
| New simulation reproducibility | Two executions produced byte-identical 18-row summaries. |
| Runtime notices | The pinned EPIMIGHT namespace emitted its three existing import-name notices for `first`, `between` and `last`. The final requested checks all ran. The early failed numerical-reference check is described above. |

## Files, reuse and implementation decisions

Paths in the table are relative to `kit/nordicepimight/`.

| Files | Functions and changes |
|---|---|
| `R/rp.R`, `R/rp_ipcw.R` | `estimate_rp` and `rp_stratum` append aggregate variance fields. `rp_pair_weights` and `rp_ipcw` expose the already-fitted censor jumps to the derivative, preserving the arithmetic of the point fit. |
| `R/rp_sandwich.R` | `rp_risk_influence` forms the three aligned contributions. `rp_ipcw_influence` differentiates the normalized weighted table and reverse KM. `rp_person_influence` applies the original tetrachoric gradient and returns a vector named by text ID. |
| `R/sandwich.R` | `sandwich_pedigree`, `pedigree_variance`, `cif_influence_at` and `sandwich_summary` handle graph construction, alignment, native CIF checks, signed variances, intervals and diagnostics. |
| `R/epimight.R`, `R/rhh.R` | `rg_args` shares the existing directional job arguments with `plan_jobs`. `estimate_rhh` reads native stratum estimates. `rhh_cohorts`, `rhh_gradient` and `rhh_person_influence` reuse native TTEs, the Jacobian and person-level assembly. |
| `NAMESPACE`, `man/estimate_rp.Rd`, `man/estimate_rhh.Rd` | Export the standalone genetic interface and document both functions, assumptions, fields and examples. |
| `tests/testthat/helper-rp.R`, `test-rp.R`, `helper-sandwich.R`, `test-rp-sandwich.R`, `test-rhh-sandwich.R` | Share existing synthetic fixtures and add the refit, multinomial, pedigree, directional, failure and age checks. All five files are in `tests/testthat/`. |
| `inst/validation/rp_simulation.R`, `sandwich_simulation.R`, `sandwich-results.tsv` | The Phase 2 generator now represents unknown parents explicitly. The new script uses its draws, dates and input format and records the aggregate validation in the same directory. |

EPIMIGHT’s public `run_rg` discards the intermediate `rhh` row when constructing its public result. Reading its pinned private `rg_estimates` avoids duplicating the native age joins, positive-heritability filters and genetic calculation. The added Jacobian needs only its three CIF inputs. The package also uses the pinned internal `SandwichAnalysis` class, as the kit’s existing technical tests do. These interfaces should be rechecked when either dependency pin changes. The new Holst derivative fills the one gap specific to the estimated shared censoring distribution. The ordinary multinomial influence and the three native CIF influences cover the other two phenotypic fits. The additions live in Nordic EPIMIGHT.

## Synthetic use and reproduction

With the committed kit installed in its pinned environment, this example reproduces one 500-person synthetic analysis.

```r
library(nordicepimight)
source(system.file("validation", "rp_simulation.R", package = "nordicepimight"))
set.seed(412)
x <- rp_sim_inputs(rp_sim_draws(500), loss = 0.35)
estimate_rp(x, "A", "B", age = 20L, shared_observation = TRUE)[,
  .(method, rp, se_sandwich, l95_sandwich, u95_sandwich, variance_status)]
```

In method order, the three estimates (SEs) were 0.31504 (0.11442), 0.24486 (0.12521) and 0.25589 (0.12615).

The kit includes a separate synthetic multigenerational study with actual parent links and family-history counts. From the repository root, run the self-test into a fresh directory and read its checked data.

```r
out <- tempfile("synthetic-selftest-")
nordicepimight::main("selftest", out)
inputs <- readRDS(file.path(out, "run", "1_check", "inputs.rds"))
estimate_rhh(inputs, "trait1", "trait2", "PO")[,
  .(birth_year, age_kc, age_kf, rhh, rhh_se_native, se_sandwich,
    l95_sandwich, u95_sandwich, variance_status)]
```

For the synthetic 1925 birth-year stratum, both CIF ages were 75, `rhh` was 0.251325, its analytical SE was 0.125644 and its sandwich SE was 0.098222 (95% interval 0.058810–0.443839). For 1950 the corresponding age was 65, `rhh` was 0.395518 and the sandwich SE was 0.141120 (0.118923–0.672112). The 1900 stratum had no native point. These are technical examples of the existing genetic calculation.

```sh
pixi run test
pixi run lint
pixi run selftest /path/to/new-synthetic-selftest
pixi run Rscript kit/nordicepimight/inst/validation/sandwich_simulation.R
pixi run Rscript kit/nordicepimight/inst/validation/rp_simulation.R
```

The companion Git bundle carries the development branch from the kit release `94d256141426f1a6869d5e3510d4b9a155e0f1a5`, including Phase 2. In a clone containing that release, `git fetch /path/to/nordic-epimight-phase-3.bundle refs/heads/phenotypic-correlation` retrieves the exact revision as `FETCH_HEAD`.

Git fills the report revision when exporting the tracked Markdown. In a checkout, `git rev-parse HEAD` prints the current revision. To reproduce the standalone report from the reported revision, run `git archive HEAD phase_3_report.md | tar -xO phase_3_report.md`.

## Methodological limits and Phase 4 requirements

- These are first-order Wald intervals conditional on the selected horizons. Censoring adjustments assume the documented common observation history, independent loss within stratum and adequate support at relevant times. Sparse tables, extreme weights, rare outcomes and boundary correlations can make the linear approximation unreliable. Separate CIFs can imply an incompatible joint table.
- The dual method groups losses and events into integer ages. Holst uses exact effective ages in the censoring fit. Their finite-sample points and intervals can therefore differ even with a shared loss process. The near-equal-margin solver sensitivity described above matters when validating tiny numerical perturbations.
- The degree-truncated uniform pedigree kernel presumes negligible aggregate dependence beyond its cutoff. Its empirical sum can be negative in a finite pedigree. The sibling simulation evaluated a single family size and one latent dependence strength. Complex pedigrees, rare-event coverage, informative loss and random-horizon uncertainty are open questions.
- Genetic validation addressed numerical derivatives, cohort weights, selected ages, ID alignment and consistency with the existing point. It provides no empirical coverage or bias assessment of the genetic estimators. The familial classification and affected-relative fractions have the same fixed-weight interpretation as in pinned EPIMIGHT.
- Phase 4 needs an explicit mapping from each directional, relationship-specific `rhh` row to the intended `rp` population, stratum and horizon. A genetic row can involve two distinct CIF ages and two distinct heritability gate ages. Their scientific compatibility with a given phenotypic horizon needs to be established.
- For joint inference, regenerate both signed vectors over the union of text IDs. The cross-moment needs the same-person products and **both** orientations of every canonical relative pair. Phase 4 can then propagate the resulting covariance for the difference and ratio, with a rule for small or zero `rp` denominators. Cross-method and cross-cohort joint outputs, pooling, study-plan integration and disclosure-controlled export remain future work.

## Sources

- Holst, Scheike and Hjelmborg (2016). *The liability threshold model for censored twin data*. Shared censoring weights were adapted to two diagnoses in one person. [Article](https://doi.org/10.1016/j.csda.2015.01.014)
- Pate et al. (2023). *Developing prediction models to estimate the risk of two survival outcomes both occurring*. [Article](https://doi.org/10.1002/sim.9771)
- Olsson (1979). *Maximum likelihood estimation of the polychoric correlation coefficient*. [Article](https://doi.org/10.1007/BF02296207)
- Pinned EPIMIGHT code for the native CIF, sandwich gradients and pedigree aggregation, genetic point function and selection of stratum ages. [CIF](https://github.com/rwaples/epimight/blob/779c568b59862df1e73617e73c2b396d05c3fa39/R/CumulativeIncidenceAnalysis-class.R) · [Sandwich](https://github.com/rwaples/epimight/blob/779c568b59862df1e73617e73c2b396d05c3fa39/R/SandwichAnalysis-class.R) · [Genetic covariance](https://github.com/rwaples/epimight/blob/779c568b59862df1e73617e73c2b396d05c3fa39/R/GeneticCorrelationAnalysis-class.R) · [Pipeline](https://github.com/rwaples/epimight/blob/779c568b59862df1e73617e73c2b396d05c3fa39/R/Pipeline-class.R)
- Pinned pedigreegraph relationship-moment aggregation. [Source](https://github.com/rwaples/pedigree-graph/blob/07c84e765ef183ead99191b334b9b51672a92d89/r/R/moments.R)
