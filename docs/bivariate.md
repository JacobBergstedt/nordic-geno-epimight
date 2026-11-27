# Bivariate covariance analyses

The optional `bivariate_analyses` key in the plan YAML names a TSV relative to that
YAML. The standard `check → cohort → epimight → tables → report → export` commands
use it automatically. Existing plans use their original analyses. A new-only study
can supply the standard five-column `analyses.tsv` header with zero legacy rows.

| Column | Meaning |
|---|---|
| `trait`, `relatives_trait` | Required names in the checked trait list. These give the index and relatives’ directions for a genetic result. Phenotypic pairs are unordered. |
| `parameters` | Required comma-separated selection from `rp`, `rhh`, `residual_covariance` and `bivariate_heritability`. |
| `relationship` | A kit relationship code for each genetic or derived request, e.g. `FS`. A purely phenotypic request needs no relatives. |
| `methods` | Comma-separated selection from `prevalence`, `holst_ipcw`, `dual_cif`. A blank requests all three when phenotypic estimates are needed. |
| `shared_observation` | Defaults to `FALSE`. Confirm with `TRUE` only for documented shared observation from birth with compatible common exits and death definitions. Adjusted requests for the same pair and age must agree. |
| `age` | Blank selects each stratum’s Phase 2 horizon. A nonnegative integer requests a phenotypic sensitivity analysis. The native genetic ages are selected separately. |
| `compatible` | Defaults to `TRUE` for the common checked study. Set `FALSE` on a derived request for a known substantive incompatibility of definitions, observation windows or target populations. The component estimates remain available. |

One unordered pair, horizon and method has one phenotypic result across all requested
relationships and directions. One direction and relationship has one genetic result
across all phenotypic horizons and methods. Derived requests automatically produce the
component tables. The local `rp.tsv` and `rhh.tsv` contain their Phase 3 fields.
`biv.tsv` retains the components and their uncertainties, the signed sampling covariance
`cov_rhh_rp`, `residual_covariance`, `bivariate_heritability` and their respective
`residual_` and `biv_h2_` variance, SE, interval and diagnostic columns. See also
`joint_status`, `compatibility`, `n_common_margins`, `cif_ages_differ` and
`h2_ages_differ`. `n_overlap` counts the intersection of paired people with the union of
the three native genetic cohorts. All four genetic ages are retained. Output rows are
stratum-specific. The site TSVs use six significant digits. Step 3 and Step 4 RDS
files retain full precision. Report plots use the existing forest-plot function.

Let A be the native liability-scale genetic covariance and P the chosen phenotypic
correlation. Residual covariance is P − A and bivariate heritability is A/P.
The latter is an unrestricted ratio of signed covariances. A residual can include
nonadditive effects, dependence between genetic and environmental effects, selection
or model discrepancies. An exclusively environmental interpretation requires the
corresponding genetic and measurement assumptions.

Each combined person score is computed by text ID over the union of the relevant
people, with zero for absence. Its pedigree sum uses the study’s degree cutoff,
both orientations of a relative pair, and the Phase 3 normalization. Differing
genetic and phenotypic ages are reported and allowed. Disagreement in shared
people’s endpoint definitions, contradictory observed histories before the
phenotypic horizon, an empty common target, or a declared incompatibility blocks
combination. Different eligible sets can contribute when there is a compatible
overlap. The site must assess the substantive target beyond what dates and IDs show.

A regular interval uses the raw point ± 1.96 sandwich SE. An exact zero P leaves
the ratio undefined. A finite ratio whose P interval contains zero is flagged
`weak_denominator`. A supported linearized SE is shown with missing Wald limits.
`ratio_outside_unit` flags values below zero or above one. Boundary, unavailable
or invalid component variances and incompatible joint covariances have their own
diagnostics. Finite component estimates and calculable derived points remain visible.

## Install and exercise the branch

The development bundle contains the branch and its Git history. An existing
`phenotypic-correlation` checkout at the report revision can start at the Pixi commands.

```sh
git clone --branch phenotypic-correlation /path/to/nordic-epimight-phase-4.bundle nordic-phase4
cd nordic-phase4
git rev-parse HEAD
pixi install --locked
pixi run setup
```

Check the printed revision against the report. Setup installs the pinned
dependencies and stamps the installed kit with the checkout commit. A first-time
build needs dependency access. For an offline installation, the kit's image
build instructions apply to this branch revision. From the repository root,
choose fresh writable directories for the synthetic site and its output.
[Image build and installation](run-with-image.md)

```sh
pixi run Rscript -e 'source(system.file("validation","bivariate_example.R",package="nordicepimight")); write_bivariate_example("synthetic-site")'
pixi run study synthetic-site/site.yaml synthetic-out
pixi run tables synthetic-site/site.yaml synthetic-out
pixi run report synthetic-site/site.yaml synthetic-out
pixi run export synthetic-site/site.yaml synthetic-out
```

The optional TSV is part of the plan checksum and input-change checks. Rerunning a
stage invalidates its later stages and stale top-level results. The local report
can display small cells, unstable estimates and comorbidity information.
`6_export/` uses the existing legacy table allowlist and independently renders
its HTML from sanitized inputs. New covariance tables, plots, outcome summaries
exclusive to the new requests and optional result metadata stay site-local.
An approved rule for joint disclosures and deductions across methods, directions
and overlapping cohorts is required before extending external export.
