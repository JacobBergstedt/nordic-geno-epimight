# Phenotypic correlation under shared independent censoring

Each entry under a method is **mean paired bias / SD of the estimate**, in correlation units.
Bias is each estimate minus the complete-history tetrachoric correlation for the same people
at the same age, averaged over 60 replicates of 2,500 people. The reference column is the
mean of those complete-history correlations.

| Synthetic scenario | Age | Reference | Prevalence | Holst IPCW | Dual CIF |
|---|---:|---:|---:|---:|---:|
| Complete follow-up | 20 | 0.443 | 0.000 / 0.036 | 0.000 / 0.036 | 0.000 / 0.036 |
| 35% uniform loss | 20 | 0.443 | +0.054 / 0.036 | +0.009 / 0.040 | +0.010 / 0.040 |
| 65% uniform loss | 20 | 0.443 | +0.086 / 0.042 | +0.006 / 0.055 | +0.013 / 0.053 |
| 65% early loss | 20 | 0.443 | +0.119 / 0.042 | +0.006 / 0.056 | +0.008 / 0.055 |
| 65% uniform loss, shorter follow-up | 12 | 0.456 | +0.028 / 0.075 | −0.008 / 0.079 | −0.002 / 0.081 |
| 35% uniform loss, rarer traits | 20 | 0.459 | +0.026 / 0.068 | −0.002 / 0.069 | 0.000 / 0.073 |
| 35% uniform loss, negative correlation | 20 | −0.256 | +0.084 / 0.059 | +0.007 / 0.061 | +0.011 / 0.061 |
| 65% uniform loss, competing mortality | 20 | 0.465 | +0.074 / 0.044 | +0.005 / 0.059 | +0.011 / 0.056 |

With complete follow-up the three methods agreed to floating-point precision. Moving loss
earlier increased the upward bias of recorded prevalence. In the negative-correlation scenario
this moved the estimate toward zero. Both adjusted methods reduced the absolute paired bias in
every censored scenario. The cost was greater sampling variability, most visibly with substantial
and early loss. Residual mean bias reached 0.013 for the dual CIF. The Holst censoring weights
use exact dates and EPIMIGHT groups CIF events and losses into whole-year bins.

The age-12 row uses its own complete-history reference. The finite-sample reference changed
from 0.443 to 0.456 and SDs were larger with fewer diagnoses. Without mortality the generating
liability correlation is the same at both ages. The table measures loss bias *within* each age.
In the mortality scenario shared death can itself change the complete-history association.

All 1,440 method-by-replicate estimates were finite and interior. The Monte Carlo standard
errors of the paired mean differences in the censored scenarios were about 0.003 to 0.006.
These runs cover independent, shared censoring in one stratum. They give limited information
about rare-event boundaries and do not establish performance under informative loss. A separate
unit fixture with coherent histories yields a joint CIF of 1/6 and a smaller marginal CIF of
1/8. The method retains both values and flags the table as incompatible.

## Design and reproduction

Two correlated standard normal liabilities determine irreversible ages at diagnosis through
decreasing thresholds, with disease probability by age $a$ equal to
$1-(1-p)^{(a/20)^2}$ before mortality. Baseline risks at age 20 are 0.20 and 0.10
and the liability correlation is 0.45. The rarer pair uses 0.08 and 0.03. The negative
scenario uses −0.25. Loss is drawn independently per person and shared by the two traits.
The percentages denote assignment to loss by age 20. Assigned loss occurs at
$20U$ years or, for early loss, $20U^2$, with $U$ uniform on [0, 1].
An administrative cutoff or earlier resolution can preempt that loss. Mortality is
independent exponential with 15% risk by 20 in the mortality scenario. Recorded times
are whole days. Within each replicate the same underlying draws are used across scenarios
and for its observed and complete-history analyses. The complete history removes loss and
retains the same administrative end and death. The kit's legacy toy data generate
some exit dates separately for each phenotype. Shared exit times here make the paired
complete-history comparison possible.

Run from the repository root with the branch's package installed in the pinned environment.
Seed 17027 is set inside the script. Its TSV also gives the SD of paired differences and
counts of estimates, boundaries and failures.

```sh
Rscript kit/nordicepimight/inst/validation/rp_simulation.R
```

The unit checks include an independent conditional-normal likelihood for conventional and
weighted tables, an exact reverse Kaplan–Meier tie example and hand-computed CIFs. The
optional comparison with `mets` was not run. It and its compiled dependencies are outside
the pinned environment.

## Subsequent work

The point estimates and interior derivatives are available for a future joint sandwich
calculation. That calculation needs aligned person-level contributions for the three risks,
including estimation of censoring survival or each endpoint's CIF, and the pedigree
covariance across those contributions. Boundaries and constant margins need separate
inference decisions. Later pipeline integration can schedule each unordered pair once and
carry its common age, diagnostics and disclosure rules through to the eventual report and
`rp.tsv` export.
