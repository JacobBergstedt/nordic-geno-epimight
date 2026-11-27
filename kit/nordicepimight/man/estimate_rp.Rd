\name{estimate_rp}
\alias{estimate_rp}
\alias{tetrachoric_from_risks}
\title{Within-person phenotypic correlation at a common age}
\description{
Estimate the correlation of two Gaussian liabilities corresponding to the two
diagnostic indicators in a stratum. Each eligible person contributes one
paired history, including people with no identified relatives.
}
\usage{
estimate_rp(inputs, trait1, trait2, methods = RP_METHODS, age = NULL,
            stratify = inputs$study$stratify, shared_observation = FALSE,
            pipeline = NULL)

tetrachoric_from_risks(k1, k2, k12)
}
\arguments{
  \item{inputs}{The validated list saved by the kit at \file{1_check/inputs.rds}.
  Use the checked inputs from the same study window for both traits.}
  \item{trait1, trait2}{Two distinct names in the checked trait list. The output
  orders the names alphabetically. Margins 1 and 2 follow that order.}
  \item{methods}{One or more of \code{"prevalence"}, \code{"holst_ipcw"} and
  \code{"dual_cif"}. The default requests all three.}
  \item{age}{A nonnegative whole age for a sensitivity analysis, or \code{NULL}
  for the greatest common supported age in each stratum.}
  \item{stratify}{Checked pedigree columns. The default uses the study strata
  and their existing birth-year bins. Use \code{character()} for one population.}
  \item{shared_observation}{Set to \code{TRUE} when the phenotype definitions
  document joint eligibility and continuous ascertainment from birth, a common
  loss or administrative end, and death as the competing event. With the
  default, compatible dates alone give \code{unknown_observation} for adjusted
  methods. Contradictions give \code{incompatible_observation} even when the
  definitions have been confirmed.}
  \item{pipeline}{Optional in-memory \code{epimight::Pipeline} from the same
  study. A previously calculated unweighted population CIF can supply an exact
  age row when its proband IDs, outcomes, integer ages and strata match.}
  \item{k1, k2, k12}{Two marginal probabilities of diagnosis and the joint
  probability of both diagnoses in the same population at the same age.}
}
\details{
The kit's proband follow-up windows and phenotype hierarchy rules apply before
intersecting IDs. For all methods, ensure that eligibility can be identified
from the checked definitions. A structural exclusion represented only by a
status 0 is indistinguishable from an observed negative or loss. Neither dates
nor a matching ID set establish common coverage. No observation after the
second diagnosis is needed.

Let \eqn{h} be the smaller of the two last observed integer endpoint ages
among paired probands in a stratum. The dual endpoint follows each person
until the later record and hence also supports this age after the history
checks. The default uses this \eqn{h}. A fixed age above it returns
\code{unsupported_age}. At the selected age all methods count diagnoses
strictly before \eqn{h}, equivalent to an integer event bin below \eqn{h}.
This is the left limit on the pinned EPIMIGHT CIF grid. Follow-up through
\eqn{h} determines any still-negative statuses at that horizon.

\describe{
  \item{\code{prevalence}}{Divide the counts of recorded diagnoses and of
  double diagnoses before the horizon by the full eligible denominator.
  A person lost before the horizon still contributes any diagnosis observed
  before loss.}
  \item{\code{holst_ipcw}}{Use one complete-pair weight per person for a
  saturated two-by-two table with distinct thresholds. A diagnosis resolves
  its own indicator. Death resolves remaining indicators as negative. Reaching
  the horizon resolves all remaining indicators. Let \eqn{B} be the earliest
  time both indicators are resolved. A resolved pair receives
  \eqn{1/G(B-)}{1/G(B-)}, with \eqn{G(B-)=P(C \ge B)}{G(B-) = P(C >= B)}.
  An earlier loss with an unresolved indicator contributes zero. Estimate
  censoring survival within the stratum by reverse Kaplan--Meier on one record
  per person, ending at resolution or the first unresolved loss. Use exact
  date-derived ages. At a tie, clinical and horizon resolutions precede loss.
  Normalize the four weighted counts by the sum of weights. The sandwich includes the derivative of the
  fitted censoring survival, including unresolved people.}
  \item{\code{dual_cif}}{The second diagnosis in either order is an ordinary
  time-to-event outcome. Both diagnoses on the same date count. A single
  diagnosis leaves the person at risk. Death before the second diagnosis is a
  competing event, including when the person already has one diagnosis.
  Emigration or administrative end before the second diagnosis censors the
  dual outcome. Apply EPIMIGHT's population CIF to both margins and this
  endpoint, using its integer-age tie convention. For a missing horizon row,
  censor remaining follow-up at the horizon and request its terminal left
  limit from the same engine. A supported endpoint with no earlier diagnosis
  has zero incidence.}
}

The adjusted methods require independent loss within stratum with respect to
the joint diagnosis and death history, and positive observation probability
through the required resolution times. Exact dates can disprove shared
observation up to the horizon. Different unresolved exit dates, conflicting
exit causes, a diagnosis after common exit, or a rule that recodes an earlier
non-death event as competing makes the adjusted estimates unavailable.
Same-day diagnoses precede exit. Death after one or both diagnoses preserves
their recorded status.

\code{tetrachoric_from_risks} inverts the bivariate standard normal lower-tail
probability at \code{qnorm(k1)} and \code{qnorm(k2)} using the integral of
Plackett's normal density identity and a bracketed root. The thresholds on the
upper-tail diagnosis scale are \code{qnorm(k, lower.tail = FALSE)}. Original
risks and implied cells are returned, including for incompatible CIF estimates.
An attainable boundary has correlation -1 or +1. When forming the lower
bound from rounded margins leaves an empty cell within floating-point
precision of zero, the boundary diagnostic records that ambiguity and the
signed probability residual. A constant margin has an unidentified correlation.
}
\value{
A \code{data.table} with one row per unordered pair, stratum and requested method.
\code{age} is the horizon used or requested, \code{max_age} the largest supported
age and \code{n} the number eligible for both traits. \code{k1}, \code{k2},
\code{k12}, the cells \code{p00}, \code{p10}, \code{p01}, \code{p11}, the liability
thresholds \code{tau1}, \code{tau2}, and \code{rp} retain full numerical precision.
\code{status} and \code{note} identify unavailable, incompatible, degenerate,
boundary or numerically unresolved results. \code{observation} records the
shared-observation assessment on a successful history check. \code{n_incompatible}
counts flagged people when the check ran. IPCW returns \code{n_resolved},
\code{weight_min}, \code{weight_median}, \code{weight_max} among resolved pairs
and \code{weight_ess}, equal to the squared weight sum divided by the sum of
squared weights.

For each method, \code{variance_sandwich}, \code{se_sandwich},
\code{l95_sandwich} and \code{u95_sandwich} describe the pedigree-aware
sandwich conditional on the realized age. The full three-risk influence of
each person is transformed by the tetrachoric gradient before summation.
EPIMIGHT adds the diagonal and twice the canonical relative-pair products
through the checked study's \code{max_degree}. Valid intervals use the
point plus or minus 1.96 SE on its original scale. \code{variance_status}
and \code{variance_note} explain unavailable inference. A boundary retains
its correlation. A negative pair sum retains its signed variance. A zero sum
returns zero SE and missing confidence limits. An invalid gradient, pedigree
or CIF mismatch leaves the point available with a diagnostic.

The standalone transformation returns the risks, cells, thresholds, correlation,
diagnostic status and note. Both interfaces include the signed joint-probability
root residual (\code{root_error}) and the interior gradient
(\code{drp_dk1}, \code{drp_dk2}, \code{drp_dk12}). Unavailable values are \code{NA}.
For lower-tail quantiles \eqn{a,b}, correlation \eqn{r}, \eqn{s=\sqrt{1-r^2}}
and bivariate normal density \eqn{f} at \eqn{(a,b)}, the three derivatives
are \eqn{-\Phi((b-ra)/s)/f}, \eqn{-\Phi((a-rb)/s)/f}, and \eqn{1/f}.
}
\examples{
# Entirely synthetic checked-format inputs with one shared loss process.
source(system.file("validation", "rp_simulation.R", package = "nordicepimight"),
       local = TRUE)
set.seed(412)
inputs <- rp_sim_inputs(rp_sim_draws(500), loss = 0.35)
estimate_rp(inputs, "A", "B", shared_observation = TRUE)[,
            .(birth_year, age, method, rp, se_sandwich, l95_sandwich, u95_sandwich, variance_status)]
estimate_rp(inputs, "B", "A", methods = "prevalence", age = 12,
            stratify = character())[, .(age, rp, status)]
tetrachoric_from_risks(0.5, 0.5, 1 / 3)$rp
}
\references{
Holst, Scheike and Hjelmborg (2016). The liability threshold model for
censored twin data. \doi{10.1016/j.csda.2015.01.014}.

Pate et al. (2023). Developing prediction models to estimate the risk of two
survival outcomes both occurring. \doi{10.1002/sim.9771}.

Olsson (1979). Maximum likelihood estimation of the polychoric correlation
coefficient. \doi{10.1007/BF02296207}.
}
\seealso{
The reproducible simulation program and results in the installed package's
\file{validation} directory, located with
\code{system.file("validation", package = "nordicepimight")}.
}
