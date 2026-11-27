\name{estimate_rhh}
\alias{estimate_rhh}
\title{Pedigree sandwich interval for the existing genetic covariance}
\description{
Return the pinned EPIMIGHT genetic covariance and a stratum-specific sandwich
standard error for one index trait, relatives' trait and relationship.
}
\usage{
estimate_rhh(inputs, trait, relatives_trait, relationship, cohort = NULL, pipeline = NULL)
}
\arguments{
  \item{inputs}{The validated object from \file{1_check/inputs.rds}.}
  \item{trait, relatives_trait}{Distinct checked trait names, in the requested
  index and relatives' direction.}
  \item{relationship}{A kit relationship code represented in the Step 2 cohort,
  for example \code{"PO"} or \code{"FS"}.}
  \item{pipeline}{Optional pipeline over this same Step 2 cohort for reuse of native fits.}
  \item{cohort}{Optional Step 2 cohort data.table from the same checked study
  with original text IDs and study strata. The default runs the existing
  cohort builder on \code{inputs}.}
}
\details{
The native genetic correlation analysis computes \code{rhh} directly from
three cumulative incidences. The population incidence of the index trait and
the familial cross incidence enter at \code{age_kc}. The population incidence
of the relatives' trait enters at \code{age_kf}. The existing positive
heritability and native estimability requirements determine which strata enter.
The two heritability ages are retained for inspection.

The native central-difference Jacobian differentiates the existing genetic
calculator in these three risks. The native CIF influence and assembly routines
use the actual cohort members, fixed affected-relative fractions, integer ages
and left limits. Contributions from overlapping cohorts add within person
before EPIMIGHT sums the diagonal and related-person products through the
study's \code{max_degree}. Inference conditions on the selected ages and
family-history classifications. Each call returns stratum-specific estimates.
}
\value{
A \code{data.table} with index and relatives' traits, relationship, relatedness,
strata, the four selected ages, the three native CIF values, the two native
heritabilities, \code{rhh}, and its original analytical \code{rhh_se_native}.
The added columns are \code{variance_sandwich}, \code{se_sandwich},
\code{l95_sandwich}, \code{u95_sandwich}, \code{variance_status} and
\code{variance_note}. Valid intervals use the estimate plus or minus 1.96
sandwich SE. The \code{status} and \code{note} columns describe point
availability, including a missing native stratum. An unavailable variance
can coexist with an available point. See \code{\link{estimate_rp}} for
variance diagnostics and interval conventions.
}
\examples{
\dontrun{
# From the repository root, using only the bundled synthetic site.
out <- tempfile("synthetic-selftest-")
nordicepimight::main("selftest", out)
inputs <- readRDS(file.path(out, "run", "1_check", "inputs.rds"))
estimate_rhh(inputs, "trait1", "trait2", "PO")[,
             .(birth_year, age_kc, age_kf, rhh, se_sandwich,
               l95_sandwich, u95_sandwich, variance_status)]
}
}
