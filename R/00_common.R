## Shared constants, priors and small helpers for the R pipeline.
##
## The model is written twice over, once in R and once in C++ (R/src/qsp_sim.cpp), and
## R/tests/test_engine.R checks the two against each other at a fixed parameter vector
## before any fit is believed.

RECEPTORS <- c("GLP1R", "GIPR", "GCGR")

PARAM_NAMES <- c(
  "q",
  "a_GLP1R", "a_GIPR", "a_GCGR",
  "b_GLP1R", "b_GIPR", "b_GCGR",
  "Dw_max", "Dd_max",
  "tau_W", "tau_L",
  "phi_GLP1R", "phi_GIPR", "phi_GCGR",
  "log_kappa_nonacyl",
  "dw_placebo_mu",
  "lf_drift",
  "bias_MRS",
  "sigma_lf", "sigma_wt",
  "cov_bl_liverfat",
  "cov_t2d"
)

## (kind, loc, scale, lo, hi). "n" normal, "hn" half-normal on [lo, hi), "ln" lognormal.
## Scales are NOT uniform across blocks: the weight-channel coefficients a_* carry scale 2
## and the direct coefficients b_* carry scale 1. The prior medians therefore differ,
## 2 * qnorm(0.75) = 1.349 against 0.674, which matters whenever a posterior median is
## compared with "the prior median" - there are two of them.
PRIORS <- list(
  q                 = list("n",  5.45, 1.35,  0.3, 15.0),
  a_GLP1R           = list("hn", 0.0,  2.0,   0.0, 20.0),
  a_GIPR            = list("hn", 0.0,  2.0,   0.0, 20.0),
  a_GCGR            = list("hn", 0.0,  2.0,   0.0, 20.0),
  b_GLP1R           = list("hn", 0.0,  1.0,   0.0, 20.0),
  b_GIPR            = list("hn", 0.0,  1.0,   0.0, 20.0),
  b_GCGR            = list("hn", 0.0,  1.0,   0.0, 20.0),
  Dw_max            = list("n",  0.30, 0.10,  0.05, 0.60),
  Dd_max            = list("n",  0.50, 0.25,  0.00, 0.95),
  tau_W             = list("ln", log(25.0), 0.45, 4.0, 120.0),
  tau_L             = list("ln", log(4.0),  0.60, 0.5, 30.0),
  phi_GLP1R         = list("n",  2.4,  0.7,   0.0, 5.0),
  phi_GIPR          = list("n",  2.4,  0.9,   0.0, 5.0),
  phi_GCGR          = list("n",  2.4,  0.9,   0.0, 5.0),
  log_kappa_nonacyl = list("n",  5.5,  3.0,  -2.0, 12.0),
  dw_placebo_mu     = list("n",  0.010, 0.012, -0.05, 0.08),
  lf_drift          = list("n",  0.08, 0.07, -0.15, 0.40),
  bias_MRS          = list("n",  1.00, 0.15,  0.4, 1.8),
  sigma_lf          = list("hn", 0.0,  12.0,  0.1, 60.0),
  sigma_wt          = list("hn", 0.0,  2.5,   0.05, 15.0),
  cov_bl_liverfat   = list("n",  0.0,  0.30, -1.5, 1.5),
  cov_t2d           = list("n",  0.0,  0.20, -1.0, 1.0)
)

## Prior medians of the two half-normal blocks, computed rather than typed. A half-normal
## is positive with probability one, so "probability above zero" is never evidence; the
## displacement of a posterior median above its own prior median is what carries
## information, and these are the two reference points for it.
PRIOR_MEDIAN_A <- 2.0 * qnorm(0.75)   # 1.3490
PRIOR_MEDIAN_B <- 1.0 * qnorm(0.75)   # 0.6745

NO_DRUG <- c("placebo", "standard_care", "lifestyle", "diet", "none")

## Trials whose control arm is an active regimen. "shared" means the drug arm received the
## same regimen, so the control arm's measured weight change is also the drug arm's
## background; "asymmetric" means it did not, so the drug arm falls back to the prior.
ACTIVE_CONTROL <- c(
  "dlift-kuchay-2020"            = "shared",
  "lira-lcd-lapinska-2026"       = "shared",
  "sema-vs-diet-dusilova-2024"   = "shared",
  "lira-vs-lifestyle-khoo-2019"  = "asymmetric",
  "lira-vs-lifestyle-moolla-2025" = "asymmetric"
)

## Trials in which every arm carries the same non-incretin drug, so the only incretin
## evidence is the within-trial contrast. Value is the shared background drug, which
## identifies the reference arm.
COMBO_CONTRAST <- c(
  "exen-pio-sathyanarayana-2011" = "pioglitazone",
  "exenda-harreiter-2021"        = "dapagliflozin"
)

ROOT <- normalizePath(file.path(dirname(sys.frame(1)$ofile %||% "."), ".."),
                      winslash = "/", mustWork = FALSE)

`%||%` <- function(a, b) if (is.null(a)) b else a

num <- function(x) suppressWarnings(as.numeric(as.character(x)))

## Weighted mean in which a missing weight counts as 1 rather than dropping the
## observation, so an arm with no recorded weight still contributes.
wmean <- function(x, w) {
  w <- ifelse(is.na(w), 1.0, w)
  sum(x * w) / sum(w)
}

clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

log_prior <- function(theta) {
  lp <- 0.0
  for (k in names(PRIORS)) {
    p <- PRIORS[[k]]
    kind <- p[[1]]; loc <- p[[2]]; scale <- p[[3]]; lo <- p[[4]]; hi <- p[[5]]
    x <- theta[[k]]
    if (!is.finite(x) || x < lo || x > hi) return(-Inf)
    if (kind == "n") {
      lp <- lp - 0.5 * ((x - loc) / scale)^2
    } else if (kind == "hn") {
      lp <- lp - 0.5 * (x / scale)^2
    } else if (kind == "ln") {
      if (x <= 0) return(-Inf)
      lp <- lp - 0.5 * ((log(x) - loc) / scale)^2 - log(x)
    }
  }
  lp
}
