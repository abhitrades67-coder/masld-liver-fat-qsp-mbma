## Collect the primary fit and the six dataset-construction refits into one table.
##
## Rscript R/10_sensitivity_table.R [--tag _primary]
##
## Each fit leaves a posterior summary and a run manifest behind. The manifest records the
## arguments the fit was run with, and the design is rebuilt here from exactly those
## arguments, so the counts in a row describe the dataset that row's posterior was fitted
## to. A count copied from the size of the arm table would read the same number of
## trials in every row, including the rows that drop trials.
##
## "Trials" is the number of trials contributing at least one liver-fat or body-weight
## observation to the likelihood. A trial whose every observation has been withdrawn is
## still present in the design arrays, but it informs nothing and is not counted.
##
## A second table gives, for the primary analysis, what each trial contributes: how many
## liver-fat and body-weight observations enter the likelihood. It is the record of which
## trials inform the liver channel, which inform only the weight channel, and which are
## in the dataset without informing the primary fit at all.

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "setup.R"))

argv <- commandArgs(TRUE)
getarg <- function(n, d = NULL) {
  i <- match(paste0("--", n), argv)
  if (is.na(i) || i == length(argv) || startsWith(argv[i + 1], "--")) return(d)
  argv[i + 1]
}
tag <- getarg("tag", "_primary")
RES_R <- RESULTS_DIR

SCENARIOS <- list(
  list(tag = tag,                      label = "Primary analysis"),
  list(tag = "_highrob",               label = "High risk-of-bias trials excluded"),
  list(tag = "_no_converted_medians",  label = "Converted medians withdrawn"),
  list(tag = "_crossover",             label = "Crossover trial included"),
  list(tag = "_frossing_literal",      label = "Frossing dispersion read as SD"),
  list(tag = "_no_dd01",               label = "DD01 trial dropped"),
  list(tag = "_no_dutour",             label = "Dutour trial dropped")
)

D <- read_analysis()

one <- function(s) {
  mf <- file.path(RES_R, sprintf("run_manifest%s.json", s$tag))
  sf <- file.path(RES_R, sprintf("posterior_summary%s.csv", s$tag))
  if (!file.exists(mf) || !file.exists(sf))
    stop("fit not found for scenario '", s$label, "': run R/04_fit.R --tag ", s$tag)
  m <- jsonlite::fromJSON(mf)
  bd <- build_design(D$arms, D$eng, D$trials,
                     frossing_literal = isTRUE(m$frossing_literal),
                     no_converted_medians = isTRUE(m$no_converted_medians),
                     include_crossover = isTRUE(m$include_crossover),
                     exclude_trials = as.character(unlist(m$exclude_trials)),
                     rules = as.character(unlist(m$rules)), verbose = FALSE)
  obs <- bd$obs
  lf <- obs$mask_lf | obs$mask_abs | obs$mask_end
  wt <- obs$mask_wt
  in_contrast <- rep(FALSE, length(lf))
  for (ct in obs$contrasts) in_contrast[c(ct$it, ct$ir)] <- TRUE
  tid <- as.character(bd$df$trial_id)
  n_lf <- sum(lf); n_wt <- sum(wt)
  ## The rebuilt design must be the one the fit saw; if it is not, the row would pair
  ## one dataset's counts with another dataset's posterior.
  stopifnot(n_lf == m$n_liverfat_obs, n_wt == m$n_weight_obs,
            length(obs$contrasts) == m$n_contrasts)
  p <- read.csv(sf, check.names = FALSE)
  g <- function(param, col) p[[col]][p$param == param]
  if (identical(s$tag, tag)) {
    all_t <- unique(tid)
    per <- data.frame(
      trial_id = all_t,
      n_arms = as.integer(table(factor(tid, levels = all_t))),
      n_liverfat_obs = vapply(all_t, function(t) sum(lf[tid == t]), numeric(1)),
      n_weight_obs = vapply(all_t, function(t) sum(wt[tid == t]), numeric(1)),
      stringsAsFactors = FALSE, row.names = NULL)
    per$contributes <- ifelse(per$n_liverfat_obs > 0 & per$n_weight_obs > 0,
                              "liver fat and body weight",
                       ifelse(per$n_liverfat_obs > 0, "liver fat only",
                       ifelse(per$n_weight_obs > 0, "body weight only", "none")))
    write.csv(per, file.path(RES_R, sprintf("trial_contributions%s.csv", tag)),
              row.names = FALSE)
    cat("primary analysis, trials by contribution:\n")
    print(table(per$contributes))
  }
  data.frame(
    scenario = s$label,
    n_trials = length(unique(tid[lf | wt | in_contrast])),
    n_trials_liverfat = length(unique(tid[lf | in_contrast])),
    n_trials_weight = length(unique(tid[wt])),
    n_arms_obs = sum(lf | wt | in_contrast),
    n_lf = n_lf, n_wt = n_wt,
    b_GLP1R = g("b_GLP1R", "q50"), b_GIPR = g("b_GIPR", "q50"),
    b_GCGR = g("b_GCGR", "q50"),
    b_GCGR_lo = g("b_GCGR", "q2.5"), b_GCGR_hi = g("b_GCGR", "q97.5"),
    above_prior = g("b_GCGR", "q50") - PRIOR_MEDIAN_B,
    q = g("q", "q50"),
    stringsAsFactors = FALSE)
}

out <- do.call(rbind, lapply(SCENARIOS, one))
write.csv(out, file.path(RES_R, sprintf("sensitivity_fits%s.csv", tag)), row.names = FALSE)

show <- out
num_cols <- vapply(show, is.numeric, logical(1))
show[num_cols] <- lapply(show[num_cols], function(v) round(v, 3))
print(show, row.names = FALSE)
cat(sprintf("\nwrote %s\n", file.path(RES_R, sprintf("sensitivity_fits%s.csv", tag))))
