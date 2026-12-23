## Reproduce the entire analysis from the extracted dataset.
##
##   Rscript R/run_all.R                       full run, as reported
##   Rscript R/run_all.R --quick               short chains, for checking the wiring
##   Rscript R/run_all.R --only fit,attribution
##
## Output goes to results_R/ and figures_R/. Set QSP_OUT and QSP_FIG to send a run
## somewhere else, which is how a verification run is kept from overwriting results that
## are already known good.
##
## Stages run in the order their inputs become available. The sensitivity fits are
## independent of each other and of the hold-outs, so they are run in parallel, one
## process per scenario, with the number of workers capped so the machine is not
## oversubscribed. Each stage writes its own log under logs_R/.
##
## Expect roughly two to three hours for the full run on twelve cores. The dominant cost
## is seventeen MCMC fits; everything downstream of them takes minutes.

t_start <- Sys.time()
ROOT <- normalizePath(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), ".."), winslash = "/")
setwd(ROOT)

argv <- commandArgs(TRUE)
has <- function(f) any(argv == paste0("--", f))
getarg <- function(n, d = NULL) {
  i <- match(paste0("--", n), argv)
  if (is.na(i) || i == length(argv) || startsWith(argv[i + 1], "--")) return(d)
  argv[i + 1]
}
QUICK <- has("quick")
STEPS    <- as.integer(getarg("steps",    if (QUICK)  600 else 12000))
WALKERS  <- as.integer(getarg("walkers",  if (QUICK)   48 else    64))
HO_STEPS <- as.integer(getarg("ho-steps", if (QUICK)  400 else  4000))
DRAWS    <- as.integer(getarg("draws",    if (QUICK)   40 else   400))
WORKERS  <- as.integer(getarg("workers",
                              max(1L, min(6L, parallel::detectCores() - 2L))))
only <- getarg("only", "")
want <- function(x) !nzchar(only) || x %in% trimws(strsplit(only, ",")[[1]])

OUT <- Sys.getenv("QSP_OUT", unset = file.path(ROOT, "results_R"))
FIG <- Sys.getenv("QSP_FIG", unset = file.path(ROOT, "figures_R"))
LOG <- file.path(ROOT, "logs_R")
for (d in c(OUT, FIG, LOG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

RSCRIPT <- file.path(R.home("bin"), "Rscript")
say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

## A stage is a label, the script, its arguments and its log. run() reports the exit
## status rather than letting a silent failure look like success, because a stage that
## dies leaves its outputs missing and every later stage then reads a stale file.
run <- function(label, script, args, log, env = character()) {
  say("START  ", label)
  t0 <- Sys.time()
  st <- system2(RSCRIPT, c(script, args), stdout = file.path(LOG, log),
                stderr = file.path(LOG, log), env = env)
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  if (identical(st, 0L)) say("   done ", label, "  (", mins, " min)")
  else {
    say("   FAILED ", label, "  exit ", st, "  (", mins, " min)  see logs_R/", log)
    tail_lines <- tryCatch(utils::tail(readLines(file.path(LOG, log), warn = FALSE), 6),
                           error = function(e) character())
    for (l in tail_lines) cat("      | ", l, "\n", sep = "")
  }
  invisible(st)
}

## The six refits behind the sensitivity table. Every row is only interpretable
## against a primary analysis built from the same arms.csv.
HIGH_ROB <- paste(c(
  "exen-pio-sathyanarayana-2011", "exen-premix-wang-2020", "lira-glargine-guo-2020",
  "lira-glargine-tang-2015", "lira-lcd-lapinska-2026", "lira-pio-zhang-2020",
  "lira-postprandial-matikainen-2019", "lira-visceral-neeland-2021", "samara-ajmera-2026",
  "sema-vs-diet-dusilova-2024", "surmount-j-kadowaki-2025",
  "surpass3-mri-gastaldelli-2022"), collapse = ",")

SCENARIOS <- list(
  list(tag = "_highrob",               extra = c("--exclude-trials", HIGH_ROB)),
  list(tag = "_no_converted_medians",  extra = "--no-converted-medians"),
  list(tag = "_crossover",             extra = "--include-crossover"),
  list(tag = "_frossing_literal",      extra = "--frossing-literal"),
  list(tag = "_no_dd01",               extra = c("--exclude-trials",
                                                 "dd01-ph2-noureddin-2026")),
  list(tag = "_no_dutour",             extra = c("--exclude-trials",
                                                 "exen-vs-reference-dutour-2016"))
)

base <- c("--steps", STEPS, "--walkers", WALKERS)
say("reproduce QSP MASH   steps=", STEPS, " walkers=", WALKERS,
    " holdout-steps=", HO_STEPS, " draws=", DRAWS, " workers=", WORKERS)
say("output -> ", OUT)

## ------------------------------------------------------------------ 0. self-checks
if (want("tests")) {
  run("tests: sampler against a known Gaussian", "R/tests/test_sampler.R", character(),
      "run_test_sampler.log")
  ## Self-contained: compiled against pure R, the filter against the loop it replaces, and
  ## closure of the mediated/direct split. Needs nothing but this tree.
  run("tests: simulator internals", "R/tests/test_engine.R", character(),
      "run_test_engine.log")
}

## ------------------------------------------------------- 1. the primary analysis
## --with-unadjusted additionally fits the same model with the four data-handling rules
## of R/01_design.R switched off, for a reader who wants to see what they change. It is
## not part of the reported analysis and nothing downstream reads it.
if (want("fit")) {
  if (has("with-unadjusted"))
    run("fit: data-handling rules switched off", "R/04_fit.R",
        c(base, "--rules", "none", "--tag", "_unadjusted"), "run_fit_unadjusted.log")
  run("fit: primary analysis", "R/04_fit.R",
      c(base, "--rules", "all", "--tag", "_primary"), "run_fit_primary.log")
}

## The same model from an unrelated seed, so that Monte Carlo error can be read against
## the posterior spread. Nothing downstream depends on its output.
if (want("seed"))
  run("fit: primary analysis from a second seed", "R/04_fit.R",
      c(base, "--rules", "all", "--tag", "_seed2", "--seed", "777013"),
      "run_fit_seed2.log")

## ------------------------------------------------------------------ 2. sensitivity fits
if (want("sensitivity")) {
  say("sensitivity: ", length(SCENARIOS), " scenarios on ", WORKERS, " workers")
  cl <- parallel::makeCluster(WORKERS)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  parallel::clusterExport(cl, c("RSCRIPT", "base", "LOG"), envir = environment())
  res <- parallel::parLapply(cl, SCENARIOS, function(s) {
    lg <- file.path(LOG, paste0("run_sens", s$tag, ".log"))
    st <- system2(RSCRIPT, c("R/04_fit.R", base, "--rules", "all", "--tag", s$tag,
                             s$extra), stdout = lg, stderr = lg)
    list(tag = s$tag, status = st)
  })
  parallel::stopCluster(cl); on.exit()
  for (r in res)
    say("   sensitivity ", r$tag, if (identical(r$status, 0L)) "  done" else
        paste0("  FAILED exit ", r$status))
}

## The table of refits needs the primary fit and all six scenarios, so it runs once both
## are on disk. It rebuilds each design from the run manifest; no sampling is involved.
if (want("sensitivity"))
  run("sensitivity table and per-trial contributions", "R/10_sensitivity_table.R",
      c("--tag", "_primary"), "run_sensitivity_table.log")

## --------------------------------------------- 3. stages that need the primary posterior
if (want("attribution"))
  run("attribution and mediation", "R/05_attribution.R",
      c("--tag", "_primary", "--rules", "all", "--draws", DRAWS), "run_attribution.log")
if (want("curves"))
  run("dose-response, counterfactual, balance surface, time courses", "R/08_curves.R",
      c("--tag", "_primary", "--draws", DRAWS), "run_curves.log")
if (want("basis"))
  run("receptor-potency bases on identical arm sets", "R/07_matched_basis.R",
      c("--steps", HO_STEPS, "--rules", "all", "--tag", "_primary"),
      "run_matched_basis.log")
if (want("validate"))
  run("hold-out validation", "R/06_validate.R",
      c("--steps", HO_STEPS, "--rules", "all", "--tag", "_primary"),
      "run_validate.log")

## ------------------------------------------------------------------ 4. figures
if (want("figures")) {
  run("figures", "R/09_figures.R", c("--tag", "_primary"), "run_figures.log")
  run("graphical abstract", "R/11_graphical_abstract.R", c("--tag", "_primary"),
      "run_graphical_abstract.log")
}

## ------------------------------------------------------------------ 5. what landed
expect <- c("posterior_summary_primary.csv", "posterior_summary_seed2.csv",
            "receptor_ranking_primary.csv", "mediation_by_drug_primary.csv",
            "attribution_by_arm_primary.csv", "dose_response_primary.csv",
            "matched_weight_counterfactual_primary.csv", "balance_surface_primary.csv",
            "predicted_timecourse_primary.csv",
            "matched_basis_test_primary.csv",
            "validation_conclusion_stability_primary.csv",
            "validation_metrics_primary.csv",
            "sensitivity_fits_primary.csv", "trial_contributions_primary.csv",
            paste0("posterior_summary", vapply(SCENARIOS, `[[`, "", "tag"), ".csv"))
present <- file.exists(file.path(OUT, expect))
say("outputs present: ", sum(present), " of ", length(expect))
if (any(!present)) for (f in expect[!present]) say("   MISSING  ", f)

if (all(present) && want("fit")) {
  s <- read.csv(file.path(OUT, "posterior_summary_primary.csv"))
  g <- function(p, c) s[[c]][s$param == p]
  say("b_GCGR  ", sprintf("%.3f [%.2f, %.2f]", g("b_GCGR", "q50"),
                          g("b_GCGR", "q2.5"), g("b_GCGR", "q97.5")))
  say("b_GIPR  ", sprintf("%.3f", g("b_GIPR", "q50")),
      "   b_GLP1R  ", sprintf("%.3f", g("b_GLP1R", "q50")),
      "   q  ", sprintf("%.3f", g("q", "q50")))
}
say("TOTAL ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1),
    " min")
