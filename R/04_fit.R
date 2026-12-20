## Fit driver. Writes a posterior and its summary for one scenario.
##
## Rscript R/04_fit.R --steps 12000 --walkers 64 --tag _primary --rules all
##   --rules            none | all | a comma list from ALL_RULES
##   --exclude-trials   comma-separated trial_ids dropped entirely
##   --include-crossover, --frossing-literal, --no-converted-medians
##   --eng              an alternative receptor-engagement table (matched-assay bases)
##   --seed             RNG seed; recorded in the run manifest
##
## Outputs go to results_R/ under the run tag, so a refit never overwrites the run it is
## being compared with and the two can be compared file by file.

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "setup.R"))

argv <- commandArgs(TRUE)
getarg <- function(name, default = NULL) {
  i <- match(paste0("--", name), argv)
  if (is.na(i)) return(default)
  if (i == length(argv) || startsWith(argv[i + 1], "--")) return(TRUE)
  argv[i + 1]
}
flag <- function(name) isTRUE(getarg(name, FALSE)) || identical(getarg(name, FALSE), TRUE)

steps    <- as.integer(getarg("steps", 12000))
walkers  <- as.integer(getarg("walkers", 64))
burnfrac <- as.numeric(getarg("burn", 0.5))
tag      <- getarg("tag", "")
if (isTRUE(tag)) tag <- ""
seed     <- as.integer(getarg("seed", 20261212))
rules_in <- getarg("rules", "none")
excl     <- getarg("exclude-trials", "")
engfile  <- getarg("eng", "")

rules <- {
  if (identical(rules_in, "none")) character(0)
  else if (identical(rules_in, "all")) ALL_RULES
  else trimws(strsplit(rules_in, ",")[[1]])
}
excl <- {
  if (isTRUE(excl) || !nzchar(excl)) character(0)
  else trimws(strsplit(excl, ",")[[1]])
}

RES_R <- RESULTS_DIR
dir.create(RES_R, showWarnings = FALSE, recursive = TRUE)

D <- read_analysis()
eng_table <- if (nzchar(engfile) && !isTRUE(engfile))
  read.csv(file.path(QSP_ROOT, engfile), stringsAsFactors = FALSE,
           check.names = FALSE, na.strings = c("", "NA")) else NULL

cat(sprintf("engine: %s   rules: %s\n", QSP_ENGINE,
            if (length(rules)) paste(rules, collapse = ",") else "none"))

bd <- build_design(D$arms, D$eng, D$trials,
                   frossing_literal = flag("frossing-literal"),
                   no_converted_medians = flag("no-converted-medians"),
                   include_crossover = flag("include-crossover"),
                   exclude_trials = excl, eng_table = eng_table, rules = rules)
des <- bd$des; obs <- bd$obs

nobs_lf <- sum(obs$mask_lf); nobs_abs <- sum(obs$mask_abs); nobs_end <- sum(obs$mask_end)
cat(sprintf("arms: %d   trials: %d\n", des$n_arms, des$n_trials))
cat(sprintf("liver-fat observations: %d relative + %d absolute + %d endpoint-only = %d   weight observations: %d\n",
            nobs_lf, nobs_abs, nobs_end, nobs_lf + nobs_abs + nobs_end, sum(obs$mask_wt)))
cat(sprintf("contrast terms: %d   trials with measured placebo weight drift: %d\n",
            length(obs$contrasts), length(obs$drift)))
nz <- colSums(des$M > 0)
cat(sprintf("arms with non-zero engagement  %s\n",
            paste(sprintf("%s=%d", RECEPTORS, nz), collapse = "  ")))
cat(sprintf("arms flagged non-albumin-bound: %d\n", sum(des$nonacyl > 0)))

logprob <- make_logprob(des, obs)
set.seed(seed)
p0 <- initial_ball(walkers)
ok <- apply(p0, 1, function(p) is.finite(logprob(p)))
if (!all(ok)) {
  cat(sprintf("reseeding %d walker(s) with non-finite start\n", sum(!ok)))
  for (i in which(!ok)) for (k in 1:200) {
    cand <- initial_ball(1)[1, ]
    if (is.finite(logprob(cand))) { p0[i, ] <- cand; break }
  }
}
if (!all(apply(p0, 1, function(p) is.finite(logprob(p)))))
  stop("could not find finite starting points")

cat(sprintf("\nsampling %d steps x %d walkers ...\n", steps, walkers))
t0 <- Sys.time()
res <- run_ensemble(logprob, p0, steps,
                    progress_every = max(1L, as.integer(steps / 10)))
elapsed <- as.numeric(Sys.time() - t0, units = "mins")

burn <- if (burnfrac < 1) as.integer(burnfrac * steps) else as.integer(burnfrac)
if (burn >= steps) stop(sprintf("burn-in (%d) must be below steps (%d)", burn, steps))
thin <- max(1L, as.integer(steps / 2000))
keep <- seq(burn + 1L, steps, by = thin)
chain <- res$chain[keep, , , drop = FALSE]
flat <- matrix(aperm(chain, c(2, 1, 3)), ncol = length(PARAM_NAMES))
colnames(flat) <- PARAM_NAMES
if (!nrow(flat) || !any(is.finite(flat)))
  stop(sprintf("empty or non-finite chain after discarding %d of %d", burn, steps))

post <- as.data.frame(flat)
gz <- gzfile(file.path(RES_R, sprintf("posterior%s.csv.gz", tag)), "w")
write.csv(post, gz, row.names = FALSE); close(gz)

tau <- vapply(seq_along(PARAM_NAMES),
              function(j) autocorr_time(res$chain[(burn + 1L):steps, , j]), numeric(1))
ess <- (steps - burn) * walkers / pmax(tau, 1)

summ <- data.frame(
  param = PARAM_NAMES,
  mean = colMeans(post), sd = apply(post, 2, sd),
  `q2.5` = apply(post, 2, quantile, 0.025),
  q50  = apply(post, 2, quantile, 0.50),
  `q97.5` = apply(post, 2, quantile, 0.975),
  autocorr = tau, ess = ess,
  prior_loc = vapply(PARAM_NAMES, function(k) PRIORS[[k]][[2]], numeric(1)),
  prior_scale = vapply(PARAM_NAMES, function(k) PRIORS[[k]][[3]], numeric(1)),
  check.names = FALSE, row.names = NULL
)
write.csv(summ, file.path(RES_R, sprintf("posterior_summary%s.csv", tag)), row.names = FALSE)

manifest <- list(
  tag = tag, engine = QSP_ENGINE, seed = seed, steps = steps, walkers = walkers,
  burn = burn, thin = thin, draws = nrow(post),
  rules = as.list(rules), exclude_trials = as.list(excl),
  include_crossover = flag("include-crossover"),
  frossing_literal = flag("frossing-literal"),
  no_converted_medians = flag("no-converted-medians"),
  eng_table = if (is.null(eng_table)) "data/analysis/receptor_engagement.csv" else engfile,
  n_arms = des$n_arms, n_trials = des$n_trials,
  n_liverfat_obs = nobs_lf + nobs_abs + nobs_end, n_weight_obs = sum(obs$mask_wt),
  n_contrasts = length(obs$contrasts), n_nonacyl = sum(des$nonacyl > 0),
  acceptance = mean(res$acceptance), minutes = elapsed,
  R_version = paste(R.version$major, R.version$minor, sep = "."),
  run_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")
)
write(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE),
      file.path(RES_R, sprintf("run_manifest%s.json", tag)))

cat(sprintf("\nacceptance fraction: %.3f   elapsed: %.1f min   draws: %d\n",
            mean(res$acceptance), elapsed, nrow(post)))
show <- summ[, c("param", "mean", "sd", "q2.5", "q50", "q97.5", "ess")]
show[, -1] <- lapply(show[, -1], function(v) round(v, 4))
print(show, row.names = FALSE)
cat(sprintf("\nwrote %s\n", RES_R))
