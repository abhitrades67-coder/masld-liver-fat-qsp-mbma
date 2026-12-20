## Hold-out validation: refit with trials withheld and score the predictions.
##
## Rscript R/06_validate.R --steps 4000 --rules all [--tag _primary]
##
## The hold-out that removes all glucagon evidence is defined by the quantity that matters
## rather than by a drug name: every trial with any arm whose M_GCGR is positive. Selecting
## by name would miss retatrutide, a GLP-1R/GIPR/GCGR triple agonist whose four active
## arms carry positive glucagon-receptor engagement. The script asserts afterwards that no
## positive glucagon engagement is left in the retained trials.
##
## Note what this hold-out can and cannot show. With no glucagon-engaged arm left,
## b_GCGR has no likelihood contribution at all, so its posterior must return to its prior.
## That is a property of the model, not a finding about glucagon, and it is reported as a
## check that the coefficient is data-driven rather than as evidence for the conclusion.

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "setup.R"))

argv <- commandArgs(TRUE)
getarg <- function(n, d = NULL) {
  i <- match(paste0("--", n), argv)
  if (is.na(i) || i == length(argv) || startsWith(argv[i + 1], "--")) return(d)
  argv[i + 1]
}
steps   <- as.integer(getarg("steps", 4000))
walkers <- as.integer(getarg("walkers", 64))
tag     <- getarg("tag", "_primary")
rules_in <- getarg("rules", "all")
rules <- if (identical(rules_in, "none")) character(0) else
         if (identical(rules_in, "all")) ALL_RULES else
         trimws(strsplit(rules_in, ",")[[1]])
only    <- getarg("only", "")

RES_R <- RESULTS_DIR
dir.create(RES_R, showWarnings = FALSE, recursive = TRUE)
D <- read_analysis()

## ----------------------------------------------------------- hold-out definitions
arm_trial <- setNames(D$arms$trial_id, D$arms$arm_id)
m_gcgr <- suppressWarnings(as.numeric(D$eng$M_GCGR))
gcgr_trials <- sort(unique(unname(arm_trial[D$eng$arm_id[!is.na(m_gcgr) & m_gcgr > 0]])))
cat("trials with any positive glucagon-receptor engagement (", length(gcgr_trials), "):\n")
for (t in gcgr_trials) cat("   ", t, "\n")

HOLDOUTS <- list(
  "none" = character(0),
  "efinopegdutide head-to-head" = "efino-vs-sema-ph2a-2023",
  "both pemvidutide trials" = c("pemvidutide-12wk-harrison-2025",
                                "impact-pemvidutide-noureddin-2025"),
  "retatrutide (only triple agonist)" = "retatrutide-masld-sanyal-2024",
  "all survodutide" = c("survodutide-ph2-sanyal-2024", "synchronize-masld-kaplan-2026"),
  "all glucagon-engaged trials" = gcgr_trials
)
if (nzchar(only) && !isTRUE(only)) HOLDOUTS <- HOLDOUTS[intersect(names(HOLDOUTS),
                                                                  trimws(strsplit(only, ";")[[1]]))]

fit_subset <- function(excl, label) {
  cat(sprintf("\n--- hold-out: %s (%d trial(s)) ---\n", label, length(excl)))
  excl <- intersect(excl, unique(as.character(D$arms$trial_id)))
  bd <- build_design(D$arms, D$eng, D$trials, exclude_trials = excl,
                     rules = rules, verbose = FALSE)
  des <- bd$des; obs <- bd$obs

  ## Assert the hold-out did what it claims: with every glucagon-engaged trial withheld,
  ## no retained arm may still carry positive glucagon engagement.
  retained <- obs$mask_lf | obs$mask_abs | obs$mask_end | obs$mask_wt
  left <- sum(des$M[retained, 3] > 0)
  cat(sprintf("    retained observations: %d liver, %d weight; retained arms with positive M_GCGR: %d\n",
              sum(obs$mask_lf | obs$mask_abs | obs$mask_end), sum(obs$mask_wt), left))
  if (identical(label, "all glucagon-engaged trials") && left > 0)
    stop("hold-out claims to remove all glucagon evidence but ", left,
         " retained arm(s) still have positive M_GCGR")

  logprob <- make_logprob(des, obs)
  set.seed(20261218)
  p0 <- initial_ball(walkers)
  bad <- which(!apply(p0, 1, function(p) is.finite(logprob(p))))
  for (i in bad) for (k in 1:300) {
    cand <- initial_ball(1)[1, ]
    if (is.finite(logprob(cand))) { p0[i, ] <- cand; break }
  }
  res <- run_ensemble(logprob, p0, steps)
  burn <- steps %/% 2L
  ch <- res$chain[(burn + 1L):steps, , , drop = FALSE]
  flat <- matrix(aperm(ch, c(2, 1, 3)), ncol = length(PARAM_NAMES))
  colnames(flat) <- PARAM_NAMES
  list(post = as.data.frame(flat), des = des, obs = obs, df = bd$df,
       acceptance = mean(res$acceptance), excl = excl)
}

## ----------------------------------------------------------- run them
rows <- list(); metrics <- list()
for (label in names(HOLDOUTS)) {
  fit <- fit_subset(HOLDOUTS[[label]], label)
  p <- fit$post
  med <- vapply(PARAM_NAMES, function(k) median(p[[k]]), numeric(1))
  rows[[length(rows) + 1L]] <- data.frame(
    held_out = label, n_trials_withheld = length(fit$excl),
    b_GLP1R_median = med[["b_GLP1R"]], b_GIPR_median = med[["b_GIPR"]],
    b_GCGR_median = med[["b_GCGR"]],
    b_GCGR_lo = quantile(p$b_GCGR, 0.025), b_GCGR_hi = quantile(p$b_GCGR, 0.975),
    gcgr_above_prior = med[["b_GCGR"]] - PRIOR_MEDIAN_B,
    a_GLP1R_median = med[["a_GLP1R"]], a_GIPR_median = med[["a_GIPR"]],
    a_GCGR_median = med[["a_GCGR"]],
    q_median = med[["q"]], acceptance = fit$acceptance,
    stringsAsFactors = FALSE, row.names = NULL)

  ## Score the WITHHELD arms against predictions from the refit that never saw them.
  if (length(fit$excl)) {
    bd_full <- build_design(D$arms, D$eng, D$trials, rules = rules, verbose = FALSE)
    des_f <- bd_full$des; obs_f <- bd_full$obs
    held <- as.character(bd_full$df$trial_id) %in% fit$excl &
            (obs_f$mask_lf | obs_f$mask_abs | obs_f$mask_end |
             is.finite(obs_f$y_lf))
    if (any(held)) {
      set.seed(5)
      take <- sample.int(nrow(p), min(400, nrow(p)))
      ## Two quantities, and they answer different questions. `pred` is the posterior of
      ## the MEAN prediction; `ppd` adds the fitted observation noise sigma_lf and is the
      ## posterior PREDICTIVE distribution. A held-out trial result is a noisy observation,
      ## so the interval it should fall inside 95% of the time is the predictive one.
      ## Scoring coverage against the interval on the mean ignores the model's own stated
      ## measurement error and reports a coverage far below nominal by construction.
      pred <- vapply(take, function(i) {
        th <- as.list(p[i, PARAM_NAMES])
        qsp_simulate(th, des_f, dw_arm = make_dw_arm(th, obs_f$arm_drift))$lf
      }, numeric(des_f$n_arms))
      ppd <- pred + matrix(rnorm(length(pred), 0, rep(p$sigma_lf[take],
                                                      each = nrow(pred))),
                           nrow(pred), ncol(pred))
      pm <- apply(pred, 1, median)
      ok <- held & is.finite(obs_f$y_lf)
      if (any(ok)) {
        r <- obs_f$y_lf[ok] - pm[ok]
        lo  <- apply(pred[ok, , drop = FALSE], 1, quantile, 0.025)
        hi  <- apply(pred[ok, , drop = FALSE], 1, quantile, 0.975)
        plo <- apply(ppd[ok, , drop = FALSE], 1, quantile, 0.025)
        phi <- apply(ppd[ok, , drop = FALSE], 1, quantile, 0.975)
        metrics[[length(metrics) + 1L]] <- data.frame(
          held_out = label, n = sum(ok),
          rmse = sqrt(mean(r^2)),
          sigma_lf = median(p$sigma_lf),
          r = if (sum(ok) > 2) suppressWarnings(cor(obs_f$y_lf[ok], pm[ok])) else NA_real_,
          coverage95_predictive = mean(obs_f$y_lf[ok] >= plo & obs_f$y_lf[ok] <= phi),
          coverage95_mean = mean(obs_f$y_lf[ok] >= lo & obs_f$y_lf[ok] <= hi),
          stringsAsFactors = FALSE, row.names = NULL)
      }
    }
  }
}

stab <- do.call(rbind, rows)
write.csv(stab, file.path(RES_R, sprintf("validation_conclusion_stability%s.csv", tag)),
          row.names = FALSE)
if (length(metrics)) {
  mt <- do.call(rbind, metrics)
  write.csv(mt, file.path(RES_R, sprintf("validation_metrics%s.csv", tag)),
            row.names = FALSE)
  cat("\n=== hold-out predictive performance ===\n")
  mt[, 3:7] <- lapply(mt[, 3:7], function(v) round(v, 3))
  print(mt, row.names = FALSE)
}

cat("\n=== conclusion stability ===\n")
show <- stab[, c("held_out", "n_trials_withheld", "b_GLP1R_median", "b_GIPR_median",
                 "b_GCGR_median", "gcgr_above_prior")]
show[, 3:6] <- lapply(show[, 3:6], function(v) round(v, 3))
print(show, row.names = FALSE)
cat(sprintf("\nprior median of the b block: %.4f\n", PRIOR_MEDIAN_B))
cat(sprintf("wrote %s\n", RES_R))
