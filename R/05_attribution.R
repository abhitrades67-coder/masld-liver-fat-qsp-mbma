## Attribution, mediation and receptor shares from a fitted posterior.
##
## Rscript R/05_attribution.R --tag _primary [--draws 400] [--rules all]
##
## Two things are done differently from the obvious reading of the model, both for reasons
## worth stating:
##
## Draw-wise summaries. Averaging each arm's posterior-median mediated fraction across the
## arms of a drug would be a mean of medians: it has no interval and it does not respect
## the constraint that the two fractions sum to one within a draw. Here the split is
## computed inside each draw, averaged across that drug's arms within the draw, and only
## then summarised - so the reported interval is a posterior interval and the two
## components close exactly.
##
## Arm selection. The goodness-of-fit columns are computed only over arms the
## model was actually fitted to and only over arms that have BOTH a prediction and an
## observation, so predicted and observed always describe the same arms. Averaging each
## column over whatever rows happen to be non-missing compares different arm sets and
## manufactures disagreement.
##
## The mediated/direct split is treated differently, and deliberately. It is a function of
## an arm's receptor engagement, baseline and duration, not of its observed liver fat, so it
## is defined for any engaged arm. Restricting it to arms with a liver-fat reading would cut
## efinopegdutide from four arms to one, because the Lawitz phase 2b arms report no liver
## fat. Every engaged non-placebo arm therefore enters the split, and the table carries
## n_arms_with_liverfat beside n_arms so a reader can see how much of each drug's summary is
## anchored on an observed outcome.

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "setup.R"))

argv <- commandArgs(TRUE)
getarg <- function(n, d = NULL) {
  i <- match(paste0("--", n), argv)
  if (is.na(i) || i == length(argv) || startsWith(argv[i + 1], "--")) return(d)
  argv[i + 1]
}
tag    <- getarg("tag", "_primary")
ndraws <- as.integer(getarg("draws", 400))
rules_in <- getarg("rules", "all")
rules <- if (identical(rules_in, "none")) character(0) else
         if (identical(rules_in, "all")) ALL_RULES else
         trimws(strsplit(rules_in, ",")[[1]])

RES_R <- RESULTS_DIR
post <- read.csv(gzfile(file.path(RES_R, sprintf("posterior%s.csv.gz", tag))))
cat(sprintf("posterior%s.csv.gz: %d draws x %d parameters\n", tag, nrow(post), ncol(post)))

D <- read_analysis()
bd <- build_design(D$arms, D$eng, D$trials, rules = rules, verbose = FALSE)
des <- bd$des; obs <- bd$obs; df <- bd$df

set.seed(20261218)
idx <- sample.int(nrow(post), min(ndraws, nrow(post)))
thetas <- lapply(idx, function(i) as.list(post[i, PARAM_NAMES]))

## Arms with a fitted liver-fat observation. This is the set a mediation statement is
## about; everything else is a simulation of the prior.
fitted_lf <- obs$mask_lf | obs$mask_abs | obs$mask_end
cat(sprintf("arms with a fitted liver-fat observation: %d of %d\n",
            sum(fitted_lf), des$n_arms))

n <- des$n_arms
nd <- length(thetas)
med_arm <- matrix(NA_real_, nd, n)      # mediated fraction, per draw per arm
dir_arm <- matrix(NA_real_, nd, n)
int_arm <- matrix(NA_real_, nd, n)      # residual absorbed by normalising the split
tot_arm <- matrix(NA_real_, nd, n)      # predicted relative liver-fat change
eff_arm <- matrix(NA_real_, nd, n)      # effect vs placebo, relative-change points
wt_arm  <- matrix(NA_real_, nd, n)
shap <- array(NA_real_, c(nd, n, 3), dimnames = list(NULL, NULL, RECEPTORS))

pb <- max(1L, nd %/% 10L)
for (k in seq_len(nd)) {
  th <- thetas[[k]]
  dwa <- make_dw_arm(th, obs$arm_drift)
  dc <- qsp_decompose(th, des, dw_arm = dwa)
  med_arm[k, ] <- dc$frac_mediated
  dir_arm[k, ] <- dc$frac_direct
  int_arm[k, ] <- dc$interaction
  tot_arm[k, ] <- dc$total_lf_rel_pct
  eff_arm[k, ] <- dc$effect_vs_placebo_pts
  wt_arm[k, ]  <- dc$weight_pct
  shap[k, , ]  <- qsp_shapley(th, des, dw_arm = dwa)
  if (k %% pb == 0) cat(sprintf("  draw %d/%d\n", k, nd))
}

qs <- function(v) c(median = median(v, na.rm = TRUE),
                    lo = unname(quantile(v, 0.025, na.rm = TRUE)),
                    hi = unname(quantile(v, 0.975, na.rm = TRUE)))

## ------------------------------------------------------------------ per-arm attribution
## Shapley values are signed: a receptor that reduces liver fat carries a negative value,
## so every value in a row shares one sign. The SHARE reported beside it is a magnitude,
## |value| / sum|values|, because that is what "share of the direct channel" means and what
## the figures stack. The signed value is kept in its own column.
shm <- apply(shap, c(2, 3), median, na.rm = TRUE)
denom <- rowSums(abs(shm)); denom[denom == 0] <- NA_real_
attrib <- data.frame(
  arm_id = df$arm_id, trial_id = df$trial_id, drug = df$drug,
  is_placebo = des$is_placebo,
  fitted_liverfat = fitted_lf,
  observed_lf_rel_pct = obs$y_lf,
  predicted_lf_rel_pct = apply(tot_arm, 2, median, na.rm = TRUE),
  effect_vs_placebo_pts = apply(eff_arm, 2, median, na.rm = TRUE),
  predicted_weight_pct = apply(wt_arm, 2, median, na.rm = TRUE),
  frac_mediated = apply(med_arm, 2, median, na.rm = TRUE),
  frac_direct = apply(dir_arm, 2, median, na.rm = TRUE),
  clamp_residual = apply(abs(int_arm), 2, median, na.rm = TRUE),
  stringsAsFactors = FALSE
)
for (j in seq_along(RECEPTORS)) {
  attrib[[paste0("shapley_", RECEPTORS[j])]] <- shm[, j]
  attrib[[paste0("share_", RECEPTORS[j])]] <- abs(shm[, j]) / denom
}
write.csv(attrib, file.path(RES_R, sprintf("attribution_by_arm%s.csv", tag)),
          row.names = FALSE)

## ------------------------------------------------------------------ mediation by drug
## Draw-wise: average over the drug's fitted arms inside each draw, then summarise.
drug <- as.character(df$drug); drug[is.na(drug)] <- ""
engaged <- rowSums(des$M) > 0
elig_arm <- engaged & !des$is_placebo & nzchar(drug)
cat(sprintf("arms entering the mediation split: %d (engaged, non-placebo, named drug)\n",
            sum(elig_arm)))
rows <- list()
for (dg in sort(unique(drug[elig_arm]))) {
  cols <- which(drug == dg & elig_arm)
  ## Aggregate the EFFECTS across the drug's arms inside each draw and only then form the
  ## fraction. Averaging the per-arm fractions instead lets na.rm average the two components
  ## over different arm sets whenever an arm's total effect is ~0 and its fraction is 0/0,
  ## and the two then no longer sum to one. Pooling effects also weights each arm by the
  ## size of the effect being split rather than treating a near-null arm as equally
  ## informative.
  tot_d <- tot_arm[, cols, drop = FALSE]
  med_e <- med_arm[, cols, drop = FALSE] * tot_d
  dir_e <- dir_arm[, cols, drop = FALSE] * tot_d
  denom_d <- rowSums(tot_d)
  per_draw_med <- rowSums(med_e) / denom_d
  per_draw_dir <- rowSums(dir_e) / denom_d
  sm <- qs(per_draw_med); sd_ <- qs(per_draw_dir)
  ## paired arms: fitted, and carrying both a prediction and an observation
  pr <- cols[fitted_lf[cols] & is.finite(attrib$observed_lf_rel_pct[cols]) &
             is.finite(attrib$predicted_lf_rel_pct[cols])]
  shr <- vapply(seq_along(RECEPTORS), function(j) {
    sh <- abs(shap[, cols, j, drop = FALSE])
    tot <- apply(abs(shap[, cols, , drop = FALSE]), 1, sum)
    median(apply(sh, 1, sum) / ifelse(tot == 0, NA_real_, tot), na.rm = TRUE)
  }, numeric(1))
  rows[[length(rows) + 1L]] <- data.frame(
    drug = dg, n_arms = length(cols),
    n_arms_with_liverfat = sum(fitted_lf[cols]),
    frac_mediated = sm[["median"]], frac_mediated_lo = sm[["lo"]],
    frac_mediated_hi = sm[["hi"]],
    frac_direct = sd_[["median"]], frac_direct_lo = sd_[["lo"]],
    frac_direct_hi = sd_[["hi"]],
    share_GLP1R = shr[1], share_GIPR = shr[2], share_GCGR = shr[3],
    pred_lf = mean(attrib$predicted_lf_rel_pct[pr]),
    obs_lf = mean(attrib$observed_lf_rel_pct[pr]),
    n_paired = length(pr),
    stringsAsFactors = FALSE)
}
mbd <- do.call(rbind, rows)
mbd$pred_minus_obs <- mbd$pred_lf - mbd$obs_lf
## Closure check. The two components are formed from the same denominator inside each
## draw, so they sum to one exactly; the medians of the two can differ from one only by the
## width of a single Monte Carlo step, and anything larger means the pooling broke.
clo <- max(abs(mbd$frac_mediated + mbd$frac_direct - 1.0), na.rm = TRUE)
cat(sprintf("mediated + direct closure, worst |sum - 1| across drugs: %.2e\n", clo))
## How much had to be absorbed to make the split exhaustive. Large values mean arms
## sitting on a clamp, whose split should not be read closely.
ri <- abs(int_arm[, elig_arm, drop = FALSE])
cat(sprintf("clamp residual absorbed: median %.2e, 99th pct %.2e, max %.2e\n",
            median(ri, na.rm = TRUE), quantile(ri, 0.99, na.rm = TRUE),
            max(ri, na.rm = TRUE)))
worst <- which.max(apply(ri, 2, median, na.rm = TRUE))
cat(sprintf("  arm with the largest typical residual: %s (%.3f)\n",
            df$arm_id[elig_arm][worst],
            median(ri[, worst], na.rm = TRUE)))
if (clo > 1e-6)
  cat("  NOTE: medians of the two components need not sum to one exactly; the split is\n",
      "  exact within each draw, and this is the median-of-medians gap.\n", sep = "")
mbd <- mbd[order(-mbd$frac_direct), ]
write.csv(mbd, file.path(RES_R, sprintf("mediation_by_drug%s.csv", tag)), row.names = FALSE)

## ------------------------------------------------------------------ receptor ranking
## P(largest direct coefficient) and the mean share of the direct channel. Both are
## functions of the joint posterior, so neither can be read off the marginal summary.
B <- as.matrix(post[, paste0("b_", RECEPTORS)])
winner <- max.col(B, ties.method = "first")
share <- B / rowSums(B)
rank_tab <- data.frame(
  receptor = RECEPTORS,
  p_largest_direct = vapply(seq_along(RECEPTORS),
                            function(j) mean(winner == j), numeric(1)),
  mean_direct_share = colMeans(share),
  median_coefficient = apply(B, 2, median),
  lo = apply(B, 2, quantile, 0.025), hi = apply(B, 2, quantile, 0.975),
  prior_median = PRIOR_MEDIAN_B,
  above_prior_median = apply(B, 2, median) - PRIOR_MEDIAN_B,
  stringsAsFactors = FALSE
)
A <- as.matrix(post[, paste0("a_", RECEPTORS)])
wa <- max.col(A, ties.method = "first")
rank_tab$p_largest_weight <- vapply(seq_along(RECEPTORS),
                                    function(j) mean(wa == j), numeric(1))
rank_tab$median_weight_coefficient <- apply(A, 2, median)
rank_tab$weight_above_prior_median <- apply(A, 2, median) - PRIOR_MEDIAN_A
write.csv(rank_tab, file.path(RES_R, sprintf("receptor_ranking%s.csv", tag)),
          row.names = FALSE)

cat("\n=== receptor ranking ===\n")
print(within(rank_tab, {
  p_largest_direct <- round(p_largest_direct, 4)
  mean_direct_share <- round(mean_direct_share, 4)
  median_coefficient <- round(median_coefficient, 3)
  above_prior_median <- round(above_prior_median, 3)
  p_largest_weight <- round(p_largest_weight, 4)
})[, c("receptor", "median_coefficient", "above_prior_median", "p_largest_direct",
       "mean_direct_share", "p_largest_weight")], row.names = FALSE)

cat("\n=== mediation by drug (draw-wise) ===\n")
show <- mbd[, c("drug", "n_arms", "n_arms_with_liverfat", "frac_mediated",
                "frac_mediated_lo", "frac_mediated_hi")]
show[, 4:6] <- lapply(show[, 4:6], function(v) round(v, 3))
print(show, row.names = FALSE)
cat(sprintf("\nwrote %s\n", RES_R))
