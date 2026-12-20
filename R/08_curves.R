## Derived response curves from a fitted posterior: single-receptor exposure-response,
## the equal-weight-loss counterfactual, and the potency-balance surface.
##
## Rscript R/08_curves.R --tag _primary [--draws 400]
##
## All three are evaluated on synthetic single-arm designs rather than on trial arms, so
## they read the fitted model rather than any one trial. Every counterfactual is placed on
## the albumin-bound scale, which is the scale the glucagon-carrying co-agonists sit on, so
## the cross-class offset is switched off.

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
TARGET <- as.numeric(getarg("target", -10.0))
TT     <- as.numeric(getarg("t", 52.0))

RES_R <- RESULTS_DIR
post <- read.csv(gzfile(file.path(RES_R, sprintf("posterior%s.csv.gz", tag))))
set.seed(20261218)
idx <- sample.int(nrow(post), min(ndraws, nrow(post)))
thetas <- lapply(idx, function(i) as.list(post[i, PARAM_NAMES]))
cat(sprintf("posterior%s: %d draws, using %d\n", tag, nrow(post), length(thetas)))

NATIVE_EC50_NM <- c(GLP1R = 0.00177, GIPR = 0.574, GCGR = 0.020)
nat <- unname(NATIVE_EC50_NM[RECEPTORS])

## A synthetic design: n arms, all active, one observation time, median baseline.
syn_design <- function(n, t = TT, M = NULL, bl = 18.0, titr = 4.0, mrs = FALSE) {
  if (is.null(M)) M <- matrix(0.0, n, 3L)
  M <- matrix(as.numeric(M), n, 3L)
  des <- list(
    t_obs_lf = rep(t, n), t_obs_wt = rep(t, n), titration_wk = rep(titr, n),
    M = M, nonacyl = rep(0.0, n), is_placebo = rep(FALSE, n),
    trial_idx = rep(1L, n), bl_liverfat = rep(bl, n),
    t2d_frac = rep(0.5, n), is_mrs = rep(mrs, n), n_trials = 1L, n_arms = n
  )
  des$cache <- qsp_cache(des)
  des
}
sim1 <- function(th, des) qsp_simulate(th, des, dw_placebo = 0.0)

ci3 <- function(mat) list(med = apply(mat, 1, median),
                          lo = apply(mat, 1, quantile, 0.025),
                          hi = apply(mat, 1, quantile, 0.975))

## ------------------------------------------------------------------ 1. dose-response
npts <- 28L
E <- seq(0, 0.995, length.out = npts)
dr <- list()
for (ri in seq_along(RECEPTORS)) {
  r <- RECEPTORS[ri]
  lf <- matrix(NA_real_, npts, length(thetas)); wt <- lf
  for (k in seq_along(thetas)) {
    th <- thetas[[k]]
    phi <- 10.0^th[[paste0("phi_", r)]]
    M <- matrix(0.0, npts, 3L)
    M[, ri] <- phi * E / pmax(1.0 - E, 1e-6)     # invert E = M / (M + phi)
    s <- sim1(th, syn_design(npts, M = M))
    lf[, k] <- s$lf; wt[, k] <- s$wt
  }
  L <- ci3(lf); W <- ci3(wt)
  dr[[ri]] <- data.frame(receptor = r, engagement = E, timepoint_wk = TT,
                         liverfat_rel_pct = L$med, liverfat_lo = L$lo,
                         liverfat_hi = L$hi, weight_pct = W$med,
                         weight_lo = W$lo, weight_hi = W$hi,
                         stringsAsFactors = FALSE)
  cat(sprintf("  dose-response %s done\n", r))
}
dr <- do.call(rbind, dr)
write.csv(dr, file.path(RES_R, sprintf("dose_response%s.csv", tag)), row.names = FALSE)

## ------------------------------------------------- 2. equal-weight-loss counterfactual
## Mixes are RELATIVE POTENCY vectors, each receptor as a multiple of the native ligand's
## own potency, because that is what the papers publish. They are not engagement ratios:
## GLP-1 is roughly eleven times more potent at GLP-1R than glucagon is at GCGR on these
## assay conventions, so a 1:1 co-agonist such as pemvidutide carries an ~11:1 ratio of
## potency multiples.
rp_mixes <- list(
  "GLP-1R alone (semaglutide-like)"       = c(1.934, 0.0,   0.0),
  "GIPR alone"                            = c(0.0,   1.0,   0.0),
  "GCGR alone (no such human drug)"       = c(0.0,   0.0,   1.0),
  "GLP-1R/GIPR (tirzepatide-like)"        = c(0.077, 1.0,   0.0),
  "GLP-1R/GCGR 8:1 (survodutide-like)"    = c(0.182, 0.0,   0.0228),
  "GLP-1R/GCGR 5:1 (cotadutide-like)"     = c(1.020, 0.0,   0.190),
  "GLP-1R/GCGR 2:1 (efinopegdutide-like)" = c(0.601, 0.0,   0.3005),
  "GLP-1R/GCGR 1:1 (pemvidutide-like)"    = c(0.601, 0.0,   0.601),
  "triple (retatrutide-like)"             = c(0.403, 8.927, 0.340),
  "balanced triple 1:1:1"                 = c(1.0,   1.0,   1.0)
)
## The 350 nM cap is deliberate: it sits inside the range of exposures in the dataset
## (up to about 369 nM, retatrutide 12 mg), so no counterfactual leaves the range the
## model was fitted on. A mix too weak to reach the weight target inside that range has
## the shortfall made up with lifestyle drift instead, and the top-up is reported beside
## the result.
CAP <- 350.0
d1 <- syn_design(1L)
rows <- list()
for (nm in names(rp_mixes)) {
  m_unit <- rp_mixes[[nm]] / nat
  lf_s <- got_s <- drift_s <- numeric(length(thetas))
  eng_s <- matrix(NA_real_, length(thetas), 3L)
  for (k in seq_along(thetas)) {
    th <- thetas[[k]]
    wt_at <- function(scale) {
      d1$M <- matrix(m_unit * scale, 1L, 3L)
      sim1(th, d1)$wt
    }
    w_hi <- wt_at(CAP)
    if (w_hi > TARGET) {
      scale <- CAP; extra <- -(TARGET - w_hi) / 100.0
    } else {
      lo <- 0.0; hi <- CAP
      for (it in 1:40) {
        mid <- 0.5 * (lo + hi)
        if (wt_at(mid) > TARGET) lo <- mid else hi <- mid
      }
      scale <- 0.5 * (lo + hi); extra <- 0.0
    }
    d1$M <- matrix(m_unit * scale, 1L, 3L)
    s <- qsp_simulate(th, d1, dw_placebo = max(extra, 0.0))
    lf_s[k] <- s$lf; got_s[k] <- s$wt; drift_s[k] <- extra * 100.0
    phi <- 10.0^unlist(th[paste0("phi_", RECEPTORS)], use.names = FALSE)
    eng_s[k, ] <- d1$M[1, ] / (d1$M[1, ] + phi)
  }
  rows[[length(rows) + 1L]] <- data.frame(
    receptor_mix = nm, weight_target_pct = TARGET,
    weight_achieved_pct = median(got_s), lifestyle_topup_pct = median(drift_s),
    liverfat_rel_pct = median(lf_s),
    liverfat_lo = unname(quantile(lf_s, 0.025)),
    liverfat_hi = unname(quantile(lf_s, 0.975)),
    E_GLP1R = median(eng_s[, 1]), E_GIPR = median(eng_s[, 2]),
    E_GCGR = median(eng_s[, 3]),
    stringsAsFactors = FALSE, row.names = NULL)
  cat(sprintf("  counterfactual %-40s lf %.1f%%  wt %.1f%%\n", nm,
              median(lf_s), median(got_s)))
}
cf <- do.call(rbind, rows)
write.csv(cf, file.path(RES_R, sprintf("matched_weight_counterfactual%s.csv", tag)),
          row.names = FALSE)

## ------------------------------------------------------------- 3. potency-balance surface
## Simplex coordinates are relative-potency shares, the way these molecules are described
## and compared ("1:1", "8:1"), not engagement shares. Exposure is held at 80 nM, near the
## middle of the dataset (semaglutide 2.4 mg is about 75 nM), so the surface answers: at one
## clinically ordinary exposure, which potency balance reduces liver fat most?
CAVG <- 80.0
stp <- 0.05
vals <- seq(0, 1, by = stp)
g <- expand.grid(g1 = vals, g2 = vals)
g$g3 <- 1.0 - g$g1 - g$g2
g <- g[g$g3 >= -1e-9, ]
g$g3 <- pmax(g$g3, 0.0)
n <- nrow(g)
Mg <- CAVG * as.matrix(g[, c("g1", "g2", "g3")]) / rep(nat, each = n)
dg <- syn_design(n, M = Mg)
lf <- matrix(NA_real_, n, length(thetas)); wt <- lf
for (k in seq_along(thetas)) {
  s <- sim1(thetas[[k]], dg)
  lf[, k] <- s$lf; wt[, k] <- s$wt
}
L <- ci3(lf)
bs <- data.frame(share_GLP1R = g$g1, share_GIPR = g$g2, share_GCGR = g$g3,
                 cavg_nm = CAVG, timepoint_wk = TT,
                 liverfat_rel_pct = L$med, liverfat_lo = L$lo, liverfat_hi = L$hi,
                 weight_pct = apply(wt, 1, median), stringsAsFactors = FALSE)
write.csv(bs, file.path(RES_R, sprintf("balance_surface%s.csv", tag)), row.names = FALSE)
best <- bs[which.min(bs$liverfat_rel_pct), ]
cat(sprintf("\nbalance surface: %d grid points; best liver-fat %.1f%% at potency shares GLP-1R %.2f / GIPR %.2f / GCGR %.2f\n",
            n, best$liverfat_rel_pct, best$share_GLP1R, best$share_GIPR, best$share_GCGR))
cat(sprintf("wrote %s\n", RES_R))
