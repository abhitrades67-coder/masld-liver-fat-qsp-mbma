## The model: receptor engagement -> body weight -> hepatic triglyceride.
##
## Hepatic triglyceride is a flow-through pool whose steady state is inflow over
## fractional outflow. Fat mass sets the NEFA inflow, so anything that shrinks fat mass
## lowers liver fat through that path. Glucagon-receptor signalling acts on the other side
## of the ratio, raising beta-oxidation and export, so it lowers liver fat without
## requiring weight loss. The two paths are separate parameters rather than one lumped
## effect, which is the whole point of the model:
##
##   L_target(t)/L0 = (W(t)/W0)^q * (1 - D_direct)
##   dW/dt = (W_ss - W)/tau_W      slow, 20-30 wk
##   dL/dt = (L_target(t) - L)/tau_L   fast, 2-6 wk
##
## so a 12-week trial reads liver fat that has nearly equilibrated to a body weight that
## has not. Ignoring that biases short trials toward looking more direct than they are.

## Integrate the two-state system for every arm at once.
##
## The liver recursion is exponential-Euler, exact for a piecewise-constant target over
## each step, so dt = 0.25 wk is ample. It is evaluated with stats::filter in recursive
## mode rather than an R loop: the sampler calls this several hundred thousand times, and
## the recursion is y_i = (1-ex) L_tgt_i + ex y_{i-1}, which is exactly what that C routine
## computes. The equivalence to the explicit loop is asserted in R/tests/test_engine.R.
## Everything that does not depend on theta is built once and cached on the design: the
## time grid, the titration ramp, the clamped baseline covariate and the observation
## indices. The sampler calls qsp_simulate about 770,000 times, and recomputing the ramp
## on each call would be most of the cost.
##
## The time-by-arm matrices are held ARM-MAJOR, (n_arms x n_t). R matrices are
## column-major, so a length-n_arms vector recycles down a column for free while a
## length-n_t vector needs an explicit expansion. There are six per-arm broadcasts here
## (three potency multiples, two covariates, the drift) against two per-time ones, so this
## orientation is the cheap one. stats::filter wants time-major, which costs one transpose.
qsp_cache <- function(des, dt = 0.25, t_max = NULL) {
  n <- des$n_arms
  t_end <- if (is.null(t_max)) max(des$t_obs_lf, des$t_obs_wt) + dt else t_max
  grid <- seq(0.0, t_end + dt, by = dt)
  nt <- length(grid)

  ramp <- matrix(1.0, n, nt)
  tw <- des$titration_wk
  ramping <- which(tw > 0)
  if (length(ramping))
    ramp[ramping, ] <- clamp(outer(1.0 / pmax(tw[ramping], 1e-9), grid), 0.0, 1.0)
  ramp[des$is_placebo, ] <- 1.0   # placebo engagement is zeroed below regardless

  list(dt = dt, grid = grid, nt = nt, ramp = ramp,
       active = !des$is_placebo,
       bl_cl = clamp(des$bl_liverfat, 1.0, 60.0),
       log_bl_ratio = log(clamp(des$bl_liverfat, 1.0, 60.0)) - log(15.0),
       t2d_centred = des$t2d_frac - 0.5,
       i_lf = clamp(round(des$t_obs_lf / dt), 0, nt - 1) + 1L,
       i_wt = clamp(round(des$t_obs_wt / dt), 0, nt - 1) + 1L,
       mrs_mult_idx = which(des$is_mrs))
}

## Entry point. Dispatches to the compiled inner loop when it is available and the caller
## does not need the full paths; the pure-R body below is the readable reference and is
## what runs if the deposit is used without a compiler. The two agree to 3e-14 at the
## posterior median, asserted in R/tests/test_engine.R.
qsp_simulate <- function(theta, des, dt = 0.25, t_max = NULL,
                         dw_placebo = NULL, dw_arm = NULL, return_paths = FALSE) {
  n <- des$n_arms
  ca <- des$cache
  if (!return_paths && is.null(t_max) && !is.null(ca) &&
      isTRUE(all.equal(ca$dt, dt)) && exists("qsp_sim_cpp", mode = "function")) {
    dwa <- if (!is.null(dw_arm)) as.numeric(dw_arm) else {
      dwp <- if (is.null(dw_placebo)) rep(theta$dw_placebo_mu, des$n_trials) else dw_placebo
      dwp[des$trial_idx]
    }
    return(qsp_sim_cpp(unlist(theta[PARAM_NAMES], use.names = FALSE),
                       des$M, des$nonacyl, des$is_placebo, des$bl_liverfat,
                       des$t2d_frac, des$is_mrs, des$titration_wk, dwa,
                       ca$i_lf - 1L, ca$i_wt - 1L, ca$dt, ca$nt))
  }
  ca <- des$cache
  if (is.null(ca) || !isTRUE(all.equal(ca$dt, dt)) || !is.null(t_max))
    ca <- qsp_cache(des, dt = dt, t_max = t_max)
  nt <- ca$nt; grid <- ca$grid; ramp <- ca$ramp

  phi <- 10.0^c(theta$phi_GLP1R, theta$phi_GIPR, theta$phi_GCGR)
  a   <- c(theta$a_GLP1R, theta$a_GIPR, theta$a_GCGR)
  b   <- c(theta$b_GLP1R, theta$b_GIPR, theta$b_GCGR)

  if (!is.null(dw_arm)) {
    dw_pl_arm <- as.numeric(dw_arm)
    if (length(dw_pl_arm) != n)
      stop(sprintf("dw_arm must have one value per arm: got %d, expected %d",
                   length(dw_pl_arm), n))
  } else {
    if (is.null(dw_placebo)) dw_placebo <- rep(theta$dw_placebo_mu, des$n_trials)
    dw_pl_arm <- dw_placebo[des$trial_idx]
  }

  ## Cross-class exposure offset. Potency multiples are built from total plasma Cavg
  ## against EC50s from albumin-free assays. Within the acylated class that is empirically
  ## the best predictor of clinical effect because every member is >99% albumin-bound and
  ## the binding factor is common. It breaks across classes: exenatide and dulaglutide do
  ## not bind albumin, so their total concentration is essentially free drug. Published
  ## free fractions are too sparse to assert, so the model carries one offset for the
  ## non-albumin-bound drugs and lets the trials estimate it.
  M_eff <- des$M * exp(theta$log_kappa_nonacyl * des$nonacyl)
  M_eff[des$is_placebo, ] <- 0.0

  ## E_k = Mt/(Mt + phi_k). phi_k = 10^x with x >= 0, so phi_k >= 1 and the ratio is 0
  ## wherever Mt is 0; no branch is needed, which matters inside the sampler.
  S_w <- matrix(0.0, n, nt)
  S_d <- matrix(0.0, n, nt)
  for (k in 1:3) {
    if (a[k] == 0 && b[k] == 0) next
    Mt <- ramp * M_eff[, k]
    Ek <- Mt / (Mt + phi[k])
    if (a[k] != 0) S_w <- S_w + a[k] * Ek
    if (b[k] != 0) S_d <- S_d + b[k] * Ek
  }
  D_w <- theta$Dw_max * S_w / (1.0 + S_w)
  D_d <- theta$Dd_max * S_d / (1.0 + S_d)

  ## covariate on the direct hepatic effect: fattier livers have more removable substrate
  cov_d <- clamp(1.0 + theta$cov_bl_liverfat * ca$log_bl_ratio, 0.2, 3.0)
  D_d <- clamp(D_d * cov_d, 0.0, 0.95)

  ## total fractional weight-loss target = lifestyle drift + drug effect
  D_w_tot <- clamp(D_w + dw_pl_arm, -0.5, 0.6)

  tau_W <- max(theta$tau_W, 1e-3)
  decay_W <- 1.0 - exp(-grid / tau_W)
  decay_m <- rep(decay_W, each = n)
  W_rel <- clamp(1.0 - D_w_tot * decay_m, 0.3, 1.6)

  ## lf_drift is a liver-fat change shared by every arm of a trial that body weight does
  ## not account for: regression to the mean after enrolling on a high screening value,
  ## assay and reader drift, and dietary change not captured by weight. Placebo arms carry
  ## zero engagement so they identify it, and because it applies to all arms alike it
  ## cancels from the between-arm contrast and cannot inflate the receptor effects.
  cov_lf <- clamp(1.0 + theta$cov_t2d * ca$t2d_centred, 0.3, 2.0)
  L_tgt <- W_rel^theta$q * (1.0 - D_d) * cov_lf *
           (1.0 - theta$lf_drift * decay_m)

  tau_L <- max(theta$tau_L, 1e-3)
  ex <- exp(-dt / tau_L)
  ## Exponential-Euler, exact for a piecewise-constant target over each step. Evaluated
  ## with the C recursive filter rather than an R loop; the equivalence is asserted in
  ## R/tests/test_engine.R. filter() is time-major, hence the transpose.
  Lt <- t(L_tgt)
  L_series <- rbind(
    rep(1.0, n),
    stats::filter((1.0 - ex) * Lt[-1, , drop = FALSE], ex,
                  method = "recursive", init = matrix(1.0, 1L, n))
  )
  L_series <- matrix(as.numeric(L_series), nt, n)

  L_at <- L_series[cbind(ca$i_lf, seq_len(n))]
  W_at <- W_rel[cbind(seq_len(n), ca$i_wt)]

  lf_rel_pct <- 100.0 * (L_at - 1.0)
  ## 1H-MRS and MRI-PDFF do not return the same relative change for the same liver
  if (length(ca$mrs_mult_idx))
    lf_rel_pct[ca$mrs_mult_idx] <- lf_rel_pct[ca$mrs_mult_idx] * theta$bias_MRS
  wt_pct <- 100.0 * (W_at - 1.0)

  if (return_paths)
    return(list(lf = lf_rel_pct, wt = wt_pct, grid = grid,
                L = L_series, W = t(W_rel)))
  list(lf = lf_rel_pct, wt = wt_pct)
}


## Split the DRUG'S EFFECT into a weight-mediated and a direct hepatic component.
##
## The quantity decomposed is the treatment effect relative to placebo in the same trial,
## not the total observed change. Taking shares of the total change counts the placebo
## terms - lifestyle weight loss and the liver-fat drift every placebo arm shows - once in
## each branch, so the shares sum to more than one and, on an arm with no drug, to 0/0.
## On the log scale the right split is immediate:
##
##   log(L/L0) = q log(W/W0) + log(1 - D_direct) + log(1 - drift)
##
## and differencing the treated arm against the same arm with the drug removed cancels the
## drift, so the two parts sum to the total exactly with no interaction left over.
qsp_decompose <- function(theta, des, dw_placebo = NULL, dw_arm = NULL) {
  full <- qsp_simulate(theta, des, dw_placebo = dw_placebo, dw_arm = dw_arm)
  without <- function(zero_a, zero_b) {
    th <- theta
    for (r in RECEPTORS) {
      if (zero_a) th[[paste0("a_", r)]] <- 0.0
      if (zero_b) th[[paste0("b_", r)]] <- 0.0
    }
    qsp_simulate(th, des, dw_placebo = dw_placebo, dw_arm = dw_arm)
  }
  nodrug <- without(TRUE, TRUE)    # placebo counterfactual
  med    <- without(FALSE, TRUE)   # weight path only
  dir    <- without(TRUE, FALSE)   # direct path only

  lg <- function(v) log(pmax(1.0 + v / 100.0, 1e-9))
  d_tot <- lg(full$lf) - lg(nodrug$lf)
  d_med <- lg(med$lf)  - lg(nodrug$lf)
  d_dir <- lg(dir$lf)  - lg(nodrug$lf)
  ## An arm with no drug effect has nothing to decompose; say so rather than divide by zero.
  denom <- ifelse(abs(d_tot) < 1e-10, NA_real_, d_tot)
  f_med <- d_med / denom
  f_dir <- d_dir / denom

  ## The two channels are additive in log space: log(L/L0) = q log(W/W0) + log(1 - D_d).
  ## They stop being exactly additive when either channel meets one of the clamps that
  ## keep the state physical, above all D_d <= 0.95. A clamp is nonlinear, so a run with
  ## one channel switched off can sit on a different side of it than the full run, and the
  ## two parts then no longer reconstruct the whole.
  ##
  ## The residual is reported rather than hidden. It is nil for most arms (median about
  ## 3e-06 across the posterior) and reaches a few percentage points only where the direct
  ## channel is saturated. The two fractions returned are normalised to sum to one so that
  ## a split presented as exhaustive is exhaustive; `interaction` is how much had to be
  ## absorbed to make that true, and anything large there means the arm is sitting on a
  ## clamp and its split should not be read closely.
  inter <- 1.0 - (f_med + f_dir)
  s <- f_med + f_dir
  s <- ifelse(abs(s) < 1e-12, NA_real_, s)
  list(
    total_lf_rel_pct       = full$lf,
    weight_pct             = full$wt,
    placebo_lf_rel_pct     = nodrug$lf,
    placebo_weight_pct     = nodrug$wt,
    effect_vs_placebo_pts  = full$lf - nodrug$lf,
    mediated_only_lf_rel_pct = med$lf,
    direct_only_lf_rel_pct = dir$lf,
    frac_mediated          = f_med / s,
    frac_direct            = f_dir / s,
    frac_mediated_raw      = f_med,
    frac_direct_raw        = f_dir,
    interaction            = inter
  )
}


## Exact Shapley attribution of log liver-fat change across the three receptor channels.
## Three players means all eight coalitions are enumerable, so this is exact rather than
## sampled, and order-invariant unlike knocking receptors out one at a time, which matters
## because the channels interact through both saturating Emax terms.
qsp_shapley <- function(theta, des, dw_placebo = NULL, dw_arm = NULL) {
  cache <- new.env(parent = emptyenv())
  v <- function(active) {
    key <- paste(sort(active), collapse = "|")
    if (!nzchar(key)) key <- "<none>"
    if (!exists(key, envir = cache, inherits = FALSE)) {
      th <- theta
      for (r in RECEPTORS) if (!(r %in% active)) {
        th[[paste0("a_", r)]] <- 0.0
        th[[paste0("b_", r)]] <- 0.0
      }
      lf <- qsp_simulate(th, des, dw_placebo = dw_placebo, dw_arm = dw_arm)$lf
      assign(key, log(pmax(1.0 + lf / 100.0, 1e-9)), envir = cache)
    }
    get(key, envir = cache, inherits = FALSE)
  }

  base <- v(character(0))
  phi <- matrix(0.0, des$n_arms, length(RECEPTORS),
                dimnames = list(NULL, RECEPTORS))
  perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3),
                c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  for (ord in perms) {
    running <- character(0)
    prev <- base
    for (i in ord) {
      running <- c(running, RECEPTORS[i])
      cur <- v(running)
      phi[, RECEPTORS[i]] <- phi[, RECEPTORS[i]] + (cur - prev)
      prev <- cur
    }
  }
  phi / length(perms)
}
