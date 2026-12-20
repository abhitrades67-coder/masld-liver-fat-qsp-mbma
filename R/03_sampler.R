## The joint likelihood and an affine-invariant ensemble sampler.
##
## Joint likelihood over two endpoints: relative liver-fat change, every arm that reports
## it including placebo arms; and body-weight change, active arms only. Placebo arms are
## design input rather than outcome for weight - their weight change is measured, so it is
## plugged in as the trial's lifestyle drift instead of being predicted. That removes one
## latent parameter per trial and turns every placebo arm into a zero-receptor observation
## of the weight-to-liver-fat elasticity q.
##
## Between-trial heterogeneity enters as an additive variance component on top of each
## arm's reported standard error, the standard random-effects structure, rather than as
## explicit per-trial offsets, which would add one parameter per trial for no
## inferential gain.
##
## The sampler is the Goodman-Weare affine-invariant ensemble with a three-move mixture:
## stretch 0.5, differential evolution 0.3, DE-snooker 0.2.
## The stretch move alone loses efficiency above about ten dimensions and this posterior
## has 22; DE proposes along directions the ensemble has already found to be correlated,
## which is what the a/b/phi blocks are, and the snooker move keeps it from collapsing onto
## one direction. Written out here rather than taken from a package so that the deposited
## code contains the sampler it actually used.

make_dw_arm <- function(theta, arm_drift) {
  ifelse(is.na(arm_drift), theta$dw_placebo_mu, arm_drift)
}

make_dw_placebo <- function(theta, des, drift) {
  dw <- rep(theta$dw_placebo_mu, des$n_trials)
  for (k in names(drift)) dw[as.integer(k)] <- drift[[k]]
  dw
}

log_like <- function(theta, des, obs) {
  sim <- tryCatch({
    if (!is.null(obs$arm_drift))
      qsp_simulate(theta, des, dw_arm = make_dw_arm(theta, obs$arm_drift))
    else
      qsp_simulate(theta, des, dw_placebo = make_dw_placebo(theta, des, obs$drift))
  }, error = function(e) NULL)
  if (is.null(sim)) return(-Inf)
  lf <- sim$lf; wt <- sim$wt
  if (!all(is.finite(lf)) || !all(is.finite(wt))) return(-Inf)

  ll <- 0.0
  bl <- obs$baseline_lf
  s_lf <- theta$sigma_lf

  ## relative liver-fat change (%), reported directly
  m <- obs$mask_lf
  if (any(m)) {
    v <- obs$se_lf[m]^2 + s_lf^2
    r <- obs$y_lf[m] - lf[m]
    ll <- ll - 0.5 * sum(r * r / v + log(2 * pi * v))
  }

  ## absolute change in fat-fraction percentage points: baseline * relative/100. The
  ## heterogeneity term is rescaled into the same units so one sigma_lf governs both.
  m <- obs$mask_abs
  if (any(m)) {
    pred <- bl[m] * lf[m] / 100.0
    v <- obs$se_abs[m]^2 + (s_lf * bl[m] / 100.0)^2
    r <- obs$y_abs[m] - pred
    ll <- ll - 0.5 * sum(r * r / v + log(2 * pi * v))
  }

  ## end-of-study fat fraction, where no change statistic was published
  m <- obs$mask_end
  if (any(m)) {
    pred <- bl[m] * (1.0 + lf[m] / 100.0)
    v <- obs$se_end[m]^2 + (s_lf * bl[m] / 100.0)^2
    r <- obs$y_end[m] - pred
    ll <- ll - 0.5 * sum(r * r / v + log(2 * pi * v))
  }

  ## Trials where every arm shares the same non-incretin drug contribute their within-trial
  ## contrast. The shared drug's own hepatic effect sits in both observations and cancels,
  ## so the trial informs the receptor channels through the increment the incretin adds and
  ## nothing else. Heterogeneity enters once per contrast, on the difference.
  for (c_ in obs$contrasts) {
    v <- c_$se^2 + 2.0 * s_lf^2
    r <- c_$y - (lf[c_$it] - lf[c_$ir])
    ll <- ll - 0.5 * (r * r / v + log(2 * pi * v))
  }

  ## body weight (%), active arms only; placebo weight is a design input, not an outcome
  m <- obs$mask_wt
  if (any(m)) {
    v <- obs$se_wt[m]^2 + theta$sigma_wt^2
    r <- obs$y_wt[m] - wt[m]
    ll <- ll - 0.5 * sum(r * r / v + log(2 * pi * v))
  }
  as.numeric(ll)
}

make_logprob <- function(des, obs) {
  function(vec) {
    theta <- as.list(vec)
    names(theta) <- PARAM_NAMES
    lp <- log_prior(theta)
    if (!is.finite(lp)) return(-Inf)
    ll <- log_like(theta, des, obs)
    if (!is.finite(ll)) return(-Inf)
    lp + ll
  }
}

initial_ball <- function(nwalkers) {
  cols <- lapply(PARAM_NAMES, function(k) {
    p <- PRIORS[[k]]
    kind <- p[[1]]; loc <- p[[2]]; scale <- p[[3]]; lo <- p[[4]]; hi <- p[[5]]
    if (kind == "n")       { c0 <- loc;                       s <- scale * 0.3 }
    else if (kind == "hn") { c0 <- max(scale * 0.5, lo + 1e-6); s <- scale * 0.25 }
    else                   { c0 <- exp(loc);                  s <- exp(loc) * 0.2 }
    clamp(rnorm(nwalkers, c0, max(s, 1e-6)), lo + 1e-6, hi - 1e-6)
  })
  matrix(unlist(cols), nrow = nwalkers, ncol = length(PARAM_NAMES),
         dimnames = list(NULL, PARAM_NAMES))
}

## ---------------------------------------------------------------- the three moves
## Each takes the complementary half of the ensemble and returns proposals plus the
## log of the proposal-density factor that enters the acceptance ratio.

move_stretch <- function(X, comp, a = 2.0) {
  k <- nrow(X); d <- ncol(X)
  j <- comp[sample.int(nrow(comp), k, replace = TRUE), , drop = FALSE]
  z <- ((a - 1.0) * runif(k) + 1.0)^2 / a
  list(prop = j + z * (X - j), logfac = (d - 1.0) * log(z))
}

## Differential evolution. x' = x + gamma0 * (z1 - z2) + jitter, with z1 and z2 drawn from
## the frozen complementary half. The proposal is symmetric in z1 and z2, so the
## proposal-density factor is zero. gamma0 = 2.38/sqrt(2d) is the usual scaling for a
## Gaussian target in d dimensions.
move_de <- function(X, comp, sigma = 1.0e-5, gamma0 = NULL) {
  k <- nrow(X); d <- ncol(X); nc <- nrow(comp)
  if (is.null(gamma0)) gamma0 <- 2.38 / sqrt(2.0 * d)
  i1 <- sample.int(nc, k, replace = TRUE)
  i2 <- sample.int(nc, k, replace = TRUE)
  same <- i1 == i2
  if (any(same)) i2[same] <- (i2[same] %% nc) + 1L
  step <- gamma0 * (comp[i1, , drop = FALSE] - comp[i2, , drop = FALSE]) +
          sigma * matrix(rnorm(k * d), k, d)
  list(prop = X + step, logfac = rep(0.0, k))
}

## Snooker (ter Braak and Vrugt 2008). An anchor z is drawn from the complementary half
## and the walker moves along the line joining it to z, by a distance set by the projection
## of two further complementary walkers onto that line. Because the move is a stretch along
## a direction that depends on the current point, the acceptance ratio carries the
## (d-1)-power Jacobian of the distance to the anchor.
move_snooker <- function(X, comp, gammas = 1.7) {
  k <- nrow(X); d <- ncol(X); nc <- nrow(comp)
  prop <- X
  logfac <- numeric(k)
  for (i in seq_len(k)) {
    idx <- sample.int(nc, 3L)
    z <- comp[idx[1], ]; z1 <- comp[idx[2], ]; z2 <- comp[idx[3], ]
    dz <- X[i, ] - z
    nrm <- sqrt(sum(dz * dz))
    if (nrm <= 0) next                       # degenerate: leave the walker where it is
    u <- dz / nrm                            # unit vector along the snooker line
    prop[i, ] <- X[i, ] + gammas * sum((z1 - z2) * u) * u
    nrm_new <- sqrt(sum((prop[i, ] - z)^2))
    logfac[i] <- (d - 1.0) * (log(nrm_new) - log(nrm))
  }
  list(prop = prop, logfac = logfac)
}

MOVES <- list(list(f = move_stretch, w = 0.5),
              list(f = move_de,      w = 0.3),
              list(f = move_snooker, w = 0.2))

## ---------------------------------------------------------------- the sampler
## Red-black ensemble update: each half is moved against the frozen other half, which is
## what keeps the chain's stationary distribution correct under these moves.
run_ensemble <- function(logprob, p0, nsteps, progress_every = 0L) {
  nw <- nrow(p0); d <- ncol(p0)
  if (nw %% 2L != 0L) stop("walkers must be even")
  X <- p0
  lp <- apply(X, 1, logprob)
  if (any(!is.finite(lp))) stop("non-finite log-probability at a starting point")

  chain <- array(NA_real_, c(nsteps, nw, d), dimnames = list(NULL, NULL, PARAM_NAMES))
  naccept <- rep(0L, nw)
  halves <- list(seq_len(nw / 2L), (nw / 2L + 1L):nw)
  wts <- vapply(MOVES, function(m) m$w, numeric(1))

  for (step in seq_len(nsteps)) {
    mv <- MOVES[[sample.int(length(MOVES), 1L, prob = wts)]]$f
    for (h in 1:2) {
      act <- halves[[h]]; oth <- halves[[3L - h]]
      pr <- mv(X[act, , drop = FALSE], X[oth, , drop = FALSE])
      newlp <- apply(pr$prop, 1, logprob)
      logr <- pr$logfac + newlp - lp[act]
      take <- is.finite(newlp) & (log(runif(length(act))) < logr)
      if (any(take)) {
        X[act[take], ] <- pr$prop[take, , drop = FALSE]
        lp[act[take]] <- newlp[take]
        naccept[act[take]] <- naccept[act[take]] + 1L
      }
    }
    chain[step, , ] <- X
    if (progress_every > 0L && step %% progress_every == 0L)
      cat(sprintf("    step %d/%d  mean logp %.2f  acc %.3f\n",
                  step, nsteps, mean(lp), mean(naccept) / (2 * step)))
  }
  list(chain = chain, logp = lp, acceptance = naccept / (2 * nsteps))
}

## Integrated autocorrelation time by Sokal's automatic windowing, on the ensemble mean
## chain. Reported as a diagnostic; a short-chain median is not a convergence test.
autocorr_time <- function(chain_param) {
  x <- rowMeans(chain_param)                 # average over walkers, length nsteps
  n <- length(x)
  x <- x - mean(x)
  nfft <- 2^ceiling(log2(2 * n))
  f <- stats::fft(c(x, rep(0, nfft - n)))
  acf <- Re(stats::fft(f * Conj(f), inverse = TRUE)) / nfft
  acf <- acf[seq_len(n)]
  if (acf[1] <= 0) return(NA_real_)
  acf <- acf / acf[1]
  taus <- 2.0 * cumsum(acf) - 1.0
  c_win <- 5.0
  w <- which(seq_along(taus) >= c_win * taus)
  if (!length(w)) return(taus[n])
  taus[w[1]]
}
