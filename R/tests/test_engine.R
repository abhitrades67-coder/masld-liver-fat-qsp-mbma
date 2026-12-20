## The two internal equivalences the simulator relies on.
##
##   Rscript R/tests/test_engine.R
##
## Both are self-contained: they compare the pipeline against itself, so they run anywhere
## the pipeline runs and need no stored reference output.
##
## 1. The compiled inner loop and the pure-R body must agree. The compiled one is what
##    runs when a compiler is available and is roughly 140 times faster; the pure-R body
##    is the readable definition and is what runs without one. If they ever diverge, the
##    speed is worthless because the answer depends on the toolchain.
##
## 2. The liver compartment is integrated with the C recursive filter rather than an R
##    loop. The filter is far faster and much easier to get subtly wrong, so it is checked
##    against the explicit loop it replaces.

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "setup.R"))

fails <- 0L
chk <- function(label, a, b, tol = 1e-10) {
  a <- as.numeric(a); b <- as.numeric(b)
  d <- if (length(a) != length(b)) Inf else max(abs(a - b), na.rm = TRUE)
  ok <- is.finite(d) && d <= tol
  cat(sprintf("  %-42s %-4s  max|diff| %.3e\n", label, if (ok) "OK" else "FAIL", d))
  if (!ok) fails <<- fails + 1L
  invisible(ok)
}

D <- read_analysis()
bd <- build_design(D$arms, D$eng, D$trials, rules = ALL_RULES, verbose = FALSE)
des <- bd$des; obs <- bd$obs

## A parameter vector to test at: the prior location of every parameter, which is a point
## the model is guaranteed to be able to evaluate.
theta <- as.list(setNames(vapply(PARAM_NAMES, function(k) {
  p <- PRIORS[[k]]
  if (identical(p[[1]], "hn")) as.numeric(p[[3]]) * 0.5 else as.numeric(p[[2]])
}, numeric(1)), PARAM_NAMES))
dwa <- make_dw_arm(theta, obs$arm_drift)

cat("=== compiled inner loop against the pure-R body ===\n")
if (!exists("qsp_sim_cpp", mode = "function")) {
  cat("  compiled simulator not built; nothing to compare. Set QSP_NO_CPP= and rerun\n")
  cat("  with a working compiler to exercise this check.\n")
} else {
  cpp <- qsp_simulate(theta, des, dw_arm = dwa)
  ## Hide the compiled function so the dispatch in qsp_simulate falls through to the
  ## pure-R path, then put it back.
  hide <- qsp_sim_cpp
  rm(qsp_sim_cpp, envir = globalenv())
  pure <- qsp_simulate(theta, des, dw_arm = dwa)
  assign("qsp_sim_cpp", hide, envir = globalenv())
  chk("liver fat, compiled vs pure R", cpp$lf, pure$lf)
  chk("body weight, compiled vs pure R", cpp$wt, pure$wt)
}

cat("\n=== exponential-Euler recursion: filter() equals the explicit loop ===\n")
set.seed(1)
n_t <- 200L; n_a <- 7L
Ltgt <- matrix(runif(n_t * n_a, 0.5, 1.2), n_t, n_a)
exf <- exp(-0.25 / 3.1)
loop <- matrix(0, n_t, n_a); loop[1, ] <- 1
for (i in 2:n_t) loop[i, ] <- Ltgt[i, ] + (loop[i - 1, ] - Ltgt[i, ]) * exf
filt <- rbind(rep(1, n_a),
              matrix(as.numeric(stats::filter((1 - exf) * Ltgt[-1, , drop = FALSE], exf,
                                              method = "recursive",
                                              init = matrix(1, 1L, n_a))),
                     n_t - 1L, n_a))
chk("filter vs explicit loop", as.numeric(filt), as.numeric(loop), tol = 1e-12)

cat("\n=== the decomposition closes ===\n")
## Whatever the split between the weight-mediated and direct channels, the two parts must
## reconstruct the total effect; a decomposition that does not close is not a
## decomposition.
dc <- qsp_decompose(theta, des, dw_arm = dwa)
ok <- is.finite(dc$frac_mediated) & is.finite(dc$frac_direct)
chk("mediated + direct = 1", dc$frac_mediated[ok] + dc$frac_direct[ok],
    rep(1, sum(ok)), tol = 1e-8)

cat(sprintf("\n%s  (%d check(s) failed)\n",
            if (fails == 0L) "ENGINE CHECKS PASSED" else "FAILURES PRESENT", fails))
quit(status = if (fails == 0L) 0L else 1L)
