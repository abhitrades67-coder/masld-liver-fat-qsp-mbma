## Does the sampler sample the distribution it is pointed at?
##
## The model posterior has no closed form, so a fit alone cannot tell a correct sampler
## from a subtly wrong one: a biased move mixture still produces a plausible-looking
## median. This test points the same sampler at a target whose answer is known exactly - a
## correlated 22-dimensional Gaussian, the same dimension as the real posterior - and
## checks the recovered mean, standard deviations and correlations. Each move is also
## tested alone, because a mixture can hide one broken component.
##
## Run:  Rscript R/tests/test_sampler.R

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "setup.R"))

d <- 22L
set.seed(7)

## A target with real correlation structure: AR(1)-like, plus a spread of scales, which is
## what the a/b/phi blocks of the real posterior look like.
sds <- exp(seq(log(0.2), log(3.0), length.out = d))
R <- outer(seq_len(d), seq_len(d), function(i, j) 0.7^abs(i - j))
Sigma <- diag(sds) %*% R %*% diag(sds)
mu <- seq(-2, 2, length.out = d)
P <- solve(Sigma)

target <- function(x) {
  r <- x - mu
  as.numeric(-0.5 * crossprod(r, P %*% r))
}

fails <- 0L
report <- function(label, got, want, tol) {
  worst <- max(abs(got - want))
  ok <- worst <= tol
  cat(sprintf("  %-38s worst |err| = %.4f  (tol %.2f)  %s\n",
              label, worst, tol, if (ok) "OK" else "FAIL"))
  if (!ok) fails <<- fails + 1L
  invisible(ok)
}

run_with <- function(moves, label, nsteps = 6000L, nw = 66L) {
  old <- MOVES
  assign("MOVES", moves, envir = globalenv())
  on.exit(assign("MOVES", old, envir = globalenv()), add = TRUE)
  set.seed(11)
  p0 <- matrix(rnorm(nw * d, 0, 1), nw, d)
  colnames(p0) <- paste0("v", seq_len(d))
  old_names <- PARAM_NAMES
  assign("PARAM_NAMES", colnames(p0), envir = globalenv())
  on.exit(assign("PARAM_NAMES", old_names, envir = globalenv()), add = TRUE)

  res <- run_ensemble(target, p0, nsteps)
  burn <- nsteps %/% 2L
  ch <- res$chain[(burn + 1L):nsteps, , , drop = FALSE]
  flat <- matrix(aperm(ch, c(2, 1, 3)), ncol = d)

  cat(sprintf("\n%s  (acceptance %.3f, %d draws)\n", label,
              mean(res$acceptance), nrow(flat)))
  report("posterior mean vs true mean", colMeans(flat), mu, 0.25)
  report("posterior sd vs true sd", apply(flat, 2, sd), sds, 0.45)
  cr <- cor(flat)
  report("correlation matrix vs truth", cr[upper.tri(cr)], R[upper.tri(R)], 0.12)
  invisible(res)
}

cat("=== each move alone ===\n")
run_with(list(list(f = move_stretch,  w = 1)), "stretch only")
run_with(list(list(f = move_de,       w = 1)), "differential evolution only")
run_with(list(list(f = move_snooker,  w = 1)), "snooker only")

cat("\n=== the mixture actually used for the fits ===\n")
run_with(list(list(f = move_stretch, w = 0.5),
              list(f = move_de,      w = 0.3),
              list(f = move_snooker, w = 0.2)), "stretch 0.5 / DE 0.3 / snooker 0.2")

cat(sprintf("\n%s  (%d check(s) failed)\n",
            if (fails == 0L) "SAMPLER VALIDATED" else "SAMPLER CHECKS FAILED", fails))
quit(status = if (fails == 0L) 0L else 1L)
