## Refit under each receptor-potency basis over the SAME 115 arms.
##
## Rscript R/07_matched_basis.R [--steps 4000] [--rules all]
##
## The matched-assay engagement tables carry 88 rows against the primary table's 115,
## and build_design turns a missing engagement row into zero engagement. Joining them
## directly would therefore turn 13 arms that carry receptor engagement in the primary
## fit - liraglutide, semaglutide, exenatide and tirzepatide arms - into no-drug arms,
## and the published and matched bases would be compared on different datasets.
##
## What the matched basis actually changes is narrow and checkable: it rescales M_GCGR,
## and nothing else, by one constant factor per drug. That factor is recovered here from
## the arms the saved tables and the primary table have in common, asserted to be constant
## within each drug, and then applied to all 115 arms. No pharmacology is re-derived, and
## every convention ends up on an identical analysis mask.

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

RES_R <- RESULTS_DIR
ANA   <- file.path(QSP_ROOT, "data", "analysis")
dir.create(RES_R, showWarnings = FALSE, recursive = TRUE)
D <- read_analysis()
primary <- D$eng
drug_of <- setNames(as.character(D$arms$drug), D$arms$arm_id)

rd <- function(p) read.csv(file.path(ANA, p), stringsAsFactors = FALSE,
                           check.names = FALSE, na.strings = c("", "NA"))

## Recover the per-drug M_GCGR scale factor implied by a saved partial table.
scale_factors <- function(saved, label) {
  ov <- intersect(primary$arm_id, saved$arm_id)
  p <- primary[match(ov, primary$arm_id), ]
  s <- saved[match(ov, saved$arm_id), ]
  for (col in c("M_GLP1R", "M_GIPR")) {
    d <- max(abs(num(p[[col]]) - num(s[[col]])), na.rm = TRUE)
    if (!is.finite(d) || d > 1e-6)
      stop(label, ": ", col, " differs between the primary and saved tables by ", d,
           "; the rebuild assumes only M_GCGR moves")
  }
  pg <- num(p$M_GCGR); sg <- num(s$M_GCGR)
  dg <- drug_of[ov]
  out <- list()
  for (g in sort(unique(dg))) {
    k <- which(dg == g & is.finite(pg) & pg > 0)
    if (!length(k)) next
    f <- sg[k] / pg[k]
    if (diff(range(f)) > 1e-6)
      stop(label, ": the M_GCGR scale factor is not constant within ", g,
           " (range ", paste(signif(range(f), 8), collapse = " to "), ")")
    out[[g]] <- f[1]
  }
  ## report only the drugs the basis actually moves
  out[vapply(out, function(v) abs(v - 1) > 1e-9, logical(1))]
}

build_basis <- function(saved_file, label) {
  saved <- rd(saved_file)
  fs <- scale_factors(saved, label)
  cat(sprintf("\n%s: %d of %d arms in the saved table; M_GCGR rescaled for %d drug(s)\n",
              label, nrow(saved), nrow(primary), length(fs)))
  for (g in names(fs)) cat(sprintf("    %-16s x %.6f\n", g, fs[[g]]))
  out <- primary
  dg <- drug_of[out$arm_id]
  for (g in names(fs)) {
    k <- which(dg == g)
    out$M_GCGR[k] <- num(out$M_GCGR[k]) * fs[[g]]
  }
  out
}

bases <- list(
  "published (primary)" = primary,
  "matched-assay" = build_basis("receptor_engagement_matched.csv", "matched-assay"),
  "matched + efinopegdutide at peer consensus" =
    build_basis("receptor_engagement_matched_consensus.csv", "matched + consensus")
)

for (nm in names(bases)) {
  stopifnot(nrow(bases[[nm]]) == nrow(primary))
  f <- file.path(ANA, sprintf("receptor_engagement_%s_full.csv",
                              gsub("[^a-z0-9]+", "_", tolower(nm))))
  write.csv(bases[[nm]], f, row.names = FALSE)
}

## ----------------------------------------------------------- refit on each basis
rows <- list()
for (nm in names(bases)) {
  cat(sprintf("\n--- refit on basis: %s ---\n", nm))
  bd <- build_design(D$arms, D$eng, D$trials, eng_table = bases[[nm]],
                     rules = rules, verbose = FALSE)
  des <- bd$des; obs <- bd$obs
  nlf <- sum(obs$mask_lf | obs$mask_abs | obs$mask_end)
  cat(sprintf("    liver obs %d, weight obs %d, engaged arms GLP1R=%d GIPR=%d GCGR=%d\n",
              nlf, sum(obs$mask_wt), sum(des$M[, 1] > 0), sum(des$M[, 2] > 0),
              sum(des$M[, 3] > 0)))
  logprob <- make_logprob(des, obs)
  set.seed(20261218)
  p0 <- initial_ball(walkers)
  for (i in which(!apply(p0, 1, function(p) is.finite(logprob(p)))))
    for (k in 1:300) {
      cand <- initial_ball(1)[1, ]
      if (is.finite(logprob(cand))) { p0[i, ] <- cand; break }
    }
  res <- run_ensemble(logprob, p0, steps)
  burn <- steps %/% 2L
  flat <- matrix(aperm(res$chain[(burn + 1L):steps, , , drop = FALSE], c(2, 1, 3)),
                 ncol = length(PARAM_NAMES))
  colnames(flat) <- PARAM_NAMES
  p <- as.data.frame(flat)
  B <- as.matrix(p[, paste0("b_", RECEPTORS)])
  rows[[length(rows) + 1L]] <- data.frame(
    basis = nm,
    n_liverfat_obs = nlf, n_weight_obs = sum(obs$mask_wt),
    n_engaged_GCGR = sum(des$M[, 3] > 0),
    b_GLP1R_median = median(p$b_GLP1R), b_GIPR_median = median(p$b_GIPR),
    b_GCGR_median = median(p$b_GCGR),
    b_GLP1R_lo = quantile(p$b_GLP1R, 0.025), b_GLP1R_hi = quantile(p$b_GLP1R, 0.975),
    b_GIPR_lo = quantile(p$b_GIPR, 0.025), b_GIPR_hi = quantile(p$b_GIPR, 0.975),
    b_GCGR_lo = quantile(p$b_GCGR, 0.025), b_GCGR_hi = quantile(p$b_GCGR, 0.975),
    p_GCGR_largest = mean(max.col(B, ties.method = "first") == 3L),
    acceptance = mean(res$acceptance),
    stringsAsFactors = FALSE, row.names = NULL)
}

mb <- do.call(rbind, rows)
write.csv(mb, file.path(RES_R, sprintf("matched_basis_test%s.csv", tag)), row.names = FALSE)
cat("\n=== receptor-potency basis comparison, identical arm sets ===\n")
show <- mb[, c("basis", "n_liverfat_obs", "n_engaged_GCGR", "b_GLP1R_median",
               "b_GIPR_median", "b_GCGR_median", "p_GCGR_largest")]
show[, 4:7] <- lapply(show[, 4:7], function(v) round(v, 3))
print(show, row.names = FALSE)
cat(sprintf("\nwrote %s\n", RES_R))
