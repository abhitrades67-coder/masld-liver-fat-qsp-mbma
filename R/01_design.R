## Assemble the Design and the observation vectors from the analysis tables.
##
## `rules` names the data-handling rules to apply; the four that exist are listed in
## ALL_RULES. Each is individually switchable, so the effect of any one of them on the
## fit can be read off rather than inferred. The analysis reported in the paper applies
## all four (rules = TRUE, or --rules all on the command line); with rules = FALSE none
## is applied.

ALL_RULES <- c("albumin_class", "placebo_corrected", "gcgr_exposure", "luo_weights")

build_design <- function(arms, eng, trials,
                         frossing_literal = FALSE, no_converted_medians = FALSE,
                         include_crossover = FALSE, exclude_trials = character(0),
                         eng_table = NULL, rules = character(0), verbose = TRUE) {

  if (isTRUE(rules)) rules <- ALL_RULES
  if (identical(rules, FALSE)) rules <- character(0)
  bad <- setdiff(rules, ALL_RULES)
  if (length(bad)) stop("unknown rule(s): ", paste(bad, collapse = ", "))
  has <- function(f) f %in% rules

  if (is.null(eng_table)) eng_table <- eng

  ## --- join ---------------------------------------------------------------------------
  ## Rule "albumin_class". The albumin class of each molecule is joined onto the design
  ## frame so that the `nonacyl` indicator is set for the nine arms that need it (four
  ## exenatide, five Fc-fusion). Without it every arm defaults to "acylated",
  ## log_kappa_nonacyl cannot change any prediction, and its posterior returns its prior.
  keep <- c("arm_id", paste0("M_", RECEPTORS), "exposure_basis")
  if (has("albumin_class") && "albumin_class" %in% names(eng_table))
    keep <- c(keep, "albumin_class")
  df <- merge(arms, eng_table[, intersect(keep, names(eng_table)), drop = FALSE],
              by = "arm_id", all.x = TRUE, sort = FALSE)
  ## merge() reorders; restore the arms.csv order so row positions are stable.
  df <- df[match(arms$arm_id, df$arm_id), , drop = FALSE]
  rownames(df) <- NULL
  if (!is.null(trials) && "design_type" %in% names(trials)) {
    dt <- trials[, c("trial_id", "design_type")]
    df$design_type <- dt$design_type[match(df$trial_id, dt$trial_id)]
  }

  tids <- sort(unique(df$trial_id))
  tmap <- setNames(seq_along(tids), tids)
  df$trial_idx <- unname(tmap[df$trial_id])
  n_arms <- nrow(df)

  ## --- titration ----------------------------------------------------------------------
  ## The arm matrix carries no titration_wk column, so every arm takes a class default of
  ## 8 weeks for weekly regimens and 4 otherwise. The actual protocol schedules differ
  ## (IMPACT used none, the 12-week pemvidutide trial used 0, 0 and 4, survodutide
  ## escalated over 24). Encoding them needs per-trial extraction that is not in the
  ## dataset, so the class default is used throughout and is a limitation of the model.
  tit <- if ("titration_wk" %in% names(df)) num(df$titration_wk) else rep(NA_real_, n_arms)
  default_tit <- ifelse(toupper(as.character(df$dose_freq)) == "QW", 8.0, 4.0)
  default_tit[is.na(default_tit)] <- 4.0
  tit_f <- ifelse(is.na(tit), default_tit, tit)
  is_placebo <- as.logical(df$is_placebo)
  is_placebo[is.na(is_placebo)] <- FALSE
  tit_f[is_placebo] <- 0.0

  ## --- observed placebo weight drift: a design input, not an outcome --------------------
  wt_pct <- num(df$weight_change_pct)
  drift <- list()
  for (tid in tids) {
    g <- which(df$trial_id == tid & is_placebo & !is.na(wt_pct))
    if (length(g))
      drift[[as.character(tmap[[tid]])]] <-
        wmean(wt_pct[g], num(df$n_randomised)[g]) / 100.0 * -1.0
  }

  ad <- build_arm_drift(df, drift, tmap, is_placebo, wt_pct)
  arm_drift <- ad$arm_drift
  drift_src <- ad$src

  dur <- num(df$duration_wk); dur[is.na(dur)] <- 24.0
  t_lf <- num(df$liverfat_rel_change_pct_wk); t_lf[is.na(t_lf)] <- dur[is.na(t_lf)]
  t_wt <- num(df$weight_change_pct_wk);       t_wt[is.na(t_wt)] <- dur[is.na(t_wt)]

  M <- as.matrix(df[, paste0("M_", RECEPTORS), drop = FALSE])
  M[is.na(M)] <- 0.0
  storage.mode(M) <- "double"

  acl <- if ("albumin_class" %in% names(df)) as.character(df$albumin_class) else
    rep("acylated", n_arms)
  acl[is.na(acl)] <- "acylated"
  nonacyl <- as.numeric(acl %in% c("non_acylated", "fc_fusion"))

  ## An arm with no reported baseline liver fat is given the reference value of 15.0, at
  ## which the baseline covariate has no effect. bl_measured below records where a
  ## baseline was reported, and only those arms may contribute an observation that
  ## depends on it.
  bl_raw <- num(df$bl_liverfat_mean)
  bl <- bl_raw; bl[is.na(bl)] <- 15.0
  t2d <- num(df$bl_t2d_pct); t2d[is.na(t2d)] <- 50.0

  des <- list(
    t_obs_lf = t_lf, t_obs_wt = t_wt, titration_wk = tit_f,
    M = M, nonacyl = nonacyl, is_placebo = is_placebo,
    trial_idx = df$trial_idx,
    bl_liverfat = bl, t2d_frac = t2d / 100.0,
    is_mrs = grepl("MRS", as.character(df$imaging_modality), fixed = TRUE),
    n_trials = length(tmap), n_arms = n_arms
  )

  ## --- observations ---------------------------------------------------------------------
  ## Many older 1H-MRS trials report liver fat only as an absolute change in fat-fraction
  ## percentage points, and a few only as a follow-up value. Rather than convert those -
  ## which would mean computing a number the paper never printed - the likelihood predicts
  ## each reported quantity in its own units from the same underlying relative change.
  y_lf <- num(df$liverfat_rel_change_pct);   se_lf <- num(df$liverfat_rel_change_pct_se)
  y_wt <- wt_pct;                            se_wt <- num(df$weight_change_pct_se)
  y_abs <- num(df$liverfat_abs_change_pct);  se_abs <- num(df$liverfat_abs_change_pct_se)
  y_end <- num(df$liverfat_endpoint_value);  se_end <- num(df$liverfat_endpoint_value_se)

  ## Rule "placebo_corrected". PROXYMO's week-19 liver-fat value is a placebo-corrected
  ## LS mean difference, as the extraction record states in its own stat_type field: the
  ## within-arm relative change is not reported anywhere in the paper or the registry.
  ## Fitting that number as a within-arm response while also using the trial's placebo arm
  ## would subtract the placebo twice, so the arm-level value is withdrawn; the trial
  ## keeps its weight observations and its placebo arm.
  placebo_corrected <- rep(FALSE, n_arms)
  if ("liverfat_rel_change_pct_ovr" %in% names(df)) {
    tagged <- grepl("placebo_cor", as.character(df$liverfat_rel_change_pct_ovr))
    tagged[is.na(tagged)] <- FALSE
    placebo_corrected <- placebo_corrected | tagged
  }
  pc_ids <- read_placebo_corrected_ids()
  placebo_corrected <- placebo_corrected | (df$arm_id %in% pc_ids)
  if (has("placebo_corrected") && any(placebo_corrected)) {
    if (verbose)
      cat(sprintf("  rule placebo_corrected: withdrawing %d placebo-corrected liver-fat value(s)\n",
                  sum(placebo_corrected & is.finite(y_lf))))
    y_lf[placebo_corrected] <- NA_real_
  }

  ## Where a paper gave no dispersion, fall back to a conservative SE from the arm size.
  nn <- num(df$n_analysed_liverfat)
  nr <- num(df$n_randomised)
  nn[is.na(nn)] <- nr[is.na(nn)]
  nn[is.na(nn)] <- 30.0
  se_lf  <- ifelse(is.finite(se_lf)  & se_lf  > 0, se_lf,  25.0 / sqrt(nn))
  se_wt  <- ifelse(is.finite(se_wt)  & se_wt  > 0, se_wt,  6.0  / sqrt(nn))
  se_abs <- ifelse(is.finite(se_abs) & se_abs > 0, se_abs, 0.25 * bl / sqrt(nn) + 0.3)
  se_end <- ifelse(is.finite(se_end) & se_end > 0, se_end, 0.30 * bl / sqrt(nn) + 0.3)

  ## --- declared-override sensitivity analyses --------------------------------------------
  ovr <- function(name) {
    col <- paste0(name, "_ovr")
    v <- if (col %in% names(df)) as.character(df[[col]]) else rep("", n_arms)
    v[is.na(v)] <- ""
    v
  }
  if (no_converted_medians) {
    dropped <- 0L
    for (nm in c("liverfat_rel_change_pct", "liverfat_abs_change_pct",
                 "liverfat_endpoint_value", "weight_change_pct")) {
      hit <- ovr(nm) == "conv"
      v <- switch(nm, liverfat_rel_change_pct = y_lf, liverfat_abs_change_pct = y_abs,
                  liverfat_endpoint_value = y_end, weight_change_pct = y_wt)
      dropped <- dropped + sum(hit & is.finite(v))
      v[hit] <- NA_real_
      assign(switch(nm, liverfat_rel_change_pct = "y_lf", liverfat_abs_change_pct = "y_abs",
                    liverfat_endpoint_value = "y_end", weight_change_pct = "y_wt"), v)
    }
    if (verbose) cat(sprintf("  --no-converted-medians: %d converted value(s) withdrawn\n",
                             dropped))
  }
  if (frossing_literal) {
    ## The dispersion_is_se_not_sd override moved the printed number into the SE field.
    ## Taking the footnote at face value means reading it as an SD instead, so the SE is
    ## that number divided by sqrt(n).
    changed <- 0L
    for (nm in c("liverfat_rel_change_pct", "liverfat_abs_change_pct",
                 "liverfat_endpoint_value", "weight_change_pct")) {
      hit <- ovr(nm) == "sd2se"
      v <- switch(nm, liverfat_rel_change_pct = se_lf, liverfat_abs_change_pct = se_abs,
                  liverfat_endpoint_value = se_end, weight_change_pct = se_wt)
      hit <- hit & is.finite(v)
      v[hit] <- v[hit] / sqrt(pmax(nn[hit], 1.0))
      changed <- changed + sum(hit)
      assign(switch(nm, liverfat_rel_change_pct = "se_lf", liverfat_abs_change_pct = "se_abs",
                    liverfat_endpoint_value = "se_end", weight_change_pct = "se_wt"), v)
    }
    if (verbose) cat(sprintf("  --frossing-literal: %d dispersion value(s) re-read as SD\n",
                             changed))
  }

  ## Whether a baseline was actually MEASURED, not whether the filled array is finite.
  bl_measured <- !is.na(bl_raw)
  has_bl <- bl_measured & is.finite(bl) & bl > 0
  ## Avoid double counting: the absolute series only where no relative one was reported,
  ## and the endpoint value only where neither change statistic exists.
  mask_lf  <- is.finite(y_lf)
  mask_abs <- is.finite(y_abs) & has_bl & !mask_lf
  mask_end <- is.finite(y_end) & has_bl & !mask_lf & !mask_abs

  ## --- eligibility ------------------------------------------------------------------------
  elig <- if ("include_in_fit" %in% names(df)) as.logical(df$include_in_fit) else
    rep(TRUE, n_arms)
  elig[is.na(elig)] <- FALSE
  ## An arm may contribute an arm-level observation only if the model has a term that can
  ## produce its effect. Zero receptor engagement is allowed only for arms that genuinely
  ## had no drug, whose change the drift explains. A pharmacological arm with no engagement
  ## has no drug term at all, so its effect would be absorbed by the drift and bias every
  ## receptor estimate down. DD01 is the case in point: its receptor potencies are
  ## recorded but it has no published clinical pharmacokinetics.
  drug_chr <- as.character(df$drug); drug_chr[is.na(drug_chr)] <- ""
  no_drug_arm <- drug_chr %in% NO_DRUG | is_placebo
  has_engagement <- rowSums(M) > 0
  unmodellable <- !no_drug_arm & !has_engagement
  if (any(unmodellable) && verbose) {
    cat(sprintf("  arms with no receptor engagement the model can act through (%d), observations withdrawn:\n",
                sum(unmodellable)))
    for (i in which(unmodellable))
      cat(sprintf("    %-34s %s\n", substr(df$trial_id[i], 1, 34), substr(drug_chr[i], 1, 16)))
  }
  elig <- elig & !unmodellable

  is_xover <- grepl("crossover", tolower(as.character(df$design_type)), fixed = TRUE)
  is_xover[is.na(is_xover)] <- FALSE
  if (any(is_xover) && !include_crossover) {
    if (verbose) for (tid in sort(unique(df$trial_id[is_xover])))
      cat(sprintf("  crossover trial held out of the primary fit: %s\n", tid))
    elig <- elig & !is_xover
  }

  if (length(exclude_trials)) {
    unknown <- setdiff(exclude_trials, unique(as.character(df$trial_id)))
    if (length(unknown))
      stop("exclude_trials names trial_id(s) not in the dataset: ",
           paste(unknown, collapse = ", "),
           "\nNothing was fitted. A misspelt id would otherwise yield a 'sensitivity' ",
           "fit identical to the primary one.")
    drop <- as.character(df$trial_id) %in% exclude_trials
    if (verbose) cat(sprintf("  exclude_trials: dropping %d trial(s), %d arm(s)\n",
                             length(unique(exclude_trials)), sum(drop)))
    elig <- elig & !drop
  }

  n_drop <- sum((mask_lf | mask_abs | mask_end) & !elig)
  mask_lf <- mask_lf & elig; mask_abs <- mask_abs & elig; mask_end <- mask_end & elig

  ## --- within-trial contrasts --------------------------------------------------------------
  ## Rule "gcgr_exposure". In the two combination trials every arm shares the same
  ## non-incretin background drug, so the only incretin evidence is the within-trial
  ## contrast. Where both sides have zero receptor engagement the model's own difference
  ## is identically zero, and the term would contribute only to the residual scale while
  ## pulling it toward a 20-point difference it cannot explain. The contrast is therefore
  ## kept only when at least one side has engagement the model can act through, and
  ## exclusions are applied to contrast terms as well as arm terms.
  ct <- build_contrasts(df, y_lf, se_lf, is.finite(y_lf) & is.finite(se_lf),
                        M = M, elig_trial = !(as.character(df$trial_id) %in% exclude_trials),
                        require_engagement = has("gcgr_exposure"), verbose = verbose)
  for (i in ct$used) { mask_lf[i] <- FALSE; mask_abs[i] <- FALSE; mask_end[i] <- FALSE }

  obs <- list(
    y_lf = y_lf, se_lf = se_lf, mask_lf = mask_lf,
    y_abs = y_abs, se_abs = se_abs, mask_abs = mask_abs,
    y_end = y_end, se_end = se_end, mask_end = mask_end,
    y_wt = ifelse(is_placebo, NA_real_, y_wt), se_wt = se_wt,
    mask_wt = is.finite(y_wt) & !is_placebo & elig,
    baseline_lf = bl, drift = drift, arm_drift = arm_drift, drift_src = drift_src,
    contrasts = ct$out, eligible = elig, n_ineligible_dropped = n_drop,
    placebo_corrected = placebo_corrected
  )
  ## Attach the theta-independent cache once, here, so every later caller gets it.
  des$cache <- qsp_cache(des)
  list(des = des, obs = obs, df = df, tmap = tmap, rules = rules)
}


## Per-arm background weight change, as a fraction lost (positive = weight lost).
## NA means "no measurement applies - use the dw_placebo_mu prior", filled in at likelihood
## time because that prior is itself a sampled parameter.
build_arm_drift <- function(df, drift, tmap, is_placebo, wt) {
  n <- nrow(df)
  arm_drift <- rep(NA_real_, n)
  src <- rep("prior", n)
  drug <- tolower(as.character(df$drug)); drug[is.na(drug)] <- ""
  for (tid in unique(df$trial_id)) {
    g <- which(df$trial_id == tid)
    key <- as.character(tmap[[tid]])
    if (!is.null(drift[[key]])) {          # placebo arm measured it for the whole trial
      arm_drift[g] <- drift[[key]]
      src[g] <- "placebo arm (trial)"
      next
    }
    ctrl <- g[drug[g] %in% NO_DRUG & !is.na(wt[g])]
    if (!length(ctrl)) next                # no non-drug arm with a weight measurement
    val <- wmean(wt[ctrl], num(df$n_randomised)[ctrl]) / 100.0 * -1.0
    mode <- unname(ACTIVE_CONTROL[tid])
    for (ix in g) {
      if (ix %in% ctrl) {
        arm_drift[ix] <- val; src[ix] <- "own measured weight (control arm)"
      } else if (!is.na(mode) && mode == "shared") {
        arm_drift[ix] <- val; src[ix] <- "control arm, regimen shared with this arm"
      } else if (!is.na(mode) && mode == "asymmetric") {
        src[ix] <- "prior (control regimen not given to this arm)"
      } else {
        src[ix] <- "prior (active control, sharing unclassified)"
      }
    }
  }
  list(arm_drift = arm_drift, src = src)
}


build_contrasts <- function(df, obs_y, obs_se, mask, M, elig_trial,
                            require_engagement = FALSE, verbose = TRUE) {
  out <- list(); used <- integer(0)
  for (tid in names(COMBO_CONTRAST)) {
    bg <- COMBO_CONTRAST[[tid]]
    g <- which(df$trial_id == tid)
    if (!length(g)) next
    if (!all(elig_trial[g])) {
      if (verbose) cat(sprintf("  contrast dropped, trial excluded: %s\n", tid))
      next
    }
    ref <- g[as.character(df$drug)[g] == bg]
    trt <- g[as.character(df$drug)[g] != bg]
    if (length(ref) != 1L || length(trt) != 1L) {
      if (verbose) cat(sprintf("  ! %s: expected one reference and one treated arm, found %d and %d - left out\n",
                               tid, length(ref), length(trt)))
      next
    }
    if (!(mask[ref] && mask[trt])) {
      if (verbose) cat(sprintf("  ! %s: both arms need the same reported series - left out\n", tid))
      next
    }
    if (require_engagement && sum(M[trt, ]) <= 0 && sum(M[ref, ]) <= 0) {
      if (verbose) cat(sprintf("  contrast dropped, neither side has engagement the model can act through: %s\n",
                               tid))
      next
    }
    se <- sqrt(obs_se[ref]^2 + obs_se[trt]^2)
    out[[length(out) + 1L]] <- list(it = trt, ir = ref,
                                    y = obs_y[trt] - obs_y[ref], se = se)
    used <- c(used, ref, trt)
  }
  list(out = out, used = used)
}


## Arm ids whose liver-fat value is a placebo-corrected between-group difference rather
## than a within-arm change. Read from the extraction JSONs so the list cannot drift from
## the source: the extraction records it in the outcome's own stat_type text.
read_placebo_corrected_ids <- function() {
  dir <- file.path(ROOT, "data", "extracted")
  if (!dir.exists(dir)) return(character(0))
  ids <- character(0)
  for (f in list.files(dir, pattern = "\\.json$", full.names = TRUE)) {
    j <- tryCatch(jsonlite::fromJSON(f, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(j) || is.null(j$arms)) next
    tid <- j$trial_id %||% tools::file_path_sans_ext(basename(f))
    for (a in j$arms) {
      lbl <- a$arm_label %||% a$label %||% ""
      for (o in (a$outcomes %||% list())) {
        v <- o$variable %||% ""
        st <- paste(unlist(o$stat_type %||% ""), collapse = " ")
        flag <- isTRUE(o$is_placebo_corrected)
        if (grepl("^liverfat_rel_change_pct$", v) &&
            (flag || grepl("placebo[- ]corrected", st, ignore.case = TRUE)))
          ids <- c(ids, paste0(tid, "::", lbl))
      }
    }
  }
  unique(ids)
}
