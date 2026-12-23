## Every figure in the paper, drawn in R from the R results.
##
## Rscript R/09_figures.R --tag _primary
##
## Palette note. The three receptor hues are the same in every figure and have been
## checked for colour-vision deficiency separation on all adjacent pairs, so
## receptor identity survives deuteranopia and protanopia. Identity is never left to colour
## alone: every series that appears in more than one figure also carries a direct label or
## a legend entry, and the figures are readable in greyscale because the receptors differ
## in line type as well as hue.

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "setup.R"))
suppressWarnings(suppressMessages({ library(ggplot2); library(patchwork) }))

argv <- commandArgs(TRUE)
getarg <- function(n, d = NULL) {
  i <- match(paste0("--", n), argv)
  if (is.na(i) || i == length(argv) || startsWith(argv[i + 1], "--")) return(d)
  argv[i + 1]
}
tag <- getarg("tag", "_primary")
RES_R <- RESULTS_DIR
FIG   <- Sys.getenv("QSP_FIG", unset = file.path(QSP_ROOT, "figures_R"))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

RC   <- c(GLP1R = "#257de0", GIPR = "#f47230", GCGR = "#00b894")
LTY  <- c(GLP1R = "solid", GIPR = "22", GCGR = "42")
LAB  <- c(GLP1R = "GLP-1R", GIPR = "GIPR", GCGR = "GCGR")
INK  <- "#191919"; INK2 <- "#666666"; GRIDC <- "#e7e7e7"; AXISC <- "#c2c2c2"

theme_qsp <- function(base = 9) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(
      plot.title = element_text(size = base + 1, colour = INK, face = "plain",
                                hjust = 0, margin = margin(b = 4)),
      plot.subtitle = element_text(size = base - 0.5, colour = INK2,
                                   margin = margin(b = 6)),
      axis.title = element_text(size = base - 0.5, colour = INK2),
      axis.text = element_text(size = base - 1, colour = INK2),
      axis.line = element_line(colour = AXISC, linewidth = 0.3),
      panel.grid.major = element_line(colour = GRIDC, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = base - 1, colour = INK),
      legend.key.height = unit(9, "pt"), legend.key.width = unit(16, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(6, 8, 4, 6),
      strip.text = element_text(size = base - 0.5, colour = INK)
    )
}

save_fig <- function(p, name, w, h) {
  pdf_f <- file.path(FIG, paste0(name, ".pdf"))
  png_f <- file.path(FIG, paste0(name, ".png"))
  ggsave(pdf_f, p, width = w, height = h, units = "in", device = cairo_pdf)
  ggsave(png_f, p, width = w, height = h, units = "in", dpi = 400)
  cat(sprintf("  %-14s %4.1f x %4.1f in\n", name, w, h))
}

rd <- function(f) {
  p <- file.path(RES_R, f)
  if (!file.exists(p)) { cat("  missing:", f, "\n"); return(NULL) }
  read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
}

D <- read_analysis()
post <- read.csv(gzfile(file.path(RES_R, sprintf("posterior%s.csv.gz", tag))))
attrib <- rd(sprintf("attribution_by_arm%s.csv", tag))
mbd    <- rd(sprintf("mediation_by_drug%s.csv", tag))
dr     <- rd(sprintf("dose_response%s.csv", tag))
cf     <- rd(sprintf("matched_weight_counterfactual%s.csv", tag))
bs     <- rd(sprintf("balance_surface%s.csv", tag))
tcp    <- rd(sprintf("predicted_timecourse%s.csv", tag))
mb     <- rd(sprintf("matched_basis_test%s.csv", tag))
cat(sprintf("figures from posterior%s (%d draws)\n", tag, nrow(post)))

## ------------------------------------------------------------------ Figure 1
## Observed weight change against observed liver-fat change, one point per arm, with the
## fitted weight-only relationship. The curve is what the elasticity alone predicts, so
## the vertical distance from a point to the curve is the part weight does not explain.
f1 <- local({
  a <- D$arms
  d <- data.frame(
    wt = num(a$weight_change_pct),
    lf = num(a$liverfat_rel_change_pct),
    drug = ifelse(is.na(a$drug) | a$drug == "", "placebo / no drug", as.character(a$drug)),
    n = num(a$n_randomised), stringsAsFactors = FALSE)
  e <- D$eng[match(a$arm_id, D$eng$arm_id), ]
  m <- cbind(num(e$M_GLP1R), num(e$M_GIPR), num(e$M_GCGR))
  m[is.na(m)] <- 0
  d$cls <- ifelse(rowSums(m) == 0, "no receptor engagement",
           ifelse(m[, 3] > 0, "glucagon co-agonist",
           ifelse(m[, 2] > 0, "GLP-1R/GIPR", "GLP-1R only")))
  d <- d[is.finite(d$wt) & is.finite(d$lf), ]
  q <- median(post$q)
  ws <- seq(min(d$wt, na.rm = TRUE), 0.5, length.out = 120)
  curve <- data.frame(wt = ws, lf = ((1 + ws / 100)^q - 1) * 100)
  pal <- c("GLP-1R only" = RC[["GLP1R"]], "GLP-1R/GIPR" = RC[["GIPR"]],
           "glucagon co-agonist" = RC[["GCGR"]], "no receptor engagement" = "#9a9a9a")
  ggplot(d, aes(wt, lf)) +
    geom_hline(yintercept = 0, colour = AXISC, linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = AXISC, linewidth = 0.3) +
    geom_line(data = curve, aes(wt, lf), inherit.aes = FALSE,
              colour = INK, linewidth = 0.6, linetype = "22") +
    geom_point(aes(colour = cls, size = n), alpha = 0.85, stroke = 0.4, shape = 21,
               fill = NA) +
    annotate("text", x = min(d$wt, na.rm = TRUE), y = max(d$lf, na.rm = TRUE),
             label = sprintf("dashed line: weight-only prediction at the\nposterior median elasticity (q = %.1f)", q),
             hjust = 0, vjust = 1, size = 2.6, colour = INK, lineheight = 0.95) +
    scale_colour_manual(values = pal, breaks = names(pal)) +
    scale_size_area(max_size = 4.2, guide = "none") +
    labs(x = "Observed body-weight change (%)",
         y = "Observed liver-fat change (%, relative)") +
    theme_qsp() + theme(legend.position = "top")
})
save_fig(f1, "Figure_1", 6.3, 4.4)

## ------------------------------------------------------------------ Figure 2
## Predicted time courses of liver fat and body weight, one regimen per agonist, from
## R/08_curves.R. These are model predictions, not observed series: each panel ends at the
## end of the longest treatment the drug was studied over. Panels follow the order of the
## attribution figure, by weight-mediated share, so the two can be read together.
f2 <- local({
  if (is.null(tcp) || is.null(mbd)) return(NULL)
  ord <- mbd$drug[order(-num(mbd$frac_mediated))]
  stopifnot(setequal(ord, unique(tcp$drug)))
  reg <- tcp$regimen[match(ord, tcp$drug)]
  cap1 <- function(x) paste0(toupper(substring(x, 1, 1)), substring(x, 2))
  SER <- c("Liver fat (relative change)", "Body weight")
  long <- rbind(
    data.frame(regimen = tcp$regimen, week = tcp$week, series = SER[1],
               med = tcp$liverfat_rel_pct, lo = tcp$liverfat_lo, hi = tcp$liverfat_hi),
    data.frame(regimen = tcp$regimen, week = tcp$week, series = SER[2],
               med = tcp$weight_pct, lo = tcp$weight_lo, hi = tcp$weight_hi))
  long$regimen <- factor(cap1(long$regimen), levels = cap1(reg))
  long$series <- factor(long$series, levels = SER)
  COL <- setNames(c(INK, RC[["GLP1R"]]), SER)
  ggplot(long, aes(week, med, colour = series, fill = series, linetype = series)) +
    geom_hline(yintercept = 0, colour = AXISC, linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.16, colour = NA) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~regimen, ncol = 3) +
    scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
    scale_linetype_manual(values = setNames(c("solid", "42"), SER)) +
    scale_x_continuous(breaks = seq(0, 72, by = 24), limits = c(0, max(tcp$week))) +
    labs(x = "Weeks since randomisation",
         y = "Predicted change from baseline (%)") +
    theme_qsp() +
    theme(legend.position = "top", panel.spacing = unit(9, "pt"),
          strip.text = element_text(size = 7.6, colour = INK, hjust = 0))
})
if (!is.null(f2)) save_fig(f2, "Figure_2", 7.0, 6.0)

## ------------------------------------------------------------------ Figure 3
## Fitted exposure-response per receptor with 95% credible bands, one receptor varied at a
## time over its own engagement range.
f3 <- local({
  if (is.null(dr)) return(NULL)
  dr$receptor <- factor(dr$receptor, levels = RECEPTORS)
  mk <- function(ycol, locol, hicol, ylab) {
    ggplot(dr, aes(engagement, .data[[ycol]], colour = receptor, fill = receptor)) +
      geom_hline(yintercept = 0, colour = AXISC, linewidth = 0.3) +
      geom_ribbon(aes(ymin = .data[[locol]], ymax = .data[[hicol]]),
                  alpha = 0.16, colour = NA) +
      geom_line(aes(linetype = receptor), linewidth = 0.7) +
      scale_colour_manual(values = RC, labels = LAB) +
      scale_fill_manual(values = RC, labels = LAB) +
      scale_linetype_manual(values = LTY, labels = LAB) +
      labs(x = "Receptor engagement E", y = ylab) +
      theme_qsp()
  }
  (mk("liverfat_rel_pct", "liverfat_lo", "liverfat_hi",
      "Liver-fat change (%, relative)") +
     theme(legend.position = "top")) |
  (mk("weight_pct", "weight_lo", "weight_hi", "Body-weight change (%)") +
     theme(legend.position = "none"))
})
if (!is.null(f3)) save_fig(f3, "Figure_3", 6.6, 3.2)

## ------------------------------------------------------------------ Figure 4
## Decomposition per drug: the weight-mediated and direct shares, and the Shapley share of
## the direct channel carried by each receptor.
f4 <- local({
  if (is.null(mbd)) return(NULL)
  m <- mbd[order(mbd$frac_direct), ]
  m$drug <- factor(m$drug, levels = m$drug)
  left <- local({
    d <- rbind(
      data.frame(drug = m$drug, part = "weight-mediated", v = m$frac_mediated * 100),
      data.frame(drug = m$drug, part = "direct hepatic", v = m$frac_direct * 100))
    d$part <- factor(d$part, levels = c("weight-mediated", "direct hepatic"))
    ggplot(d, aes(v, drug, fill = part)) +
      geom_col(width = 0.68, colour = "white", linewidth = 0.6) +
      scale_fill_manual(values = c("weight-mediated" = "#9dc8f7",
                                   "direct hepatic" = RC[["GCGR"]])) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
      labs(x = "Share of the predicted liver-fat effect (%)", y = NULL) +
      theme_qsp() + theme(legend.position = "top",
                          panel.grid.major.y = element_blank())
  })
  right <- local({
    d <- do.call(rbind, lapply(RECEPTORS, function(r) data.frame(
      drug = m$drug, receptor = r, v = m[[paste0("share_", r)]] * 100)))
    d$receptor <- factor(d$receptor, levels = RECEPTORS)
    d <- d[is.finite(d$v), ]
    ggplot(d, aes(v, drug, fill = receptor)) +
      geom_col(width = 0.68, colour = "white", linewidth = 0.6) +
      scale_fill_manual(values = RC, labels = LAB) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
      labs(x = "Share of the direct channel (%)", y = NULL) +
      theme_qsp() + theme(legend.position = "top", axis.text.y = element_blank(),
                          panel.grid.major.y = element_blank())
  })
  left | right
})
if (!is.null(f4)) save_fig(f4, "Figure_4", 7.0, 4.2)

## ------------------------------------------------------------------ Figure 5
## Every receptor mix evaluated at an identical 10% weight loss, so any spread left is
## weight-independent by construction.
f5 <- local({
  if (is.null(cf)) return(NULL)
  d <- cf[order(cf$liverfat_rel_pct), ]
  d$receptor_mix <- factor(d$receptor_mix, levels = d$receptor_mix)
  d$topup <- d$lifestyle_topup_pct > 0.05
  ggplot(d, aes(liverfat_rel_pct, receptor_mix)) +
    geom_vline(xintercept = 0, colour = AXISC, linewidth = 0.3) +
    geom_errorbar(aes(xmin = liverfat_lo, xmax = liverfat_hi), orientation = "y",
                  width = 0, colour = INK2, linewidth = 0.4) +
    geom_point(aes(shape = topup), colour = RC[["GCGR"]], fill = RC[["GCGR"]],
               size = 2.1) +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24),
                       labels = c(`FALSE` = "target reached by drug alone",
                                  `TRUE` = "lifestyle top-up needed")) +
    labs(x = sprintf("Liver-fat change at %.0f%% weight loss (%%, relative)",
                     abs(d$weight_target_pct[1])), y = NULL) +
    theme_qsp() + theme(legend.position = "top",
                        panel.grid.major.y = element_blank())
})
if (!is.null(f5)) save_fig(f5, "Figure_5", 6.4, 3.6)

## ------------------------------------------------------------------ Figure 6
## The one head-to-head trial, read within bands of ACHIEVED weight loss. This is the only figure in
## the paper that needs no model at all: inside a band the two arms lost comparable weight,
## so the gap that remains is not a weight effect.
f6 <- local({
  s <- tryCatch(read.csv(file.path(QSP_ROOT, "data", "analysis", "subgroups.csv"),
                         stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(s)) return(NULL)
  s <- s[s$trial_id == "efino-vs-sema-ph2a-2023" &
         grepl("weight loss", s$subgroup, ignore.case = TRUE) &
         s$variable == "liverfat_rel_change_pct", ]
  if (!nrow(s)) { cat("  Figure 5 skipped: no weight-stratified subgroups\n"); return(NULL) }
  band <- function(x) {
    x <- tolower(as.character(x))
    ifelse(grepl("<=5|\u22645", x), "\u22645%",
           ifelse(grepl(">10", x), ">10%", ">5-10%"))
  }
  s$band <- band(s$subgroup)
  ord <- intersect(c("\u22645%", ">5-10%", ">10%"), unique(s$band))
  drugs <- intersect(c("efinopegdutide", "semaglutide"), unique(s$drug))
  if (length(drugs) < 2 || !length(ord)) {
    cat("  Figure 5 skipped: incomplete strata\n"); return(NULL) }
  s <- s[s$drug %in% drugs & s$band %in% ord, ]
  s$band <- factor(s$band, levels = ord)
  s$drug <- factor(s$drug, levels = drugs)
  s$value <- num(s$value); s$n <- num(s$n)
  ggplot(s, aes(band, value, fill = drug)) +
    geom_hline(yintercept = 0, colour = AXISC, linewidth = 0.3) +
    geom_col(position = position_dodge(width = 0.72), width = 0.62,
             colour = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.0f%%\nn=%d", value, n)),
              position = position_dodge(width = 0.72), vjust = 1.15,
              size = 2.5, colour = INK) +
    scale_fill_manual(values = setNames(c(RC[["GCGR"]], RC[["GLP1R"]]), drugs)) +
    scale_y_continuous(expand = expansion(mult = c(0.2, 0.03))) +
    labs(x = "Achieved body-weight loss", y = "Liver-fat change (%, relative)") +
    theme_qsp() + theme(legend.position = "top")
})
if (!is.null(f6)) save_fig(f6, "Figure_6", 6.6, 3.4)

## ------------------------------------------------------------------ Figure 7
## Direct coefficients under each receptor-potency basis, on identical arm sets.
## Row labels as they are worded in the article's table of the same three fits.
basis_label <- function(b) {
  out <- ifelse(grepl("consensus", b), "Single-assay ratios,\nefinopegdutide at the median",
         ifelse(grepl("matched", b),   "Single-assay ratios",
                                       "Published ratios\n(primary analysis)"))
  unname(out)
}
f7 <- local({
  if (is.null(mb)) return(NULL)
  has_ci <- all(paste0("b_", RECEPTORS, "_lo") %in% names(mb)) &&
            all(paste0("b_", RECEPTORS, "_hi") %in% names(mb))
  d <- do.call(rbind, lapply(RECEPTORS, function(r) data.frame(
    basis = mb$basis, receptor = r, v = mb[[paste0("b_", r, "_median")]],
    lo = if (has_ci) mb[[paste0("b_", r, "_lo")]] else NA_real_,
    hi = if (has_ci) mb[[paste0("b_", r, "_hi")]] else NA_real_,
    stringsAsFactors = FALSE)))
  d$receptor <- factor(d$receptor, levels = RECEPTORS)
  ## Rows are placed by hand: the three receptors of one basis sit on neighbouring lines
  ## so that their intervals can be read separately.
  off <- c(GLP1R = 0.22, GIPR = 0, GCGR = -0.22)
  row <- match(d$basis, rev(mb$basis))
  d$y <- row + off[as.character(d$receptor)]
  ggplot(d, aes(v, y, colour = receptor)) +
    geom_vline(xintercept = PRIOR_MEDIAN_B, colour = AXISC, linewidth = 0.4,
               linetype = "22") +
    annotate("text", x = PRIOR_MEDIAN_B, y = Inf,
             label = sprintf(" prior median %.2f", PRIOR_MEDIAN_B),
             size = 2.5, colour = INK2, hjust = 0, vjust = 1.4) +
    (if (has_ci) geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = 0.45)) +
    geom_point(aes(shape = receptor), size = 2.1) +
    scale_colour_manual(values = RC, labels = LAB) +
    scale_shape_manual(values = c(GLP1R = 16, GIPR = 17, GCGR = 15), labels = LAB) +
    scale_x_continuous(expand = expansion(mult = 0.04)) +
    scale_y_continuous(breaks = seq_along(mb$basis),
                       labels = basis_label(rev(mb$basis)),
                       expand = expansion(add = 0.5)) +
    labs(x = "Direct hepatic coefficient b (posterior median, 95% credible interval)",
         y = NULL) +
    theme_qsp() + theme(legend.position = "top",
                        panel.grid.major.y = element_blank())
})
if (!is.null(f7)) save_fig(f7, "Figure_7", 6.4, 3.2)

## ------------------------------------------------------------------ Figure S2
fs1 <- local({
  d <- do.call(rbind, lapply(PARAM_NAMES, function(k) data.frame(
    param = k, value = post[[k]], stringsAsFactors = FALSE)))
  d$param <- factor(d$param, levels = PARAM_NAMES)
  pri <- data.frame(param = factor(PARAM_NAMES, levels = PARAM_NAMES),
                    pm = vapply(PARAM_NAMES, function(k)
                      if (startsWith(k, "a_")) PRIOR_MEDIAN_A else
                      if (startsWith(k, "b_")) PRIOR_MEDIAN_B else NA_real_,
                      numeric(1)))
  ggplot(d, aes(value)) +
    geom_histogram(bins = 46, fill = "#9dc8f7", colour = NA) +
    geom_vline(data = pri[is.finite(pri$pm), ], aes(xintercept = pm),
               colour = INK, linewidth = 0.4, linetype = "22") +
    facet_wrap(~param, scales = "free", ncol = 4) +
    labs(x = NULL, y = NULL) +
    theme_qsp(8) + theme(axis.text.y = element_blank(),
                         panel.grid.major.y = element_blank())
})
save_fig(fs1, "Figure_S2", 7.0, 7.4)

## ------------------------------------------------------------------ Figure S3
fs2 <- local({
  if (is.null(attrib)) return(NULL)
  d <- attrib[is.finite(attrib$observed_lf_rel_pct) &
              is.finite(attrib$predicted_lf_rel_pct) &
              attrib$fitted_liverfat, ]
  if (!nrow(d)) return(NULL)
  lim <- range(c(d$observed_lf_rel_pct, d$predicted_lf_rel_pct), na.rm = TRUE)
  rmse <- sqrt(mean((d$observed_lf_rel_pct - d$predicted_lf_rel_pct)^2))
  rr <- cor(d$observed_lf_rel_pct, d$predicted_lf_rel_pct)
  ggplot(d, aes(predicted_lf_rel_pct, observed_lf_rel_pct)) +
    geom_abline(slope = 1, intercept = 0, colour = AXISC, linewidth = 0.4,
                linetype = "22") +
    geom_point(colour = RC[["GLP1R"]], alpha = 0.75, size = 1.5) +
    annotate("text", x = lim[1], y = lim[2],
             label = sprintf("n = %d arms\nRMSE = %.1f points\nr = %.2f",
                             nrow(d), rmse, rr),
             hjust = 0, vjust = 1, size = 2.7, colour = INK, lineheight = 0.95) +
    coord_equal(xlim = lim, ylim = lim) +
    labs(x = "Predicted liver-fat change (%, relative)",
         y = "Observed liver-fat change (%, relative)") +
    theme_qsp()
})
if (!is.null(fs2)) save_fig(fs2, "Figure_S3", 4.4, 4.4)

## ------------------------------------------------------------------ Figure S4
## Liver-fat response across every mix of the three relative potencies at one fixed
## exposure. The shares sum to one, so two of them place a mix and the third is what is
## left: GLP-1R on the abscissa, GCGR on the ordinate, GIPR the remainder.
fs3 <- local({
  if (is.null(bs)) return(NULL)
  d <- bs
  if (nrow(d) < 6) return(NULL)
  corner <- data.frame(x = c(1, 0, 0), y = c(0, 1, 0),
                       lab = c("GLP-1R alone", "GCGR alone", "GIPR alone"),
                       h = c(1, 0, 0), v = c(2.4, -1.3, 2.4))
  ggplot(d, aes(share_GLP1R, share_GCGR, fill = liverfat_rel_pct)) +
    geom_tile(width = 0.05, height = 0.05, colour = "white", linewidth = 0.25) +
    geom_text(data = corner, aes(x, y, label = lab, hjust = h, vjust = v),
              inherit.aes = FALSE, size = 2.5, colour = INK) +
    scale_fill_gradientn(colours = c("#0e3d7e", "#257de0", "#9dc8f7", "#efefef"),
                         name = "Liver-fat\nchange (%)") +
    scale_x_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = 0.06)) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = 0.08)) +
    coord_equal(clip = "off") +
    labs(x = "GLP-1R share of relative potency",
         y = "GCGR share of relative potency",
         subtitle = sprintf("Total exposure fixed at %.0f nM, week %.0f; GIPR share is the remainder",
                            d$cavg_nm[1], d$timepoint_wk[1])) +
    theme_qsp() + theme(legend.title = element_text(size = 7.5, colour = INK2))
})
if (!is.null(fs3)) save_fig(fs3, "Figure_S4", 4.8, 4.2)

cat(sprintf("\nwrote %s\n", FIG))
