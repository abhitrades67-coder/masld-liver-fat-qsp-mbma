// Inner loop of the QSP simulator.
//
// The sampler evaluates this a few hundred thousand times per fit, and in plain R the
// cost is dominated by allocating a dozen arm-by-time matrices per call. Written out
// arm-by-arm in C++ there is no allocation at all inside the loop: each arm carries two
// scalars of state and the time stepping is a scalar recursion.
//
// This is a transcription of R/02_qsp_model.R, not a different model. The two are checked
// against each other at a fixed parameter vector in R/tests/test_engine.R, so the pure-R
// version remains a readable reference that does not need a compiler.
//
// Parameter order is PARAM_NAMES from R/00_common.R; the indices are asserted on the R
// side before this is called.

#include <Rcpp.h>
using namespace Rcpp;

static inline double clamp2(double x, double lo, double hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

// [[Rcpp::export]]
List qsp_sim_cpp(NumericVector theta,
                 NumericMatrix M,
                 NumericVector nonacyl,
                 LogicalVector is_placebo,
                 NumericVector bl_liverfat,
                 NumericVector t2d_frac,
                 LogicalVector is_mrs,
                 NumericVector titration_wk,
                 NumericVector dw_arm,
                 IntegerVector i_lf,
                 IntegerVector i_wt,
                 double dt,
                 int nt) {

  const double q          = theta[0];
  const double a0 = theta[1], a1 = theta[2], a2 = theta[3];
  const double b0 = theta[4], b1 = theta[5], b2 = theta[6];
  const double Dw_max     = theta[7];
  const double Dd_max     = theta[8];
  const double tau_W      = theta[9]  > 1e-3 ? theta[9]  : 1e-3;
  const double tau_L      = theta[10] > 1e-3 ? theta[10] : 1e-3;
  const double phi0 = std::pow(10.0, theta[11]);
  const double phi1 = std::pow(10.0, theta[12]);
  const double phi2 = std::pow(10.0, theta[13]);
  const double logkappa   = theta[14];
  const double lf_drift   = theta[16];
  const double bias_MRS   = theta[17];
  const double cov_bl     = theta[20];
  const double cov_t2d    = theta[21];

  const int n = M.nrow();
  NumericVector lf_out(n), wt_out(n);

  // decay_W depends only on time, so it is built once for all arms
  std::vector<double> decay(nt);
  for (int i = 0; i < nt; ++i) decay[i] = 1.0 - std::exp(-(i * dt) / tau_W);

  const double ex = std::exp(-dt / tau_L);

  for (int aidx = 0; aidx < n; ++aidx) {
    const bool pl = is_placebo[aidx];
    const double kap = std::exp(logkappa * nonacyl[aidx]);
    const double m0 = pl ? 0.0 : M(aidx, 0) * kap;
    const double m1 = pl ? 0.0 : M(aidx, 1) * kap;
    const double m2 = pl ? 0.0 : M(aidx, 2) * kap;

    const double blc = clamp2(bl_liverfat[aidx], 1.0, 60.0);
    const double cov_d = clamp2(1.0 + cov_bl * (std::log(blc) - std::log(15.0)), 0.2, 3.0);
    const double cov_lf = clamp2(1.0 + cov_t2d * (t2d_frac[aidx] - 0.5), 0.3, 2.0);
    const double tit = titration_wk[aidx];
    const double dw = dw_arm[aidx];

    const int ilf = i_lf[aidx], iwt = i_wt[aidx];
    double L = 1.0;
    double L_at = 1.0, W_at = 1.0;
    bool got_lf = false, got_wt = false;
    const int i_last = (ilf > iwt ? ilf : iwt);

    for (int i = 0; i <= i_last && i < nt; ++i) {
      const double t = i * dt;
      const double ramp = (tit > 0.0) ? clamp2(t / (tit > 1e-9 ? tit : 1e-9), 0.0, 1.0) : 1.0;

      const double M0 = ramp * m0, M1 = ramp * m1, M2 = ramp * m2;
      // phi_k = 10^x with x >= 0 by the prior bound, so phi_k >= 1 and the ratio is 0
      // wherever the multiple is 0; no branch needed.
      const double E0 = M0 / (M0 + phi0);
      const double E1 = M1 / (M1 + phi1);
      const double E2 = M2 / (M2 + phi2);

      const double S_w = a0 * E0 + a1 * E1 + a2 * E2;
      const double S_d = b0 * E0 + b1 * E1 + b2 * E2;
      const double D_w = Dw_max * S_w / (1.0 + S_w);
      double D_d = Dd_max * S_d / (1.0 + S_d);
      D_d = clamp2(D_d * cov_d, 0.0, 0.95);

      const double D_w_tot = clamp2(D_w + dw, -0.5, 0.6);
      const double W = clamp2(1.0 - D_w_tot * decay[i], 0.3, 1.6);

      const double L_tgt = std::pow(W, q) * (1.0 - D_d) * cov_lf
                           * (1.0 - lf_drift * decay[i]);

      // L(0) = 1 by definition; the recursion starts at the first step.
      if (i > 0) L = L_tgt + (L - L_tgt) * ex;

      if (i == iwt) { W_at = W; got_wt = true; }
      if (i == ilf) { L_at = L; got_lf = true; }
    }
    if (!got_lf || !got_wt) {   // observation index beyond the grid: clamp to the end
      // should not happen, the grid is built from the observation times
      if (!got_lf) L_at = L;
    }

    double lf = 100.0 * (L_at - 1.0);
    if (is_mrs[aidx]) lf *= bias_MRS;
    lf_out[aidx] = lf;
    wt_out[aidx] = 100.0 * (W_at - 1.0);
  }

  return List::create(_["lf"] = lf_out, _["wt"] = wt_out);
}
