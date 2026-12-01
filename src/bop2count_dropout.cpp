// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

using namespace arma;

//' Exact operating characteristics for the BOP2 count design with dropout
//'
//' Propagates the joint distribution of the cumulative count and the cumulative
//' realized exposure across looks for every candidate futility cutoff, using
//' two-dimensional fast Fourier transforms. This is the compiled engine called
//' by \code{bop2count_dropout()}; it is not intended to be called directly.
//'
//' @param inc_list A list of numeric matrices, one per look, giving the joint
//'   distribution of the count and exposure increment contributed by the
//'   patients enrolled at that look.
//' @param sY Integer vector of the retained count support size at each look.
//' @param sU Integer vector of the retained exposure support size at each look.
//' @param g0 Integer vector of the padded transform size along the count axis at
//'   each look, defined for the second look onward.
//' @param g1 Integer vector of the padded transform size along the exposure axis
//'   at each look, defined for the second look onward.
//' @param post Numeric matrix of the monitored posterior statistic on the
//'   count by exposure grid, oriented by direction.
//' @param thr_mat Numeric matrix of futility cutoffs, one row per design and one
//'   column per look.
//' @param cum_n Numeric vector of the cumulative sample size at each look.
//' @param total_n The maximum sample size.
//' @return A numeric matrix with one row per design and columns for the
//'   rejection probability, the expected sample size, and the probability of
//'   early termination.
//' @keywords internal
// [[Rcpp::export]]
arma::mat bop2count_dropout_oc(const Rcpp::List& inc_list,
                               const arma::ivec& sY,
                               const arma::ivec& sU,
                               const arma::ivec& g0,
                               const arma::ivec& g1,
                               const arma::mat& post,
                               const arma::mat& thr_mat,
                               const arma::vec& cum_n,
                               double total_n) {
  int num_looks = inc_list.size();
  int nd = thr_mat.n_rows;

  // Space domain increments and their padded frequency domain transforms. The
  // transforms are the same across designs, so they are built once per scenario.
  std::vector<mat> inc(num_looks);
  std::vector<cx_mat> incf(num_looks);
  for (int k = 0; k < num_looks; ++k) {
    inc[k] = Rcpp::as<mat>(inc_list[k]);
  }
  for (int k = 1; k < num_looks; ++k) {
    mat PB(g0[k], g1[k], fill::zeros);
    PB.submat(0, 0, inc[k].n_rows - 1, inc[k].n_cols - 1) = inc[k];
    incf[k] = fft2(PB);
  }

  int sY0 = sY[0];
  int sU0 = sU[0];

  mat out(nd, 3, fill::zeros);

  for (int i = 0; i < nd; ++i) {
    mat surv = inc[0];
    vec pstop(num_looks, fill::zeros);
    double rej = 0.0;

    double thr0 = thr_mat(i, 0);
    if (num_looks == 1) {
      double s = 0.0;
      for (int c = 0; c < sU0; ++c)
        for (int r = 0; r < sY0; ++r)
          if (!(post(r, c) < thr0)) s += surv(r, c);
      rej = s;
    } else {
      double sp = 0.0;
      for (int c = 0; c < sU0; ++c)
        for (int r = 0; r < sY0; ++r)
          if (post(r, c) < thr0) { sp += surv(r, c); surv(r, c) = 0.0; }
      pstop[0] = sp;

      for (int k = 1; k < num_looks; ++k) {
        int g0k = g0[k];
        int g1k = g1[k];
        mat PA(g0k, g1k, fill::zeros);
        PA.submat(0, 0, surv.n_rows - 1, surv.n_cols - 1) = surv;
        mat R = real(ifft2(fft2(PA) % incf[k]));
        int sy = sY[k];
        int su = sU[k];
        surv = R.submat(0, 0, sy - 1, su - 1);
        surv.transform([](double v) { return v < 0.0 ? 0.0 : v; });
        double thrk = thr_mat(i, k);
        if (k < num_looks - 1) {
          double s = 0.0;
          for (int c = 0; c < su; ++c)
            for (int r = 0; r < sy; ++r)
              if (post(r, c) < thrk) { s += surv(r, c); surv(r, c) = 0.0; }
          pstop[k] = s;
        } else {
          double s = 0.0;
          for (int c = 0; c < su; ++c)
            for (int r = 0; r < sy; ++r)
              if (!(post(r, c) < thrk)) s += surv(r, c);
          rej = s;
        }
      }
    }

    double pet, en;
    if (num_looks >= 2) {
      double sp = 0.0;
      double sen = 0.0;
      for (int k = 0; k < num_looks - 1; ++k) {
        sp += pstop[k];
        sen += cum_n[k] * pstop[k];
      }
      pet = sp;
      en = sen + total_n * (1.0 - pet);
    } else {
      pet = 0.0;
      en = total_n;
    }

    out(i, 0) = rej;
    out(i, 1) = en;
    out(i, 2) = pet;
  }

  return out;
}
