#include <Rcpp.h>
using namespace Rcpp;

// Negative binomial probability mass function on counts 0..Ymax, with
// dispersion size_r and mean mu, returned as a vector.
static std::vector<double> nb_pmf(double size_r, double mu, int Ymax) {
  std::vector<double> out(Ymax + 1);
  for (int x = 0; x <= Ymax; ++x) {
    out[x] = R::dnbinom_mu(x, size_r, mu, 0);
  }
  return out;
}

// Discrete convolution of two count distributions, truncated at Ymax (exact,
// no FFT error).
static std::vector<double> conv_trunc(const std::vector<double>& u,
                                      const std::vector<double>& v, int Ymax) {
  std::vector<double> out(Ymax + 1, 0.0);
  for (std::size_t j = 0; j < v.size(); ++j) {
    double vj = v[j];
    if (vj == 0.0) {
      continue;
    }
    for (std::size_t i = 0; i < u.size(); ++i) {
      int idx = (int)(i + j);
      if (idx > Ymax) {
        break;
      }
      out[idx] += vj * u[i];
    }
  }
  return out;
}

// Exact operating characteristics for one futility boundary fvec at event rate
// rate. Propagates the distribution of the cumulative count across looks,
// peeling off the futility stopping mass at each look. With direction 0 fewer
// events is better, so futility is the upper tail and the null is rejected at
// the final look when the count is below the boundary. With direction 1 more
// events is better and the tails are reversed. Results are written to reject,
// expected_n and pet by reference.
static void exact_oc_count(const IntegerVector& fvec, const NumericVector& n,
                           const IntegerVector& cum_n, int total_n,
                           double size, double offset, double rate,
                           int direction, int Ymax,
                           double& reject, double& expected_n, double& pet) {
  int num_looks = n.size();
  std::vector<double> cont = nb_pmf(n[0] * size, n[0] * rate * offset, Ymax);
  reject = 0.0;
  expected_n = 0.0;
  pet = 0.0;
  for (int k = 0; k < num_looks; ++k) {
    int len = (int)cont.size();
    if (k < num_looks - 1) {
      int fk = fvec[k];
      double m_fut = 0.0;
      for (int x = 0; x < len; ++x) {
        bool fut = (direction == 0) ? (x >= fk) : (x <= fk);
        if (fut) {
          m_fut += cont[x];
          cont[x] = 0.0;
        }
      }
      pet += m_fut;
      expected_n += m_fut * (double)cum_n[k];
      std::vector<double> inc =
        nb_pmf(n[k + 1] * size, n[k + 1] * rate * offset, Ymax);
      cont = conv_trunc(cont, inc, Ymax);
    } else {
      int fk = fvec[k];
      double tail = 0.0;
      double total_mass = 0.0;
      for (int x = 0; x < len; ++x) {
        total_mass += cont[x];
        bool go = (direction == 0) ? (x < fk) : (x > fk);
        if (go) {
          tail += cont[x];
        }
      }
      reject += tail;
      expected_n += total_mass * (double)total_n;
    }
  }
}

//' Exact operating characteristics for BOP2 single count endpoint
//'
//' Evaluates each distinct futility boundary once and returns the operating
//' characteristics under the null and alternative event rates. This is the
//' compiled engine called by \code{bop2count_single()}; it is not intended to
//' be called directly.
//'
//' @param f_mat Integer matrix of futility boundaries, one row per distinct
//'   design and one column per look.
//' @param n Numeric vector of additional patients enrolled at each look.
//' @param size Negative binomial dispersion, held fixed.
//' @param offset Exposure per patient.
//' @param r0 Event rate under the null.
//' @param r1 Event rate under the alternative.
//' @param direction Integer, 0 when fewer events is better and 1 when more
//'   events is better.
//' @param Ymax Upper bound of the count support used for truncation.
//' @return A numeric matrix with one row per design and columns \code{typeI},
//'   \code{power}, \code{EN_H0}, \code{EN_H1}, \code{PET_H0}, \code{PET_H1}.
//' @keywords internal
// [[Rcpp::export]]
NumericMatrix bop2count_single_oc(IntegerMatrix f_mat, NumericVector n,
                                  double size, double offset,
                                  double r0, double r1,
                                  int direction, int Ymax) {
  int num_designs = f_mat.nrow();
  int num_looks = n.size();
  IntegerVector cum_n(num_looks);
  int acc = 0;
  for (int k = 0; k < num_looks; ++k) {
    acc += (int)n[k];
    cum_n[k] = acc;
  }
  int total_n = acc;

  NumericMatrix out(num_designs, 6);
  for (int d = 0; d < num_designs; ++d) {
    IntegerVector fvec = f_mat(d, _);
    double reject0, en0, pet0;
    double reject1, en1, pet1;
    exact_oc_count(fvec, n, cum_n, total_n, size, offset, r0, direction, Ymax,
                   reject0, en0, pet0);
    exact_oc_count(fvec, n, cum_n, total_n, size, offset, r1, direction, Ymax,
                   reject1, en1, pet1);
    out(d, 0) = reject0;
    out(d, 1) = reject1;
    out(d, 2) = en0;
    out(d, 3) = en1;
    out(d, 4) = pet0;
    out(d, 5) = pet1;
  }
  colnames(out) = CharacterVector::create("typeI", "power", "EN_H0", "EN_H1",
                                          "PET_H0", "PET_H1");
  return out;
}
