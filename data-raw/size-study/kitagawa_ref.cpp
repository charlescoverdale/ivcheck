// Reference code for checking iv_kitagawa(). Written separately from the
// package: rows are redrawn one by one as in Kitagawa (2015) Algorithms 2.1
// and 3.1, whereas the package draws the cell counts directly.
#include <Rcpp.h>
using namespace Rcpp;

// Largest and smallest value over intervals (g1, g2] of
// (P_lo - P_hi) / max(sd, xi) * scale. cl, ch: cumulative weighted counts
// with a leading 0, length G + 1.
static void range_pair(const double* cl, const double* ch, int G, double nl,
                       double nh, double xi, double& up, double& dn) {
  double scale = std::sqrt(nl * nh / (nl + nh)); up = 0; dn = 0;
  for (int a = 0; a < G; a++) for (int b = a + 1; b <= G; b++) {
    double p = (cl[b] - cl[a]) / nl, q = (ch[b] - ch[a]) / nh;
    double v = (nh * p * (1 - p) + nl * q * (1 - q)) / (nl + nh);
    double t = scale * (p - q) / (v > xi * xi ? std::sqrt(v) : xi);
    if (t > up) up = t; if (-t > dn) dn = -t;
  }
}

// Statistic for a pair of cells in each direction. s[0]: "lo" has the smaller
// first stage; s[1]: "hi" has. rows: draws of row numbers. dlev: treatment
// level 0..L (the stochastic-dominance part is used only when L > 1).
static void pair_stat(const std::vector<int>& lo, const std::vector<int>& hi,
                      const IntegerVector& bin, const IntegerVector& dlev,
                      const NumericVector& w, int G, int L, double xi, double* s) {
  std::vector<double> c[2][2], m[2]; double tot[2] = {0, 0};
  for (int k = 0; k < 2; k++) {
    for (int d = 0; d < 2; d++) c[k][d].assign(G + 1, 0.0);
    m[k].assign(L + 1, 0.0);
    const std::vector<int>& r = k ? hi : lo;
    for (size_t j = 0; j < r.size(); j++) {
      int i = r[j]; tot[k] += w[i]; m[k][dlev[i]] += w[i];
      if (dlev[i] == 0) c[k][0][bin[i]] += w[i];
      if (dlev[i] == L) c[k][1][bin[i]] += w[i];
    }
    for (int d = 0; d < 2; d++) for (int g = 1; g <= G; g++) c[k][d][g] += c[k][d][g - 1];
  }
  double u1, d1, u0, d0;
  range_pair(&c[0][1][0], &c[1][1][0], G, tot[0], tot[1], xi, u1, d1);
  range_pair(&c[0][0][0], &c[1][0][0], G, tot[0], tot[1], xi, u0, d0);
  s[0] = std::max(u1, d0); s[1] = std::max(d1, u0);
  if (L > 1) {
    double scale = std::sqrt(tot[0] * tot[1] / (tot[0] + tot[1])), p = 0, q = 0;
    for (int l = 0; l < L; l++) {
      p += m[0][l] / tot[0]; q += m[1][l] / tot[1];
      double v = (tot[1] * p * (1 - p) + tot[0] * q * (1 - q)) / (tot[0] + tot[1]);
      double t = scale * (q - p) / std::max(std::sqrt(std::max(v, 0.0)), xi);
      s[0] = std::max(s[0], t); s[1] = std::max(s[1], -t);
    }
  }
}

// Pooled bootstrap. cell: 1..K in order of the estimated first stage. bin:
// 1..G. Each pair of cells is redrawn from its own pool, independently of the
// other pairs. Two columns per pair (one per direction); row 1 is observed.
// [[Rcpp::export]]
NumericMatrix kit_pooled(IntegerVector bin, IntegerVector dlev, IntegerVector cell,
                         NumericVector w, int G, int L, int K, double xi, int B,
                         bool adjacent = false) {
  std::vector<std::vector<int> > idx(K);
  for (int i = 0; i < bin.size(); i++) idx[cell[i] - 1].push_back(i);
  int np = adjacent ? K - 1 : K * (K - 1) / 2, c = 0; NumericMatrix out(B + 1, 2 * np);
  for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++) {
    if (adjacent && b != a + 1) continue;
    double s[2]; pair_stat(idx[a], idx[b], bin, dlev, w, G, L, xi, s); out(0, c) = s[0]; out(0, c + 1) = s[1];
    std::vector<int> pool(idx[a]);
    pool.insert(pool.end(), idx[b].begin(), idx[b].end());
    std::vector<int> lo(idx[a].size()), hi(idx[b].size());
    for (int r = 1; r <= B; r++) {
      for (size_t j = 0; j < lo.size(); j++) lo[j] = pool[(int) R_unif_index(pool.size())];
      for (size_t j = 0; j < hi.size(); j++) hi[j] = pool[(int) R_unif_index(pool.size())];
      pair_stat(lo, hi, bin, dlev, w, G, L, xi, s); out(r, c) = s[0]; out(r, c + 1) = s[1];
    }
    c += 2;
  }
  return out;
}

// Port of the bootstrap in ivcheck 0.1.3 and earlier (Rademacher multipliers
// around each cell's own mean, standard errors fixed at the observed ones).
// Uses R's generator in the same order, so p-values equal the package's.
// Binary treatment, two cells.
// [[Rcpp::export]]
NumericVector kit_old(IntegerVector bin, IntegerVector dlev, IntegerVector cell,
                      NumericVector w, int G, double xi, int B) {
  int n = bin.size(); double tot[2] = {0, 0};
  std::vector<double> F[2][2], S[2];
  for (int k = 0; k < 2; k++) for (int d = 0; d < 2; d++) F[k][d].assign(G + 1, 0.0);
  for (int i = 0; i < n; i++) { tot[cell[i] - 1] += w[i]; F[cell[i] - 1][dlev[i]][bin[i]] += w[i]; }
  for (int k = 0; k < 2; k++) for (int d = 0; d < 2; d++)
    for (int g = 1; g <= G; g++) F[k][d][g] += F[k][d][g - 1];
  NumericVector out(B + 1);
  double u1, d1, u0, d0;
  range_pair(&F[0][1][0], &F[1][1][0], G, tot[0], tot[1], xi, u1, d1);
  range_pair(&F[0][0][0], &F[1][0][0], G, tot[0], tot[1], xi, u0, d0);
  out[0] = std::max(u1, d0);
  double scale = std::sqrt(tot[0] * tot[1] / (tot[0] + tot[1]));
  for (int d = 0; d < 2; d++) {
    S[d].assign((G + 1) * (G + 1), xi);
    for (int a = 0; a < G; a++) for (int b = a + 1; b <= G; b++) {
      double p = (F[0][d][b] - F[0][d][a]) / tot[0], q = (F[1][d][b] - F[1][d][a]) / tot[1];
      double v = (tot[1] * p * (1 - p) + tot[0] * q * (1 - q)) / (tot[0] + tot[1]);
      S[d][a * (G + 1) + b] = std::max(std::sqrt(std::max(v, 0.0)), xi);
    }
  }
  std::vector<double> C[2][2]; std::vector<double> W(n);
  for (int r = 1; r <= B; r++) {
    double sW[2] = {0, 0};
    for (int k = 0; k < 2; k++) for (int d = 0; d < 2; d++) C[k][d].assign(G + 1, 0.0);
    for (int i = 0; i < n; i++) W[i] = R_unif_index(2.0) < 0.5 ? -1 : 1;
    for (int i = 0; i < n; i++) { int k = cell[i] - 1; double x = W[i] * w[i]; sW[k] += x; C[k][dlev[i]][bin[i]] += x; }
    double best = 0;
    for (int d = 0; d < 2; d++) {
      for (int k = 0; k < 2; k++) for (int g = 1; g <= G; g++) C[k][d][g] += C[k][d][g - 1];
      for (int k = 0; k < 2; k++) for (int g = 0; g <= G; g++) C[k][d][g] = (C[k][d][g] - sW[k] * F[k][d][g] / tot[k]) / tot[k];
      double sgn = d ? 1 : -1;
      for (int a = 0; a < G; a++) for (int b = a + 1; b <= G; b++) {
        double t = sgn * ((C[0][d][b] - C[0][d][a]) - (C[1][d][b] - C[1][d][a])) / S[d][a * (G + 1) + b];
        if (t > best) best = t;
      }
    }
    out[r] = scale * best;
  }
  return out;
}
