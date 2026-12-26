// Reference code for checking iv_mw(x = ). Written separately from the package.
// [[Rcpp::depends(RcppArmadillo)]]
#define ARMA_NO_DEBUG
#include <RcppArmadillo.h>
using namespace Rcpp;
using arma::mat; using arma::vec; using arma::uword;

// Cell regression of interval events on a basis, evaluated at the grid of x.
// S0(b, x): fitted share of bin b at x. Variances by the sandwich formula,
// written out observation by observation for one interval at a time would be
// slow, so sums over bins are accumulated first.
struct Cell {
  bool ok; mat A; mat a;                 // a: XG x P, a(x) = A b(x)
  vec h;                                 // b(x)' A b(x)
  arma::cube F, V2, beta; std::vector<arma::cube> X; std::vector<mat> O;
};
static Cell fit_cell(const mat& B, const mat& Bg, const IntegerVector& bin,
                     const IntegerVector& d, const std::vector<int>& id, int nb) {
  Cell c; int P = B.n_cols, XG = Bg.n_rows; mat BtB(P, P, arma::fill::zeros);
  for (int i : id) BtB += B.row(i).t() * B.row(i);
  c.ok = (int) id.size() > P && arma::rcond(BtB) > 1e-12; if (!c.ok) return c;
  c.A = arma::inv(BtB); c.a = Bg * c.A; c.h = arma::sum(c.a % Bg, 1);
  c.F.zeros(nb + 1, XG, 2); c.V2.zeros(nb + 1, XG, 2); c.beta.zeros(nb + 1, P, 2);
  c.X.assign(2, arma::cube(nb + 1, XG, P, arma::fill::zeros)); c.O.assign(XG, mat(P, P, arma::fill::zeros));
  for (int i : id) {
    vec w = c.a * B.row(i).t(); int b = bin[i], v = d[i];
    c.beta.slice(v).row(b) += B.row(i) * c.A;
    for (int x = 0; x < XG; x++) {
      double w2 = w[x] * w[x]; c.F(b, x, v) += w[x]; c.V2(b, x, v) += w2;
      for (int p = 0; p < P; p++) { c.X[v](b, x, p) += w2 * B(i, p); for (int q = 0; q < P; q++) c.O[x](p, q) += w2 * B(i, p) * B(i, q); }
    }
  }
  for (int v = 0; v < 2; v++) { c.F.slice(v) = arma::cumsum(c.F.slice(v)); c.V2.slice(v) = arma::cumsum(c.V2.slice(v)); c.beta.slice(v) = arma::cumsum(c.beta.slice(v));
    for (int p = 0; p < P; p++) c.X[v].slice(p) = arma::cumsum(c.X[v].slice(p)); }
  return c;
}
static double var_int(const Cell& c, int a, int b, int x, int v) {
  int P = c.A.n_rows; double s = c.V2(b, x, v) - c.V2(a, x, v); double be[12];
  for (int p = 0; p < P; p++) { be[p] = c.beta(b, p, v) - c.beta(a, p, v); s -= 2 * (c.X[v](b, x, p) - c.X[v](a, x, p)) * be[p]; }
  for (int p = 0; p < P; p++) for (int q = 0; q < P; q++) s += be[p] * be[q] * c.O[x](p, q);
  return s;
}
// All studentised differences for one pair. bin: 1..nb. half: lower half-lines only.
static bool all_xi(const mat& B, const mat& Bg, const IntegerVector& bin, const IntegerVector& d,
                   const std::vector<int>& lo, const std::vector<int>& hi, int nb, double floor_, bool rel, bool half, std::vector<double>& out) {
  Cell l = fit_cell(B, Bg, bin, d, lo, nb), h = fit_cell(B, Bg, bin, d, hi, nb); if (!l.ok || !h.ok) return false;
  int XG = Bg.n_rows; out.clear();
  for (int v = 0; v < 2; v++) for (int a = 0; a < (half ? 1 : nb); a++) for (int b = a + 1; b <= nb; b++) for (int x = 0; x < XG; x++) {
    double df = (l.F(b, x, v) - l.F(a, x, v)) - (h.F(b, x, v) - h.F(a, x, v)); if (v == 0) df = -df;
    double s = std::sqrt(std::max(var_int(l, a, b, x, v), 0.0) + std::max(var_int(h, a, b, x, v), 0.0));
    double f = rel ? floor_ * std::sqrt(l.h[x] + h.h[x]) : floor_;
    out.push_back(df / std::max(s, f));
  }
  return true;
}
// Largest studentised differences of one redraw, without storing them all.
static bool sup_xi(const mat& B, const mat& Bg, const IntegerVector& bin, const IntegerVector& d,
                   const std::vector<int>& lo, const std::vector<int>& hi, int nb, double floor_, bool rel, bool half,
                   const std::vector<double>& xo, const NumericVector& kappa, NumericMatrix& out, int r) {
  Cell l = fit_cell(B, Bg, bin, d, lo, nb), h = fit_cell(B, Bg, bin, d, hi, nb); if (!l.ok || !h.ok) return false;
  int XG = Bg.n_rows, nk = kappa.size(); size_t j = 0; std::vector<double> f(XG), best(nk + 1, 0.0); double low = 0;
  for (int x = 0; x < XG; x++) f[x] = rel ? floor_ * std::sqrt(l.h[x] + h.h[x]) : floor_;
  for (int v = 0; v < 2; v++) for (int a = 0; a < (half ? 1 : nb); a++) for (int b = a + 1; b <= nb; b++) for (int x = 0; x < XG; x++, j++) {
    double df = (l.F(b, x, v) - l.F(a, x, v)) - (h.F(b, x, v) - h.F(a, x, v)); if (v == 0) df = -df;
    if (df <= low * f[x]) continue;
    double s = std::sqrt(std::max(var_int(l, a, b, x, v), 0.0) + std::max(var_int(h, a, b, x, v), 0.0)), t = df / std::max(s, f[x]);
    if (t <= low) continue;
    if (t > best[0]) best[0] = t;
    for (int k = 0; k < nk; k++) if (xo[j] >= -kappa[k] && t > best[k + 1]) best[k + 1] = t;
    low = *std::min_element(best.begin(), best.end());
  }
  for (int k = 0; k <= nk; k++) out(r, k) = best[k];
  return true;
}
// Redraw the instrument from the propensity e, holding (y, d, x) fixed.
// First column: no selection; then one column per kappa (selection of moments
// with observed value >= -kappa). First row: observed statistic.
// [[Rcpp::export]]
NumericMatrix mw_redraw(NumericMatrix B_, NumericMatrix Bg_, IntegerVector bin, IntegerVector d, IntegerVector z,
                        NumericVector e, int nb, double floor_, bool rel, NumericVector kappa, int R, bool half = false) {
  mat B = as<mat>(B_), Bg = as<mat>(Bg_); int n = z.size(), nk = kappa.size(); NumericMatrix out(R + 1, nk + 1);
  std::vector<int> lo, hi; for (int i = 0; i < n; i++) (z[i] ? hi : lo).push_back(i);
  std::vector<double> xo; if (!all_xi(B, Bg, bin, d, lo, hi, nb, floor_, rel, half, xo)) stop("rank");
  double t = 0; for (double v : xo) t = std::max(t, v); for (int k = 0; k <= nk; k++) out(0, k) = t;
  for (int r = 1; r <= R; r++) {
    bool ok = false; int tries = 0;
    while (!ok) { if (++tries > 200) stop("redraw"); lo.clear(); hi.clear(); for (int i = 0; i < n; i++) (R::unif_rand() < e[i] ? hi : lo).push_back(i); ok = sup_xi(B, Bg, bin, d, lo, hi, nb, floor_, rel, half, xo, kappa, out, r); }
  }
  return out;
}
// Multiplier bootstrap of residuals within each cell, standard errors
// recomputed in each draw: the second candidate.
// [[Rcpp::export]]
NumericMatrix mw_wild(NumericMatrix B_, NumericMatrix Bg_, IntegerVector bin, IntegerVector d, IntegerVector z,
                      int nb, double floor_, bool rel, NumericVector kappa, int R) {
  mat B = as<mat>(B_), Bg = as<mat>(Bg_); int n = z.size(), nk = kappa.size(), XG = Bg.n_rows; NumericMatrix out(R + 1, nk + 1);
  std::vector<int> id[2]; for (int i = 0; i < n; i++) id[z[i]].push_back(i);
  std::vector<double> xo; if (!all_xi(B, Bg, bin, d, id[0], id[1], nb, floor_, rel, false, xo)) stop("rank");
  double t = 0; for (double v : xo) t = std::max(t, v); for (int k = 0; k <= nk; k++) out(0, k) = t;
  std::vector<mat> Bk(2), H(2), Wt(2), W2(2); std::vector<mat> Res[2]; vec lev[2];
  std::vector<std::pair<int,int> > iv; for (int a = 0; a < nb; a++) for (int b = a + 1; b <= nb; b++) iv.push_back(std::make_pair(a, b));
  for (int k = 0; k < 2; k++) { int m = id[k].size(); Bk[k].set_size(m, B.n_cols); for (int j = 0; j < m; j++) Bk[k].row(j) = B.row(id[k][j]); mat A = arma::inv(Bk[k].t() * Bk[k]); H[k] = A * Bk[k].t(); Wt[k] = Bg * H[k]; W2[k] = arma::square(Wt[k]); lev[k] = arma::sum((Bg * A) % Bg, 1);
    for (int v = 0; v < 2; v++) { mat E(m, iv.size()); for (size_t q = 0; q < iv.size(); q++) for (int j = 0; j < m; j++) { int b = bin[id[k][j]]; E(j, q) = d[id[k][j]] == v && b > iv[q].first && b <= iv[q].second; } Res[k].push_back(E - Bk[k] * (H[k] * E)); } }
  for (int r = 1; r <= R; r++) {
    vec g[2]; for (int k = 0; k < 2; k++) { g[k].set_size(id[k].size()); for (uword j = 0; j < g[k].n_elem; j++) g[k][j] = R::unif_rand() < 0.5 ? -1 : 1; }
    size_t j0 = 0;
    for (int v = 0; v < 2; v++) { mat F[2], S[2]; for (int k = 0; k < 2; k++) { mat E = Res[k][v]; E.each_col() %= g[k]; mat be = H[k] * E; F[k] = Bg * be; S[k] = W2[k] * arma::square(E - Bk[k] * be); }
      for (size_t q = 0; q < iv.size(); q++) for (int x = 0; x < XG; x++, j0++) { double df = F[0](x, q) - F[1](x, q); if (v == 0) df = -df; double s = std::sqrt(S[0](x, q) + S[1](x, q)); double f = rel ? floor_ * std::sqrt(lev[0][x] + lev[1][x]) : floor_; double val = df / std::max(s, f);
        if (val > out(r, 0)) out(r, 0) = val; for (int k = 0; k < nk; k++) if (xo[j0] >= -kappa[k] && val > out(r, k + 1)) out(r, k + 1) = val; } }
  }
  return out;
}
// Port of iv_mw(x = ) as in ivcheck 0.1.4 before this fix. Same random
// numbers in the same order, so p-values equal the package's.
// [[Rcpp::export]]
NumericVector mw_old(NumericVector y, IntegerVector d, IntegerVector z, NumericMatrix B_, NumericMatrix Bg_, NumericVector yg, int R, double kappa) {
  mat B = as<mat>(B_), Bg = as<mat>(Bg_); int n = y.size(), G = yg.size(), P = B.n_cols; double rn = std::sqrt((double) n), fl = 0.001;
  std::vector<int> id[2]; for (int i = 0; i < n; i++) id[z[i]].push_back(i);
  mat Bk[2], A[2], Rs[2][2], F[2][2], S[2][2], Wt[2];
  for (int k = 0; k < 2; k++) { int m = id[k].size(); Bk[k].set_size(m, P); for (int j = 0; j < m; j++) Bk[k].row(j) = B.row(id[k][j]); A[k] = arma::inv(Bk[k].t() * Bk[k] + 1e-8 * arma::eye(P, P)); Wt[k] = Bg * A[k] * Bk[k].t(); mat W2 = arma::square(Wt[k]);
    for (int v = 0; v < 2; v++) { mat E(m, G); for (int g = 0; g < G; g++) for (int j = 0; j < m; j++) E(j, g) = d[id[k][j]] == v && y[id[k][j]] <= yg[g]; F[k][v] = Wt[k] * E; Rs[k][v] = E - Bk[k] * (A[k] * (Bk[k].t() * E)); S[k][v] = arma::sqrt(W2 * arma::square(Rs[k][v])); S[k][v].transform([fl](double u) { return std::max(u, fl); }); } }
  mat X[2], SP[2]; double t = 0; for (int v = 0; v < 2; v++) { SP[v] = arma::sqrt(arma::square(S[0][v]) + arma::square(S[1][v])); X[v] = rn * (v ? F[0][v] - F[1][v] : F[1][v] - F[0][v]) / SP[v]; t = std::max(t, X[v].max()); }
  NumericVector out(R + 1); out[0] = t; vec W(n);
  for (int r = 1; r <= R; r++) { for (int i = 0; i < n; i++) W[i] = R_unif_index(2.0) < 0.5 ? -1 : 1; double best = 0;
    for (int v = 0; v < 2; v++) { mat Fs[2]; for (int k = 0; k < 2; k++) { mat E = Rs[k][v]; for (uword j = 0; j < E.n_rows; j++) E.row(j) *= W[id[k][j]]; Fs[k] = Wt[k] * E; } mat x = rn * (v ? Fs[0] - Fs[1] : Fs[1] - Fs[0]) / SP[v]; for (uword j = 0; j < x.n_elem; j++) if (X[v][j] >= -kappa && x[j] > best) best = x[j]; }
    out[r] = best; }
  return out;
}
