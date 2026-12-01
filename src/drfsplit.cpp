// Many-facet partial credit model with criterion DIF, random rater-by-group
// DRF, and a dyadic rater-writer match effect.
// eta_{nrc} = theta_n - delta_r + f_n * (D_c + u_r) + gamma * m_{nr}
// P(X = k) proportional to exp( sum_{j<=k} (eta - b_{cj}) ),  k = 0..K
#include <TMB.hpp>

template<class Type>
Type objective_function<Type>::operator() ()
{
  DATA_IVECTOR(x);        // observed category 0..K
  DATA_IVECTOR(wr);       // writer index 0..N-1
  DATA_IVECTOR(ra);       // rater index 0..R-1
  DATA_IVECTOR(cr);       // criterion index 0..C-1
  DATA_VECTOR(foc);       // focal indicator per writer (length N)
  DATA_VECTOR(mt);        // match indicator per observation
  DATA_IVECTOR(pr);       // writer-rater pair index 0..P-1 per observation
  DATA_MATRIX(Adif);      // C x p contrast for criterion DIF
  DATA_MATRIX(Adel);      // R x (R-1) sum-to-zero contrast for rater severity
  DATA_MATRIX(Astep);     // K x (K-1) sum-to-zero contrast for step parameters
  DATA_INTEGER(use_drf);  // 0: u fixed at 0 and its prior omitted
  DATA_INTEGER(use_halo); // 0: v fixed at 0 and its prior omitted

  PARAMETER_VECTOR(loc);   // C criterion locations
  PARAMETER_MATRIX(stepf); // (K-1) x C free step parameters (shared under RSM)
  PARAMETER_VECTOR(delta_free);
  PARAMETER(mu);
  PARAMETER(log_sigma);
  PARAMETER_VECTOR(dif);  // p
  PARAMETER(gamma);
  PARAMETER(log_tau);
  PARAMETER(log_omega);
  PARAMETER_VECTOR(theta); // random, N
  PARAMETER_VECTOR(u);     // random, R
  PARAMETER_VECTOR(v);     // random, P: rater-by-writer interaction (halo)

  int nobs = x.size();
  int N = theta.size();
  int R = u.size();
  Type sigma = exp(log_sigma);
  Type tau = exp(log_tau);
  Type omega = exp(log_omega);
  int P = v.size();
  vector<Type> delta = Adel * delta_free;
  vector<Type> D = Adif * dif;
  int C = loc.size();
  int K = Astep.rows();
  matrix<Type> b(K, C);
  matrix<Type> st = Astep * stepf;
  for (int c = 0; c < C; c++) for (int k = 0; k < K; k++) b(k, c) = loc(c) + st(k, c);

  Type nll = 0.0;
  for (int n = 0; n < N; n++) nll -= dnorm(theta(n), mu * foc(n), sigma, true);
  if (use_drf) for (int r = 0; r < R; r++) nll -= dnorm(u(r), Type(0), tau, true);
  if (use_halo) for (int q = 0; q < P; q++) nll -= dnorm(v(q), Type(0), omega, true);

  for (int i = 0; i < nobs; i++) {
    int n = wr(i), r = ra(i), c = cr(i);
    Type eta = theta(n) - delta(r) + foc(n) * (D(c) + u(r)) + gamma * mt(i) + v(pr(i));
    vector<Type> s(K + 1);
    s(0) = 0.0;
    for (int k = 1; k <= K; k++) s(k) = s(k - 1) + eta - b(k - 1, c);
    Type lse = s(0);
    Type mx = s.maxCoeff();
    Type acc = 0.0;
    for (int k = 0; k <= K; k++) acc += exp(s(k) - mx);
    lse = mx + log(acc);
    nll -= s(x(i)) - lse;
  }
  vector<Type> rater_severity = delta;
  vector<Type> criterion_dif = D;
  ADREPORT(criterion_dif);
  vector<Type> dif_free = dif;
  ADREPORT(dif_free);
  ADREPORT(mu);
  ADREPORT(gamma);
  REPORT(b);
  ADREPORT(rater_severity);
  ADREPORT(sigma);
  ADREPORT(tau);
  ADREPORT(omega);
  return nll;
}
