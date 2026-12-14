// ============================================================
// cole_cnls.h
//
// Reference complex nonlinear least-squares (CNLS) fit of the Cole
// model for the microcontroller: Levenberg-Marquardt, analytic
// Jacobian, parameters [Rinf, R1, ln C, alpha], bounds
// Rinf >= 0, R1 > 0, 1e-3 <= alpha <= 1 (active-set strategy).
//
// The algorithm is the same as cole_fit_cnls.m (GNU Octave):
// same damping strategy, step acceptance, bounds, active set and
// stopping rules. Implementation detail for the MCU: J^T J (4x4),
// J^T r and the cost are accumulated point by point, so the 2N x 4
// Jacobian is never stored.
//
// Precision: float (same as the proposed method).
// Objective (weighting 2): sum of (R - Rhat)^2 + (X - Xhat)^2, as in
// Freeborn 2019 and in cole_fit_cnls.m.
//
// The random multistart (100 initial values exported from GNU Octave,
// cnls_starts_Zx.h; best converged fit retained, as
// cole_fit_cnls_multistart.m) is in Cole_estimator.ino.
// ============================================================

#ifndef COLE_CNLS_H
#define COLE_CNLS_H

#include <math.h>

typedef float creal;
#define CR_LOG   logf
#define CR_EXP   expf
#define CR_COS   cosf
#define CR_SIN   sinf
#define CR_FABS  fabsf
#define CR_SQRT  sqrtf

// stopping criteria of T. J. Freeborn, Pers. Ubiquit. Comput. 23 (2019)
// 279-285, identical to cole_fit_cnls.m (in single precision the step
// criterion is below the resolution of float, so in practice the
// objective criterion and the 'no further decrease' rule stop the fit)
static const creal CNLS_TOL_STEP = 1e-10f;
static const creal CNLS_TOL_COST = 1e-6f;
static const creal CNLS_TINY     = 1e-30f;
#define CNLS_MAX_EVALS   3000

#define CNLS_ALPHA_MIN   ((creal)1e-3)
#define CNLS_ALPHA_MAX   ((creal)1.0)
#define CNLS_RINF_MIN    ((creal)0.0)

static const double CNLS_PI = 3.14159265358979323846;

// portable finiteness test (no dependence on isfinite/std::isfinite)
static inline bool cnlsFinite(double x)
{
  return (x == x) && (x - x == 0.0);
}

// weighting: 0 = proportional (R and X separately), 1 = modulus, 2 = unit
struct CnlsResult
{
  creal Rinf;
  creal R1;
  creal C;
  creal alpha;
  creal cost;
  int   iterations;
  int   evals;
  bool  converged;
};

// ------------------------------------------------------------
// cost, J^T J and J^T r at theta = [Rinf, R1, lnC, alpha]
// ------------------------------------------------------------
static creal cnlsEvaluate(const float* RR, const float* XX, const float* ff, int N,
                          int weighting, const creal th[4], creal A[4][4], creal g[4])
{
  const creal Rinf = th[0];
  const creal R1   = th[1];
  const creal C    = CR_EXP(th[2]);
  const creal a    = th[3];
  const creal k    = R1 * C;
  const creal k2   = R1 * R1 * C;
  const creal ca   = CR_COS(a * (creal)(CNLS_PI / 2.0));
  const creal sa   = CR_SIN(a * (creal)(CNLS_PI / 2.0));
  const creal hp   = (creal)(CNLS_PI / 2.0);

  for (int i = 0; i < 4; i++)
  {
    g[i] = 0;
    for (int j = 0; j < 4; j++) A[i][j] = 0;
  }
  creal cost = 0;

  for (int n = 0; n < N; n++)
  {
    const creal R = RR[n];
    const creal X = XX[n];
    const creal lnw = CR_LOG((creal)(2.0 * CNLS_PI) * (creal)ff[n]);
    const creal wa  = CR_EXP(a * lnw);

    // s = (j w)^a
    const creal sr = wa * ca, si = wa * sa;

    // D = 1 + R1*C*s
    const creal Dr = 1 + k * sr, Di = k * si;
    const creal Dm = Dr * Dr + Di * Di;

    // Zh = Rinf + R1 / D
    const creal Zr = Rinf + R1 * Dr / Dm;
    const creal Zi = -R1 * Di / Dm;

    // e = Zm - Zh,  Zm = R - jX
    const creal er = R - Zr;
    const creal ei = -X - Zi;

    creal wr, wi;
    if (weighting == 0)      { wr = 1 / CR_FABS(R); wi = 1 / CR_FABS(X); }
    else if (weighting == 1) { wr = 1 / CR_SQRT(R * R + X * X); wi = wr; }
    else                     { wr = 1; wi = 1; }

    const creal r1 = wr * er;
    const creal r2 = wi * ei;
    cost += r1 * r1 + r2 * r2;

    // 1/D^2
    const creal D2r = Dr * Dr - Di * Di, D2i = 2 * Dr * Di;
    const creal D2m = D2r * D2r + D2i * D2i;
    const creal iDr = D2r / D2m, iDi = -D2i / D2m;

    // dZ/dRinf = 1, dZ/dR1 = 1/D^2, dZ/dlnC = -R1^2 C s / D^2,
    // dZ/da = dZ/dlnC * (ln w + j pi/2)
    const creal sDr = sr * iDr - si * iDi, sDi = sr * iDi + si * iDr;
    const creal cr = -k2 * sDr, ci = -k2 * sDi;
    const creal ar = cr * lnw - ci * hp, ai = cr * hp + ci * lnw;

    // rows of J (residual = Zm - Zh -> J = -dZ, weighted)
    const creal j1[4] = { -wr * 1, -wr * iDr, -wr * cr, -wr * ar };
    const creal j2[4] = {  0,      -wi * iDi, -wi * ci, -wi * ai };

    for (int i = 0; i < 4; i++)
    {
      g[i] += j1[i] * r1 + j2[i] * r2;
      for (int j = i; j < 4; j++) A[i][j] += j1[i] * j1[j] + j2[i] * j2[j];
    }
  }

  for (int i = 0; i < 4; i++)
    for (int j = 0; j < i; j++) A[i][j] = A[j][i];

  return cost;
}


// ------------------------------------------------------------
// solve H(idx,idx) x = b(idx) for the free indices (Gaussian
// elimination with partial pivoting); returns false if singular
// ------------------------------------------------------------
static bool cnlsSolve(const creal H[4][4], const creal b[4], const bool free_[4], creal x[4])
{
  int idx[4], m = 0;
  for (int i = 0; i < 4; i++) { x[i] = 0; if (free_[i]) idx[m++] = i; }
  if (m == 0) return true;

  creal M[4][5];
  for (int i = 0; i < m; i++)
  {
    for (int j = 0; j < m; j++) M[i][j] = H[idx[i]][idx[j]];
    M[i][m] = b[idx[i]];
  }

  for (int c = 0; c < m; c++)
  {
    int p = c;
    for (int r = c + 1; r < m; r++) if (CR_FABS(M[r][c]) > CR_FABS(M[p][c])) p = r;
    if (!(CR_FABS(M[p][c]) > 0) || !cnlsFinite((double)M[p][c])) return false;
    if (p != c) for (int j = 0; j <= m; j++) { creal t = M[c][j]; M[c][j] = M[p][j]; M[p][j] = t; }
    for (int r = c + 1; r < m; r++)
    {
      creal f = M[r][c] / M[c][c];
      for (int j = c; j <= m; j++) M[r][j] -= f * M[c][j];
    }
  }

  creal y[4];
  for (int i = m - 1; i >= 0; i--)
  {
    creal s = M[i][m];
    for (int j = i + 1; j < m; j++) s -= M[i][j] * y[j];
    y[i] = s / M[i][i];
  }

  for (int i = 0; i < m; i++) x[idx[i]] = y[i];
  return true;
}


// ------------------------------------------------------------
// single CNLS fit from p0 = {Rinf0, R10, C0, alpha0}
// ------------------------------------------------------------
static CnlsResult cnlsFit(const float* RR, const float* XX, const float* ff, int N,
                          int weighting, const float p0[4])
{
  const creal INF = (creal)INFINITY;
  const creal lb[4] = { CNLS_RINF_MIN, 0, -INF, CNLS_ALPHA_MIN };
  const creal ub[4] = { INF,           INF, INF, CNLS_ALPHA_MAX };

  creal th[4] = { p0[0], p0[1], CR_LOG((creal)p0[2]), p0[3] };
  for (int i = 0; i < 4; i++)
  {
    if (th[i] < lb[i]) th[i] = lb[i];
    if (th[i] > ub[i]) th[i] = ub[i];
  }
  if (th[1] <= 0) th[1] = (creal)1e-12;

  creal A[4][4], g[4], An[4][4], gn[4];
  creal cost = cnlsEvaluate(RR, XX, ff, N, weighting, th, A, g);
  int evals = 1;

  creal lambda = (creal)1e-3;
  bool converged = false;
  int it = 0;

  while (evals < CNLS_MAX_EVALS)
  {
    it++;

    bool accepted = false;
    creal thn[4], cost_new = 0;

    while (!accepted)
    {
      creal H[4][4], mg[4], delta[4];
      for (int i = 0; i < 4; i++)
      {
        for (int j = 0; j < 4; j++) H[i][j] = A[i][j];
        creal d = A[i][i] > (creal)1e-30 ? A[i][i] : (creal)1e-30;
        H[i][i] += lambda * d;
        mg[i] = -g[i];
      }

      bool all_free[4] = { true, true, true, true };
      bool ok = cnlsSolve(H, mg, all_free, delta);

      // active set: parameters at a bound with an outward step are fixed
      if (ok)
      {
        bool free_[4], any_active = false;
        for (int i = 0; i < 4; i++)
        {
          bool act = (th[i] <= lb[i] + (creal)1e-12 && delta[i] < 0) ||
                     (th[i] >= ub[i] - (creal)1e-12 && delta[i] > 0);
          free_[i] = !act;
          any_active = any_active || act;
        }
        if (any_active) ok = cnlsSolve(H, mg, free_, delta);
      }

      bool finite_ok = ok;
      for (int i = 0; i < 4 && finite_ok; i++)
      {
        thn[i] = th[i] + delta[i];
        if (thn[i] < lb[i]) thn[i] = lb[i];
        if (thn[i] > ub[i]) thn[i] = ub[i];
        if (!cnlsFinite((double)thn[i])) finite_ok = false;
      }

      if (!finite_ok || thn[1] <= 0)
      {
        lambda *= 10;
      }
      else
      {
        cost_new = cnlsEvaluate(RR, XX, ff, N, weighting, thn, An, gn);
        evals++;
        if (cnlsFinite((double)cost_new) && cost_new < cost) accepted = true;
        else lambda *= 10;
      }

      if (lambda > (creal)1e16 || evals >= CNLS_MAX_EVALS) break;
    }

    if (!accepted)
    {
      if (evals < CNLS_MAX_EVALS) converged = true;   // no further decrease possible
      break;
    }

    creal step2 = 0;
    for (int i = 0; i < 4; i++)
    {
      creal sc = CR_FABS(th[i]) > (creal)1e-12 ? CR_FABS(th[i]) : (creal)1e-12;
      creal d = (thn[i] - th[i]) / sc;
      step2 += d * d;
    }
    creal step_rel = CR_SQRT(step2);
    creal cost_rel = (cost - cost_new) / (cost > CNLS_TINY ? cost : CNLS_TINY);

    for (int i = 0; i < 4; i++)
    {
      th[i] = thn[i];
      g[i] = gn[i];
      for (int j = 0; j < 4; j++) A[i][j] = An[i][j];
    }
    cost = cost_new;
    lambda = lambda / 10 > (creal)1e-12 ? lambda / 10 : (creal)1e-12;

    if (step_rel < CNLS_TOL_STEP) { converged = true; break; }
    if (cost_rel < CNLS_TOL_COST) { converged = true; break; }
  }

  CnlsResult res;
  res.Rinf = th[0];
  res.R1 = th[1];
  res.C = CR_EXP(th[2]);
  res.alpha = th[3];
  res.cost = cost;
  res.iterations = it;
  res.evals = evals;
  res.converged = converged;
  return res;
}


#endif // COLE_CNLS_H
