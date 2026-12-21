// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

/*!
\page page_SYMMAT Functions of symmetric matrices as external operations
\author Benoit Chachuat

The classes of this page are functions of a symmetric \f$n\times n\f$ matrix \f$A\f$ as external
operations of a DAG -- the criteria of optimal experimental design on a Fisher information matrix,
among others. Their operands are the \f$m=n(n+1)/2\f$ entries of a triangle of \f$A\f$, packed row by
row: the upper triangle by default, \f$a_{00},a_{01},\ldots,a_{0,n-1},a_{11},\ldots,a_{n-1,n-1}\f$, or
the lower one, \f$a_{00},a_{10},a_{11},a_{20},\ldots,a_{n-1,n-1}\f$, with the argument
mc::FFSYMMAP::LOWER. The lower layout is reordered into the upper one at the insertion, so that a DAG
holds a single layout:
- mc::FFLogDet is the logarithm of the determinant of a positive-definite matrix, \f$\log\det A\f$, the
  criterion of D-optimality, concave;
- mc::FFTrInv is the trace of its inverse, \f$\mathrm{tr}\,A^{-1}\f$, the criterion of A-optimality,
  convex;
- mc::FFEigMax and mc::FFEigMin are the largest and smallest eigenvalues of a symmetric matrix,
  \f$\lambda_{\max}(A)\f$ and \f$\lambda_{\min}(A)\f$, convex and concave -- the latter the criterion
  of E-optimality (see \ref sec_SYMMAT_eig).

\code
  #include "ffsymmat.hpp"
  typedef mc::Interval I;

  mc::FFGraph DAG;
  std::vector<mc::FFVar> A = DAG.add_vars( 6 );   // 3x3 symmetric matrix, upper triangle row by row
  mc::FFLogDet<I> Op;
  mc::FFVar L = Op( A );                            // Op( A, Op.LOWER ) for the lower triangle
  Op.options.CENTRED = false;                       // options of the log-determinant ...
  Op.options.RELAX = { Op.options.MC };             // ... and of its relaxations
  mc::FFVar T = mc::FFTrInv<I>()( A );              // the trace of the inverse of the same matrix
  mc::FFVar E = mc::FFEigMin<I>()( A );             // its smallest eigenvalue
\endcode

As with mc::FFDet, the map itself (mc::LogDet, mc::TrInv, mc::EigMax, mc::EigMin, all mc::SymMatMap) is kept by the operation --
one map per size -- and its options (mc::SymMat::Options) are those of the operation, alongside its
relaxation options (mc::FFEXTERN_OPTIONS), shared by every operation on that function of a matrix of
that size in a DAG and changeable after the insertion.

<b>Domain.</b> The log-determinant and the trace of the inverse are defined on positive-definite matrices. In double precision, a matrix
that is not positive definite gives NaN, as the logarithm of a negative number does. In the arithmetics
on bounds -- intervals, McCormick relaxations, spectral bounds -- every matrix of the box must be shown
to be positive definite, by a lower bound \f$\underline{\lambda}\f$ on its smallest eigenvalue or by the
interval \f$LDL^{\sf T}\f$ factorization; otherwise the evaluation throws, as that of the logarithm on
an interval that holds zero does. The bound \f$\underline{\lambda}\f$ (and \f$\overline{\lambda}\f$ on the
largest eigenvalue) is the best of Gershgorin's, Rohn's (\f$\lambda_{\min}(\hat A)-\rho(R)\f$, with
\f$\hat A\f$ the midpoint matrix and \f$R\f$ the matrix of the radii) and Hertz's -- exact, from
\f$2^{n-1}\f$ vertex matrices, up to the size MAXHERTZ.

<b>Evaluation.</b> In double precision, from a Cholesky factorization: Armadillo's
(<tt>arma::log_det_sympd</tt>, <tt>arma::inv_sympd</tt>) under MC__USE_ARMADILLO, one of its own
otherwise. In the other arithmetics of MC++, from the \f$LDL^{\sf T}\f$ factorization without square
roots, with the pivots
\f[ d_k = a_{kk} - \sum_{j<k} l_{kj}\,u_{kj}, \qquad u_{ik} = a_{ik} - \sum_{j<k} l_{ij}\,u_{kj}, \qquad
    l_{ik} = u_{ik}/d_k \quad (i>k), \f]
and \f$W=L^{-1}\f$: \f$\log\det A = \sum_k\log d_k\f$ and \f$\mathrm{tr}\,A^{-1} = \sum_k (1+\sum_{i<k}
w_{ki}^2)/d_k\f$. The gradients in the packed entries are \f$A^{-1}\f$ and \f$-A^{-2}\f$, their
off-diagonal entries doubled.

<b>Interval bounds.</b> They intersect the interval \f$LDL^{\sf T}\f$ factorization (option CHOLESKY),
the tightest on most boxes, with the centred forms at the midpoint (option CENTRED) -- the tangent,
\f$f(\hat A)\pm\sum_k|g_k|\,r_k\f$ with \f$g\f$ the gradient at \f$\hat A\f$ and \f$r\f$ the radii of the
entries, valid on the whole box on the side that convexity or concavity gives, and on the other the
second-order Taylor bound, tightest on narrow boxes -- and with bounds of their own:
- log-determinant: above, Hadamard's inequality \f$\log\det A\le\sum_i\log a_{ii}\f$, exact where the
  off-diagonal entries can vanish; below, \f$n\log\underline{\lambda}\f$, and the Taylor bound
  \f$\log\det\hat A - \sum_k|g_k|\,r_k - \|R\|_F^2/(2\underline{\lambda}^2)\f$;
- trace of the inverse: below, \f$\sum_i 1/a_{ii}\f$, since \f$(A^{-1})_{ii}\ge 1/a_{ii}\f$, exact where the
  off-diagonal entries can vanish; above, \f$n/\underline{\lambda}\f$, and the Taylor bound
  \f$\mathrm{tr}\,\hat A^{-1} + \sum_k|g_k|\,r_k + \|R\|_F^2/\underline{\lambda}^3\f$.

On random boxes of positive-definite matrices of size 3 to 5, the interval factorization overestimates
the lower bound of the log-determinant by up to 25% of the range, and the Taylor bound improves on it on
the narrowest boxes and for larger matrices; for the trace of the inverse, the tangent and the
factorization bound it from below within 10%, and the factorization and the Taylor bound from above
within 40% on all but the widest boxes.

<b>Relaxations.</b> The relaxations are those of mc::FFEXTERN, McCormick (MC) and spectral (SB) by
default. On the exact side -- above the concave log-determinant, below the convex trace of the inverse,
the side that D- and A-optimality need -- the function is bounded by its tangents everywhere on the
positive-definite cone, e.g.
\f[ \log\det A \le \log\det A_0 + \mathrm{tr}\big(A_0^{-1}(A-A_0)\big). \f]
On the other side, the relaxations take the tangents of the \f$\alpha\f$BB estimator, or the interval
bound. The spectrum of the Hessian in the packed entries is in \f$[-2/\underline{\lambda}^2,
-1/\overline{\lambda}^2]\f$ for the log-determinant, \f$-\mathrm{tr}(A^{-1}HA^{-1}H)\f$, and in
\f$[2/\overline{\lambda}^3, 4/\underline{\lambda}^3]\f$ for the trace of the inverse,
\f$2\,\mathrm{tr}(A^{-1}HA^{-1}HA^{-1})\f$: the spectral bounds (mc::Specbnd) take it, and the
relaxation SB has exact tangents at \f$2m+1\f$ points (option SBLIN), where the McCormick relaxation has
one, at the midpoint. With AUX, the polyhedral relaxation goes through the expression tree of the
\f$LDL^{\sf T}\f$ factorization (mc::SymMatMap::dag), whose pivots must stay positive on the box. The
backward propagation of interval bounds (option REVAL) contracts the diagonal: by Hadamard's
inequality, \f$\log a_{jj}\ge \underline{y} - \sum_{i\neq j}\log\overline{a}_{ii}\f$, and by
\f$1/a_{jj}\le \overline{y} - \sum_{i\neq j}1/\overline{a}_{ii}\f$.

\section sec_SYMMAT_eig Extreme eigenvalues

mc::FFEigMax and mc::FFEigMin (maps mc::EigMax and mc::EigMin, on mc::SymEigMap) are defined on every
symmetric matrix. They are evaluated in double precision by a symmetric eigendecomposition --
<tt>arma::eig_sym</tt> under MC__USE_ARMADILLO, the cyclic Jacobi method otherwise -- with the gradient
\f$vv^{\sf T}\f$ in the packed entries, \f$v\f$ the unit eigenvector and the off-diagonal entries doubled:
a subgradient where the eigenvalue is multiple, where the function is not differentiable. Eigenvalues have no
factorable expression: there is no evaluation in the other arithmetics of MC++ (Chebyshev and superposition
models, ...) nor an expression tree for the relaxation AUX, and these throw.

The interval bounds of the largest eigenvalue are, above, those on the eigenvalues of the interval matrix
-- exact with Hertz's method, as the maximum of a convex function lies at a vertex -- and below the best of
Weyl's inequality \f$\lambda_{\max}(\hat A)-\rho(R)\f$, the diagonal entries (\f$\lambda_{\max}(A)\ge
a_{ii}\f$) and, with CENTRED, the tangent at the midpoint, \f$\lambda_{\max}(A)\ge \hat v^{\sf T}A\hat v\ge
\lambda_{\max}(\hat A) - |\hat v|^{\sf T}R\,|\hat v|\f$; those of the smallest eigenvalue mirror them. The
bounds of the gradient are those of \f$vv^{\sf T}\f$ for a unit vector, tightened by Davis-Kahan's theorem
where the gap \f$g\f$ of the midpoint exceeds \f$\rho(R)\f$: the projector moves by at most
\f$\sin\theta\le\rho(R)/(g-\rho(R))\f$.

Convex, the largest eigenvalue lies above the linear functions \f$v^{\sf T}Av\f$ of the unit vectors \f$v\f$,
and the smallest one below them, everywhere: the exact side of the relaxations, the one E-optimality -- a
maximization of the smallest eigenvalue -- needs. On the other side, the Hessian is bounded only where the
eigenvalue stays simple on the box, its gap at least \f$\underline{g} = g - 2\rho(R)\f$ (Weyl): its spectrum
in the packed entries is then in \f$[0, 4/\underline{g}]\f$ (or \f$[-4/\underline{g}, 0]\f$), for the
\f$\alpha\f$BB estimators; otherwise the spectral bound is unbounded on that side, and the relaxations keep the
interval bound there. The backward propagation (REVAL) bounds the diagonal by the eigenvalue: \f$a_{ii}\le
\overline{y}\f$ for the largest, \f$a_{ii}\ge\underline{y}\f$ for the smallest. The option CHOLESKY is unused.
*/

#ifndef MC__FFSYMMAT_HPP
#define MC__FFSYMMAT_HPP

#if defined(MC__USE_ARMADILLO)
#include <armadillo>
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "ffhome.hpp"
#include "ffmap.hpp"
#include "interval.hpp"

namespace mc
{

//! @brief Helpers for the functions of symmetric matrices in packed storage
////////////////////////////////////////////////////////////////////////
//! mc::SymMat gathers the packing of a symmetric matrix -- the upper triangle
//! row by row -- the eigenvalues of a symmetric matrix in double precision,
//! and bounds on the eigenvalues of a symmetric interval matrix, for the maps
//! of \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
struct SymMat
{
  //! @brief Size n of the matrix whose triangle has m entries, 0 if m is not of the form n(n+1)/2
  static size_t
  size(size_t const m)
  {
    size_t n = static_cast<size_t>(
        std::llround((std::sqrt(8. * static_cast<double>(m) + 1.) - 1.) / 2.));
    return n * (n + 1) / 2 == m ? n : 0;
  }

  //! @brief Position of the entry (i,j) of an n-by-n symmetric matrix in the upper triangle, row by row
  static size_t
  pos(size_t const n, size_t i, size_t j)
  {
    if (i > j) std::swap(i, j);
    return i * n - i * (i + 1) / 2 + j;
  }

  //! @brief Position of the entry (i,j), i >= j, in the lower triangle, row by row
  static size_t
  pos_lower(size_t const i, size_t const j)
  {
    return i * (i + 1) / 2 + j;
  }

  //! @brief Full n-by-n matrix (row-major) of the packed entries x
  template <typename U>
  static void
  unpack(size_t const n, U const* x, std::vector<U>& A)
  {
    A.resize(n * n);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i; j < n; ++j)
        A[i * n + j] = A[j * n + i] = x[pos(n, i, j)];
  }

  //! @brief Eigenvalues w (ascending) of the symmetric n-by-n matrix A (row-major), and its orthonormal
  //! eigenvectors in the columns of V (row-major) if given: arma::eig_sym under MC__USE_ARMADILLO, the
  //! cyclic Jacobi method otherwise
  static void eig(size_t const n, std::vector<double> const& A,
                  std::vector<double>& w, std::vector<double>* V = nullptr);

  //! @brief Bounds on the eigenvalues of a symmetric interval matrix
  struct EigBounds
  {
    //! @brief Lower bound on the smallest eigenvalue over the box
    double lmin;
    //! @brief Upper bound on the largest eigenvalue over the box
    double lmax;
    //! @brief Smallest eigenvalue of the midpoint matrix
    double lmid;
    //! @brief Spectral radius of the radius matrix
    double rho;
    //! @brief Gaps between the two smallest and the two largest eigenvalues of the midpoint matrix
    //! (infinite for n = 1)
    double gapmin, gapmax;
  };

  //! @brief Bounds on the eigenvalues of the symmetric interval matrix of midpoint Ac and radius R (n-by-n,
  //! row-major): the best of Gershgorin's, Rohn's and, up to the size maxhertz, Hertz's (exact, from
  //! 2^(n-1) vertex matrices)
  static EigBounds eigbnd(size_t const n, std::vector<double> const& Ac,
                          std::vector<double> const& R, size_t const maxhertz);

  //! @brief Inverse Ai (n-by-n, row-major) of the positive-definite matrix of packed entries x, and its
  //! log-determinant in ldet if given: Armadillo's (arma::inv_sympd, arma::log_det_sympd) under
  //! MC__USE_ARMADILLO from Armadillo 11, a Cholesky factorization of its own otherwise; false where the
  //! matrix is not positive definite
  static bool spd_inverse(size_t const n, double const* x,
                          std::vector<double>& Ai, double* ldet = nullptr);

  //! @brief Options of the maps of symmetric matrices (mc::LogDet, mc::TrInv)
  struct Options
  {
    //! @brief Constructor
    Options() { reset(); }
    //! @brief Reset the options to their default values
    void
    reset()
    {
      TANGENT  = false;
      ADJOINT  = false;
      CENTRED  = true;
      CHOLESKY = true;
      MAXHERTZ = 8;
      REVAL    = true;
    }
    //! @brief Whether the forward symbolic differentiation of the operation
    //! inserts its directional derivative, in place of its Jacobian
    bool TANGENT;
    //! @brief Whether the backward symbolic differentiation of the operation
    //! inserts its adjoint, in place of its Jacobian
    bool ADJOINT;
    //! @brief Whether the interval bounds are intersected with the centred
    //! forms at the midpoint: the tangent, and the second-order Taylor bound
    bool CENTRED;
    //! @brief Whether the interval bounds are intersected with those of the
    //! interval LDL^T factorization
    bool CHOLESKY;
    //! @brief Largest size n of the matrix for Hertz's bounds on the
    //! eigenvalues of the interval matrix, whose cost is in 2^(n-1)
    //! eigendecompositions (at most 30): Gershgorin's and Rohn's beyond
    size_t MAXHERTZ;
    //! @brief Whether the backward propagation of interval bounds contracts
    //! the diagonal entries (otherwise it leaves them unchanged)
    bool REVAL;
  };
};

inline void
SymMat::eig(size_t const n, std::vector<double> const& A,
            std::vector<double>& w, std::vector<double>* V)
{
  w.assign(n, 0.);
  if (V) V->assign(n * n, 0.);
  if (!n) return;
#if defined(MC__USE_ARMADILLO)
  arma::mat M(n, n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) M(i, j) = A[i * n + j];
  arma::vec e;
  arma::mat Q;
  bool const ok = V ? arma::eig_sym(e, Q, M) : arma::eig_sym(e, M);
  if (ok)
  {
    for (size_t i = 0; i < n; ++i) w[i] = e(i);
    if (V)
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) (*V)[i * n + j] = Q(i, j);
    return;
  }
  // the decomposition failed (non-finite entries): the Jacobi method below
#endif
  std::vector<double> M2(A), Q2;
  if (V)
  {
    Q2.assign(n * n, 0.);
    for (size_t i = 0; i < n; ++i) Q2[i * n + i] = 1.;
  }
  for (unsigned sweep = 0; sweep < 100; ++sweep)
  {
    double off = 0., nrm = 0.;
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < n; ++j)
      {
        nrm += M2[i * n + j] * M2[i * n + j];
        if (i != j) off += M2[i * n + j] * M2[i * n + j];
      }
    if (!(off > 1e-32 * nrm)) break;
    for (size_t p = 0; p + 1 < n; ++p)
      for (size_t q = p + 1; q < n; ++q)
      {
        double const apq = M2[p * n + q];
        if (apq == 0.) continue;
        double const theta = (M2[q * n + q] - M2[p * n + p]) / (2. * apq);
        double const t     = (theta >= 0. ? 1. : -1.) /
                         (std::fabs(theta) + std::sqrt(theta * theta + 1.));
        double const c = 1. / std::sqrt(t * t + 1.), s = t * c;
        for (size_t k = 0; k < n; ++k)
        {
          double const akp = M2[k * n + p], akq = M2[k * n + q];
          M2[k * n + p] = c * akp - s * akq;
          M2[k * n + q] = s * akp + c * akq;
        }
        for (size_t k = 0; k < n; ++k)
        {
          double const apk = M2[p * n + k], aqk = M2[q * n + k];
          M2[p * n + k] = c * apk - s * aqk;
          M2[q * n + k] = s * apk + c * aqk;
        }
        if (V)
          for (size_t k = 0; k < n; ++k)
          {
            double const vkp = Q2[k * n + p], vkq = Q2[k * n + q];
            Q2[k * n + p] = c * vkp - s * vkq;
            Q2[k * n + q] = s * vkp + c * vkq;
          }
      }
  }
  std::vector<size_t> ord(n);
  for (size_t i = 0; i < n; ++i) ord[i] = i;
  std::sort(ord.begin(), ord.end(),
            [&](size_t a, size_t b) { return M2[a * n + a] < M2[b * n + b]; });
  for (size_t i = 0; i < n; ++i)
  {
    w[i] = M2[ord[i] * n + ord[i]];
    if (V)
      for (size_t k = 0; k < n; ++k) (*V)[k * n + i] = Q2[k * n + ord[i]];
  }
}

inline SymMat::EigBounds
SymMat::eigbnd(size_t const n, std::vector<double> const& Ac,
               std::vector<double> const& R, size_t const maxhertz)
{
  double const inf = std::numeric_limits<double>::infinity();
  EigBounds b{-inf, inf, 0., 0., inf, inf};
  if (!n) return b;
  // Gershgorin
  double glo = inf, ghi = -inf;
  for (size_t i = 0; i < n; ++i)
  {
    double rad = 0.;
    for (size_t j = 0; j < n; ++j)
      if (j != i) rad += std::fabs(Ac[i * n + j]) + R[i * n + j];
    glo = std::min(glo, Ac[i * n + i] - R[i * n + i] - rad);
    ghi = std::max(ghi, Ac[i * n + i] + R[i * n + i] + rad);
  }
  // Rohn: the eigenvalues of the midpoint, -/+ the spectral radius of the radius matrix
  std::vector<double> w, wr;
  eig(n, Ac, w);
  eig(n, R, wr);
  b.lmid = w[0];
  b.rho  = wr[n - 1];
  if (n > 1)
  {
    b.gapmin = w[1] - w[0];
    b.gapmax = w[n - 1] - w[n - 2];
  }
  b.lmin = std::max(glo, w[0] - b.rho);
  b.lmax = std::min(ghi, w[n - 1] + b.rho);
  // Hertz: the extreme eigenvalues are those of the vertex matrices Ac -/+ D_z R D_z, z in {-1,1}^n, z_0 = 1
  if (n > 1 && n <= maxhertz && n <= 30)
  {
    double hlo = inf, hhi = -inf;
    std::vector<double> Am(n * n), Ap(n * n), z(n);
    for (uint64_t s = 0; s < (uint64_t(1) << (n - 1)); ++s)
    {
      z[0] = 1.;
      for (size_t k = 1; k < n; ++k) z[k] = (s >> (k - 1) & 1) ? -1. : 1.;
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
        {
          double const t = R[i * n + j] * z[i] * z[j];
          Am[i * n + j]  = Ac[i * n + j] - t;
          Ap[i * n + j]  = Ac[i * n + j] + t;
        }
      eig(n, Am, w);
      hlo = std::min(hlo, w[0]);
      eig(n, Ap, w);
      hhi = std::max(hhi, w[n - 1]);
    }
    b.lmin = std::max(b.lmin, hlo);
    b.lmax = std::min(b.lmax, hhi);
  }
  else if (n == 1)
  {
    b.lmin = Ac[0] - R[0];
    b.lmax = Ac[0] + R[0];
  }
  return b;
}

inline bool
SymMat::spd_inverse(size_t const n, double const* x, std::vector<double>& Ai,
                    double* ldet)
{
  Ai.assign(n * n, 0.);
  if (!n)
  {
    if (ldet) *ldet = 0.;
    return true;
  }
#if defined(MC__USE_ARMADILLO) && ARMA_VERSION_MAJOR >= 11
  arma::mat A(n, n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j) A(i, j) = A(j, i) = x[pos(n, i, j)];
  if (ldet && !arma::log_det_sympd(*ldet, A)) return false;
  arma::mat B;
  if (!arma::inv_sympd(B, A)) return false;
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) Ai[i * n + j] = B(i, j);
  return true;
#else
  // Cholesky factorization A = L L^T, L lower (row-major)
  std::vector<double> L(n * n, 0.);
  double f = 0.;
  for (size_t j = 0; j < n; ++j)
    for (size_t i = j; i < n; ++i)
    {
      double s = x[pos(n, i, j)];
      for (size_t k = 0; k < j; ++k) s -= L[i * n + k] * L[j * n + k];
      if (i == j)
      {
        if (!(s > 0.)) return false;
        L[j * n + j] = std::sqrt(s);
        f += std::log(L[j * n + j]);
      }
      else
        L[i * n + j] = s / L[j * n + j];
    }
  if (ldet) *ldet = 2. * f;
  // inv(L), lower; inv(A) = inv(L)^T inv(L)
  std::vector<double> Li(n * n, 0.);
  for (size_t j = 0; j < n; ++j)
  {
    Li[j * n + j] = 1. / L[j * n + j];
    for (size_t i = j + 1; i < n; ++i)
    {
      double s = 0.;
      for (size_t k = j; k < i; ++k) s += L[i * n + k] * Li[k * n + j];
      Li[i * n + j] = -s / L[i * n + i];
    }
  }
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j)
    {
      double s = 0.;
      for (size_t k = j; k < n; ++k) s += Li[k * n + i] * Li[k * n + j];
      Ai[i * n + j] = Ai[j * n + i] = s;
    }
  return true;
#endif
}

//! @brief C++ base class template for the maps of a symmetric matrix of
//! \ref page_SYMMAT
////////////////////////////////////////////////////////////////////////
//! mc::SymMatMap holds what the maps of a symmetric n-by-n matrix share, as a
//! function of the n(n+1)/2 entries of its upper triangle, row by row: the
//! options, the members that mc::FFMAP asks of a map, the LDL^T factorization
//! in any arithmetic, the proof that a box is positive definite, and the
//! McCormick relaxations and spectral bounds of a convex or concave function
//! from its tangents and the spectrum of its Hessian. The map MAP derived from
//! it gives:
//! - tag(), the name of the operation; CONVEX, whether it is convex (concave
//!   otherwise) on its domain; and FACTOR, whether it is a function of the
//!   LDL^T factors on the positive-definite cone (otherwise, it is defined on
//!   every symmetric matrix and has no expression in the other arithmetics);
//! - with FACTOR, _generic(d, L) and _generic_grad(d, L, J), its value and
//!   packed gradient from the LDL^T factors, in any arithmetic;
//! - _value(x, g), its value and packed gradient in double precision, NaN off
//!   its domain;
//! - _bounds(x, box), its interval bounds, and _grad_bounds(x, box, J), those
//!   of its packed gradient, on a box shown to be positive definite;
//! - _hessian(eb), the spectrum of its Hessian in the packed entries from the
//!   bounds eb on the eigenvalues over the box;
//! - _reval(x, y), the contraction of the entries from its bounds y.
////////////////////////////////////////////////////////////////////////
template <typename T, typename MAP>
class SymMatMap
////////////////////////////////////////////////////////////////////////
{
 public:
  //! @brief Options of the map
  typedef SymMat::Options Options;

 protected:
  //! @brief Storage of the options: of the map's own, or those of the home of
  //! the operation in a DAG (see mc::ffhome_traits)
  std::shared_ptr<Options> _popt;

 public:
  //! @brief Options of the map: its own, or, for the copy that a DAG holds,
  //! those of the operations on it
  Options& options;

 protected:
  //! @brief Size of the matrix
  size_t _n;
  //! @brief Stamp of the content (mc::ffhome_uid)
  size_t _uid;
  //! @brief Expression tree of the LDL^T factorization, for the polyhedral
  //! relaxation with auxiliary variables
  FFGraph* _dag;
  std::vector<FFVar> _varin, _varout;
  FFSubgraph _codelist;
  std::vector<PolVar<T>> _wkPOL;

  //! @brief A box of packed entries, shown to be positive definite
  struct Box
  {
    //! @brief Midpoint and radius of the packed entries
    std::vector<double> c, r;
    //! @brief Full midpoint and radius matrices (row-major)
    std::vector<double> Ac, R;
    //! @brief Bounds on the eigenvalues over the box
    SymMat::EigBounds eb;
    //! @brief Whether the interval LDL^T factorization succeeded, all its pivots positive
    bool chol;
    //! @brief Pivots and unit lower factor of the interval LDL^T factorization
    std::vector<T> d, L;
  };

  //! @brief The derived map
  MAP const&
  _map() const
  {
    return static_cast<MAP const&>(*this);
  }

  //! @brief Position of the entry (i,j) in the packed operands
  size_t
  _pos(size_t const i, size_t const j) const
  {
    return SymMat::pos(_n, i, j);
  }

  //! @brief LDL^T factorization of the matrix of packed entries x in the
  //! arithmetic of x: pivots d and unit lower factor L (row-major, below the
  //! diagonal); in interval arithmetic, false as soon as a pivot is not positive
  template <typename U>
  bool _ldl(U const* x, std::vector<U>& d, std::vector<U>& L) const;

  //! @brief Inverse W of the unit lower factor L (row-major, below the diagonal)
  template <typename U>
  void _ldl_w(std::vector<U> const& L, std::vector<U>& W) const;

  //! @brief Inverse Ai (row-major, full) of the matrix of LDL^T factors d and L
  template <typename U>
  void _ldl_inv(std::vector<U> const& d, std::vector<U> const& L,
                std::vector<U>& Ai) const;

  //! @brief Midpoint, radius and eigenvalue bounds of the box x, and its
  //! interval LDL^T factorization; throws unless every matrix in the box is
  //! shown to be positive definite
  void _box(T const* x, Box& b) const;

  //! @brief Build the expression tree of the LDL^T factorization
  void _set_dag();

  //! @brief Throw where a map without FACTOR is asked for an expression in another arithmetic
  [[noreturn]] void
  _unavailable(char const* what) const
  {
    throw std::runtime_error("mc::" + MAP::tag() + "::" + what +
                             " ** No expression in this arithmetic, nor "
                             "expression tree (relaxation AUX): only "
                             "double precision, forward derivatives, "
                             "intervals, McCormick relaxations and spectral "
                             "bounds\n");
  }

 public:
  //! @brief Constructor for an n-by-n matrix
  explicit SymMatMap(size_t const n = 0)
      : _popt(std::make_shared<Options>()),
        options(*_popt),
        _n(n),
        _uid(ffhome_uid()),
        _dag(nullptr)
  {
  }

  //! @brief Copy constructor: the copy keeps the stamp, has a copy of the
  //! options, and builds an expression tree of its own
  SymMatMap(SymMatMap const& other)
      : _popt(std::make_shared<Options>(other.options)),
        options(*_popt),
        _n(other._n),
        _uid(other._uid),
        _dag(nullptr)
  {
  }

  //! @brief Copy that reads its options from <a>popt</a>: the options of the
  //! operations on it, for the copy that a DAG holds
  SymMatMap(SymMatMap const& other, std::shared_ptr<Options> const& popt)
      : _popt(popt ? popt : std::make_shared<Options>(other.options)),
        options(*_popt),
        _n(other._n),
        _uid(other._uid),
        _dag(nullptr)
  {
  }

  //! @brief Assignment operator
  SymMatMap&
  operator=(SymMatMap const& other)
  {
    if (this == &other) return *this;
    options = other.options;
    _n      = other._n;
    _uid    = other._uid;
    delete _dag;
    _dag = nullptr;
    _varin.clear();
    _varout.clear();
    _codelist.clear();
    _wkPOL.clear();
    return *this;
  }

  virtual ~SymMatMap() { delete _dag; }

  //! @brief Size n of the matrix
  size_t
  size() const
  {
    return _n;
  }
  //! @brief Number of operands of the map (mc::FFMAP): the n(n+1)/2 entries of
  //! the upper triangle, row by row
  size_t
  nvar() const
  {
    return _n * (_n + 1) / 2;
  }
  //! @brief Number of results of the map (mc::FFMAP)
  size_t
  nout() const
  {
    return 1;
  }
  //! @brief Stamp of the content (mc::ffhome_uid), kept by the copies
  size_t
  uid() const
  {
    return _uid;
  }

  //! @brief Value at the packed entries x, in the arithmetic of x: LDL^T
  //! factorization
  template <typename U>
  void
  eval(U const* x, U* y) const
  {
    if constexpr (MAP::FACTOR)
    {
      std::vector<U> d, L;
      if (_n) _ldl(x, d, L);
      y[0] = _map()._generic(d, L);
    }
    else
      _unavailable("eval");
  }

  //! @brief Value in double precision: NaN off the domain
  void
  eval(double const* x, double* y) const
  {
    y[0] = _map()._value(x, nullptr);
  }

  //! @brief Value with forward derivatives: the value and the packed gradient
  //! in double precision, combined with the derivatives of the entries
  void eval(FADType<double> const* x, FADType<double>* y) const;

  //! @brief Interval bounds, on a box shown to be positive definite
  void
  eval(T const* x, T* y) const
  {
    Box b;
    _box(x, b);
    y[0] = _map()._bounds(x, b);
  }

  //! @brief McCormick relaxations: on the exact side, the tangent at a
  //! reference point; on the other, the tangent of the alphaBB estimator or the
  //! interval bound; each composed with the relaxations of the entries
  void eval(McCormick<T> const* x, McCormick<T>* y) const;

  //! @brief Spectral bounds: interval bounds of the value and the gradient, and
  //! the spectrum of the Hessian from those of the map and of the entries
  void eval(Specbnd<T> const* x, Specbnd<T>* y) const;

  //! @brief Polyhedral image through the expression tree of the LDL^T
  //! factorization: an auxiliary variable for each pivot and factor
  void
  eval(PolVar<T> const* x, PolVar<T>* y)
  {
    _set_dag();
    _dag->eval(_codelist, _wkPOL, _varout.size(), _varout.data(), y,
               _varin.size(), _varin.data(), x);
  }

  //! @brief Contract the bounds x on the entries and y on the value: false if
  //! no matrix in x has its value in y
  bool reval(T* x, T* y) const;

  //! @brief Jacobian (the packed gradient) at x in the arithmetic of x, and the
  //! value in y if given: LDL^T factorization
  template <typename U>
  void
  grad(U const* x, U* J, U* y = nullptr) const
  {
    if constexpr (MAP::FACTOR)
    {
      std::vector<U> d, L;
      if (_n) _ldl(x, d, L);
      if (y) y[0] = _map()._generic(d, L);
      if (_n) _map()._generic_grad(d, L, J);
    }
    else
      _unavailable("grad");
  }

  //! @brief Jacobian in double precision, and the value in y if given
  void
  grad(double const* x, double* J, double* y = nullptr) const
  {
    double const f = _map()._value(x, J);
    if (y) y[0] = f;
  }

  //! @brief Interval bounds of the Jacobian, and of the value in y if given
  void
  grad(T const* x, T* J, T* y = nullptr) const
  {
    Box b;
    _box(x, b);
    if (y) y[0] = _map()._bounds(x, b);
    _map()._grad_bounds(x, b, J);
  }

  //! @brief Directional derivative along dx, and the value in y if given
  template <typename U>
  void
  tang(U const* x, U const* dx, U* dy, U* y = nullptr) const
  {
    size_t const m = nvar();
    if (!m)
    {
      dy[0] = 0.;
      if (y) grad(x, static_cast<U*>(nullptr), y);
      return;
    }
    std::vector<U> G(m);
    grad(x, G.data(), y);
    U s = G[0] * dx[0];
    for (size_t k = 1; k < m; ++k) s = s + G[k] * dx[k];
    dy[0] = s;
  }

  //! @brief Product of the transposed Jacobian with the weight ay of the
  //! value, and the value in y if given
  template <typename U>
  void
  adj(U const* x, U const* ay, U* ax, U* y = nullptr) const
  {
    size_t const m = nvar();
    if (!m)
    {
      if (y) grad(x, static_cast<U*>(nullptr), y);
      return;
    }
    std::vector<U> G(m);
    grad(x, G.data(), y);
    for (size_t k = 0; k < m; ++k) ax[k] = ay[0] * G[k];
  }

  //! @brief Variables of the expression tree: the packed entries
  std::vector<FFVar> const&
  varin()
  {
    _set_dag();
    return _varin;
  }
  //! @brief Dependent of the expression tree
  std::vector<FFVar> const&
  varout()
  {
    _set_dag();
    return _varout;
  }
  //! @brief Expression tree of the LDL^T factorization
  FFGraph*
  dag()
  {
    _set_dag();
    return _dag;
  }
};

////////////////////////////////////////////////////////////////////////

template <typename T, typename MAP>
template <typename U>
inline bool
SymMatMap<T, MAP>::_ldl(U const* x, std::vector<U>& d, std::vector<U>& L) const
{
  size_t const n = _n;
  d.resize(n);
  L.resize(n * n);
  std::vector<U> u(n * n);  // u_ik = l_ik d_k, i > k
  for (size_t k = 0; k < n; ++k)
  {
    U s = x[_pos(k, k)];
    for (size_t j = 0; j < k; ++j) s = s - L[k * n + j] * u[k * n + j];
    if constexpr (std::is_same<U, T>::value)
      if (!(Op<T>::l(s) > 0.)) return false;
    d[k] = s;
    for (size_t i = k + 1; i < n; ++i)
    {
      U t = x[_pos(k, i)];
      for (size_t j = 0; j < k; ++j) t = t - L[i * n + j] * u[k * n + j];
      u[i * n + k] = t;
      L[i * n + k] = t / d[k];
    }
  }
  return true;
}

template <typename T, typename MAP>
template <typename U>
inline void
SymMatMap<T, MAP>::_ldl_w(std::vector<U> const& L, std::vector<U>& W) const
{
  // W = inv(L), unit lower: W_ij = -l_ij - sum_{j<k<i} l_ik W_kj
  size_t const n = _n;
  W.resize(n * n);
  for (size_t i = 1; i < n; ++i)
    for (size_t j = i; j-- > 0;)
    {
      U w = -L[i * n + j];
      for (size_t k = j + 1; k < i; ++k) w = w - L[i * n + k] * W[k * n + j];
      W[i * n + j] = w;
    }
}

template <typename T, typename MAP>
template <typename U>
inline void
SymMatMap<T, MAP>::_ldl_inv(std::vector<U> const& d, std::vector<U> const& L,
                            std::vector<U>& Ai) const
{
  // inv(A) = W^T inv(D) W: (inv A)_ij = sum_{k >= max(i,j)} W_ki W_kj / d_k, W_kk = 1
  size_t const n = _n;
  std::vector<U> W;
  _ldl_w(L, W);
  Ai.resize(n * n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j)
    {
      U s = (i == j) ? U(1. / d[j]) : U(W[j * n + i] / d[j]);
      for (size_t k = j + 1; k < n; ++k)
        s = s + W[k * n + i] * W[k * n + j] / d[k];
      Ai[i * n + j] = s;
      if (i != j) Ai[j * n + i] = s;
    }
}

template <typename T, typename MAP>
inline void
SymMatMap<T, MAP>::_box(T const* x, Box& b) const
{
  size_t const n = _n, m = nvar();
  b.c.resize(m);
  b.r.resize(m);
  for (size_t k = 0; k < m; ++k)
  {
    b.c[k] = Op<T>::mid(x[k]);
    b.r[k] = 0.5 * Op<T>::diam(x[k]);
  }
  SymMat::unpack(n, b.c.data(), b.Ac);
  SymMat::unpack(n, b.r.data(), b.R);
  b.eb   = SymMat::eigbnd(n, b.Ac, b.R, options.MAXHERTZ);
  b.chol = false;
  if constexpr (!MAP::FACTOR) return;  // defined on every symmetric matrix
  if (n && (options.CHOLESKY || !(b.eb.lmin > 0.)))
  {
    try
    {
      b.chol = _ldl(x, b.d, b.L);
    }
    catch (...)
    {
      b.chol = false;
    }
  }
  if (n && !b.chol && !(b.eb.lmin > 0.))
    throw std::runtime_error(
        "mc::" + MAP::tag() + " ** Box of " + std::to_string(n) + "-by-" +
        std::to_string(n) +
        " matrices not shown to be positive definite: lower bound " +
        std::to_string(b.eb.lmin) + " on the smallest eigenvalue\n");
}

template <typename T, typename MAP>
inline void
SymMatMap<T, MAP>::eval(FADType<double> const* x, FADType<double>* y) const
{
  size_t const m = nvar();
  if (!m)
  {
    y[0] = _map()._value(nullptr, nullptr);
    return;
  }
  std::vector<double> xv(m), g(m);
  for (size_t k = 0; k < m; ++k) xv[k] = x[k].x();
  double const f    = _map()._value(xv.data(), g.data());
  FADType<double> r = (x[0] - xv[0]) * g[0];
  for (size_t k = 1; k < m; ++k) r = r + (x[k] - xv[k]) * g[k];
  y[0] = r + f;
}

template <typename T, typename MAP>
inline void
SymMatMap<T, MAP>::eval(McCormick<T> const* x, McCormick<T>* y) const
{
  size_t const m = nvar();
  if (!m)
  {
    y[0] = _map()._value(nullptr, nullptr);
    return;
  }
  std::vector<T> I(m);
  for (size_t k = 0; k < m; ++k) I[k] = x[k].I();
  Box b;
  _box(I.data(), b);
  T const B   = _map()._bounds(I.data(), b);
  unsigned ns = 0;
  for (size_t k = 0; k < m; ++k) ns = std::max(ns, x[k].nsub());

  // reference point: the middle of the relaxations of the entries
  std::vector<double> z0(m), zl(m), zu(m), g(m);
  for (size_t k = 0; k < m; ++k)
  {
    zl[k] = Op<T>::l(I[k]);
    zu[k] = Op<T>::u(I[k]);
    z0[k] = std::min(zu[k], std::max(zl[k], 0.5 * (x[k].cv() + x[k].cc())));
  }
  double const f0 = _map()._value(z0.data(), g.data());

  // affine estimator f + sum_k c_k (z_k - z0_k) composed with the relaxations of the entries, below
  // (lower = true: the convex relaxation of an entry where c_k >= 0, its concave one otherwise) or above
  auto compose = [&](double f, std::vector<double> const& c, bool const lower,
                     std::vector<double>& sub)
  {
    sub.assign(ns, 0.);
    for (size_t k = 0; k < m; ++k)
    {
      bool const cv = (c[k] >= 0.) == lower;
      f += c[k] * ((cv ? x[k].cv() : x[k].cc()) - z0[k]);
      if (x[k].nsub() == ns)
        for (unsigned i = 0; i < ns; ++i)
          sub[i] += c[k] * (cv ? x[k].cvsub(i) : x[k].ccsub(i));
    }
    return f;
  };

  double cv = Op<T>::l(B), cc = Op<T>::u(B);
  std::vector<double> cvsub(ns, 0.), ccsub(ns, 0.), tsub;
  if (std::isfinite(f0))
  {
    // the exact side: the tangent at z0, valid on the positive-definite cone
    double const ft = compose(f0, g, MAP::CONVEX, tsub);
    if (MAP::CONVEX && ft > cv)
    {
      cv    = ft;
      cvsub = tsub;
    }
    else if (!MAP::CONVEX && ft < cc)
    {
      cc    = ft;
      ccsub = tsub;
    }
    // the other side: the tangent at z0 of the alphaBB estimator f + s gamma sum_k (z_k - zl_k)(zu_k - z_k),
    // s = +1 above a convex map, -1 below a concave one, gamma half the largest eigenvalue of the Hessian
    // of the opposite sign
    auto const h       = _map()._hessian(b.eb);
    double const s     = MAP::CONVEX ? 1. : -1.;
    double const gamma = MAP::CONVEX ? 0.5 * h.second : -0.5 * h.first;
    if (std::isfinite(gamma) && gamma >= 0.)
    {
      double fa = f0;
      std::vector<double> ga(m);
      for (size_t k = 0; k < m; ++k)
      {
        fa += s * gamma * (z0[k] - zl[k]) * (zu[k] - z0[k]);
        ga[k] = g[k] + s * gamma * (zl[k] + zu[k] - 2. * z0[k]);
      }
      double const fo = compose(fa, ga, !MAP::CONVEX, tsub);
      if (!MAP::CONVEX && fo > cv)
      {
        cv    = fo;
        cvsub = tsub;
      }
      else if (MAP::CONVEX && fo < cc)
      {
        cc    = fo;
        ccsub = tsub;
      }
    }
  }
  McCormick<T> z(B, std::min(cv, Op<T>::u(B)), std::max(cc, Op<T>::l(B)));
  if (ns) z.sub(ns, cvsub.data(), ccsub.data());
  y[0] = z.cut();
}

template <typename T, typename MAP>
inline void
SymMatMap<T, MAP>::eval(Specbnd<T> const* x, Specbnd<T>* y) const
{
  size_t const m = nvar();
  if (!m)
  {
    y[0] = _map()._value(nullptr, nullptr);
    return;
  }
  std::vector<T> I(m), G(m);
  for (size_t k = 0; k < m; ++k) I[k] = x[k].I();
  Box b;
  _box(I.data(), b);
  T const B = _map()._bounds(I.data(), b);
  _map()._grad_bounds(I.data(), b, G.data());

  unsigned nx = 0;
  std::set<unsigned> D;
  for (size_t k = 0; k < m; ++k)
  {
    nx = std::max(nx, x[k].n());
    D.insert(x[k].D().cbegin(), x[k].D().cend());
  }
  typename Specbnd<T>::FT FB(B);
  if (nx)
  {
    FB.diff(0, nx);
    for (unsigned i = 0; i < nx; ++i)
    {
      T s(0.);
      for (size_t k = 0; k < m; ++k)
        if (x[k].FI() && i < x[k].n()) s += G[k] * x[k].FI()[i];
      FB.d(i) = s;
    }
  }

  // Hessian J^T H J + sum_k G_k H_k, with H the Hessian of the map in the packed entries (spectrum in
  // [h.first, h.second]) and J the gradients of the entries: ||J||_2^2 bounded by min(||J||_F^2, ||J||_1
  // ||J||_inf); the spectrum of J^T H J is in [min(h.first,0), max(h.second,0)] ||J||_2^2
  double F2 = 0., n1 = 0.;
  std::vector<double> rows(nx, 0.);
  for (size_t k = 0; k < m; ++k)
  {
    if (!x[k].FI()) continue;
    double col = 0.;
    for (unsigned i = 0; i < x[k].n(); ++i)
    {
      double const a = std::max(std::fabs(Op<T>::l(x[k].FI()[i])),
                                std::fabs(Op<T>::u(x[k].FI()[i])));
      F2 += a * a;
      col += a;
      rows[i] += a;
    }
    n1 = std::max(n1, col);
  }
  double ninf = 0.;
  for (double const& a : rows) ninf = std::max(ninf, a);
  double const NJ = std::min(F2, n1 * ninf);
  T SI(0.);
  if (NJ > 0.)
  {
    auto const h = _map()._hessian(b.eb);
    SI           = T(std::min(h.first, 0.) * NJ, std::max(h.second, 0.) * NJ);
  }
  for (size_t k = 0; k < m; ++k)
    if (x[k].n()) SI += G[k] * x[k].SI();
  y[0].set(nx, D, D, FB, SI);
}

template <typename T, typename MAP>
inline bool
SymMatMap<T, MAP>::reval(T* x, T* y) const
{
  if (!options.REVAL || !_n) return true;
  Box b;
  try
  {
    _box(x, b);
  }
  catch (...)
  {
    return true;  // nothing to contract on a box not shown to be positive
                  // definite
  }
  if (!Op<T>::inter(y[0], y[0], _map()._bounds(x, b))) return false;
  return _map()._reval(x, y[0]);
}

template <typename T, typename MAP>
inline void
SymMatMap<T, MAP>::_set_dag()
{
  if (_dag) return;
  if constexpr (!MAP::FACTOR) _unavailable("dag");
  _dag   = new FFGraph;
  _varin = _dag->add_vars(nvar(), "A");
  FFVar f(0.);
  eval(_varin.data(), &f);
  _varout.assign(1, f);
  _codelist.clear();
}

//! @brief C++ class for the logarithm of the determinant of a positive-definite
//! matrix as a map of its packed entries, for the external operation mc::FFLogDet
////////////////////////////////////////////////////////////////////////
//! mc::LogDet is the log-determinant of a symmetric positive-definite n-by-n
//! matrix as a function of the n(n+1)/2 entries of its upper triangle, row by
//! row: mc::SymMatMap, concave. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class LogDet
    ////////////////////////////////////////////////////////////////////////
    : public SymMatMap<T, LogDet<T>>
{
  typedef SymMatMap<T, LogDet<T>> t_Base;
  friend class SymMatMap<T, LogDet<T>>;
  using t_Base::_n;
  using t_Base::_pos;
  typedef typename t_Base::Box Box;

  //! @brief Concave
  static constexpr bool CONVEX = false;
  //! @brief A function of the LDL^T factors
  static constexpr bool FACTOR = true;

  //! @brief Sum of the logarithms of the pivots
  template <typename U>
  U
  _generic(std::vector<U> const& d, std::vector<U> const&) const
  {
    if (!_n) return U(0.);
    U s = log(d[0]);
    for (size_t k = 1; k < _n; ++k) s = s + log(d[k]);
    return s;
  }

  //! @brief The inverse, its off-diagonal entries doubled
  template <typename U>
  void
  _generic_grad(std::vector<U> const& d, std::vector<U> const& L, U* J) const
  {
    std::vector<U> Ai;
    this->_ldl_inv(d, L, Ai);
    for (size_t i = 0; i < _n; ++i)
      for (size_t j = i; j < _n; ++j)
        J[_pos(i, j)] = (i == j) ? Ai[i * _n + i] : 2. * Ai[i * _n + j];
  }

  //! @brief Value and packed gradient in double precision
  double _value(double const* x, double* g) const;

  //! @brief Interval bounds: interval LDL^T factorization, Hadamard's
  //! inequality, centred forms and eigenvalue bound, intersected
  T _bounds(T const* x, Box const& b) const;

  //! @brief Interval bounds of the packed gradient
  void _grad_bounds(T const* x, Box const& b, T* J) const;

  //! @brief Spectrum of the Hessian in the packed entries: [-2/lmin^2, -1/lmax^2]
  std::pair<double, double>
  _hessian(SymMat::EigBounds const& eb) const
  {
    if (!(eb.lmin > 0.)) return {-std::numeric_limits<double>::infinity(), 0.};
    return {-2. / (eb.lmin * eb.lmin), -1. / (eb.lmax * eb.lmax)};
  }

  //! @brief Hadamard's inequality: log a_jj >= y_L - sum_{i != j} log a_ii^U
  bool _reval(T* x, T const& y) const;

 public:
  //! @brief Constructor for an n-by-n matrix
  explicit LogDet(size_t const n = 0) : t_Base(n) {}
  //! @brief Copy constructor
  LogDet(LogDet const& other) : t_Base(other) {}
  //! @brief Copy that reads its options from <a>popt</a>
  LogDet(LogDet const& other,
         std::shared_ptr<typename t_Base::Options> const& popt)
      : t_Base(other, popt)
  {
  }
  //! @brief Assignment operator
  LogDet&
  operator=(LogDet const& other)
  {
    t_Base::operator=(other);
    return *this;
  }
  //! @brief Name of the external operations on the map (mc::FFMAP)
  static std::string
  tag()
  {
    return "LOGDET";
  }
};

template <typename T>
inline double
LogDet<T>::_value(double const* x, double* g) const
{
  double f = 0.;
  std::vector<double> Ai;
  if (!SymMat::spd_inverse(_n, x, Ai, &f))
  {
    if (g)
      std::fill(g, g + this->nvar(), std::numeric_limits<double>::quiet_NaN());
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (g)
    for (size_t i = 0; i < _n; ++i)
      for (size_t j = i; j < _n; ++j)
        g[_pos(i, j)] = (i == j ? 1. : 2.) * Ai[i * _n + j];
  return f;
}

template <typename T>
inline T
LogDet<T>::_bounds(T const* x, Box const& b) const
{
  size_t const n = _n, m = this->nvar();
  if (!n) return T(0.);
  double lo = -std::numeric_limits<double>::infinity(), hi = 0.;
  // Hadamard's inequality
  for (size_t i = 0; i < n; ++i) hi += std::log(Op<T>::u(x[_pos(i, i)]));
  // interval LDL^T factorization
  if (b.chol)
  {
    T f(0.);
    for (size_t k = 0; k < n; ++k) f += Op<T>::log(b.d[k]);
    lo = std::max(lo, Op<T>::l(f));
    hi = std::min(hi, Op<T>::u(f));
  }
  // smallest eigenvalue
  if (b.eb.lmin > 0.)
    lo = std::max(lo, static_cast<double>(n) * std::log(b.eb.lmin));
  // centred forms at the midpoint: the tangent above (concavity); below, the second-order Taylor bound,
  // the Hessian -tr(A^-1 H A^-1 H) >= -||H||_F^2 / lmin^2
  if (this->options.CENTRED)
  {
    std::vector<double> gc(m);
    double const fc = _value(b.c.data(), gc.data());
    if (std::isfinite(fc))
    {
      double s = 0.;
      for (size_t k = 0; k < m; ++k) s += std::fabs(gc[k]) * b.r[k];
      hi = std::min(hi, fc + s);
      if (b.eb.lmin > 0.)
      {
        double RF2 = 0.;
        for (double const& rij : b.R) RF2 += rij * rij;
        lo = std::max(lo, fc - s - RF2 / (2. * b.eb.lmin * b.eb.lmin));
      }
    }
  }
  return T(std::min(lo, hi), std::max(lo, hi));
}

template <typename T>
inline void
LogDet<T>::_grad_bounds(T const* x, Box const& b, T* J) const
{
  size_t const n = _n, m = this->nvar();
  // (inv A)_ii in [1/a_ii, 1/lmin], |(inv A)_ij| <= 1/lmin
  bool const eig = b.eb.lmin > 0.;
  if (eig)
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i; j < n; ++j)
        J[_pos(i, j)] = (i == j)
                            ? T(1. / Op<T>::u(x[_pos(i, i)]), 1. / b.eb.lmin)
                            : T(-2. / b.eb.lmin, 2. / b.eb.lmin);
  if (!b.chol) return;
  std::vector<T> G(m);
  try
  {
    _generic_grad(b.d, b.L, G.data());
  }
  catch (...)
  {
    return;
  }
  for (size_t k = 0; k < m; ++k)
    if (!eig || !Op<T>::inter(J[k], J[k], G[k])) J[k] = G[k];
}

template <typename T>
inline bool
LogDet<T>::_reval(T* x, T const& y) const
{
  double su = 0.;
  for (size_t i = 0; i < _n; ++i) su += std::log(Op<T>::u(x[_pos(i, i)]));
  for (size_t j = 0; j < _n; ++j)
  {
    T& ajj          = x[_pos(j, j)];
    double const lb = std::exp(Op<T>::l(y) - (su - std::log(Op<T>::u(ajj))));
    if (lb > Op<T>::u(ajj)) return false;
    if (lb > Op<T>::l(ajj)) ajj = T(lb, Op<T>::u(ajj));
  }
  return true;
}

//! @brief C++ class for the trace of the inverse of a positive-definite matrix
//! as a map of its packed entries, for the external operation mc::FFTrInv
////////////////////////////////////////////////////////////////////////
//! mc::TrInv is the trace of the inverse of a symmetric positive-definite
//! n-by-n matrix as a function of the n(n+1)/2 entries of its upper triangle,
//! row by row: mc::SymMatMap, convex. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class TrInv
    ////////////////////////////////////////////////////////////////////////
    : public SymMatMap<T, TrInv<T>>
{
  typedef SymMatMap<T, TrInv<T>> t_Base;
  friend class SymMatMap<T, TrInv<T>>;
  using t_Base::_n;
  using t_Base::_pos;
  typedef typename t_Base::Box Box;

  //! @brief Convex
  static constexpr bool CONVEX = true;
  //! @brief A function of the LDL^T factors
  static constexpr bool FACTOR = true;

  //! @brief tr inv(A) = sum_k (1 + sum_{i<k} w_ki^2) / d_k, with W = inv(L)
  template <typename U>
  U
  _generic(std::vector<U> const& d, std::vector<U> const& L) const
  {
    if (!_n) return U(0.);
    std::vector<U> W;
    this->_ldl_w(L, W);
    U t;
    for (size_t k = 0; k < _n; ++k)
    {
      U s(1.);
      for (size_t i = 0; i < k; ++i)
      {
        if constexpr (std::is_same<U, T>::value)
          s = s + Op<T>::sqr(W[k * _n + i]);
        else
          s = s + sqr(W[k * _n + i]);
      }
      t = k ? t + s / d[k] : s / d[k];
    }
    return t;
  }

  //! @brief Minus the square of the inverse, its off-diagonal entries doubled
  template <typename U>
  void
  _generic_grad(std::vector<U> const& d, std::vector<U> const& L, U* J) const
  {
    std::vector<U> Ai;
    this->_ldl_inv(d, L, Ai);
    for (size_t i = 0; i < _n; ++i)
      for (size_t j = i; j < _n; ++j)
      {
        U s = Ai[i * _n] * Ai[j * _n];
        for (size_t k = 1; k < _n; ++k) s = s + Ai[i * _n + k] * Ai[j * _n + k];
        J[_pos(i, j)] = (i == j) ? -s : -2. * s;
      }
  }

  //! @brief Value and packed gradient in double precision
  double _value(double const* x, double* g) const;

  //! @brief Interval bounds: interval LDL^T factorization, diagonal and
  //! eigenvalue bounds, centred forms, intersected
  T _bounds(T const* x, Box const& b) const;

  //! @brief Interval bounds of the packed gradient
  void _grad_bounds(T const* x, Box const& b, T* J) const;

  //! @brief Spectrum of the Hessian in the packed entries: [2/lmax^3, 4/lmin^3]
  std::pair<double, double>
  _hessian(SymMat::EigBounds const& eb) const
  {
    if (!(eb.lmin > 0.)) return {0., std::numeric_limits<double>::infinity()};
    return {2. / (eb.lmax * eb.lmax * eb.lmax),
            4. / (eb.lmin * eb.lmin * eb.lmin)};
  }

  //! @brief tr inv(A) >= sum_i 1/a_ii: 1/a_jj <= y_U - sum_{i != j} 1/a_ii^U
  bool _reval(T* x, T const& y) const;

 public:
  //! @brief Constructor for an n-by-n matrix
  explicit TrInv(size_t const n = 0) : t_Base(n) {}
  //! @brief Copy constructor
  TrInv(TrInv const& other) : t_Base(other) {}
  //! @brief Copy that reads its options from <a>popt</a>
  TrInv(TrInv const& other,
        std::shared_ptr<typename t_Base::Options> const& popt)
      : t_Base(other, popt)
  {
  }
  //! @brief Assignment operator
  TrInv&
  operator=(TrInv const& other)
  {
    t_Base::operator=(other);
    return *this;
  }
  //! @brief Name of the external operations on the map (mc::FFMAP)
  static std::string
  tag()
  {
    return "TRINV";
  }
};

template <typename T>
inline double
TrInv<T>::_value(double const* x, double* g) const
{
  std::vector<double> Ai;
  if (!SymMat::spd_inverse(_n, x, Ai))
  {
    if (g)
      std::fill(g, g + this->nvar(), std::numeric_limits<double>::quiet_NaN());
    return std::numeric_limits<double>::quiet_NaN();
  }
  double t = 0.;
  for (size_t i = 0; i < _n; ++i) t += Ai[i * _n + i];
  if (g)
    for (size_t i = 0; i < _n; ++i)
      for (size_t j = i; j < _n; ++j)
      {
        double s = 0.;
        for (size_t k = 0; k < _n; ++k) s += Ai[i * _n + k] * Ai[k * _n + j];
        g[_pos(i, j)] = (i == j ? -1. : -2.) * s;
      }
  return t;
}

template <typename T>
inline T
TrInv<T>::_bounds(T const* x, Box const& b) const
{
  size_t const n = _n, m = this->nvar();
  if (!n) return T(0.);
  double lo = 0., hi = std::numeric_limits<double>::infinity();
  // (inv A)_ii >= 1/a_ii, and the smallest eigenvalue
  for (size_t i = 0; i < n; ++i) lo += 1. / Op<T>::u(x[_pos(i, i)]);
  if (b.eb.lmin > 0.) hi = static_cast<double>(n) / b.eb.lmin;
  // interval LDL^T factorization
  if (b.chol)
  {
    T f;
    try
    {
      f  = _generic(b.d, b.L);
      lo = std::max(lo, Op<T>::l(f));
      hi = std::min(hi, Op<T>::u(f));
    }
    catch (...)
    {
    }
  }
  // centred forms at the midpoint: the tangent below (convexity); above, the second-order Taylor bound,
  // the Hessian 2 tr(A^-1 H A^-1 H A^-1) <= 2 ||H||_F^2 / lmin^3
  if (this->options.CENTRED)
  {
    std::vector<double> gc(m);
    double const fc = _value(b.c.data(), gc.data());
    if (std::isfinite(fc))
    {
      double s = 0.;
      for (size_t k = 0; k < m; ++k) s += std::fabs(gc[k]) * b.r[k];
      lo = std::max(lo, fc - s);
      if (b.eb.lmin > 0.)
      {
        double RF2 = 0.;
        for (double const& rij : b.R) RF2 += rij * rij;
        hi = std::min(hi, fc + s + RF2 / (b.eb.lmin * b.eb.lmin * b.eb.lmin));
      }
    }
  }
  return T(std::min(lo, hi), std::max(lo, hi));
}

template <typename T>
inline void
TrInv<T>::_grad_bounds(T const* x, Box const& b, T* J) const
{
  size_t const n = _n, m = this->nvar();
  // (inv A)^2_ii in [1/a_ii^2, 1/lmin^2], |(inv A)^2_ij| <= 1/lmin^2
  bool const eig = b.eb.lmin > 0.;
  if (eig)
  {
    double const l2 = 1. / (b.eb.lmin * b.eb.lmin);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i; j < n; ++j)
      {
        double const aii = Op<T>::u(x[_pos(i, i)]);
        J[_pos(i, j)] =
            (i == j) ? T(-l2, -1. / (aii * aii)) : T(-2. * l2, 2. * l2);
      }
  }
  if (!b.chol) return;
  std::vector<T> G(m);
  try
  {
    _generic_grad(b.d, b.L, G.data());
  }
  catch (...)
  {
    return;
  }
  for (size_t k = 0; k < m; ++k)
    if (!eig || !Op<T>::inter(J[k], J[k], G[k])) J[k] = G[k];
}

template <typename T>
inline bool
TrInv<T>::_reval(T* x, T const& y) const
{
  double su = 0.;
  for (size_t i = 0; i < _n; ++i) su += 1. / Op<T>::u(x[_pos(i, i)]);
  for (size_t j = 0; j < _n; ++j)
  {
    T& ajj         = x[_pos(j, j)];
    double const s = Op<T>::u(y) - (su - 1. / Op<T>::u(ajj));
    if (!(s > 0.)) return false;
    double const lb = 1. / s;
    if (lb > Op<T>::u(ajj)) return false;
    if (lb > Op<T>::l(ajj)) ajj = T(lb, Op<T>::u(ajj));
  }
  return true;
}

//! @brief C++ base class template for the extreme eigenvalues of a symmetric
//! matrix as maps of its packed entries
////////////////////////////////////////////////////////////////////////
//! mc::SymEigMap is the largest eigenvalue (MAX) or the smallest one of a
//! symmetric n-by-n matrix as a function of the n(n+1)/2 entries of its upper
//! triangle, row by row: mc::SymMatMap, convex (MAX) or concave, defined on
//! every symmetric matrix, and without expression in the other arithmetics of
//! MC++ (no FACTOR). See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T, typename MAP, bool MAX>
class SymEigMap
    ////////////////////////////////////////////////////////////////////////
    : public SymMatMap<T, MAP>
{
  friend class SymMatMap<T, MAP>;

 protected:
  typedef SymMatMap<T, MAP> t_Base;
  using t_Base::_n;
  using t_Base::_pos;
  typedef typename t_Base::Box Box;

  //! @brief Convex for the largest eigenvalue, concave for the smallest
  static constexpr bool CONVEX = MAX;
  //! @brief Not a function of the LDL^T factors: defined on every symmetric matrix
  static constexpr bool FACTOR = false;

  //! @brief The extreme eigenvalue of the full matrix A, its unit eigenvector in v if given, and the gap
  //! to the next eigenvalue in gap if given (infinite for n = 1)
  double
  _extreme(std::vector<double> const& A, std::vector<double>* v = nullptr,
           double* gap = nullptr) const
  {
    std::vector<double> w, V;
    SymMat::eig(_n, A, w, v ? &V : nullptr);
    size_t const k = MAX ? _n - 1 : 0;
    if (v)
    {
      v->resize(_n);
      for (size_t i = 0; i < _n; ++i) (*v)[i] = V[i * _n + k];
    }
    if (gap)
      *gap = _n < 2 ? std::numeric_limits<double>::infinity()
                    : (MAX ? w[_n - 1] - w[_n - 2] : w[1] - w[0]);
    return w[k];
  }

  //! @brief Value and packed gradient -- v v^T, its off-diagonal entries doubled, for the unit eigenvector
  //! v: a subgradient where the eigenvalue is multiple -- in double precision
  double
  _value(double const* x, double* g) const
  {
    if (!_n) return 0.;
    size_t const m = this->nvar();
    for (size_t k = 0; k < m; ++k)
      if (!std::isfinite(x[k]))
      {
        if (g) std::fill(g, g + m, std::numeric_limits<double>::quiet_NaN());
        return std::numeric_limits<double>::quiet_NaN();
      }
    std::vector<double> A, v;
    SymMat::unpack(_n, x, A);
    double const f = _extreme(A, g ? &v : nullptr);
    if (g)
      for (size_t i = 0; i < _n; ++i)
        for (size_t j = i; j < _n; ++j)
          g[_pos(i, j)] = (i == j ? 1. : 2.) * v[i] * v[j];
    return f;
  }

  //! @brief Interval bounds: on the far side, those on the eigenvalues of the interval matrix (exact with
  //! Hertz's method); on the near side, the best of Weyl's inequality, the diagonal entries and, with
  //! CENTRED, the tangent at the midpoint -- for MAX, lambda_max(A) >= v^T A v >= lambda_max(A_c) -
  //! |v|^T R |v| with v the eigenvector at the midpoint
  T
  _bounds(T const* x, Box const& b) const
  {
    if (!_n) return T(0.);
    std::vector<double> v;
    double const fc = _extreme(b.Ac, &v);
    if (MAX)
    {
      double lo = fc - b.eb.rho;
      for (size_t i = 0; i < _n; ++i)
        lo = std::max(lo, Op<T>::l(x[_pos(i, i)]));
      if (this->options.CENTRED)
      {
        double s = 0.;
        for (size_t i = 0; i < _n; ++i)
          for (size_t j = i; j < _n; ++j)
            s += (i == j ? 1. : 2.) * std::fabs(v[i] * v[j]) * b.r[_pos(i, j)];
        lo = std::max(lo, fc - s);
      }
      return T(std::min(lo, b.eb.lmax), std::max(lo, b.eb.lmax));
    }
    double hi = fc + b.eb.rho;
    for (size_t i = 0; i < _n; ++i) hi = std::min(hi, Op<T>::u(x[_pos(i, i)]));
    if (this->options.CENTRED)
    {
      double s = 0.;
      for (size_t i = 0; i < _n; ++i)
        for (size_t j = i; j < _n; ++j)
          s += (i == j ? 1. : 2.) * std::fabs(v[i] * v[j]) * b.r[_pos(i, j)];
      hi = std::min(hi, fc + s);
    }
    return T(std::min(b.eb.lmin, hi), std::max(b.eb.lmin, hi));
  }

  //! @brief Interval bounds of the packed gradient v v^T: entries in [0,1] on the diagonal and [-1,1] off
  //! it (doubled), and, where the gap g of the midpoint exceeds the spectral radius rho of the radius
  //! matrix, within sin(theta) <= rho / (g - rho) of those at the midpoint (Davis-Kahan)
  void
  _grad_bounds(T const* x, Box const& b, T* J) const
  {
    (void)x;
    if (!_n) return;
    std::vector<double> v;
    double gap;
    _extreme(b.Ac, &v, &gap);
    double const s =
        gap > b.eb.rho ? std::min(1., b.eb.rho / (gap - b.eb.rho)) : 1.;
    for (size_t i = 0; i < _n; ++i)
      for (size_t j = i; j < _n; ++j)
      {
        double const c = i == j ? 1. : 2., p = v[i] * v[j];
        double const lo = i == j ? std::max(0., p - s) : std::max(-0.5, p - s);
        double const hi = i == j ? std::min(1., p + s) : std::min(0.5, p + s);
        J[_pos(i, j)]   = T(c * lo, c * hi);
      }
  }

  //! @brief Spectrum of the Hessian in the packed entries, where the extreme eigenvalue is simple on the
  //! box -- its gap at least that of the midpoint minus twice the spectral radius of the radius matrix
  //! (Weyl): [0, 4/gap] for MAX, [-4/gap, 0] otherwise; unbounded without such a gap
  std::pair<double, double>
  _hessian(SymMat::EigBounds const& eb) const
  {
    double const g   = (MAX ? eb.gapmax : eb.gapmin) - 2. * eb.rho;
    double const inf = std::numeric_limits<double>::infinity();
    double const h   = g > 0. ? 4. / g : inf;
    return MAX ? std::make_pair(0., h) : std::make_pair(-h, 0.);
  }

  //! @brief The diagonal entries lie within the extreme eigenvalues: a_ii <= y_U for MAX, a_ii >= y_L
  //! otherwise
  bool
  _reval(T* x, T const& y) const
  {
    for (size_t i = 0; i < _n; ++i)
    {
      T& aii = x[_pos(i, i)];
      if (MAX)
      {
        if (Op<T>::l(aii) > Op<T>::u(y)) return false;
        if (Op<T>::u(aii) > Op<T>::u(y)) aii = T(Op<T>::l(aii), Op<T>::u(y));
      }
      else
      {
        if (Op<T>::u(aii) < Op<T>::l(y)) return false;
        if (Op<T>::l(aii) < Op<T>::l(y)) aii = T(Op<T>::l(y), Op<T>::u(aii));
      }
    }
    return true;
  }

 public:
  //! @brief Constructor for an n-by-n matrix
  explicit SymEigMap(size_t const n = 0) : t_Base(n) {}
  //! @brief Copy constructor
  SymEigMap(SymEigMap const& other) : t_Base(other) {}
  //! @brief Copy that reads its options from <a>popt</a>
  SymEigMap(SymEigMap const& other,
            std::shared_ptr<typename t_Base::Options> const& popt)
      : t_Base(other, popt)
  {
  }
};

//! @brief C++ class for the largest eigenvalue of a symmetric matrix as a map
//! of its packed entries, for the external operation mc::FFEigMax
////////////////////////////////////////////////////////////////////////
//! mc::EigMax is the largest eigenvalue of a symmetric n-by-n matrix as a
//! function of the n(n+1)/2 entries of its upper triangle, row by row:
//! mc::SymEigMap, convex. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class EigMax
    ////////////////////////////////////////////////////////////////////////
    : public SymEigMap<T, EigMax<T>, true>
{
  typedef SymEigMap<T, EigMax<T>, true> t_Base;

 public:
  //! @brief Constructor for an n-by-n matrix
  explicit EigMax(size_t const n = 0) : t_Base(n) {}
  //! @brief Copy constructor
  EigMax(EigMax const& other) : t_Base(other) {}
  //! @brief Copy that reads its options from <a>popt</a>
  EigMax(EigMax const& other, std::shared_ptr<SymMat::Options> const& popt)
      : t_Base(other, popt)
  {
  }
  //! @brief Assignment operator
  EigMax&
  operator=(EigMax const& other)
  {
    t_Base::operator=(other);
    return *this;
  }
  //! @brief Name of the external operations on the map (mc::FFMAP)
  static std::string
  tag()
  {
    return "EIGMAX";
  }
};

//! @brief C++ class for the smallest eigenvalue of a symmetric matrix as a map
//! of its packed entries, for the external operation mc::FFEigMin
////////////////////////////////////////////////////////////////////////
//! mc::EigMin is the smallest eigenvalue of a symmetric n-by-n matrix as a
//! function of the n(n+1)/2 entries of its upper triangle, row by row:
//! mc::SymEigMap, concave. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class EigMin
    ////////////////////////////////////////////////////////////////////////
    : public SymEigMap<T, EigMin<T>, false>
{
  typedef SymEigMap<T, EigMin<T>, false> t_Base;

 public:
  //! @brief Constructor for an n-by-n matrix
  explicit EigMin(size_t const n = 0) : t_Base(n) {}
  //! @brief Copy constructor
  EigMin(EigMin const& other) : t_Base(other) {}
  //! @brief Copy that reads its options from <a>popt</a>
  EigMin(EigMin const& other, std::shared_ptr<SymMat::Options> const& popt)
      : t_Base(other, popt)
  {
  }
  //! @brief Assignment operator
  EigMin&
  operator=(EigMin const& other)
  {
    t_Base::operator=(other);
    return *this;
  }
  //! @brief Name of the external operations on the map (mc::FFMAP)
  static std::string
  tag()
  {
    return "EIGMIN";
  }
};

//! @brief Options of the operations on a log-determinant (mc::FFLogDet): those
//! of its relaxations (mc::FFEXTERN_OPTIONS), McCormick and spectral by default,
//! and those of the map (mc::SymMat::Options)
template <typename T>
struct FFEXTERN_OPTIONS<T, LogDet<T>> : public FFEXTERN_OPTIONS<T, void>,
                                        public SymMat::Options
{
  //! @brief Default constructor
  FFEXTERN_OPTIONS() { reset(); }
  //! @brief Reset options
  void
  reset()
  {
    FFEXTERN_OPTIONS<T, void>::reset();
    SymMat::Options::reset();
    this->RELAX = {FFEXTERN_OPTIONS<T, void>::MC,
                   FFEXTERN_OPTIONS<T, void>::SB};
  }
};

//! @brief Options of the operations on the trace of an inverse (mc::FFTrInv):
//! those of its relaxations (mc::FFEXTERN_OPTIONS), McCormick and spectral by
//! default, and those of the map (mc::SymMat::Options)
template <typename T>
struct FFEXTERN_OPTIONS<T, TrInv<T>> : public FFEXTERN_OPTIONS<T, void>,
                                       public SymMat::Options
{
  //! @brief Default constructor
  FFEXTERN_OPTIONS() { reset(); }
  //! @brief Reset options
  void
  reset()
  {
    FFEXTERN_OPTIONS<T, void>::reset();
    SymMat::Options::reset();
    this->RELAX = {FFEXTERN_OPTIONS<T, void>::MC,
                   FFEXTERN_OPTIONS<T, void>::SB};
  }
};

//! @brief Options of the operations on an extreme eigenvalue (mc::FFEigMax,
//! mc::FFEigMin): those of its relaxations (mc::FFEXTERN_OPTIONS), McCormick and
//! spectral by default, and those of the map (mc::SymMat::Options)
template <typename T>
struct FFEXTERN_OPTIONS<T, EigMax<T>> : public FFEXTERN_OPTIONS<T, void>,
                                        public SymMat::Options
{
  //! @brief Default constructor
  FFEXTERN_OPTIONS() { reset(); }
  //! @brief Reset options
  void
  reset()
  {
    FFEXTERN_OPTIONS<T, void>::reset();
    SymMat::Options::reset();
    this->RELAX = {FFEXTERN_OPTIONS<T, void>::MC,
                   FFEXTERN_OPTIONS<T, void>::SB};
  }
};

//! @brief Options of the operations on the smallest eigenvalue (mc::FFEigMin):
//! see FFEXTERN_OPTIONS<T, EigMax<T>>
template <typename T>
struct FFEXTERN_OPTIONS<T, EigMin<T>> : public FFEXTERN_OPTIONS<T, void>,
                                        public SymMat::Options
{
  //! @brief Default constructor
  FFEXTERN_OPTIONS() { reset(); }
  //! @brief Reset options
  void
  reset()
  {
    FFEXTERN_OPTIONS<T, void>::reset();
    SymMat::Options::reset();
    this->RELAX = {FFEXTERN_OPTIONS<T, void>::MC,
                   FFEXTERN_OPTIONS<T, void>::SB};
  }
};

//! @brief Copies of a map of a symmetric matrix for a DAG: the copy that a home
//! holds reads the options of that home (see mc::ffhome_traits)
template <typename MAP>
struct symmat_home_traits
{
  static std::shared_ptr<MAP>
  copy(MAP const& obj)
  {
    return std::make_shared<MAP>(obj);
  }
  template <typename OPT>
  static auto
  copy(MAP const& obj, std::shared_ptr<OPT> const& popt)
      -> decltype(std::shared_ptr<SymMat::Options>(popt),
                  std::shared_ptr<MAP>())
  {
    return std::make_shared<MAP>(obj, std::shared_ptr<SymMat::Options>(popt));
  }
};

//! @brief Copies of an mc::LogDet for a DAG (see mc::symmat_home_traits)
template <typename T>
struct ffhome_traits<LogDet<T>> : public symmat_home_traits<LogDet<T>>
{
};

//! @brief Copies of an mc::TrInv for a DAG (see mc::symmat_home_traits)
template <typename T>
struct ffhome_traits<TrInv<T>> : public symmat_home_traits<TrInv<T>>
{
};

//! @brief Copies of an mc::EigMax for a DAG (see mc::symmat_home_traits)
template <typename T>
struct ffhome_traits<EigMax<T>> : public symmat_home_traits<EigMax<T>>
{
};

//! @brief Copies of an mc::EigMin for a DAG (see mc::symmat_home_traits)
template <typename T>
struct ffhome_traits<EigMin<T>> : public symmat_home_traits<EigMin<T>>
{
};

//! @brief C++ class template for a function of a symmetric matrix as an
//! external DAG operation
////////////////////////////////////////////////////////////////////////
//! mc::FFSYMMAP is a function of a symmetric n-by-n matrix of DAG variables,
//! given by a triangle packed row by row, as an external operation: mc::FFMAP
//! on a map MAP of the packed upper triangle, which it keeps to itself -- one
//! map per size, shared by every handle, so that the function of the same
//! entries is one operation of a DAG. The lower triangle (LOWER) is reordered
//! into the upper one at the insertion. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T, typename MAP>
class FFSYMMAP
    ////////////////////////////////////////////////////////////////////////
    : public FFMAP<T, MAP>
{
  typedef FFMAP<T, MAP> t_Base;

  //! @brief The map of size n, for nVar = n(n+1)/2 operands
  static MAP*
  _map(size_t const nVar)
  {
    size_t const n = SymMat::size(nVar);
    if (!n)
      throw std::runtime_error("mc::FFSYMMAP ** " + std::to_string(nVar) +
                               " operands: the " + MAP::tag() +
                               " operation takes the n(n+1)/2 entries of a "
                               "triangle of a symmetric matrix, "
                               "row by row\n");
    static std::mutex mtx;
    static std::map<size_t, std::unique_ptr<MAP>> maps;
    std::lock_guard<std::mutex> lock(mtx);
    auto& pMap = maps[n];
    if (!pMap) pMap.reset(new MAP(n));
    return pMap.get();
  }

 public:
  //! @brief Layout of the operands: a triangle of the matrix, row by row
  enum LAYOUT
  {
    UPPER = 0,  //!< Upper triangle: a_00, a_01, ..., a_0(n-1), a_11, ...,
                //!< a_(n-1)(n-1)
    LOWER       //!< Lower triangle: a_00, a_10, a_11, a_20, ..., a_(n-1)(n-1)
  };

  //! @brief Options of the operation: those of its relaxations
  //! (mc::FFEXTERN_OPTIONS) and of the map
  typedef typename t_Base::Options Options;

  //! @brief Default constructor
  FFSYMMAP() : t_Base() {}

  //! @brief Copy constructor
  FFSYMMAP(FFSYMMAP<T, MAP> const& other) : t_Base(other) {}

  //! @brief Insert the function of the symmetric matrix with the nA entries pA
  //! of a triangle, row by row, in their DAG
  FFVar&
  operator()(size_t const nA, FFVar const* pA, LAYOUT const layout = UPPER)
  {
    MAP* pMap = _map(nA);
    if (layout == UPPER)
      return *t_Base::operator()(nA, pA, pMap, t_Base::COPY)[0];
    size_t const n = pMap->size();
    std::vector<FFVar> vA(nA);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i; j < n; ++j)
        vA[SymMat::pos(n, i, j)] = pA[SymMat::pos_lower(j, i)];
    return *t_Base::operator()(nA, vA.data(), pMap, t_Base::COPY)[0];
  }

  //! @brief Insert the function of the symmetric matrix with the entries vA of
  //! a triangle, row by row, in their DAG
  FFVar&
  operator()(std::vector<FFVar> const& vA, LAYOUT const layout = UPPER)
  {
    return (*this)(vA.size(), vA.data(), layout);
  }
};

//! @brief C++ class for the logarithm of the determinant of a positive-definite
//! matrix as an external DAG operation
////////////////////////////////////////////////////////////////////////
//! mc::FFLogDet is the log-determinant of a symmetric positive-definite n-by-n
//! matrix of DAG variables, given by a triangle packed row by row:
//! mc::FFSYMMAP on an mc::LogDet. Its options, mc::FFLogDet::options, are those
//! of the map alongside those of its relaxations. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T>
class FFLogDet
    ////////////////////////////////////////////////////////////////////////
    : public FFSYMMAP<T, LogDet<T>>
{
 public:
  //! @brief Default constructor
  FFLogDet() : FFSYMMAP<T, LogDet<T>>() {}

  //! @brief Copy constructor
  FFLogDet(FFLogDet<T> const& other) : FFSYMMAP<T, LogDet<T>>(other) {}
};

//! @brief C++ class for the trace of the inverse of a positive-definite matrix
//! as an external DAG operation
////////////////////////////////////////////////////////////////////////
//! mc::FFTrInv is the trace of the inverse of a symmetric positive-definite
//! n-by-n matrix of DAG variables, given by a triangle packed row by row:
//! mc::FFSYMMAP on an mc::TrInv. Its options, mc::FFTrInv::options, are those
//! of the map alongside those of its relaxations. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T>
class FFTrInv
    ////////////////////////////////////////////////////////////////////////
    : public FFSYMMAP<T, TrInv<T>>
{
 public:
  //! @brief Default constructor
  FFTrInv() : FFSYMMAP<T, TrInv<T>>() {}

  //! @brief Copy constructor
  FFTrInv(FFTrInv<T> const& other) : FFSYMMAP<T, TrInv<T>>(other) {}
};

//! @brief C++ class for the largest eigenvalue of a symmetric matrix as an
//! external DAG operation
////////////////////////////////////////////////////////////////////////
//! mc::FFEigMax is the largest eigenvalue of a symmetric n-by-n matrix of DAG
//! variables, given by a triangle packed row by row: mc::FFSYMMAP on an
//! mc::EigMax. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T>
class FFEigMax
    ////////////////////////////////////////////////////////////////////////
    : public FFSYMMAP<T, EigMax<T>>
{
 public:
  //! @brief Default constructor
  FFEigMax() : FFSYMMAP<T, EigMax<T>>() {}

  //! @brief Copy constructor
  FFEigMax(FFEigMax<T> const& other) : FFSYMMAP<T, EigMax<T>>(other) {}
};

//! @brief C++ class for the smallest eigenvalue of a symmetric matrix as an
//! external DAG operation
////////////////////////////////////////////////////////////////////////
//! mc::FFEigMin is the smallest eigenvalue of a symmetric n-by-n matrix of DAG
//! variables, given by a triangle packed row by row: mc::FFSYMMAP on an
//! mc::EigMin -- the criterion of E-optimal design. See \ref page_SYMMAT.
////////////////////////////////////////////////////////////////////////
template <typename T>
class FFEigMin
    ////////////////////////////////////////////////////////////////////////
    : public FFSYMMAP<T, EigMin<T>>
{
 public:
  //! @brief Default constructor
  FFEigMin() : FFSYMMAP<T, EigMin<T>>() {}

  //! @brief Copy constructor
  FFEigMin(FFEigMin<T> const& other) : FFSYMMAP<T, EigMin<T>>(other) {}
};

}  // namespace mc

#endif
