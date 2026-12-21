// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// DAG_logdet.cpp
// Checks of mc::FFLogDet, the log-determinant of a symmetric positive-definite
// matrix as an external operation (mc::FFSYMMAP on an mc::LogDet), with the
// entries of a triangle packed row by row: values in double precision against
// the Leibniz formula, NaN off the positive-definite cone, upper and lower
// layouts; interval bounds against sample values and vertices of the box,
// with and without the centred forms and the interval factorization; a box
// not shown positive definite refused; McCormick relaxations, spectral bounds
// and sparse Chebyshev models at sample points; forward and backward
// derivatives -- Jacobian, tangent and adjoint operations -- against the
// inverse; forward derivatives (FADType) of the map; interval gradients;
// options after the insertion; polyhedral relaxations (MC, SB, AUX) at sample
// points; backward propagation; the eigenvalue helpers of mc::SymMat.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o DAG_logdet DAG_logdet.cpp
//       (with the libraries of ffextern.hpp: armadillo, lapack, blas)
// =============================================================================

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include "interval.hpp"
#include "ffsymmat.hpp"
#include "mccormick.hpp"
#include "scmodel.hpp"
#include "specbnd.hpp"
#include "supmodel.hpp"
#include "pwlu.hpp"

typedef mc::Interval I;
typedef mc::McCormick<I> MC;
typedef mc::Specbnd<I> SB;
typedef mc::SCModel<I> SCM;
typedef mc::SCVar<I> SCV;
typedef mc::PolVar<I> POLV;

static int nfail = 0;
static void
check(std::string const& what, bool const ok)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  if (!ok) ++nfail;
}

static std::mt19937 gen(11);
static std::uniform_real_distribution<double> U(-1., 1.), U01(0., 1.);

// Full matrix (row-major) of the packed upper triangle
static std::vector<double>
full(std::vector<double> const& z, size_t const n)
{
  std::vector<double> A;
  mc::SymMat::unpack(n, z.data(), A);
  return A;
}

// Determinant by the Leibniz formula
static double
leibniz(std::vector<double> const& a, size_t const n)
{
  std::vector<size_t> p(n);
  std::iota(p.begin(), p.end(), 0);
  double d = 0.;
  do
  {
    int inv = 0;
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i + 1; j < n; ++j) inv += p[i] > p[j];
    double t = (inv % 2) ? -1. : 1.;
    for (size_t i = 0; i < n; ++i) t *= a[i * n + p[i]];
    d += t;
  } while (std::next_permutation(p.begin(), p.end()));
  return d;
}

// Packed gradient of the log-determinant: cofactors over the determinant, off-diagonal doubled
static std::vector<double>
gradient(std::vector<double> const& z, size_t const n)
{
  std::vector<double> const A = full(z, n);
  double const d              = leibniz(A, n);
  std::vector<double> g(z.size());
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j)
    {
      std::vector<double> m;
      for (size_t k = 0; k < n; ++k)
        for (size_t l = 0; l < n; ++l)
          if (k != i && l != j) m.push_back(A[k * n + l]);
      double const c =
          (n == 1 ? 1. : leibniz(m, n - 1)) * (((i + j) % 2) ? -1. : 1.);
      g[mc::SymMat::pos(n, i, j)] = (i == j ? 1. : 2.) * c / d;
    }
  return g;
}

// Random positive-definite matrix, packed: Q diag(lambda) Q^T with eigenvalues in [1, cond]
static std::vector<double>
spd(size_t const n, double const cond = 10.)
{
  std::vector<double> M(n * n), w, Q, A(n * n, 0.);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j <= i; ++j) M[i * n + j] = M[j * n + i] = U(gen);
  mc::SymMat::eig(n, M, w, &Q);  // orthonormal Q
  std::vector<double> lam(n);
  for (auto& l : lam) l = std::exp(U01(gen) * std::log(cond));
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j)
      for (size_t k = 0; k < n; ++k)
        A[i * n + j] += Q[i * n + k] * lam[k] * Q[j * n + k];
  std::vector<double> z(n * (n + 1) / 2);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j) z[mc::SymMat::pos(n, i, j)] = A[i * n + j];
  return z;
}

// Box of relative radius delta around the packed matrix z
static std::vector<I>
box(std::vector<double> const& z, size_t const n, double const delta)
{
  std::vector<I> B(z.size());
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j)
    {
      size_t const k = mc::SymMat::pos(n, i, j);
      double const r = delta * std::sqrt(z[mc::SymMat::pos(n, i, i)] *
                                         z[mc::SymMat::pos(n, j, j)]);
      B[k]           = I(z[k] - r, z[k] + r);
    }
  return B;
}

// Random point of a box (vertex with probability pv)
static std::vector<double>
point(std::vector<I> const& B, double const pv = 0.3)
{
  std::vector<double> z(B.size());
  bool const vertex = U01(gen) < pv;
  for (size_t k = 0; k < B.size(); ++k)
    z[k] = vertex ? (U01(gen) < 0.5 ? mc::Op<I>::l(B[k]) : mc::Op<I>::u(B[k]))
                  : mc::Op<I>::l(B[k]) + U01(gen) * mc::Op<I>::diam(B[k]);
  return z;
}

static double
logdet(std::vector<double> const& z, size_t const n)
{
  return std::log(leibniz(full(z, n), n));
}

int
main()
{
  // ---------------------------------------------------------------------------
  std::cout << "Eigenvalues (mc::SymMat)" << std::endl;
  {
    bool ok = true;
    for (size_t n : {1, 2, 5, 9})
    {
      std::vector<double> M(n * n), w, V;
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j <= i; ++j) M[i * n + j] = M[j * n + i] = U(gen);
      mc::SymMat::eig(n, M, w, &V);
      // M V = V diag(w), ascending
      double err = 0.;
      for (size_t i = 0; i < n; ++i)
        for (size_t k = 0; k < n; ++k)
        {
          double s = 0.;
          for (size_t j = 0; j < n; ++j) s += M[i * n + j] * V[j * n + k];
          err = std::max(err, std::fabs(s - w[k] * V[i * n + k]));
        }
      for (size_t k = 1; k < n; ++k) ok = ok && w[k - 1] <= w[k];
      ok = ok && err < 1e-12;
    }
    check("eigenpairs of random symmetric matrices, n = 1, 2, 5, 9", ok);
    // bounds on the eigenvalues of an interval matrix enclose those at sample points
    size_t const n        = 4;
    std::vector<double> z = spd(n);
    std::vector<I> B      = box(z, n, 0.05);
    std::vector<double> c(z.size()), r(z.size()), Ac, R, w;
    for (size_t k = 0; k < z.size(); ++k)
    {
      c[k] = mc::Op<I>::mid(B[k]);
      r[k] = 0.5 * mc::Op<I>::diam(B[k]);
    }
    mc::SymMat::unpack(n, c.data(), Ac);
    mc::SymMat::unpack(n, r.data(), R);
    auto const eh = mc::SymMat::eigbnd(n, Ac, R, 8),
               er = mc::SymMat::eigbnd(n, Ac, R, 0);
    ok            = eh.lmin >= er.lmin - 1e-12 && eh.lmax <= er.lmax + 1e-12;
    for (int s = 0; s < 300; ++s)
    {
      mc::SymMat::eig(n, full(point(B), n), w);
      ok = ok && eh.lmin <= w[0] + 1e-12 && w[n - 1] <= eh.lmax + 1e-12;
    }
    std::cout << "  smallest eigenvalue >= " << eh.lmin << " (Hertz), "
              << er.lmin << " (Gershgorin, Rohn)" << std::endl;
    check(
        "eigenvalue bounds enclose 300 sample matrices; Hertz's tighten "
        "Gershgorin's and Rohn's",
        ok);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Values in double precision" << std::endl;
  {
    double err = 0.;
    bool lower = true;
    for (size_t n = 1; n <= 6; ++n)
    {
      size_t const m = n * (n + 1) / 2;
      mc::FFGraph DAG;
      std::vector<mc::FFVar> A = DAG.add_vars(m);
      mc::FFLogDet<I> Op;
      mc::FFVar L           = Op(A);
      std::vector<double> z = spd(n), y(1);
      DAG.eval({L}, y, A, z);
      err = std::max(err, std::fabs(y[0] - logdet(z, n)));
      // the lower triangle, row by row, is the upper one column by column
      std::vector<mc::FFVar> Al(m);
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j <= i; ++j)
          Al[mc::SymMat::pos_lower(i, j)] = A[mc::SymMat::pos(n, j, i)];
      lower = lower && Op(Al, Op.LOWER) == L &&
              Op(m, Al.data(), Op.LOWER) == L && Op(m, A.data()) == L;
    }
    check("Cholesky factorization against the Leibniz formula, n = 1..6",
          err < 1e-12);
    check("lower layout and array overloads: the same operation", lower);
    mc::LogDet<I> ld(2);
    double y;
    std::vector<double> z = {1., 2., 1.};  // eigenvalues -1 and 3
    ld.eval(z.data(), &y);
    check("indefinite matrix: NaN", std::isnan(y));
    bool thrown = false;
    try
    {
      mc::FFGraph DAG;
      mc::FFLogDet<I>()(DAG.add_vars(5));
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    check("5 operands, not a triangle: refused", thrown);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Interval bounds" << std::endl;
  for (size_t n : {2, 3, 4, 5})
  {
    for (double delta : {0.01, 0.1})
    {
      double wall = 0., wnoc = 0., wnoch = 0., wsamp = 0.;
      bool encl        = true;
      int const ntrial = 10;
      for (int t = 0; t < ntrial; ++t)
      {
        std::vector<double> z = spd(n);
        std::vector<I> B      = box(z, n, delta);
        mc::LogDet<I> ld(n);
        I yall, ynoc, ynoch;
        try
        {
          ld.eval(B.data(), &yall);
          ld.options.CENTRED = false;
          ld.eval(B.data(), &ynoc);
          ld.options.CHOLESKY = false;
          ld.eval(B.data(), &ynoch);
        }
        catch (std::runtime_error const&)
        {
          --t;  // box not positive definite: draw another one
          continue;
        }
        double lo = 1e300, hi = -1e300;
        for (int s = 0; s < 400; ++s)
        {
          double const f = logdet(point(B), n);
          lo             = std::min(lo, f);
          hi             = std::max(hi, f);
        }
        for (I const* y : {&yall, &ynoc, &ynoch})
          encl = encl && mc::Op<I>::l(*y) <= lo + 1e-10 &&
                 mc::Op<I>::u(*y) >= hi - 1e-10;
        wall += mc::Op<I>::diam(yall);
        wnoc += mc::Op<I>::diam(ynoc);
        wnoch += mc::Op<I>::diam(ynoch);
        wsamp += hi - lo;
      }
      std::cout << "  n = " << n << ", radius " << delta
                << ": width / sampled range, all " << std::setprecision(3)
                << wall / wsamp << ", without centred forms " << wnoc / wsamp
                << ", without either " << wnoch / wsamp << std::setprecision(6)
                << std::endl;
      check("bounds enclose 400 sample values, n = " + std::to_string(n) +
                ", radius " + std::to_string(delta),
            encl);
      check("the centred forms and the factorization do not widen them",
            wall <= wnoc + 1e-12 && wnoc <= wnoch + 1e-12);
    }
  }
  {
    // through the DAG, combined with other operations
    size_t const n = 3, m = 6;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    mc::FFLogDet<I> Op;
    mc::FFVar F           = sqr(Op(A)) + A[0];
    std::vector<double> z = spd(n), f(1);
    std::vector<I> IA     = box(z, n, 0.05), IF(1);
    DAG.eval({F}, IF, A, IA);
    bool ok = true;
    for (int s = 0; s < 200; ++s)
    {
      DAG.eval({F}, f, A, point(IA));
      ok = ok && mc::Op<I>::l(IF[0]) <= f[0] + 1e-12 &&
           f[0] <= mc::Op<I>::u(IF[0]) + 1e-12;
    }
    check("bounds through a DAG enclose 200 sample values", ok);
    // a box with an indefinite matrix: refused
    std::vector<I> J = {I(1.), I(0.5, 2.), I(1.), I(0.), I(0.), I(1.)};
    bool thrown      = false;
    try
    {
      mc::LogDet<I>(n).eval(J.data(), IF.data());
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    check("box holding an indefinite matrix: refused", thrown);
  }

  // ---------------------------------------------------------------------------
  std::cout << "McCormick relaxations, spectral bounds and Chebyshev models"
            << std::endl;
  {
    size_t const n = 3, m = 6;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    mc::FFLogDet<I> Op;
    mc::FFVar L           = Op(A);
    std::vector<double> z = spd(n), y(1);
    std::vector<I> IA     = box(z, n, 0.1);
    bool ok               = true;
    double gap            = 0.;
    for (int s = 0; s < 100; ++s)
    {
      std::vector<double> a = point(IA, 0.);
      std::vector<MC> MA(m), ML(1);
      for (size_t k = 0; k < m; ++k) MA[k] = MC(IA[k], a[k]).sub(m, k);
      DAG.eval({L}, ML, A, MA);
      DAG.eval({L}, y, A, a);
      ok = ok && ML[0].cv() <= y[0] + 1e-12 && y[0] <= ML[0].cc() + 1e-12;
      // the affine relaxations at a are valid at other points of the box
      for (int t = 0; t < 20; ++t)
      {
        std::vector<double> b = point(IA);
        double const fb       = logdet(b, n);
        double lin = ML[0].cv(), uin = ML[0].cc();
        for (size_t k = 0; k < m; ++k)
        {
          lin += ML[0].cvsub(k) * (b[k] - a[k]);
          uin += ML[0].ccsub(k) * (b[k] - a[k]);
        }
        ok = ok && lin <= fb + 1e-10 && fb <= uin + 1e-10;
      }
      gap += (ML[0].cc() - ML[0].cv()) / 100.;
    }
    std::cout << "  mean gap cc - cv: " << gap << std::endl;
    check(
        "McCormick relaxations: cv <= f <= cc at 100 points, their "
        "subgradients valid at 2000",
        ok);

    // spectral bounds: value, gradient and Hessian spectrum
    std::vector<SB> SA(m), SL(1);
    for (size_t k = 0; k < m; ++k) SA[k] = SB(IA[k], k, m);
    DAG.eval({L}, SL, A, SA);
    ok = true;
    for (int s = 0; s < 100; ++s)
    {
      std::vector<double> a = point(IA);
      std::vector<double> g = gradient(a, n);
      ok = ok && mc::Op<I>::l(SL[0].I()) <= logdet(a, n) + 1e-12 &&
           logdet(a, n) <= mc::Op<I>::u(SL[0].I()) + 1e-12;
      for (size_t k = 0; k < m; ++k)
        ok = ok && mc::Op<I>::l(SL[0].FI()[k]) <= g[k] + 1e-12 &&
             g[k] <= mc::Op<I>::u(SL[0].FI()[k]) + 1e-12;
      // Hessian by central differences of the gradient
      std::vector<double> H(m * m), w;
      double const h = 1e-5;
      for (size_t k = 0; k < m; ++k)
      {
        std::vector<double> ap = a, am = a;
        ap[k] += h;
        am[k] -= h;
        std::vector<double> gp = gradient(ap, n), gm = gradient(am, n);
        for (size_t l = 0; l < m; ++l)
          H[l * m + k] = (gp[l] - gm[l]) / (2. * h);
      }
      for (size_t k = 0; k < m; ++k)
        for (size_t l = 0; l < k; ++l)
          H[k * m + l] = H[l * m + k] = 0.5 * (H[k * m + l] + H[l * m + k]);
      mc::SymMat::eig(m, H, w);
      ok = ok && mc::Op<I>::l(SL[0].SI()) <= w[0] + 1e-6 &&
           w[m - 1] <= mc::Op<I>::u(SL[0].SI()) + 1e-6;
    }
    std::cout << "  spectral bound " << SL[0].SI() << std::endl;
    check(
        "spectral bounds enclose the value, gradient and Hessian spectrum at "
        "100 points",
        ok);

    // sparse Chebyshev model, through the LDL^T factorization
    SCM mod(4);
    std::vector<SCV> CA(m), CL(1);
    for (size_t k = 0; k < m; ++k) CA[k] = SCV(&mod, k, IA[k]);
    DAG.eval({L}, CL, A, CA);
    ok = true;
    for (int s = 0; s < 100; ++s)
    {
      std::vector<double> a = point(IA);
      double const f        = logdet(a, n);
      ok                    = ok && mc::Op<I>::l(CL[0].B()) <= f + 1e-10 &&
           f <= mc::Op<I>::u(CL[0].B()) + 1e-10;
    }
    std::cout << "  Chebyshev model bound " << CL[0].B() << std::endl;
    check("sparse Chebyshev model of order 4 encloses 100 sample values", ok);
  }
  {
    // piecewise-linear superposition models, through the LDL^T factorization: the sums of the estimators
    // of the log-pivots, whose breakpoints part by rounding, threw PWLU::Exceptions::RANGE before 5.2.0
    size_t const n = 5, m = 15;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    mc::FFVar L              = mc::FFLogDet<I>()(A);
    bool ok                  = true;
    int nbox                 = 0;
    while (nbox < 10)
    {
      std::vector<I> IA = box(spd(n), n, 0.05), IL(1);
      try
      {
        DAG.eval({L}, IL, A, IA);
      }
      catch (std::runtime_error const&)
      {
        continue;  // box not positive definite
      }
      ++nbox;
      for (unsigned ndiv : {4, 16})
      {
        mc::SupModel<mc::PWLU> pmod(m);
        std::vector<mc::SupVar<mc::PWLU>> PA, PL(1);
        for (size_t k = 0; k < m; ++k)
          PA.push_back(mc::SupVar<mc::PWLU>(pmod, k, IA[k], ndiv));
        try
        {
          DAG.eval({L}, PL, A, PA);
        }
        catch (...)
        {
          ok = false;
          continue;
        }
        for (int s = 0; s < 50; ++s)
        {
          double const f = logdet(point(IA), n);
          ok = ok && PL[0].l() <= f + 1e-10 && f <= PL[0].u() + 1e-10;
        }
      }
    }
    check(
        "piecewise-linear superposition models (4 and 16 divisions) on 10 "
        "boxes of 5x5 matrices: "
        "evaluated, and enclosing 50 sample values each",
        ok);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Derivatives" << std::endl;
  for (size_t n : {1, 2, 3, 4})
  {
    size_t const m = n * (n + 1) / 2;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    mc::LogDet<I> ld(n);
    mc::FFLogDet<I> Op;
    mc::FFVar L           = Op(A);
    std::vector<double> z = spd(n), g = gradient(z, n);
    auto dagrad = [&](bool const backward)
    {
      std::vector<mc::FFVar> G = backward ? DAG.BAD({L}, A) : DAG.FAD({L}, A);
      std::vector<double> dg(m);
      DAG.eval(G, dg, A, z);
      double err = 0.;
      for (size_t k = 0; k < m; ++k)
        err = std::max(err, std::fabs(dg[k] - g[k]));
      return err;
    };
    std::string const sz = std::to_string(n) + "x" + std::to_string(n);
    check(
        "forward and backward derivatives by the Jacobian, against the "
        "inverse, " +
            sz,
        dagrad(false) < 1e-11 && dagrad(true) < 1e-11);
    Op.options.TANGENT = Op.options.ADJOINT = true;
    check("by the tangent and adjoint operations, " + sz,
          dagrad(false) < 1e-11 && dagrad(true) < 1e-11);
    Op.options.TANGENT = Op.options.ADJOINT = false;

    std::vector<mc::FADType<double>> FA(m), FL(1);
    for (size_t k = 0; k < m; ++k)
    {
      FA[k] = z[k];
      FA[k].diff(k, m);
    }
    ld.eval(FA.data(), FL.data());
    double err = std::fabs(FL[0].x() - logdet(z, n));
    for (size_t k = 0; k < m; ++k)
      err = std::max(err, std::fabs(FL[0].d(k) - g[k]));
    check("forward derivatives of the map (FADType), " + sz, err < 1e-11);

    std::vector<I> IA = box(z, n, 0.05), IG(m);
    ld.grad(IA.data(), IG.data());
    bool ok = true;
    for (int s = 0; s < 50; ++s)
    {
      std::vector<double> gb = gradient(point(IA), n);
      for (size_t k = 0; k < m; ++k)
        ok = ok && mc::Op<I>::l(IG[k]) <= gb[k] + 1e-12 &&
             gb[k] <= mc::Op<I>::u(IG[k]) + 1e-12;
    }
    check("interval gradient encloses those at 50 points, " + sz, ok);

    // derivatives through the DAG in interval arithmetic: the generic factorization path
    std::vector<mc::FFVar> G = DAG.FAD({L}, A);
    std::vector<I> DG(m);
    DAG.eval(G, DG, A, IA);
    ok = true;
    for (size_t k = 0; k < m; ++k)
      ok = ok && mc::Op<I>::l(DG[k]) <= g[k] && g[k] <= mc::Op<I>::u(DG[k]);
    check("interval Jacobian operation encloses the gradient at the centre, " +
              sz,
          ok);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Options of the operation" << std::endl;
  {
    size_t const n = 4, m = 10;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    mc::FFLogDet<I> Op;
    mc::FFVar L           = Op(A);
    std::vector<double> z = spd(n);
    std::vector<I> IA     = box(z, n, 0.005), IL(1);
    DAG.eval({L}, IL, A, IA);
    double const wc    = mc::Op<I>::diam(IL[0]);
    Op.options.CENTRED = false;  // after the insertion: the operation follows
    DAG.eval({L}, IL, A, IA);
    double const wn = mc::Op<I>::diam(IL[0]);
    std::cout << "  widths with and without the centred forms: " << wc << ", "
              << wn << std::endl;
    check("CENTRED changed after the insertion: the operation follows",
          wc < wn);
    mc::FFLogDet<I> Op2;
    check("another handle on the same entries: the same operation",
          Op2(A) == L);
    check("... whose options are those of the home",
          Op2.home_options().CENTRED == false);
    check("relaxations MC and SB by default",
          Op2.home_options().RELAX ==
              std::set<mc::FFLogDet<I>::Options::RELAX_TYPE>{
                  mc::FFLogDet<I>::Options::MC, mc::FFLogDet<I>::Options::SB});
    mc::FFGraph DAG2;
    std::vector<mc::FFVar> A2 = DAG2.add_vars(m), L2(1);
    DAG2.insert(&DAG, std::vector<mc::FFVar>{L}, L2);
    auto vopt = mc::FFLogDet<I>::dag_options(&DAG2);
    check("the other DAG has one set of options for the log-determinant",
          vopt.size() == 1);
    vopt[0]->CENTRED = true;
    std::vector<I> IL2(1);
    DAG2.eval(L2, IL2, A2, IA);
    DAG.eval({L}, IL, A, IA);
    check("its copy of the map reads them, and the first DAG keeps its own",
          std::fabs(mc::Op<I>::diam(IL2[0]) - wc) < 1e-14 &&
              std::fabs(mc::Op<I>::diam(IL[0]) - wn) < 1e-14);
    Op.options.CENTRED = true;
  }

  // ---------------------------------------------------------------------------
  std::cout << "Polyhedral relaxations" << std::endl;
  {
    size_t const n = 3, m = 6;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    mc::FFLogDet<I> Op;
    mc::FFVar L           = Op(A);
    std::vector<double> z = spd(n);
    std::vector<I> IA     = box(z, n, 0.1);
    typedef mc::FFLogDet<I>::Options O;
    for (auto relax : {O::MC, O::SB, O::AUX})
    {
      Op.options.RELAX = {relax};
      mc::PolImg<I> IMG;
      std::vector<POLV> PA, PL(1);
      for (size_t k = 0; k < m; ++k) PA.push_back(POLV(&IMG, A[k], IA[k]));
      DAG.eval({L}, PL, A, PA);
      IMG.generate_cuts(PL);
      std::string const name = relax == O::MC   ? "MC"
                               : relax == O::SB ? "SB"
                                                : "AUX";
      std::cout << "  " << name << ": " << IMG.Vars().size() << " variables, "
                << IMG.Cuts().size() << " cuts" << std::endl;
      // the cuts in the entries and the log-determinant alone hold at points of the graph
      bool ok     = true;
      size_t ncut = 0;
      if (relax != O::AUX)
        for (int s = 0; s < 200; ++s)
        {
          std::vector<double> a = point(IA);
          double const f        = logdet(a, n);
          for (auto const& cut : IMG.Cuts())
          {
            double v  = 0.;
            bool mine = true;
            for (unsigned i = 0; i < cut->nvar(); ++i)
            {
              if (cut->var()[i].id().first != POLV::VARCONT)
              {
                mine = false;
                break;
              }
              mc::FFVar const& var = cut->var()[i].var();
              size_t k             = m;
              for (size_t j = 0; j < m; ++j)
                if (var == A[j]) k = j;
              if (var == L)
                v += cut->coef()[i] * f;
              else if (k < m)
                v += cut->coef()[i] * a[k];
              else
                mine = false;
            }
            if (!mine) continue;
            if (!s) ++ncut;
            double const rhs = cut->rhs(), tol = 1e-8 * (1. + std::fabs(rhs));
            switch (cut->type())
            {
              case mc::PolCut<I>::LE:
                ok = ok && v <= rhs + tol;
                break;
              case mc::PolCut<I>::GE:
                ok = ok && v >= rhs - tol;
                break;
              case mc::PolCut<I>::EQ:
                ok = ok && std::fabs(v - rhs) <= tol;
                break;
              default:
                break;
            }
          }
        }
      check("polyhedral relaxation " + name + ": cuts generated" +
                (relax != O::AUX ? ", the " + std::to_string(ncut) +
                                       " in the entries valid at 200 points"
                                 : ""),
            IMG.Cuts().size() > 0 && ok);
    }
  }

  // ---------------------------------------------------------------------------
  std::cout << "Backward propagation" << std::endl;
  {
    // log det diag(a, b) = log 4 with a in [0.5, 4], b in [1, 2]: a in [2, 4]
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    mc::FFLogDet<I> Op;
    mc::FFVar L       = Op({X[0], 0., X[1]});
    std::vector<I> IX = {I(0.5, 4.), I(1., 2.)}, IL = {I(std::log(4.))};
    int const flag = DAG.reval({L}, IL, X, IX, I(-1e10, 1e10), 10);
    std::cout << "  " << flag << " passes: a in " << IX[0] << ", b in " << IX[1]
              << std::endl;
    check("contraction of the diagonal from Hadamard's inequality",
          flag >= 0 && std::fabs(mc::Op<I>::l(IX[0]) - 2.) < 1e-9 &&
              std::fabs(mc::Op<I>::u(IX[0]) - 4.) < 1e-9);
    std::vector<I> JX = {I(1., 2.), I(1., 2.)}, JL = {I(std::log(5.))};
    check("infeasibility detected: log det <= log 4 cannot be log 5",
          DAG.reval({L}, JL, X, JX, I(-1e10, 1e10), 10) < 0);
  }

  std::cout << (nfail ? "FAILED" : "ALL PASS") << std::endl;
  return nfail;
}
