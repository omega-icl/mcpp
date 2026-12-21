// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// DAG_eig.cpp
// Checks of mc::FFEigMax and mc::FFEigMin, the extreme eigenvalues of a
// symmetric matrix as external operations (mc::FFSYMMAP on an mc::EigMax,
// mc::EigMin), with the entries of a triangle packed row by row: values in
// double precision against the closed form for 2x2 matrices and the Rayleigh
// quotient, upper and lower layouts; interval bounds against sample values
// and the exact far end over the vertices of the box (Hertz), indefinite
// boxes included, with and without the centred form; McCormick relaxations
// and spectral bounds at sample points; forward and backward derivatives --
// Jacobian, tangent and adjoint operations -- against finite differences;
// interval gradients (Davis-Kahan); options after the insertion; polyhedral
// relaxations (MC, SB) at sample points, AUX and the other arithmetics
// refused; backward propagation.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o DAG_eig DAG_eig.cpp
//       (with the libraries of ffextern.hpp: armadillo, lapack, blas)
// =============================================================================

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include "interval.hpp"
#include "ffsymmat.hpp"
#include "mccormick.hpp"
#include "scmodel.hpp"
#include "specbnd.hpp"

typedef mc::Interval I;
typedef mc::McCormick<I> MC;
typedef mc::Specbnd<I> SB;
typedef mc::PolVar<I> POLV;

static int nfail = 0;
static void
check(std::string const& what, bool const ok)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  if (!ok) ++nfail;
}

static std::mt19937 gen(13);
static std::uniform_real_distribution<double> U(-1., 1.), U01(0., 1.);

static std::vector<double>
full(std::vector<double> const& z, size_t const n)
{
  std::vector<double> A;
  mc::SymMat::unpack(n, z.data(), A);
  return A;
}

// Random symmetric matrix, packed: entries in [-1, 1], the diagonal shifted by shift
static std::vector<double>
sym(size_t const n, double const shift = 0.)
{
  std::vector<double> z(n * (n + 1) / 2);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j)
      z[mc::SymMat::pos(n, i, j)] = U(gen) + (i == j ? shift * (i + 1) : 0.);
  return z;
}

static std::vector<I>
box(std::vector<double> const& z, double const r)
{
  std::vector<I> B(z.size());
  for (size_t k = 0; k < z.size(); ++k) B[k] = I(z[k] - r, z[k] + r);
  return B;
}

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

// Extreme eigenvalue by the power method on a shifted matrix: independent of mc::SymMat::eig
static double
power(std::vector<double> const& z, size_t const n, bool const max)
{
  std::vector<double> A = full(z, n), x(n, 1.), y(n);
  double nrm            = 0.;
  for (double const& a : A) nrm += std::fabs(a);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j)
      A[i * n + j] = (max ? A[i * n + j] : -A[i * n + j]) +
                     (i == j ? nrm : 0.);  // positive definite
  for (size_t k = 0; k < n; ++k) x[k] += 0.1 * k;
  double lam = 0.;
  for (int it = 0; it < 200000; ++it)
  {
    double s = 0.;
    for (size_t i = 0; i < n; ++i)
    {
      y[i] = 0.;
      for (size_t j = 0; j < n; ++j) y[i] += A[i * n + j] * x[j];
      s += y[i] * y[i];
    }
    s        = std::sqrt(s);
    double l = 0.;
    for (size_t i = 0; i < n; ++i)
    {
      l += x[i] * y[i];
      x[i] = y[i] / s;
    }
    if (std::fabs(l - lam) < 1e-15 * std::fabs(l)) break;
    lam = l;
  }
  return max ? lam - nrm : nrm - lam;
}

template <template <typename> class FFOP, template <typename> class MAP>
static void
checks(bool const MAX)
{
  std::string const name = MAX ? "EigMax" : "EigMin";
  auto value             = [MAX](std::vector<double> const& z, size_t const n)
  {
    std::vector<double> w;
    mc::SymMat::eig(n, full(z, n), w);
    return MAX ? w[n - 1] : w[0];
  };
  auto fdgrad = [&](std::vector<double> const& z, size_t const n)
  {
    std::vector<double> g(z.size());
    for (size_t k = 0; k < z.size(); ++k)
    {
      std::vector<double> zp = z, zm = z;
      zp[k] += 1e-6;
      zm[k] -= 1e-6;
      g[k] = (value(zp, n) - value(zm, n)) / 2e-6;
    }
    return g;
  };

  // ---------------------------------------------------------------------------
  std::cout << name << ": values in double precision" << std::endl;
  {
    double err = 0.;
    bool lower = true;
    for (size_t n = 1; n <= 6; ++n)
    {
      size_t const m = n * (n + 1) / 2;
      mc::FFGraph DAG;
      std::vector<mc::FFVar> A = DAG.add_vars(m);
      FFOP<I> Op;
      mc::FFVar L           = Op(A);
      std::vector<double> z = sym(n), y(1);
      DAG.eval({L}, y, A, z);
      err = std::max(err, std::fabs(y[0] - power(z, n, MAX)));
      if (n == 2)
      {
        double const t = 0.5 * (z[0] + z[2]),
                     d = std::sqrt(0.25 * (z[0] - z[2]) * (z[0] - z[2]) +
                                   z[1] * z[1]);
        err            = std::max(err, std::fabs(y[0] - (MAX ? t + d : t - d)));
      }
      std::vector<mc::FFVar> Al(m);
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j <= i; ++j)
          Al[mc::SymMat::pos_lower(i, j)] = A[mc::SymMat::pos(n, j, i)];
      lower = lower && Op(Al, Op.LOWER) == L;
    }
    check(name +
              ": against the power method (and the closed form for 2x2), n = "
              "1..6",
          err < 1e-9);
    check(name + ": lower layout, the same operation", lower);
  }

  // ---------------------------------------------------------------------------
  std::cout << name << ": interval bounds" << std::endl;
  for (size_t n : {2, 3, 4})
  {
    size_t const m = n * (n + 1) / 2;
    for (double r : {0.01, 0.2})
    {
      bool encl = true, exact = true;
      double wc = 0., wn = 0., ws = 0.;
      for (int t = 0; t < 8; ++t)
      {
        std::vector<double> z = sym(n);
        std::vector<I> B      = box(z, r);
        MAP<I> ev(n);
        I yc, yn;
        ev.eval(B.data(), &yc);
        ev.options.CENTRED = false;
        ev.eval(B.data(), &yn);
        double lo = 1e300, hi = -1e300;
        for (int s = 0; s < 400; ++s)
        {
          double const f = value(point(B), n);
          lo             = std::min(lo, f);
          hi             = std::max(hi, f);
        }
        encl = encl && mc::Op<I>::l(yc) <= lo + 1e-10 &&
               hi <= mc::Op<I>::u(yc) + 1e-10 &&
               mc::Op<I>::l(yn) <= lo + 1e-10 && hi <= mc::Op<I>::u(yn) + 1e-10;
        // the far end -- the maximum of the convex largest eigenvalue, the minimum of the concave smallest
        // one -- is at a vertex, and Hertz's bound is exact
        if (m <= 10)
        {
          double far = MAX ? -1e300 : 1e300;
          std::vector<double> v(m);
          for (uint64_t s = 0; s < (uint64_t(1) << m); ++s)
          {
            for (size_t k = 0; k < m; ++k)
              v[k] = (s >> k & 1) ? mc::Op<I>::u(B[k]) : mc::Op<I>::l(B[k]);
            far = MAX ? std::max(far, value(v, n)) : std::min(far, value(v, n));
          }
          exact = exact &&
                  std::fabs((MAX ? mc::Op<I>::u(yc) : mc::Op<I>::l(yc)) - far) <
                      1e-10;
        }
        wc += mc::Op<I>::diam(yc);
        wn += mc::Op<I>::diam(yn);
        ws += hi - lo;
      }
      std::cout << "  n = " << n << ", radius " << r
                << ": width / sampled range, with the centred form "
                << std::defaultfloat << std::setprecision(3) << wc / ws
                << ", without " << wn / ws << std::setprecision(6) << std::endl;
      check(name + ": bounds enclose 400 sample values, n = " +
                std::to_string(n) + ", radius " + std::to_string(r),
            encl);
      check(name +
                ": the far end is exact (vertices of the box), and the centred "
                "form does not widen them",
            exact && wc <= wn + 1e-12);
    }
  }

  // ---------------------------------------------------------------------------
  std::cout << name << ": McCormick relaxations and spectral bounds"
            << std::endl;
  {
    size_t const n = 3, m = 6;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    FFOP<I> Op;
    mc::FFVar L = Op(A);
    for (double shift : {0., 1.5})  // without a gap on the box (the identity in
                                    // its middle), and with one
    {
      std::vector<double> z = shift
                                  ? sym(n, shift)
                                  : std::vector<double>{1., 0., 0., 1., 0., 1.},
                          y(1);
      std::vector<I> IA = box(z, 0.05);
      bool ok           = true;
      for (int s = 0; s < 50; ++s)
      {
        std::vector<double> a = point(IA, 0.);
        std::vector<MC> MA(m), ML(1);
        for (size_t k = 0; k < m; ++k) MA[k] = MC(IA[k], a[k]).sub(m, k);
        DAG.eval({L}, ML, A, MA);
        double const fa = value(a, n);
        ok = ok && ML[0].cv() <= fa + 1e-12 && fa <= ML[0].cc() + 1e-12;
        for (int t = 0; t < 20; ++t)
        {
          std::vector<double> b = point(IA);
          double const fb       = value(b, n);
          double lin = ML[0].cv(), uin = ML[0].cc();
          for (size_t k = 0; k < m; ++k)
          {
            lin += ML[0].cvsub(k) * (b[k] - a[k]);
            uin += ML[0].ccsub(k) * (b[k] - a[k]);
          }
          ok = ok && lin <= fb + 1e-10 && fb <= uin + 1e-10;
        }
      }
      check(name + ": McCormick relaxations and their subgradients valid, " +
                (shift ? "with" : "without") + " a gap",
            ok);

      std::vector<SB> SA(m), SL(1);
      for (size_t k = 0; k < m; ++k) SA[k] = SB(IA[k], k, m);
      DAG.eval({L}, SL, A, SA);
      ok = true;
      for (int s = 0; s < 50; ++s)
      {
        std::vector<double> a = point(IA), g = fdgrad(a, n);
        ok = ok && mc::Op<I>::l(SL[0].I()) <= value(a, n) + 1e-12 &&
             value(a, n) <= mc::Op<I>::u(SL[0].I()) + 1e-12;
        for (size_t k = 0; k < m; ++k)
          ok = ok && mc::Op<I>::l(SL[0].FI()[k]) <= g[k] + 1e-6 &&
               g[k] <= mc::Op<I>::u(SL[0].FI()[k]) + 1e-6;
        if (!shift) continue;
        // Hessian by central differences of the gradient, where the eigenvalue is simple
        std::vector<double> H(m * m), w;
        for (size_t k = 0; k < m; ++k)
        {
          std::vector<double> ap = a, am = a;
          ap[k] += 1e-4;
          am[k] -= 1e-4;
          std::vector<double> gp(m), gm(m);
          for (size_t l = 0; l < m; ++l)
          {
            std::vector<double> zp = ap, zm = ap;
            zp[l] += 1e-4;
            zm[l] -= 1e-4;
            gp[l] = (value(zp, n) - value(zm, n)) / 2e-4;
            zp    = am;
            zm    = am;
            zp[l] += 1e-4;
            zm[l] -= 1e-4;
            gm[l] = (value(zp, n) - value(zm, n)) / 2e-4;
          }
          for (size_t l = 0; l < m; ++l) H[l * m + k] = (gp[l] - gm[l]) / 2e-4;
        }
        for (size_t k = 0; k < m; ++k)
          for (size_t l = 0; l < k; ++l)
            H[k * m + l] = H[l * m + k] = 0.5 * (H[k * m + l] + H[l * m + k]);
        mc::SymMat::eig(m, H, w);
        ok = ok && mc::Op<I>::l(SL[0].SI()) <= w[0] + 1e-3 &&
             w[m - 1] <= mc::Op<I>::u(SL[0].SI()) + 1e-3;
      }
      std::cout << "  spectral bound " << SL[0].SI() << std::endl;
      check(name + ": spectral bounds enclose the value and gradient" +
                (shift ? ", and the Hessian spectrum, with a gap"
                       : ", without a gap (unbounded Hessian)"),
            ok && (shift || std::isinf(MAX ? mc::Op<I>::u(SL[0].SI())
                                           : mc::Op<I>::l(SL[0].SI()))));
    }
  }

  // ---------------------------------------------------------------------------
  std::cout << name << ": derivatives" << std::endl;
  for (size_t n : {1, 2, 3, 4})
  {
    size_t const m = n * (n + 1) / 2;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    FFOP<I> Op;
    mc::FFVar L           = Op(A);
    std::vector<double> z = sym(n, 1.), g = fdgrad(z, n);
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
        name +
            ": forward and backward derivatives against finite differences, " +
            sz,
        dagrad(false) < 1e-7 && dagrad(true) < 1e-7);
    Op.options.TANGENT = Op.options.ADJOINT = true;
    check(name + ": by the tangent and adjoint operations, " + sz,
          dagrad(false) < 1e-7 && dagrad(true) < 1e-7);
    Op.options.TANGENT = Op.options.ADJOINT = false;

    MAP<I> ev(n);
    std::vector<mc::FADType<double>> FA(m), FL(1);
    for (size_t k = 0; k < m; ++k)
    {
      FA[k] = z[k];
      FA[k].diff(k, m);
    }
    ev.eval(FA.data(), FL.data());
    double err = std::fabs(FL[0].x() - value(z, n));
    for (size_t k = 0; k < m; ++k)
      err = std::max(err, std::fabs(FL[0].d(k) - g[k]));
    check(name + ": forward derivatives of the map (FADType), " + sz,
          err < 1e-7);

    for (double r : {0.02, 0.5})
    {
      std::vector<I> IA = box(z, r), IG(m);
      ev.grad(IA.data(), IG.data());
      bool ok = true;
      for (int s = 0; s < 50; ++s)
      {
        std::vector<double> gb = fdgrad(point(IA), n);
        for (size_t k = 0; k < m; ++k)
          ok = ok && mc::Op<I>::l(IG[k]) <= gb[k] + 1e-6 &&
               gb[k] <= mc::Op<I>::u(IG[k]) + 1e-6;
      }
      check(name + ": interval gradient encloses those at 50 points, " + sz +
                ", radius " + std::to_string(r),
            ok);
    }
  }

  // ---------------------------------------------------------------------------
  std::cout << name << ": options, relaxations, refusals, backward propagation"
            << std::endl;
  {
    size_t const n = 3, m = 6;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(m);
    FFOP<I> Op;
    mc::FFVar L       = Op(A);
    std::vector<I> IA = box(sym(n), 0.1), IL(1);
    DAG.eval({L}, IL, A, IA);
    double const wc    = mc::Op<I>::diam(IL[0]);
    Op.options.CENTRED = false;
    DAG.eval({L}, IL, A, IA);
    double const wn    = mc::Op<I>::diam(IL[0]);
    Op.options.CENTRED = true;
    check(name + ": CENTRED changed after the insertion: the operation follows",
          wc < wn);
    typedef typename FFOP<I>::Options O;
    check(name + ": relaxations MC and SB by default",
          FFOP<I>().options.RELAX ==
              std::set<typename O::RELAX_TYPE>{O::MC, O::SB});

    for (auto relax : {O::MC, O::SB})
    {
      Op.options.RELAX = {relax};
      mc::PolImg<I> IMG;
      std::vector<POLV> PA, PL(1);
      for (size_t k = 0; k < m; ++k) PA.push_back(POLV(&IMG, A[k], IA[k]));
      DAG.eval({L}, PL, A, PA);
      IMG.generate_cuts(PL);
      bool ok     = true;
      size_t ncut = 0;
      for (int s = 0; s < 200; ++s)
      {
        std::vector<double> a = point(IA);
        double const f        = value(a, n);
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
      check(name + ": polyhedral relaxation " + (relax == O::MC ? "MC" : "SB") +
                ", " + std::to_string(ncut) + " cuts valid at 200 points",
            ncut > 0 && ok);
    }
    Op.options.RELAX = {O::AUX};
    bool thrown      = false;
    try
    {
      mc::PolImg<I> IMG;
      std::vector<POLV> PA, PL(1);
      for (size_t k = 0; k < m; ++k) PA.push_back(POLV(&IMG, A[k], IA[k]));
      DAG.eval({L}, PL, A, PA);
      IMG.generate_cuts(PL);
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    catch (typename mc::PolImg<I>::Exceptions const&)
    {
      thrown = true;
    }
    check(name + ": relaxation AUX refused (no expression tree)", thrown);
    Op.options.RELAX = {O::MC, O::SB};
    thrown           = false;
    try
    {
      mc::SCModel<I> mod(3);
      std::vector<mc::SCVar<I>> CA, CL(1);
      for (size_t k = 0; k < m; ++k) CA.push_back(mc::SCVar<I>(&mod, k, IA[k]));
      DAG.eval({L}, CL, A, CA);
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    check(name + ": sparse Chebyshev models refused (no expression)", thrown);

    // MAX: lambda_max(diag(a, b)) <= 1 with a in [0, 2]: a in [0, 1];  MIN: lambda_min >= 1 with a in [0, 2]: [1, 2]
    mc::FFGraph DAG2;
    std::vector<mc::FFVar> X = DAG2.add_vars(2);
    FFOP<I> Op2;
    mc::FFVar E       = Op2({X[0], 0., X[1]});
    std::vector<I> IX = {I(0., 2.), I(0.5, 1.5)},
                   IE = {MAX ? I(-1e10, 1.) : I(1., 1e10)};
    int const flag    = DAG2.reval({E}, IE, X, IX, I(-1e10, 1e10), 10);
    std::cout << "  " << flag << " passes: a in " << IX[0] << std::endl;
    check(name + ": contraction of the diagonal",
          flag >= 0 &&
              std::fabs(mc::Op<I>::l(IX[0]) - (MAX ? 0. : 1.)) < 1e-12 &&
              std::fabs(mc::Op<I>::u(IX[0]) - (MAX ? 1. : 2.)) < 1e-12);
  }
}

int
main()
{
  checks<mc::FFEigMax, mc::EigMax>(true);
  checks<mc::FFEigMin, mc::EigMin>(false);
  std::cout << (nfail ? "FAILED" : "ALL PASS") << std::endl;
  return nfail;
}
