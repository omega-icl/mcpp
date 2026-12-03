// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// DAG_det.cpp
// Checks of mc::FFDet, the determinant of a square matrix as an external
// operation (mc::FFMAP on an mc::Det): values in double precision against the
// Leibniz formula; interval bounds against the exact range (vertices of the
// box: the determinant is affine in each entry), with and without the
// mean-value form; McCormick relaxations and sparse Chebyshev models at
// sample points; forward and backward derivatives -- Jacobian, tangent and
// adjoint operations -- against the cofactors and finite differences, a
// singular matrix included; forward derivatives (FADType) of the map;
// polyhedral relaxations through the McCormick relaxations and through the
// expression tree (AUX); backward propagation; constant entries; the size
// limit of the Laplace expansion.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o DAG_det DAG_det.cpp
//       (with the libraries of ffextern.hpp: armadillo, lapack, blas)
// =============================================================================

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include "interval.hpp"
#include "ffdet.hpp"
#include "mccormick.hpp"
#include "scmodel.hpp"

typedef mc::Interval I;
typedef mc::McCormick<I> MC;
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

// Determinant by the Leibniz formula (sum over the permutations)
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

// Cofactor (i,j) by the Leibniz formula on the minor
static double
cofactor(std::vector<double> const& a, size_t const n, size_t const i, size_t const j)
{
  std::vector<double> m;
  for (size_t k = 0; k < n; ++k)
    for (size_t l = 0; l < n; ++l)
      if (k != i && l != j) m.push_back(a[k * n + l]);
  double const c = (n == 1) ? 1. : leibniz(m, n - 1);
  return ((i + j) % 2) ? -c : c;
}

// Exact range over a box: the determinant is multilinear, so its extrema are at vertices
static std::pair<double, double>
range(std::vector<I> const& A, size_t const n)
{
  size_t const nn = n * n;
  double lo = 1e300, hi = -1e300;
  std::vector<double> v(nn);
  for (uint64_t s = 0; s < (uint64_t(1) << nn); ++s)
  {
    for (size_t k = 0; k < nn; ++k) v[k] = (s >> k & 1) ? mc::Op<I>::u(A[k]) : mc::Op<I>::l(A[k]);
    double const d = leibniz(v, n);
    lo = std::min(lo, d);
    hi = std::max(hi, d);
  }
  return {lo, hi};
}

int
main()
{
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> U(-1., 1.), U01(0., 1.);

  // ---------------------------------------------------------------------------
  std::cout << "Values in double precision" << std::endl;
  {
    double err = 0.;
    for (size_t n = 1; n <= 6; ++n)
    {
      mc::FFGraph DAG;
      std::vector<mc::FFVar> A = DAG.add_vars(n * n);
      mc::FFDet<I> Op;
      mc::FFVar D = Op(A);
      std::vector<double> a(n * n), d(1);
      for (auto& v : a) v = U(gen);
      DAG.eval({D}, d, A, a);
      err = std::max(err, std::fabs(d[0] - leibniz(a, n)));
    }
    check("LU factorization against the Leibniz formula, n = 1..6", err < 1e-13);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Interval bounds" << std::endl;
  for (size_t n : {2, 3, 4})
  {
    for (double r : {0.01, 0.3})
    {
      double wl = 0., wm = 0.;
      bool encl = true;
      int const ntrial = 10;
      for (int t = 0; t < ntrial; ++t)
      {
        std::vector<I> A(n * n);
        for (auto& v : A)
        {
          double const c = U(gen);
          v = I(c - r, c + r);
        }
        auto const ex = range(A, n);
        mc::Det<I> det(n);
        I dL, dM;
        det.options.MEANVALUE = false;
        det.eval(A.data(), &dL);
        det.options.MEANVALUE = true;
        det.eval(A.data(), &dM);
        encl = encl && mc::Op<I>::l(dL) <= ex.first + 1e-12 && mc::Op<I>::u(dL) >= ex.second - 1e-12;
        encl = encl && mc::Op<I>::l(dM) <= ex.first + 1e-12 && mc::Op<I>::u(dM) >= ex.second - 1e-12;
        wl += mc::Op<I>::diam(dL) / (ex.second - ex.first);
        wm += mc::Op<I>::diam(dM) / (ex.second - ex.first);
      }
      std::cout << "  n = " << n << ", radius " << r << ": width / range width, Laplace " << std::setprecision(3)
                << wl / ntrial << ", with the mean-value form " << wm / ntrial << std::setprecision(6) << std::endl;
      check("bounds enclose the exact range, n = " + std::to_string(n) + ", radius " + std::to_string(r), encl);
      check("the mean-value form does not widen them", wm <= wl + 1e-12);
    }
  }
  {
    // through the DAG: the operation, combined with other operations
    size_t const n = 3;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(n * n);
    mc::FFDet<I> Op;
    mc::FFVar F = sqr(Op(A)) + A[0];
    std::vector<I> IA(n * n), IF(1);
    for (auto& v : IA) v = I(-0.5, 0.5) + U(gen);
    DAG.eval({F}, IF, A, IA);
    bool ok = true;
    std::vector<double> a(n * n), f(1);
    for (int s = 0; s < 200; ++s)
    {
      for (size_t k = 0; k < n * n; ++k) a[k] = mc::Op<I>::l(IA[k]) + U01(gen) * mc::Op<I>::diam(IA[k]);
      DAG.eval({F}, f, A, a);
      ok = ok && mc::Op<I>::l(IF[0]) <= f[0] + 1e-12 && f[0] <= mc::Op<I>::u(IF[0]) + 1e-12;
    }
    check("bounds through a DAG enclose 200 sample values", ok);
  }

  // ---------------------------------------------------------------------------
  std::cout << "McCormick relaxations and sparse Chebyshev models" << std::endl;
  {
    size_t const n = 3, nn = n * n;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(nn);
    mc::FFDet<I> Op;
    mc::FFVar D = Op(A);
    std::vector<I> IA(nn);
    std::vector<double> c(nn);
    for (size_t k = 0; k < nn; ++k)
    {
      c[k]  = U(gen);
      IA[k] = I(c[k] - 0.2, c[k] + 0.2);
    }
    // McCormick relaxations, at their reference point; valid at sample points of the box
    std::vector<double> a(nn), d(1);
    bool ok = true;
    for (int s = 0; s < 100; ++s)
    {
      for (size_t k = 0; k < nn; ++k) a[k] = mc::Op<I>::l(IA[k]) + U01(gen) * mc::Op<I>::diam(IA[k]);
      std::vector<MC> MA(nn), MD(1);
      for (size_t k = 0; k < nn; ++k) MA[k] = MC(IA[k], a[k]);
      DAG.eval({D}, MD, A, MA);
      DAG.eval({D}, d, A, a);
      ok = ok && MD[0].cv() <= d[0] + 1e-12 && d[0] <= MD[0].cc() + 1e-12 && mc::Op<I>::l(MD[0].I()) <= d[0] + 1e-12 &&
           d[0] <= mc::Op<I>::u(MD[0].I()) + 1e-12;
    }
    check("McCormick relaxations: cv <= det <= cc at 100 points", ok);

    // sparse Chebyshev model of order n: the determinant exactly, without remainder
    SCM mod(n);
    std::vector<SCV> SA(nn), SD(1);
    for (size_t k = 0; k < nn; ++k) SA[k] = SCV(&mod, k, IA[k]);
    DAG.eval({D}, SD, A, SA);
    double const rem = mc::Op<I>::diam(SD[0].R());
    ok = true;
    for (int s = 0; s < 100; ++s)
    {
      for (size_t k = 0; k < nn; ++k) a[k] = mc::Op<I>::l(IA[k]) + U01(gen) * mc::Op<I>::diam(IA[k]);
      DAG.eval({D}, d, A, a);
      std::map<unsigned, double> pa;
      for (size_t k = 0; k < nn; ++k) pa[k] = a[k];
      ok = ok && std::fabs(SD[0].P(pa) - d[0]) < 1e-10;
    }
    std::cout << "  remainder width " << rem << std::endl;
    check("sparse Chebyshev model of order 3: exact polynomial at 100 points", ok && rem < 1e-10);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Derivatives" << std::endl;
  for (size_t n : {1, 2, 3, 4})
  {
    size_t const nn = n * n;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(nn);
    mc::Det<I> det(n);
    mc::FFDet<I> Op;
    mc::FFVar D = Op(A);
    std::vector<double> a(nn);
    for (auto& v : a) v = U(gen);
    if (n == 4)
      for (size_t j = 0; j < n; ++j) a[3 * n + j] = a[j] + 2. * a[n + j];  // singular: row 4 = row 1 + 2 row 2
    std::vector<double> g(nn);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < n; ++j) g[i * n + j] = cofactor(a, n, i, j);
    auto gradient = [&](bool const backward)
    {
      std::vector<mc::FFVar> G = backward ? DAG.BAD({D}, A) : DAG.FAD({D}, A);
      std::vector<double> dg(nn);
      DAG.eval(G, dg, A, a);
      double err = 0.;
      for (size_t k = 0; k < nn; ++k) err = std::max(err, std::fabs(dg[k] - g[k]));
      return err;
    };
    std::string const sz = std::to_string(n) + "x" + std::to_string(n) + (n == 4 ? ", singular" : "");
    check("forward and backward derivatives by the Jacobian, against the cofactors, " + sz,
          gradient(false) < 1e-12 && gradient(true) < 1e-12);
    Op.options.TANGENT = Op.options.ADJOINT = true;
    check("by the tangent and adjoint operations, " + sz, gradient(false) < 1e-12 && gradient(true) < 1e-12);
    Op.options.TANGENT = Op.options.ADJOINT = false;

    // forward derivatives of the map itself (FADType)
    std::vector<mc::FADType<double>> FA(nn), FD(1);
    for (size_t k = 0; k < nn; ++k)
    {
      FA[k] = a[k];
      FA[k].diff(k, nn);
    }
    det.eval(FA.data(), FD.data());
    double err = std::fabs(FD[0].x() - leibniz(a, n));
    for (size_t k = 0; k < nn; ++k) err = std::max(err, std::fabs(FD[0].d(k) - g[k]));
    check("forward derivatives of the map (FADType), " + sz, err < 1e-12);

    // the cofactors in interval arithmetic enclose those at points of the box
    if (n >= 2)
    {
      std::vector<I> IA(nn), IG(nn);
      for (size_t k = 0; k < nn; ++k) IA[k] = I(a[k] - 0.1, a[k] + 0.1);
      det.grad(IA.data(), IG.data());
      bool ok = true;
      std::vector<double> b(nn);
      for (int s = 0; s < 50; ++s)
      {
        for (size_t k = 0; k < nn; ++k) b[k] = a[k] - 0.1 + 0.2 * U01(gen);
        for (size_t i = 0; i < n; ++i)
          for (size_t j = 0; j < n; ++j)
          {
            double const c = cofactor(b, n, i, j);
            ok = ok && mc::Op<I>::l(IG[i * n + j]) <= c + 1e-12 && c <= mc::Op<I>::u(IG[i * n + j]) + 1e-12;
          }
      }
      check("interval cofactors enclose those at 50 points, " + sz, ok);
    }
  }
  // ---------------------------------------------------------------------------
  std::cout << "Options of the operation" << std::endl;
  {
    size_t const n = 4, nn = n * n;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(nn);
    mc::FFDet<I> Op;
    mc::FFVar D = Op(A);
    std::vector<I> IA(nn), ID(1);
    for (auto& v : IA) v = I(-0.005, 0.005) + U(gen);
    DAG.eval({D}, ID, A, IA);
    double const wmv = mc::Op<I>::diam(ID[0]);
    Op.options.MEANVALUE = false;  // after the insertion: the operation follows
    DAG.eval({D}, ID, A, IA);
    double const wlp = mc::Op<I>::diam(ID[0]);
    std::cout << "  widths with and without the mean-value form: " << wmv << ", " << wlp << std::endl;
    check("MEANVALUE changed after the insertion: the operation follows", wmv < wlp);

    // another handle, on the same entries: the same operation, and the options of its home
    mc::FFDet<I> Op2;
    check("another handle on the same entries: the same operation", Op2(A) == D);
    check("the entries as an array: the same operation", Op2(nn, A.data()) == D);
    check("... whose options are those of the home", Op2.home_options().MEANVALUE == false);

    // a DAG made by inserting D in another one has options of its own, which its copy of the map reads
    mc::FFGraph DAG2;
    std::vector<mc::FFVar> A2 = DAG2.add_vars(nn), D2(1);
    DAG2.insert(&DAG, std::vector<mc::FFVar>{D}, D2);
    auto vopt = mc::FFDet<I>::dag_options(&DAG2);
    check("the other DAG has one set of options for the determinant", vopt.size() == 1);
    vopt[0]->MEANVALUE = true;
    std::vector<I> ID2(1);
    DAG2.eval(D2, ID2, A2, IA);
    DAG.eval({D}, ID, A, IA);
    std::cout << "  widths, MEANVALUE on in the other DAG only: " << mc::Op<I>::diam(ID2[0]) << ", "
              << mc::Op<I>::diam(ID[0]) << std::endl;
    check("its copy of the map reads them, and the first DAG keeps its own",
          std::fabs(mc::Op<I>::diam(ID2[0]) - wmv) < 1e-14 && std::fabs(mc::Op<I>::diam(ID[0]) - wlp) < 1e-14);
    Op.options.MEANVALUE = true;
  }
  {
    bool thrown = false;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(6);
    try
    {
      mc::FFDet<I>()(A);
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    check("6 operands, not a square matrix: refused", thrown);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Polyhedral relaxations" << std::endl;
  {
    size_t const n = 3, nn = n * n;
    mc::FFGraph DAG;
    std::vector<mc::FFVar> A = DAG.add_vars(nn);
    mc::FFDet<I> Op;
    mc::FFVar D = Op(A);
    std::vector<I> IA(nn);
    for (auto& v : IA) v = I(-0.3, 0.3) + U(gen);
    for (int relax = 0; relax < 2; ++relax)
    {
      Op.options.RELAX = {relax ? mc::FFDet<I>::Options::AUX : mc::FFDet<I>::Options::MC};
      mc::PolImg<I> IMG;
      std::vector<POLV> PA, PD(1);
      for (size_t k = 0; k < nn; ++k) PA.push_back(POLV(&IMG, A[k], IA[k]));
      DAG.eval({D}, PD, A, PA);
      IMG.generate_cuts(PD);
      std::cout << "  " << (relax ? "AUX" : "MC") << ": " << IMG.Vars().size() << " variables, " << IMG.Cuts().size()
                << " cuts" << std::endl;
      check(std::string("polyhedral relaxation, ") + (relax ? "through the expression tree (AUX)" : "McCormick (MC)"),
            IMG.Cuts().size() > 0);
    }
  }

  // ---------------------------------------------------------------------------
  std::cout << "Backward propagation" << std::endl;
  {
    // det [[a, 1], [1, b]] = ab - 1 = 0 with a in [0.5, 4], b in [0.5, 1]: a in [1, 2]
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    mc::FFDet<I> Op;
    mc::FFVar D = Op({X[0], 1., 1., X[1]});
    std::vector<I> IX = {I(0.5, 4.), I(0.5, 1.)}, ID = {I(0.)};
    int const flag = DAG.reval({D}, ID, X, IX, I(-1e10, 1e10), 10);
    std::cout << "  " << flag << " passes: a in " << IX[0] << ", b in " << IX[1] << std::endl;
    check("contraction of the entries from the determinant", flag >= 0 && std::fabs(mc::Op<I>::l(IX[0]) - 1.) < 1e-9 &&
                                                                  std::fabs(mc::Op<I>::u(IX[0]) - 2.) < 1e-9);
    std::vector<I> JX = {I(2., 4.), I(2., 3.)}, JD = {I(0.)};
    check("infeasibility detected: det in [3, 11] cannot be 0", DAG.reval({D}, JD, X, JX, I(-1e10, 1e10), 10) < 0);
  }

  // ---------------------------------------------------------------------------
  std::cout << "Constant entries and size limit" << std::endl;
  {
    // upper-triangular with constant zeros: det = product of the diagonal
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(6);
    mc::FFVar Z(0.);
    mc::FFDet<I> Op;
    mc::FFVar D = Op({X[0], X[1], X[2], Z, X[3], X[4], Z, Z, X[5]});
    std::vector<double> x = {2., 7., -1., 3., 5., 0.5}, d(1);
    DAG.eval({D}, d, X, x);
    std::vector<I> IX(6, I(1., 2.)), ID(1);
    DAG.eval({D}, ID, X, IX);
    check("upper-triangular matrix: value 3 and bounds [1, 8]", std::fabs(d[0] - 3.) < 1e-14 &&
                                                                    std::fabs(mc::Op<I>::l(ID[0]) - 1.) < 1e-12 &&
                                                                    std::fabs(mc::Op<I>::u(ID[0]) - 8.) < 1e-12);
  }
  {
    size_t const n = 14, nn = n * n;
    mc::Det<I> det(n);
    std::vector<double> a(nn), C(nn);
    for (auto& v : a) v = U(gen);
    double d;
    det.eval(a.data(), &d);
    det.grad(a.data(), C.data());
    check("double precision beyond MAXSIZE: value and cofactors", std::isfinite(d) && std::isfinite(C[0]));
    std::vector<I> IA(nn, I(-1., 1.));
    I ID;
    bool thrown = false;
    try
    {
      det.eval(IA.data(), &ID);
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    check("interval arithmetic beyond MAXSIZE = 12: refused", thrown);
  }

  std::cout << (nfail ? "FAILED" : "ALL PASS") << std::endl;
  return nfail;
}
