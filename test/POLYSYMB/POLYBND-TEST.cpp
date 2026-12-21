// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// POLYBND-TEST.cpp
// Checks of the range bounders of the polynomial models -- Taylor models
// (mc::TModel), Chebyshev models (mc::CModel) and sparse Chebyshev models
// (mc::SCModel): every bounder of a model (NAIVE, LSB, EIGEN, BERNSTEIN,
// HYBRID) must enclose the range of the polynomial part of a model, here the
// values at the vertices of the box and at random points, for four functions of
// 2 to 4 variables, models of order 2, 3 and 5, and the Bernstein bounder at
// the order of the model and at twice that order.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o POLYBND-TEST POLYBND-TEST.cpp
//       (with the libraries of cmodel.hpp: armadillo, lapack, blas)
// =============================================================================

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>
#include "interval.hpp"
#include "tmodel.hpp"
#include "cmodel.hpp"
#include "scmodel.hpp"

typedef mc::Interval I;
typedef mc::TModel<I> TM;
typedef mc::TVar<I> TV;
typedef mc::CModel<I> CM;
typedef mc::CVar<I> CV;
typedef mc::SCModel<I> SCM;
typedef mc::SCVar<I> SCV;

static int nfail = 0;
static void
check(std::string const& what, bool const ok)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  if (!ok) ++nfail;
}

// The functions of the checks
template <typename U>
U
fun(unsigned const ifun, std::vector<U> const& X)
{
  switch (ifun)
  {
    case 0:
      return X[0] + X[1];
    case 1:
      return exp(X[0]) * X[1] - sqr(X[1]) * X[0];
    case 2:
      return X[0] * X[1] * X[2] + sqr(X[0] - X[2]) - exp(0.5 * X[1]);
    default:
      return X[0] * X[3] - sqr(X[1]) * X[2] + exp(0.3 * (X[0] - X[3])) * X[1];
  }
}
static unsigned const NFUN       = 4;
static unsigned const nvar[NFUN] = {2, 2, 3, 4};

// Value of the polynomial part of a model at a point
static double
polval(TV const& Y, std::vector<double> const& x)
{
  return Y.P(x.data());
}
static double
polval(CV const& Y, std::vector<double> const& x)
{
  return Y.P(x.data());
}
static double
polval(SCV const& Y, std::vector<double> const& x)
{
  std::map<unsigned, double> xmap;
  for (unsigned i = 0; i < x.size(); i++) xmap[i] = x[i];
  return Y.P(xmap);
}

// Enclosure of the sampled range of the polynomial part by each bounder in <a>types</a>; returns the largest
// ratio of the width of a bound to the width of the sampled range
template <typename MOD, typename VAR>
double
enclosure(std::string const& name, unsigned const ifun, unsigned const nord,
          unsigned const bernord,
          std::vector<std::pair<int, std::string>> const& types,
          std::vector<I> const& box)
{
  unsigned const n = nvar[ifun];
  // The dense models are built for a number of variables, the sparse ones take their variables as they come
  std::unique_ptr<MOD> pmod;
  if constexpr (std::is_constructible_v<MOD, unsigned, unsigned>)
    pmod.reset(new MOD(n, nord));
  else
    pmod.reset(new MOD(nord));
  MOD& mod                    = *pmod;
  mod.options.BERNSTEIN_ORDER = bernord;
  std::vector<VAR> X(n);
  for (unsigned i = 0; i < n; i++) X[i].set(&mod, i, box[i]);
  VAR const Y = fun(ifun, X);

  // Values at the vertices of the box and at random points
  std::mt19937 gen(ifun + 1);
  std::uniform_real_distribution<double> unif(0., 1.);
  double lo = 1e300, up = -1e300;
  std::vector<double> x(n);
  for (unsigned s = 0; s < 5000; s++)
  {
    for (unsigned i = 0; i < n; i++)
    {
      double const t = (s < (1u << n) ? ((s >> i) & 1) : unif(gen));
      x[i]           = box[i].l() + t * (box[i].u() - box[i].l());
    }
    double const v = polval(Y, x);
    lo             = std::min(lo, v);
    up             = std::max(up, v);
  }

  double ratio     = 0.;
  double const tol = 1e-9 * (1. + std::max(std::fabs(lo), std::fabs(up)));
  for (auto const& [type, tag] : types)
  {
    I const bnd = Y.bndpol(type);
    std::ostringstream what;
    what << name << ", function " << ifun << ", order " << nord;
    if (bernord) what << ", Bernstein order " << bernord;
    what << ", " << tag << ": [" << std::setprecision(4) << bnd.l() << ", "
         << bnd.u() << "] encloses [" << lo << ", " << up << "]";
    check(what.str(), bnd.l() <= lo + tol && bnd.u() >= up - tol);
    ratio = std::max(ratio, (bnd.u() - bnd.l()) / (up - lo));
  }
  return ratio;
}

int
main()
{
  std::vector<std::pair<int, std::string>> const dense{
      {TM::Options::NAIVE, "NAIVE"},
      {TM::Options::LSB, "LSB"},
      {TM::Options::EIGEN, "EIGEN"},
      {TM::Options::BERNSTEIN, "BERNSTEIN"},
      {TM::Options::HYBRID, "HYBRID"}};
  std::vector<std::pair<int, std::string>> const sparse{
      {SCM::Options::NAIVE, "NAIVE"},
      {SCM::Options::LSB, "LSB"},
      {SCM::Options::EIGEN, "EIGEN"},
      {SCM::Options::BERNSTEIN, "BERNSTEIN"},
      {SCM::Options::HYBRID, "HYBRID"}};
  std::vector<std::pair<int, std::string>> const bern{
      {TM::Options::BERNSTEIN, "BERNSTEIN"}};
  std::vector<std::pair<int, std::string>> const sbern{
      {SCM::Options::BERNSTEIN, "BERNSTEIN"}};
  check("the bounders of the Taylor and Chebyshev models have the same numbers",
        (int)TM::Options::NAIVE == (int)CM::Options::NAIVE &&
            (int)TM::Options::LSB == (int)CM::Options::LSB &&
            (int)TM::Options::EIGEN == (int)CM::Options::EIGEN &&
            (int)TM::Options::BERNSTEIN == (int)CM::Options::BERNSTEIN &&
            (int)TM::Options::HYBRID == (int)CM::Options::HYBRID);

  // A box that is neither centred nor a cube
  std::vector<I> box{I(-1., 1.5), I(-0.7, 1.7), I(-0.4, 1.9), I(-0.1, 2.1)};

  for (unsigned nord : {2u, 3u, 5u})
    for (unsigned ifun = 0; ifun < NFUN; ifun++)
    {
      std::cout << "\n--- Function " << ifun << " (" << nvar[ifun]
                << " variables), order " << nord << std::endl;
      enclosure<TM, TV>("Taylor", ifun, nord, 0, dense, box);
      enclosure<CM, CV>("Chebyshev", ifun, nord, 0, dense, box);
      enclosure<SCM, SCV>("sparse Chebyshev", ifun, nord, 0, sparse, box);
      // The Bernstein bounder at twice the order of the model: tighter, still an enclosure
      double const rT =
          enclosure<TM, TV>("Taylor", ifun, nord, 2 * nord, bern, box);
      double const rC =
          enclosure<CM, CV>("Chebyshev", ifun, nord, 2 * nord, bern, box);
      double const rS = enclosure<SCM, SCV>("sparse Chebyshev", ifun, nord,
                                            2 * nord, sbern, box);
      std::ostringstream what;
      what << "Bernstein at twice the order: within 15% of the sampled range ("
           << std::setprecision(3) << rT << ", " << rC << ", " << rS << ")";
      check(what.str(), rT < 1.15 && rC < 1.15 && rS < 1.15);
    }

  // The case that showed the defect of the exponent table: x + y on [-1,1]^2 at order 3, whose Bernstein
  // coefficients at the corners (3,3) are the extreme ones
  std::cout << "\n--- x + y on [-1,1]^2, order 3" << std::endl;
  {
    std::vector<I> unit{I(-1., 1.), I(-1., 1.)};
    for (unsigned bernord : {0u, 4u, 6u})
    {
      CM cmod(2, 3);
      cmod.options.BERNSTEIN_ORDER = bernord;
      CV CX(&cmod, 0, unit[0]), CY(&cmod, 1, unit[1]);
      I const bC = (CX + CY).bndpol(CM::Options::BERNSTEIN);
      TM tmod(2, 3);
      tmod.options.BERNSTEIN_ORDER = bernord;
      TV TX(&tmod, 0, unit[0]), TY(&tmod, 1, unit[1]);
      I const bT = (TX + TY).bndpol(TM::Options::BERNSTEIN);
      std::ostringstream what;
      what << "Bernstein order " << (bernord ? bernord : 3)
           << ": [-2, 2] for the Chebyshev and Taylor models";
      check(what.str(), std::fabs(bC.l() + 2.) < 1e-12 &&
                            std::fabs(bC.u() - 2.) < 1e-12 &&
                            std::fabs(bT.l() + 2.) < 1e-12 &&
                            std::fabs(bT.u() - 2.) < 1e-12);
    }
  }

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
