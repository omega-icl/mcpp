// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// SMODEL-MIXED-CHECK.cpp
// Checks of the sparse polynomial models (mc::SCModel, mc::SICModel) with the
// option MIXED_IA, which intersects the bound of a model with the bound of
// the same expression in the interval arithmetic: for each univariate
// function, alone and in a composite expression, the bound of the model must
// enclose the values of the function on a grid, and the bound with the option
// be within the bound without it. The ranges are such that no two functions
// share their range.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SMODEL-MIXED-CHECK
//       SMODEL-MIXED-CHECK.cpp
//       (with the libraries of scmodel.hpp: armadillo, lapack, blas)
// =============================================================================

#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "interval.hpp"
#include "scmodel.hpp"
#include "sicmodel.hpp"

typedef mc::Interval I;

static int nfail = 0;
static void
check(std::string const& what, bool const ok)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  if (!ok) ++nfail;
}

static std::string
str(I const& B)
{
  std::ostringstream o;
  o << std::setprecision(4) << "[" << B.l() << ", " << B.u() << "]";
  return o.str();
}

// A univariate function in the arithmetic of a model and in real arithmetic,
// with the range of its argument
template <typename VAR>
struct Univ
{
  std::string name;
  I X;
  std::function<VAR(VAR const&)> model;
  std::function<double(double)> value;
};

template <typename VAR>
static std::vector<Univ<VAR>>
functions()
{
  using std::pow;
  return {{"inv", I(0.5, 3.), [](VAR const& x) { return inv(x); },
           [](double x) { return 1. / x; }},
          {"sqrt", I(0.5, 2.), [](VAR const& x) { return sqrt(x); },
           [](double x) { return std::sqrt(x); }},
          {"exp", I(-1., 2.), [](VAR const& x) { return exp(x); },
           [](double x) { return std::exp(x); }},
          {"log", I(1.2, 3.), [](VAR const& x) { return log(x); },
           [](double x) { return std::log(x); }},
          {"xlog", I(0.5, 2.), [](VAR const& x) { return xlog(x); },
           [](double x) { return x * std::log(x); }},
          {"sqr", I(-1., 2.), [](VAR const& x) { return sqr(x); },
           [](double x) { return x * x; }},
          {"pow(.,3)", I(-1., 2.), [](VAR const& x) { return pow(x, 3); },
           [](double x) { return x * x * x; }},
          {"pow(.,-2)", I(0.5, 3.), [](VAR const& x) { return pow(x, -2); },
           [](double x) { return 1. / (x * x); }},
          {"pow(.,-3)", I(0.5, 3.), [](VAR const& x) { return pow(x, -3); },
           [](double x) { return 1. / (x * x * x); }},
          {"pow(.,4)", I(-1., 2.), [](VAR const& x) { return pow(x, 4); },
           [](double x) { return x * x * x * x; }},
          {"exp(2 .)", I(-1., 1.), [](VAR const& x) { return exp(2. * x); },
           [](double x) { return std::exp(2. * x); }},
          {"pow(.,1.5)", I(0.5, 2.), [](VAR const& x) { return pow(x, 1.5); },
           [](double x) { return std::pow(x, 1.5); }},
          {"cheb(.,3)", I(-0.8, 0.6), [](VAR const& x) { return cheb(x, 3); },
           [](double x) { return 4. * x * x * x - 3. * x; }},
          {"cos", I(-1., 2.), [](VAR const& x) { return cos(x); },
           [](double x) { return std::cos(x); }},
          {"sin", I(-1., 2.), [](VAR const& x) { return sin(x); },
           [](double x) { return std::sin(x); }},
          {"tan", I(-1., 1.), [](VAR const& x) { return tan(x); },
           [](double x) { return std::tan(x); }},
          {"acos", I(-0.8, 0.6), [](VAR const& x) { return acos(x); },
           [](double x) { return std::acos(x); }},
          {"asin", I(-0.8, 0.6), [](VAR const& x) { return asin(x); },
           [](double x) { return std::asin(x); }},
          {"atan", I(-1., 2.), [](VAR const& x) { return atan(x); },
           [](double x) { return std::atan(x); }},
          {"cosh", I(-1., 2.), [](VAR const& x) { return cosh(x); },
           [](double x) { return std::cosh(x); }},
          {"sinh", I(-1., 2.), [](VAR const& x) { return sinh(x); },
           [](double x) { return std::sinh(x); }},
          {"tanh", I(-1., 2.), [](VAR const& x) { return tanh(x); },
           [](double x) { return std::tanh(x); }},
          {"erf", I(-1., 2.), [](VAR const& x) { return erf(x); },
           [](double x) { return std::erf(x); }},
          {"erfc", I(-1., 2.), [](VAR const& x) { return erfc(x); },
           [](double x) { return std::erfc(x); }},
          {"fabs", I(-1., 2.), [](VAR const& x) { return fabs(x); },
           [](double x) { return std::fabs(x); }}};
}

template <typename MOD, typename VAR>
static void
check_model(std::string const& name)
{
  std::cout << "\n--- " << name << std::endl;
  for (auto const& f : functions<VAR>())
  {
    // Range of the function and of a composite expression on a grid
    double lo = 1e300, up = -1e300, clo = 1e300, cup = -1e300;
    for (unsigned k = 0; k <= 1000; k++)
    {
      double const x = f.X.l() + k * (f.X.u() - f.X.l()) / 1000.;
      double const v = f.value(x), c = v * x - 2. * v + x;
      lo  = std::min(lo, v);
      up  = std::max(up, v);
      clo = std::min(clo, c);
      cup = std::max(cup, c);
    }
    double const tol = 1e-9;

    // The bounds with and without the intersection with the interval bounds
    I B[2], C[2];
    std::string err;
    for (bool mixed : {false, true})
    {
      try
      {
        MOD mod(3);
        mod.options.MIXED_IA = mixed;
        VAR X(&mod, 0, f.X);
        VAR const Y = f.model(X);
        VAR const Z = Y * X - 2. * Y + X;
        B[mixed]    = Y.B();
        C[mixed]    = Z.B();
      }
      catch (I::Exceptions& e)
      {
        err = e.what();
      }
      catch (typename MOD::Exceptions& e)
      {
        err = e.what();
      }
    }
    if (!err.empty())
    {
      check(f.name + ": exception " + err, false);
      continue;
    }
    check(f.name + " on " + str(f.X) + ", range " + str(I(lo, up)) +
              ": bound " + str(B[1]) + " with MIXED_IA, " + str(B[0]) +
              " without",
          B[1].l() <= lo + tol && B[1].u() >= up - tol &&
              B[0].l() <= lo + tol && B[0].u() >= up - tol &&
              B[1].l() >= B[0].l() - tol && B[1].u() <= B[0].u() + tol);
    check("    f(x) x - 2 f(x) + x, range " + str(I(clo, cup)) + ": bound " +
              str(C[1]) + " with MIXED_IA, " + str(C[0]) + " without",
          C[1].l() <= clo + tol && C[1].u() >= cup - tol &&
              C[0].l() <= clo + tol && C[0].u() >= cup - tol);
  }
}

int
main()
{
  check_model<mc::SCModel<I>, mc::SCVar<I>>("SCModel");
  check_model<mc::SICModel<I>, mc::SICVar<I>>("SICModel");

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
