// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// SPOLY-CHECK.cpp
// Checks of mc::SPoly, the sparse multivariate polynomials in the monomial or
// Chebyshev basis: the assignment of the options; values, derivatives and
// factors against the expression the polynomial was built from, in both bases;
// the conversion between the bases.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SPOLY-CHECK SPOLY-CHECK.cpp
// =============================================================================

#include <cmath>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include "spoly.hpp"

typedef mc::SPoly<> t_SPoly;

static int nfail = 0;
static void
check(std::string const& what, bool const ok)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  if (!ok) ++nfail;
}

// The expression of the checks, P = (x0 + x1^2 - 2 x2)^3, and its derivatives
static double
fun(double const* x)
{
  return std::pow(x[0] + x[1] * x[1] - 2. * x[2], 3);
}
static double
dfun(double const* x, unsigned const i)
{
  double const s = 3. * std::pow(x[0] + x[1] * x[1] - 2. * x[2], 2);
  return i == 0 ? s : (i == 1 ? 2. * x[1] * s : -2. * s);
}

int
main()
{
  size_t const NX = 3;
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> unif(-1., 1.);

  std::cout << "\n--- Options" << std::endl;
  {
    t_SPoly::Options opt1, opt2;
    opt1.BASIS    = t_SPoly::Options::CHEB;
    opt1.REMZERO  = false;
    opt1.DISPLEN  = 9;
    opt1.DISPLINE = false;
    opt2          = opt1;
    check("assignment copies BASIS, REMZERO, DISPLEN and DISPLINE",
          opt2.BASIS == opt1.BASIS && opt2.REMZERO == opt1.REMZERO && opt2.DISPLEN == opt1.DISPLEN &&
              opt2.DISPLINE == opt1.DISPLINE);
    opt1.DISPLEN  = 0;
    opt1.DISPLINE = true;
    opt2          = opt1;
    check("assignment with DISPLEN = 0 and DISPLINE = true", opt2.DISPLEN == 0 && opt2.DISPLINE == true);
    t_SPoly::Options opt3(opt1);
    check("copy constructor likewise", opt3.DISPLEN == 0 && opt3.DISPLINE == true);
  }

  for (int basis : {t_SPoly::Options::MONOM, t_SPoly::Options::CHEB})
  {
    std::string const name = (basis == t_SPoly::Options::MONOM ? "MONOM" : "CHEB");
    std::cout << "\n--- Basis " << name << std::endl;
    t_SPoly::options.BASIS = basis;

    t_SPoly X[NX];
    for (unsigned i = 0; i < NX; i++) X[i].var(i);
    t_SPoly P = pow(X[0] + sqr(X[1]) - 2. * X[2], 3);
    check(name + ": 3 variables, order 6", P.nvar() == 3 && P.maxord() == 6);

    // Values, derivatives and factors at sample points of [-1,1]^3
    double errval = 0., errder = 0., errfac = 0.;
    auto const& facmap = P.factor(0);
    for (unsigned s = 0; s < 50; s++)
    {
      double x[NX];
      std::map<unsigned, double> xmap;
      for (unsigned i = 0; i < NX; i++) xmap[i] = x[i] = unif(gen);
      errval = std::max(errval, std::fabs(P.eval(xmap) - fun(x)));
      for (unsigned i = 0; i < NX; i++)
        errder = std::max(errder, std::fabs(P.diff(i).eval(xmap) - dfun(x, i)));
      // P = sum_k factor_k(x1,x2) b_k(x0), with b_k the k-th basis function
      double val = 0.;
      for (auto const& [ord, fac] : facmap)
        val += fac.eval(xmap) *
               (basis == t_SPoly::Options::MONOM ? std::pow(x[0], ord) : std::cos(ord * std::acos(x[0])));
      errfac = std::max(errfac, std::fabs(val - fun(x)));
    }
    check(name + ": values at 50 points", errval < 1e-12);
    check(name + ": derivatives in each variable at 50 points", errder < 1e-11);
    check(name + ": factors in x0 at 50 points", errfac < 1e-12);
    check(name + ": the derivative in a variable that does not participate is zero", P.diff(7).nmon() == 0);

    // Conversion to the other basis: the same function
    int const other = (basis == t_SPoly::Options::MONOM ? t_SPoly::Options::CHEB : t_SPoly::Options::MONOM);
    t_SPoly Q(P);
    Q.convert(other);
    t_SPoly::options.BASIS = other;
    double errcnv = 0.;
    for (unsigned s = 0; s < 50; s++)
    {
      double x[NX];
      std::map<unsigned, double> xmap;
      for (unsigned i = 0; i < NX; i++) xmap[i] = x[i] = unif(gen);
      errcnv = std::max(errcnv, std::fabs(Q.eval(xmap) - fun(x)));
    }
    check(name + ": converted to the other basis, the same values", errcnv < 1e-12);
    // ... where the expression expands into the same polynomial
    t_SPoly Y[NX];
    for (unsigned i = 0; i < NX; i++) Y[i].var(i);
    t_SPoly R = pow(Y[0] + sqr(Y[1]) - 2. * Y[2], 3);
    R -= Q;
    double maxcoef = 0.;
    for (auto const& [mon, coef] : R.mapmon()) maxcoef = std::max(maxcoef, std::fabs(coef));
    check(name + ": converted to the other basis, the coefficients of the expansion in that basis", maxcoef < 1e-12);
  }
  t_SPoly::options.BASIS = t_SPoly::Options::MONOM;

  std::cout << "\n" << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)" : "All checks passed") << std::endl;
  return nfail ? 1 : 0;
}
