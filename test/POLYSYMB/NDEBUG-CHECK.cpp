// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// NDEBUG-CHECK.cpp
// Checks that the products of sparse polynomials (mc::SPoly) and of sparse
// Chebyshev models (mc::SCModel, mc::SICModel) do not depend on the assertions:
// this file defines NDEBUG before it includes the headers, as a program built
// on MC++ with -DNDEBUG does. The products used to insert the variable of a
// lifted monomial within an assertion, and lost it without.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o NDEBUG-CHECK NDEBUG-CHECK.cpp
// =============================================================================

#ifndef NDEBUG
#define NDEBUG
#endif

#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include "interval.hpp"
#include "spoly.hpp"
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

// The expression of the checks, a product of sums in three variables
template <typename U>
U
fun(U const& x, U const& y, U const& z)
{
  return (x + 2. * y - z) * (x * y + z - 1.) * (y - 0.5 * z);
}

int
main()
{
  double const x0[3] = {0.3, -0.6, 0.8};

  std::cout << "\n--- With NDEBUG defined" << std::endl;
  for (int basis : {mc::SPoly<>::Options::MONOM, mc::SPoly<>::Options::CHEB})
  {
    std::string const name =
        (basis == mc::SPoly<>::Options::MONOM ? "MONOM" : "CHEB");
    mc::SPoly<>::options.BASIS = basis;
    mc::SPoly<> X[3];
    for (unsigned i = 0; i < 3; i++) X[i].var(i);
    mc::SPoly<> const P = fun(X[0], X[1], X[2]);
    std::map<unsigned, double> const xmap{{0, x0[0]}, {1, x0[1]}, {2, x0[2]}};
    check("SPoly, " + name +
              ": a product of three sums in three variables, its value and its "
              "order",
          std::fabs(P.eval(xmap) - fun(x0[0], x0[1], x0[2])) < 1e-13 &&
              P.maxord() == 4 && P.nvar() == 3);
  }
  mc::SPoly<>::options.BASIS = mc::SPoly<>::Options::MONOM;

  {
    mc::SCModel<I> mod(4);
    mc::SCVar<I> X(&mod, 0, I(-1., 1.)), Y(&mod, 1, I(-1., 1.)),
        Z(&mod, 2, I(0., 1.));
    mc::SCVar<I> const F = fun(X, Y, Z);
    std::map<unsigned, double> const xmap{{0, x0[0]}, {1, x0[1]}, {2, x0[2]}};
    check("SCModel: the same product, the value of its polynomial part",
          std::fabs(F.P(xmap) - fun(x0[0], x0[1], x0[2])) < 1e-13);
  }

  {
    mc::SICModel<I> mod(4);
    mc::SICVar<I> X(&mod, 0, I(-1., 1.)), Y(&mod, 1, I(-1., 1.)),
        Z(&mod, 2, I(0., 1.));
    mc::SICVar<I> const F = fun(X, Y, Z);
    I const B             = F.B();
    check("SICModel: the same product, its bound encloses the value at a point",
          B.l() <= fun(x0[0], x0[1], x0[2]) &&
              fun(x0[0], x0[1], x0[2]) <= B.u() && B.u() - B.l() < 20.);
  }

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
