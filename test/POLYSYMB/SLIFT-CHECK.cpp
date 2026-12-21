// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// SLIFT-CHECK.cpp
// Checks of the basis of the sparse polynomials in a lifting environment
// (mc::SLiftEnv::Options::BASIS): the polynomials of the lifted expressions
// are in the basis of the environment, or in the default basis of the sparse
// polynomials when the option is negative, and are transcribed into the DAG
// (mc::SLiftEnv::insert_dag) in their own basis, whatever the default is by
// then.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SLIFT-CHECK SLIFT-CHECK.cpp
//       (with the libraries of ffunc.hpp: armadillo, lapack, blas)
// =============================================================================

#include <cmath>
#include <iostream>
#include <string>
#include "slift.hpp"

typedef mc::SLiftVar::t_poly t_poly;
typedef t_poly::t_mon t_mon;

static int nfail = 0;
static void
check(std::string const& what, bool const ok)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  if (!ok) ++nfail;
}

int
main()
{
  int const MONOM = t_poly::Options::MONOM, CHEB = t_poly::Options::CHEB;
  double const x0[2] = {0.3, -0.6};
  auto fun           = [](double const* x)
  { return (x[0] * x[0] + 2. * x[1]) * (x[0] - x[1] * x[1]) + 1.; };

  // The expression (x^2 + 2 y)(x - y^2) + 1 expanded in the lifting arithmetic, with the basis <a>envbasis</a> of
  // the environment under the default <a>dflt</a> of the sparse polynomials, then transcribed into the DAG under
  // the other default
  for (int envbasis : {-1, MONOM, CHEB})
    for (int dflt : {MONOM, CHEB})
    {
      std::string const tag =
          std::string("environment ") +
          (envbasis < 0 ? "default" : (envbasis == MONOM ? "MONOM" : "CHEB")) +
          ", default " + (dflt == MONOM ? "MONOM" : "CHEB") + ": ";
      int const expected = (envbasis < 0 ? dflt : envbasis);

      mc::FFGraph DAG;
      mc::FFVar X[2];
      for (unsigned i = 0; i < 2; i++) X[i].set(&DAG);
      mc::SLiftEnv env(&DAG);
      env.options.KEEPFACT = false;  // expand the products
      env.options.BASIS    = envbasis;

      t_poly::options.BASIS = dflt;
      mc::SLiftVar SX(&env, X[0]), SY(&env, X[1]);
      mc::SLiftVar const SF = (sqr(SX) + 2. * SY) * (SX - sqr(SY)) + 1.;
      check(tag +
                "basis of the environment, of the variables and of the "
                "expanded polynomial",
            env.basis() == expected && SX.numer().basis() == expected &&
                SF.numer().basis() == expected && SF.denom().nmon() == 1 &&
                SF.denom().maxord() == 0);
      // x^3 in the monomial basis, T3(x)/4 + ... in the Chebyshev one
      double const c3 = SF.numer().coef(
          t_mon(SX.numer().mapmon().cbegin()->first.expr.cbegin()->first, 3));
      check(tag + "coefficient of the third-order term in x",
            std::fabs(c3 - (expected == MONOM ? 1. : 0.25)) < 1e-14);

      // Transcription into the DAG, under the other default
      t_poly::options.BASIS = (dflt == MONOM ? CHEB : MONOM);
      mc::FFVar F           = env.insert_dag(SF.numer());
      double val;
      DAG.eval(1, &F, &val, 2, X, x0);
      check(tag +
                "transcribed into the DAG under the other default: the value "
                "of the expression",
            std::fabs(val - fun(x0)) < 1e-13);
    }
  t_poly::options.BASIS = MONOM;

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
