// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// SPOLYBND-CHECK.cpp
// Checks of the range bounders of the sparse polynomials (mc::SPolyBnd): the
// naive, Lin & Stadtherr, Bernstein and eigenvalue bounders, and the
// intersections of their bounds, must enclose the range of a polynomial -- here
// its values at the vertices of the box and at random points -- in the monomial
// and Chebyshev bases, for real and interval coefficients, for variables in
// [-1,1] or in given ranges, in interval and in McCormick arithmetic. Also the
// cases where a bounder is exact, the errors, the bounders of the sparse
// polynomial models (mc::SCModel, mc::SICModel), which are the same ones, and
// the concurrent use of the Bernstein bounder.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SPOLYBND-CHECK SPOLYBND-CHECK.cpp
//       (with the libraries of scmodel.hpp: armadillo, lapack, blas)
// =============================================================================

#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "interval.hpp"
#include "mccormick.hpp"
#ifdef MC__USE_BOOST
#include "mcboost.hpp"
#endif
#include "scmodel.hpp"
#include "sicmodel.hpp"
#include "spolybnd.hpp"

typedef mc::Interval I;
typedef mc::McCormick<I> MC;
typedef mc::SPoly<> SP;
typedef mc::SMon<> SM;
typedef mc::SPolyBnd<I> SPB;
typedef SPB::Options OPT;
typedef std::set<OPT::BOUNDER_TYPE> t_set;
typedef mc::SCModel<I> SCM;
typedef mc::SCVar<I> SCV;
typedef mc::SICModel<I> SICM;
typedef mc::SICVar<I> SICV;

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

static bool
encloses(I const& B, I const& R)
{
  double const tol = 1e-9 * (1. + std::max(std::fabs(R.l()), std::fabs(R.u())));
  return B.l() <= R.l() + tol && B.u() >= R.u() - tol;
}

static bool
equals(I const& B, double const& l, double const& u)
{
  return std::fabs(B.l() - l) < 1e-12 && std::fabs(B.u() - u) < 1e-12;
}

// Points of a box: its vertices first, then random points
static std::vector<std::map<unsigned, double>>
points(std::map<unsigned, I> const& box, unsigned const npts = 4000)
{
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> unif(0., 1.);
  std::vector<std::map<unsigned, double>> pts(npts);
  unsigned const n = box.size();
  for (unsigned s = 0; s < npts; s++)
  {
    unsigned i = 0;
    for (auto const& [var, X] : box)
    {
      double const t = (s < (1u << n) ? ((s >> i) & 1) : unif(gen));
      pts[s][var]    = X.l() + t * (X.u() - X.l());
      ++i;
    }
  }
  return pts;
}

// Sampled range of a function over a box
template <typename FUN>
static I
sampled(FUN const& fun, std::map<unsigned, I> const& box)
{
  double lo = 1e300, up = -1e300;
  for (auto const& x : points(box))
  {
    double const v = fun(x);
    lo             = std::min(lo, v);
    up             = std::max(up, v);
  }
  return I(lo, up);
}

// The polynomials of the checks, from the variables in a basis
static SP
poly(unsigned const ipol, int const basis)
{
  SP X(std::make_pair(SM(0u), 1.), basis), Y(std::make_pair(SM(1u), 1.), basis),
      Z(std::make_pair(SM(2u), 1.), basis);
  switch (ipol)
  {
    case 0:
      return sqr(X) - 3. * X + 2. * sqr(Y) + Y - 0.5 * X * Y;
    case 1:
      return sqr(X + Y) + sqr(Z - X) - X * Y * Z + Z * Z * Z - 2. * Z;
    case 2:
      return sqr(sqr(X)) - sqr(X) * Y + Y - 0.3;
    case 3:
      return X * Y + Y * Z + X * Z;
    default:
      return 1e-9 * sqr(X) + X - sqr(Y) + sqr(Z) * X - 4. * Y * Z + 1.;
  }
}
static unsigned const NPOL = 5;

static t_set const ALL{OPT::NAIVE, OPT::LSB, OPT::BERNSTEIN, OPT::EIGEN};

// 1. The bounders on sparse polynomials, in the two bases, for given ranges and
// for variables in [-1,1]
static void
check_spoly()
{
  std::cout
      << "\n--- Sparse polynomials: every bounder encloses the sampled range"
      << std::endl;
  std::map<unsigned, I> const unit{
      {0, I(-1., 1.)}, {1, I(-1., 1.)}, {2, I(-1., 1.)}};
  // The Chebyshev basis needs its variables in [-1,1]; the monomial basis takes
  // any range
  std::map<unsigned, I> const boxes[2] = {
      {{0, I(-1., 2.)}, {1, I(0., 1.)}, {2, I(-0.5, 3.)}},
      {{0, I(-1., 0.5)}, {1, I(-0.3, 1.)}, {2, I(0.2, 0.9)}}};
  for (int basis : {(int)SP::Options::MONOM, (int)SP::Options::CHEB})
    for (unsigned ipol = 0; ipol < NPOL; ipol++)
      for (bool ranges : {false, true})
      {
        SP const P = poly(ipol, basis);
        std::map<unsigned, I> box;
        for (auto const& var : P.setvar())
          box[var] = (ranges ? boxes[basis].at(var) : unit.at(var));
        I const R     = sampled([&](std::map<unsigned, double> const& x)
                            { return P.eval(x); }, box);
        auto bndbasis = (ranges ? SPB::basis(P.mapmon(), basis, box)
                                : std::map<unsigned, std::vector<I>>());

        std::vector<std::pair<std::string, I>> bnd{
            {"NAIVE", SPB::naive(P.mapmon(), basis, bndbasis)},
            {"LSB", SPB::LSB(P.mapmon(), basis, bndbasis)},
            {"EIGEN", SPB::eigen(P.mapmon(), basis, bndbasis)},
            {"BERNSTEIN", SPB::bernstein(P.mapmon(), basis, bndbasis)},
            {"BERNSTEIN(8)", SPB::bernstein(P.mapmon(), basis, bndbasis, 8)}};
        bool ok = true;
        std::ostringstream what;
        what << (basis ? "Chebyshev" : "monomial") << " basis, polynomial "
             << ipol << (ranges ? ", given ranges" : ", variables in [-1,1]")
             << ", range " << str(R) << ":";
        for (auto const& [name, B] : bnd)
        {
          what << " " << name << " " << str(B);
          ok = ok && encloses(B, R);
        }
        check(what.str(), ok);

        // The bounds of several bounders are intersected; none stands for the
        // naive bounder
        I const BH =
            SPB::bound(P.mapmon(), basis, bndbasis, {OPT::LSB, OPT::EIGEN});
        I const BA = SPB::bound(P.mapmon(), basis, bndbasis, ALL, 8);
        I const B0 = SPB::bound(P.mapmon(), basis, bndbasis, t_set());
        bool inall = true;
        for (unsigned k : {0u, 1u, 2u, 4u})
          inall = inall && encloses(bnd[k].second, BA);
        check("    {LSB, EIGEN} " + str(BH) + " and all four " + str(BA) +
                  ": enclose the range, within each bound",
              encloses(BH, R) && encloses(BA, R) &&
                  encloses(bnd[1].second, BH) && encloses(bnd[2].second, BH) &&
                  inall && B0.l() == bnd[0].second.l() &&
                  B0.u() == bnd[0].second.u());

        // An object carries the selection of the bounders
        SPB bounder;
        bounder.options.BOUNDER         = ALL;
        bounder.options.BERNSTEIN_ORDER = 8;
        I const BO = (ranges ? bounder.bound(P, box) : bounder.bound(P));
        check("    the same from an object with these options",
              BO.l() == BA.l() && BO.u() == BA.u());
      }
}

// 2. Cases where a bounder is exact
static void
check_exact()
{
  std::cout << "\n--- Exact cases" << std::endl;
  std::map<unsigned, std::vector<I>> const unit;
  SP X(0u), Y(1u), Z(2u), W(3u);
  {
    SP const P = sqr(X + Y);
    I const BL = SPB::LSB(P.mapmon(), P.basis(), unit),
            BE = SPB::eigen(P.mapmon(), P.basis(), unit);
    check("(x+y)^2 on [-1,1]^2: EIGEN " + str(BE) +
              " is the range [0,4], LSB " + str(BL) + " is [-2,4]",
          equals(BE, 0., 4.) && equals(BL, -2., 4.));
  }
  {
    // Two blocks of coupled variables and a variable on its own
    SP const P = sqr(X + Y) + sqr(Z - W) + 3. * SP(4u) - 1.;
    I const BE = SPB::eigen(P.mapmon(), P.basis(), unit);
    check("(x+y)^2 + (z-w)^2 + 3v - 1 on [-1,1]^5: EIGEN " + str(BE) +
              " is the range [-4,10]",
          equals(BE, -4., 10.));
  }
  {
    SP XC(std::make_pair(SM(0u), 1.), SP::Options::CHEB),
        YC(std::make_pair(SM(1u), 1.), SP::Options::CHEB);
    SP const P = sqr(XC - YC);
    I const BE = SPB::eigen(P.mapmon(), P.basis(), unit);
    check("(x-y)^2 in the Chebyshev basis on [-1,1]^2: EIGEN " + str(BE) +
              " is the range [0,4]",
          equals(BE, 0., 4.));
  }
  {
    SP const P = X * (1. - X);
    std::map<unsigned, I> box{{0, I(0., 1.)}};
    auto bndbasis = SPB::basis(P.mapmon(), P.basis(), box);
    I const B2    = SPB::bernstein(P.mapmon(), P.basis(), bndbasis),
            B16   = SPB::bernstein(P.mapmon(), P.basis(), bndbasis, 16);
    check("x(1-x) on [0,1]: BERNSTEIN " + str(B2) +
              " is [0,0.5] at degree 2, " + str(B16) + " at degree 16",
          equals(B2, 0., 0.5) && std::fabs(B16.l()) < 1e-12 &&
              B16.u() >= 0.25 && B16.u() < 0.27);
  }
  {
    // Boxes with an end at zero: some Bernstein coefficients are zero
    SP const P = X * Y, Q = X * Y * Z - 2. * X * Y;
    std::map<unsigned, I> box{{0, I(0., 1.)}, {1, I(0., 1.)}, {2, I(-1., 0.)}};
    I const BP = SPB::bernstein(P.mapmon(), P.basis(),
                                SPB::basis(P.mapmon(), P.basis(), box)),
            BQ = SPB::bound(Q.mapmon(), Q.basis(),
                            SPB::basis(Q.mapmon(), Q.basis(), box),
                            t_set{OPT::BERNSTEIN});
    check("x*y on [0,1]^2: BERNSTEIN " + str(BP) +
              " is the range [0,1]; x*y*z - 2xy on [0,1]^2x[-1,0]: " + str(BQ) +
              " is the range [-3,0]",
          equals(BP, 0., 1.) && equals(BQ, -3., 0.));
  }
  {
    // A variable at a point is a constant of the polynomial
    SP const P = sqr(X) * Y - X * sqr(Y);
    std::map<unsigned, I> box{{0, I(0.5, 0.5)}, {1, I(0., 2.)}};
    I const B = SPB::bernstein(P.mapmon(), P.basis(),
                               SPB::basis(P.mapmon(), P.basis(), box));
    check("x^2 y - x y^2 on {0.5}x[0,2]: BERNSTEIN " + str(B) +
              " is the hull [-1.5,0.25] of the coefficients in y",
          equals(B, -1.5, 0.25));
  }
  {
    SP const P = sqr(X) + 2. * X * Y;
    std::map<unsigned, I> box{{0, I(1., 2.)}, {1, I(0., 3.)}};
    I const B = SPB::bernstein(P.mapmon(), P.basis(),
                               SPB::basis(P.mapmon(), P.basis(), box));
    check("x^2 + 2xy on [1,2]x[0,3]: BERNSTEIN " + str(B) +
              " is the range [1,16]",
          equals(B, 1., 16.));
  }
  {
    std::vector<I> const bm = SPB::basis(4, I(-0.5, 2.), SP::Options::MONOM),
                         bc = SPB::basis(4, I(-0.5, 1.), SP::Options::CHEB);
    check(
        "bounds of the basis functions: x^4 on [-0.5,2] is [0,16], T2 on "
        "[-0.5,1] is [-1,1]",
        bm.size() == 5 && equals(bm[4], 0., 16.) && equals(bm[3], -0.125, 8.) &&
            equals(bc[2], -1., 1.) && equals(bc[1], -0.5, 1.) &&
            equals(bc[0], 1., 1.));
  }
}

// 3. Interval coefficients
static void
check_interval()
{
  std::cout << "\n--- Interval coefficients" << std::endl;
  typedef std::map<SM, I, mc::lt_SMon<>> t_ipoly;
  for (int basis : {(int)SP::Options::MONOM, (int)SP::Options::CHEB})
  {
    SP X(std::make_pair(SM(0u), 1.), basis),
        Y(std::make_pair(SM(1u), 1.), basis);
    // Midpoint polynomial and radii of the coefficients
    SP const PM = 1.1 * sqr(X) - 0.5 * X * Y + 2.05 * sqr(Y) - 2.95 * X +
                  0.4 * Y + sqr(X) * Y + 0.05;
    t_ipoly IP;
    unsigned k = 0;
    std::vector<double> rad;
    for (auto const& [mon, coef] : PM.mapmon())
    {
      rad.push_back(0.02 * (1 + k++ % 3));
      IP[mon] = coef + rad.back() * I(-1., 1.);
    }
    std::map<unsigned, I> box{{0, I(-0.8, 0.6)}, {1, I(-0.2, 1.)}};
    // Sampled range: the coefficients at their bounds, by the sign of their
    // monomials
    double lo = 1e300, up = -1e300;
    for (auto const& x : points(box))
    {
      double vl = 0., vu = 0.;
      unsigned j = 0;
      for (auto const& [mon, coef] : PM.mapmon())
      {
        double const m = mon.eval(x, basis);
        vl += coef * m - rad[j] * std::fabs(m);
        vu += coef * m + rad[j] * std::fabs(m);
        ++j;
      }
      lo = std::min(lo, vl);
      up = std::max(up, vu);
    }
    I const R(lo, up);
    auto bndbasis = SPB::basis(IP, basis, box);
    I const BN    = SPB::naive(IP, basis, bndbasis),
            BL    = SPB::LSB(IP, basis, bndbasis),
            BE    = SPB::eigen(IP, basis, bndbasis),
            BB    = SPB::bernstein(IP, basis, bndbasis, 6),
            BA    = SPB::bound(IP, basis, bndbasis, ALL, 6);
    check(std::string(basis ? "Chebyshev" : "monomial") + " basis, range " +
              str(R) + ": NAIVE " + str(BN) + " LSB " + str(BL) + " EIGEN " +
              str(BE) + " BERNSTEIN(6) " + str(BB) + " all " + str(BA),
          encloses(BN, R) && encloses(BL, R) && encloses(BE, R) &&
              encloses(BB, R) && encloses(BA, R));
  }
  {
    // A square coefficient with a zero midpoint: no completion of the square
    t_ipoly IP{{SM(0u, 2), I(-1., 1.)}, {SM(0u), I(1.)}};
    std::map<unsigned, std::vector<I>> const unit;
    I const BL = SPB::LSB(IP, SP::Options::MONOM, unit),
            BE = SPB::eigen(IP, SP::Options::MONOM, unit);
    check("[-1,1] x^2 + x on [-1,1]: LSB " + str(BL) + " and EIGEN " + str(BE) +
              " enclose [-2,2]",
          encloses(BL, I(-2., 2.)) && encloses(BE, I(-2., 2.)) && BL.u() < 3. &&
              BE.u() < 3.);
  }
}

// 4. Another arithmetic than the interval type: McCormick relaxations
static void
check_mccormick()
{
  std::cout << "\n--- McCormick arithmetic" << std::endl;
  SP const P = poly(1, SP::Options::MONOM);
  std::map<unsigned, I> box{{0, I(-1., 2.)}, {1, I(0., 1.)}, {2, I(-0.5, 3.)}};
  std::map<unsigned, double> ref{{0, 0.7}, {1, 0.4}, {2, 1.9}};
  std::map<unsigned, MC> mcvar;
  for (auto const& [var, X] : box) mcvar[var] = MC(X, ref[var]);
  auto bndbasis = SPB::basis(P.mapmon(), P.basis(), mcvar);
  I const R     = sampled(
      [&](std::map<unsigned, double> const& x) { return P.eval(x); }, box);
  double const pv = P.eval(ref);
  MC const BN     = SPB::naive(P.mapmon(), P.basis(), bndbasis),
           BL     = SPB::LSB(P.mapmon(), P.basis(), bndbasis),
           BE     = SPB::eigen(P.mapmon(), P.basis(), bndbasis),
           BB     = SPB::bernstein(P.mapmon(), P.basis(), bndbasis),
           BA     = SPB::bound(P.mapmon(), P.basis(), bndbasis, ALL);
  bool ok         = true;
  for (MC const* B : {&BN, &BL, &BE, &BB, &BA})
    ok = ok && encloses(I(B->l(), B->u()), R) && B->cv() <= pv + 1e-9 &&
         B->cc() >= pv - 1e-9;
  check(
      "the bounds enclose the range, the relaxations the value at the "
      "reference point",
      ok);
  check(
      "the relaxations are tighter than the bounds for LSB and EIGEN at the "
      "reference point",
      BL.cv() > BL.l() + 1e-6 && BE.cv() > BE.l() + 1e-6);
}

// 5. Errors
static void
check_errors()
{
  std::cout << "\n--- Errors" << std::endl;
  SP XC(std::make_pair(SM(0u), 1.), SP::Options::CHEB),
      YC(std::make_pair(SM(1u), 1.), SP::Options::CHEB);
  SP const P  = sqr(XC) + YC;
  auto thrown = [](auto const& call) -> int
  {
    try
    {
      call();
    }
    catch (SPB::Exceptions const& e)
    {
      return e.ierr();
    }
    return 0;
  };
  std::map<unsigned, std::vector<I>> const unit;
  check("a basis that is neither the monomial nor the Chebyshev one",
        thrown([&]() { SPB::LSB(P.mapmon(), 2, unit); }) ==
            SPB::Exceptions::BASIS);
  check(
      "a range outside [-1,1] for a variable at a power above one in the "
      "Chebyshev basis",
      thrown(
          [&]() {
            SPB().bound(P,
                        std::map<unsigned, I>{{0, I(0., 2.)}, {1, I(0., 1.)}});
          }) == SPB::Exceptions::RANGE);
  check("... but not for a variable at power one",
        thrown(
            [&]() {
              SPB().bound(
                  P, std::map<unsigned, I>{{0, I(0., 1.)}, {1, I(0., 2.)}});
            }) == 0);
  check("no range for a variable",
        thrown([&]()
               { SPB().bound(P, std::map<unsigned, I>{{0, I(0., 1.)}}); }) ==
            SPB::Exceptions::NOVAR);
  check("no bound of the basis functions for a variable",
        thrown(
            [&]()
            {
              SPB::eigen(P.mapmon(), P.basis(),
                         std::map<unsigned, std::vector<I>>{
                             {0, {I(1.), I(0., 1.), I(-1., 1.)}}});
            }) == SPB::Exceptions::NOVAR);
}

// 6. The sparse polynomial models use the same bounders
template <typename U>
static U
fun(unsigned const ifun, std::vector<U> const& X)
{
  switch (ifun)
  {
    case 0:
      return exp(X[0]) * X[1] - sqr(X[1]) * X[0];
    case 1:
      return X[0] * X[1] * X[2] + sqr(X[0] - X[2]) - exp(0.5 * X[1]);
    default:
      return sqr(X[0] + X[1]) - 3. * X[0] * X[2] + 2. * sqr(X[2]) + X[1] -
             cos(X[0] - X[2]);
  }
}
static I
polrange(SCV const& Y, std::map<unsigned, double> const& x)
{
  return I(Y.P(x));
}
static I
polrange(SICV const& Y, std::map<unsigned, double> const& x)
{
  return Y.IP(x);
}
static I
polbound(SCV const& Y, int const type)
{
  return Y.bndpol(type);
}
static I
polbound(SICV const& Y, int const type)
{
  return Y.bound(type);
}

template <typename MOD, typename VAR>
static void
check_model(std::string const& name)
{
  std::map<unsigned, I> const box{
      {0, I(-1., 1.5)}, {1, I(-0.7, 1.7)}, {2, I(-0.4, 1.9)}};
  for (unsigned basis :
       {(unsigned)MOD::Options::CHEB, (unsigned)MOD::Options::MONOM})
    for (unsigned ifun = 0; ifun < 3; ifun++)
    {
      MOD mod(3);
      mod.options.BASIS           = basis;
      mod.options.BERNSTEIN_ORDER = 6;
      std::vector<VAR> X(3);
      for (unsigned i = 0; i < 3; i++) X[i].set(&mod, i, box.at(i));
      VAR const Y = fun(ifun, X);
      double lo = 1e300, up = -1e300;
      for (auto const& x : points(box))
      {
        I const v = polrange(Y, x);
        lo        = std::min(lo, v.l());
        up        = std::max(up, v.u());
      }
      I const R(lo, up);
      I const BN = polbound(Y, MOD::Options::NAIVE),
              BL = polbound(Y, MOD::Options::LSB),
              BB = polbound(Y, MOD::Options::BERNSTEIN),
              BE = polbound(Y, MOD::Options::EIGEN),
              BH = polbound(Y, MOD::Options::HYBRID);
      std::ostringstream what;
      what << name << ", "
           << (basis == (unsigned)MOD::Options::CHEB ? "Chebyshev" : "monomial")
           << " basis, function " << ifun << ", range " << str(R) << ": NAIVE "
           << str(BN) << " LSB " << str(BL) << " BERNSTEIN(6) " << str(BB)
           << " EIGEN " << str(BE) << " HYBRID " << str(BH);
      check(what.str(), encloses(BN, R) && encloses(BL, R) && encloses(BB, R) &&
                            encloses(BE, R) && encloses(BH, R) &&
                            encloses(BL, BH) && encloses(BE, BH));
    }
}

template <typename MOD, typename VAR>
static void
check_cache(std::string const& name)
{
  // T4 - T2 = 8x^4 - 10x^2 + 2 on [-1,1], after a bound in the monomial basis
  // with the same model
  MOD mod(4);
  mod.options.BASIS = MOD::Options::MONOM;
  VAR X(&mod, 0, I(-1., 1.));
  VAR P = sqr(sqr(X));
  (void)polbound(P, MOD::Options::BERNSTEIN);
  mod.options.BASIS = MOD::Options::CHEB;
  X.set(&mod, 0, I(-1., 1.));
  P         = cheb(X, 4) - cheb(X, 2);
  I const B = polbound(P, MOD::Options::BERNSTEIN);
  check(name + ": BERNSTEIN " + str(B) +
            " encloses the range [-1.125,2] of T4 - T2 after a change of basis "
            "of the model",
        encloses(B, I(-1.125, 2.)));
}

static void
check_models()
{
  std::cout << "\n--- Sparse polynomial models" << std::endl;
  check(
      "the bounders of the models have the numbers of those of the sparse "
      "polynomials",
      (int)SCM::Options::NAIVE == (int)OPT::NAIVE &&
          (int)SCM::Options::LSB == (int)OPT::LSB &&
          (int)SCM::Options::BERNSTEIN == (int)OPT::BERNSTEIN &&
          (int)SCM::Options::EIGEN == (int)OPT::EIGEN &&
          (int)SICM::Options::NAIVE == (int)OPT::NAIVE &&
          (int)SICM::Options::LSB == (int)OPT::LSB &&
          (int)SICM::Options::BERNSTEIN == (int)OPT::BERNSTEIN &&
          (int)SICM::Options::EIGEN == (int)OPT::EIGEN &&
          (int)SCM::Options::HYBRID == (int)SICM::Options::HYBRID &&
          SCM::Options::BOUNDER_NAME[4] == "HYBRID" &&
          SICM::Options::BOUNDER_NAME[3] == "EIGEN");
  check_model<SCM, SCV>("SCModel");
  check_model<SICM, SICV>("SICModel");

  // The bounder of a model is the default of its options
  {
    SCM mod(2);
    mod.options.BOUNDER_TYPE = SCM::Options::EIGEN;
    SCV X(&mod, 0, I(-1., 1.)), Y(&mod, 1, I(-1., 1.));
    SCV const P = sqr(X + Y);
    check("SCModel with BOUNDER_TYPE = EIGEN: (x+y)^2 on [-1,1]^2 bounded by " +
              str(P.B()) + ", the range [0,4]",
          equals(P.B(), 0., 4.));
  }

  // Bounds of the basis functions given by the caller
  {
    SCM mod(2);
    SCV X(&mod, 0, I(-1., 1.)), Y(&mod, 1, I(-1., 1.));
    SCV const P = X * Y;
    std::map<unsigned, std::vector<I>> bndbasis{
        {0, SPB::basis(2, I(-0.5, 0.8), SP::Options::CHEB)},
        {1, SPB::basis(2, I(-0.4, 0.75), SP::Options::CHEB)}};
    I const BL = P.bound(bndbasis, I(0.), SCM::Options::LSB),
            BB = P.bound(bndbasis, I(0.), SCM::Options::BERNSTEIN);
    check("SCModel: x*y for x in [-0.5,0.8], y in [-0.4,0.75]: LSB " + str(BL) +
              " and BERNSTEIN " + str(BB) + " are the range [-0.375,0.6]",
          equals(BL, -0.375, 0.6) && equals(BB, -0.375, 0.6));
  }
  {
    SICM mod(2);
    mod.options.BASIS = SICM::Options::MONOM;
    SICV X(&mod, 0, I(-1., 1.));
    SICV P = X + sqr(X);
    for (auto& [mon, coef] : P.coefmon())
      if (mon.tord == 2) coef = I(-1., 1.);
    I const B = P.bound(SICM::Options::LSB);
    check("SICModel: [-1,1] x^2 + x on [-1,1]: LSB " + str(B) +
              " encloses [-2,2]",
          encloses(B, I(-2., 2.)) && B.u() < 3.);
  }
  check_cache<SCM, SCV>("SCModel");
  check_cache<SICM, SICV>("SICModel");

  // Bounds of the basis functions and of the monomials from the ranges of the
  // variables of a model
  {
    SCM mod(3);
    SCV X(&mod, 0, I(1., 3.)), Y(&mod, 1, I(-2., 0.));
    std::map<unsigned, I> rng{{0, I(1.5, 3.)}, {1, I(-2., -1.)}};
    std::map<unsigned, std::vector<I>> bndbasis;
    mod.get_basis(3, rng, bndbasis);
    // Scaled ranges [-0.5,1] and [-1,0]: T2 and T3 on them
    std::map<SM, I, mc::lt_SMon<>> bndmon{
        {SM(), I(0.)}, {SM(0u, 2), I(0.)}, {SM(1u, 3), I(0.)}};
    mod.get_bndmon(bndmon, rng);
    check(
        "SCModel::get_basis, get_bndmon: T2 on [-0.5,1] is " +
            str(bndbasis[0][2]) + ", T3 on [-1,0] is " + str(bndmon[SM(1u, 3)]),
        bndbasis.size() == 2 && bndbasis[0].size() == 4 &&
            equals(bndbasis[0][1], -0.5, 1.) &&
            equals(bndbasis[0][2], -1., 1.) &&
            equals(bndbasis[1][1], -1., 0.) &&
            equals(bndmon[SM(0u, 2)], -1., 1.) &&
            equals(bndmon[SM(1u, 3)], -1., 1.) && equals(bndmon[SM()], 1., 1.));
    SICM imod(3);
    SICV IX(&imod, 0, I(1., 3.)), IY(&imod, 1, I(-2., 0.));
    std::map<unsigned, std::vector<I>> ibndbasis;
    imod.get_basis(3, rng, ibndbasis);
    std::map<SM, I, mc::lt_SMon<>> ibndmon{{SM(0u, 2), I(0.)}};
    imod.get_bndmon(ibndmon, rng);
    check("SICModel::get_basis, get_bndmon: the same",
          ibndbasis.size() == 2 && equals(ibndbasis[0][2], -1., 1.) &&
              equals(ibndmon[SM(0u, 2)], -1., 1.));
  }
}

// 7. The Bernstein bounder from several threads: the basis functions are kept
// from one bound to the next
static void
check_threads()
{
  std::cout << "\n--- Concurrent bounds" << std::endl;
  // Polynomials of increasing degree in the two bases, with keys of a type that
  // no other check uses, so that the threads are the ones that fill the cache
  typedef mc::SPoly<int> SPI;
  typedef mc::SPolyBnd<I, int> SPBI;
  unsigned const NTHREAD = 8, NDEG = 12;
  std::vector<SPI> pol;
  for (int basis : {(int)SP::Options::MONOM, (int)SP::Options::CHEB})
  {
    SPI X(std::make_pair(mc::SMon<int>(0), 1.), basis),
        Y(std::make_pair(mc::SMon<int>(1), 1.), basis);
    SPI P = X - 0.5 * Y;
    for (unsigned d = 2; d <= NDEG; d++)
    {
      P = P * X + (d % 2 ? 1. : -1.) * Y * Y - 0.3;
      pol.push_back(P);
    }
  }
  std::map<int, std::vector<I>, std::less<unsigned>> const unit;
  std::vector<std::vector<I>> res(NTHREAD, std::vector<I>(pol.size()));
  std::vector<std::thread> pool;
  for (unsigned t = 0; t < NTHREAD; t++)
    pool.emplace_back(
        [&, t]()
        {
          // Each thread in an order of its own
          for (unsigned k = 0; k < pol.size(); k++)
          {
            unsigned const j =
                (t % 2 ? pol.size() - 1 - k : (k + t) % pol.size());
            res[t][j] =
                SPBI::bernstein(pol[j].mapmon(), pol[j].basis(), unit, 14);
          }
        });
  for (auto& th : pool) th.join();
  bool same = true, valid = true;
  for (unsigned j = 0; j < pol.size(); j++)
  {
    // The reference: the same polynomial with unsigned keys, bounded in this
    // thread
    std::map<SM, double, mc::lt_SMon<>> ref;
    for (auto const& [mon, coef] : pol[j].mapmon())
    {
      std::map<unsigned, unsigned> expr;
      for (auto const& [var, ord] : mon.expr) expr[var] = ord;
      ref[SM(mon.tord, expr)] = coef;
    }
    I const B = SPB::bernstein(ref, pol[j].basis(),
                               std::map<unsigned, std::vector<I>>(), 14);
    for (unsigned k = 0; k <= 20; k++)
      for (unsigned l = 0; l <= 20; l++)
      {
        double const v = pol[j].eval(std::map<int, double, std::less<unsigned>>{
            {0, -1. + 0.1 * k}, {1, -1. + 0.1 * l}});
        valid          = valid && encloses(B, I(v));
      }
    for (unsigned t = 0; t < NTHREAD; t++)
      same = same && res[t][j].l() == B.l() && res[t][j].u() == B.u();
  }
  check("Bernstein bounds of " + std::to_string(pol.size()) +
            " polynomials from " + std::to_string(NTHREAD) +
            " threads: the bounds of a single thread, enclosing the values on "
            "a grid",
        same && valid);
}

// The Chebyshev polynomials of an interval of another library: they were
// [-1,1] whatever the interval and the order, so that the bounds of a
// polynomial in the Chebyshev basis were looser than with mc::Interval
#ifdef MC__USE_BOOST
static void
check_backend()
{
  std::cout << "\nChebyshev polynomials of a Boost interval\n";
  typedef boost::numeric::interval_lib::save_state<
      boost::numeric::interval_lib::rounded_transc_opp<double>>
      T_round;
  typedef boost::numeric::interval_lib::checking_base<double> T_check;
  typedef boost::numeric::interval_lib::policies<T_round, T_check> T_policy;
  typedef boost::numeric::interval<double, T_policy> IB;
  typedef mc::Op<IB> OB;

  std::mt19937 gen(5);
  std::uniform_real_distribution<double> unif(-1., 1.);
  bool encl = true, tight = true;
  double gap = 0.;
  for (unsigned n = 0; n <= 12; ++n)
    for (unsigned s = 0; s < 60; ++s)
    {
      double a = unif(gen), b = unif(gen);
      if (a > b) std::swap(a, b);
      if (s == 0) a = -1., b = 1.;
      if (s == 1) a = b = 0.3;
      if (s == 2) a = std::cos(mc::PI / 3.), b = 1.;  // an end at an extremum
      IB const TB = OB::cheb(IB(a, b), n);
      I const TI  = mc::cheb(I(a, b), n);
      // encloses the values on a grid, the ends included
      for (unsigned k = 0; k <= 200; ++k)
      {
        double const x = a + (b - a) * k / 200.;
        double const v = std::cos(n * std::acos(x));
        encl = encl && OB::l(TB) <= v + 1e-13 && OB::u(TB) >= v - 1e-13;
      }
      // and is the range that mc::Interval gives, to rounding
      gap = std::max(
          {gap, std::fabs(OB::l(TB) - TI.l()), std::fabs(OB::u(TB) - TI.u())});
      tight = tight && OB::l(TB) >= -1. && OB::u(TB) <= 1.;
    }
  check(
      "orders 0 to 12 over 60 intervals each: the values on a grid are "
      "enclosed, within [-1,1]",
      encl && tight);
  std::ostringstream o;
  o << std::setprecision(2) << gap;
  check("... and the bounds are those of mc::Interval (largest difference " +
            o.str() + ")",
        gap < 1e-12);
  check("order 0 is 1, order 1 the interval itself",
        OB::l(OB::cheb(IB(0.2, 0.5), 0)) == 1. &&
            OB::u(OB::cheb(IB(0.2, 0.5), 0)) == 1. &&
            OB::l(OB::cheb(IB(0.2, 0.5), 1)) == 0.2 &&
            OB::u(OB::cheb(IB(0.2, 0.5), 1)) == 0.5);
  IB const T3 = OB::cheb(IB(0., 2.), 3);
  check(
      "an interval beyond [-1,1] is taken within it, as mc::Interval "
      "takes it: T3 over [0,2] is T3 over [0,1]",
      OB::l(T3) <= -1. + 1e-15 && OB::u(T3) >= 1. - 1e-15 && OB::u(T3) <= 1.);
  bool thrown = false;
  try
  {
    OB::cheb(IB(1.5, 2.), 3);
  }
  catch (std::domain_error const&)
  {
    thrown = true;
  }
  check("an interval that does not meet [-1,1] is an error", thrown);

  // The bounders in the Chebyshev basis: the same bounds with either type
  typedef mc::SPolyBnd<IB> SPBB;
  SP const X(std::make_pair(SM(0u), 1.), SP::Options::CHEB),
      Y(std::make_pair(SM(1u), 1.), SP::Options::CHEB);
  SP const P = cheb(X, 3) * Y - 2. * cheb(Y, 2) + cheb(X, 2) + 0.5 * X;
  std::map<unsigned, I> const box{{0, I(0., 0.5)}, {1, I(-0.4, 0.9)}};
  std::map<unsigned, IB> const boxB{{0, IB(0., 0.5)}, {1, IB(-0.4, 0.9)}};
  double diff = 0.;
  for (t_set const& types : {t_set{}, t_set{OPT::LSB}, t_set{OPT::EIGEN}})
  {
    std::set<SPBB::Options::BOUNDER_TYPE> typesB;
    for (auto const& t : types)
      typesB.insert((SPBB::Options::BOUNDER_TYPE)(int)t);
    I const B   = SPB::bound(P.mapmon(), P.basis(),
                             SPB::basis(P.mapmon(), P.basis(), box), types);
    IB const BB = SPBB::bound(P.mapmon(), P.basis(),
                              SPBB::basis(P.mapmon(), P.basis(), boxB), typesB);
    diff        = std::max(
        {diff, std::fabs(OB::l(BB) - B.l()), std::fabs(OB::u(BB) - B.u())});
  }
  std::ostringstream od;
  od << std::setprecision(2) << diff;
  check(
      "a polynomial in the Chebyshev basis over a box within [-1,1]: the "
      "naive, LSB and EIGEN bounds are those with mc::Interval (largest "
      "difference " +
          od.str() + ")",
      diff < 1e-12);
}
#endif

int
main()
{
  check_spoly();
  check_exact();
  check_interval();
  check_mccormick();
  check_errors();
  check_models();
  check_threads();
#ifdef MC__USE_BOOST
  check_backend();
#endif

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
