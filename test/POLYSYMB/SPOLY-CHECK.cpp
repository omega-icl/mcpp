// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// SPOLY-CHECK.cpp
// Checks of mc::SPoly, the sparse multivariate polynomials in the monomial or
// Chebyshev basis: the assignment of the options; values, derivatives and
// factors against the expression the polynomial was built from, in both bases;
// the conversion between the bases; the basis of a polynomial -- set at its
// construction, kept whatever becomes of the default, carried by the results
// of the operations, changed by a conversion only -- and the operations between
// polynomials in different bases, which throw unless one of them is the same in
// both bases.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SPOLY-CHECK SPOLY-CHECK.cpp
// =============================================================================

#include <cmath>
#include <functional>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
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
          opt2.BASIS == opt1.BASIS && opt2.REMZERO == opt1.REMZERO &&
              opt2.DISPLEN == opt1.DISPLEN && opt2.DISPLINE == opt1.DISPLINE);
    opt1.DISPLEN  = 0;
    opt1.DISPLINE = true;
    opt2          = opt1;
    check("assignment with DISPLEN = 0 and DISPLINE = true",
          opt2.DISPLEN == 0 && opt2.DISPLINE == true);
    t_SPoly::Options opt3(opt1);
    check("copy constructor likewise",
          opt3.DISPLEN == 0 && opt3.DISPLINE == true);
  }

  for (int basis : {t_SPoly::Options::MONOM, t_SPoly::Options::CHEB})
  {
    std::string const name =
        (basis == t_SPoly::Options::MONOM ? "MONOM" : "CHEB");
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
        val += fac.eval(xmap) * (basis == t_SPoly::Options::MONOM
                                     ? std::pow(x[0], ord)
                                     : std::cos(ord * std::acos(x[0])));
      errfac = std::max(errfac, std::fabs(val - fun(x)));
    }
    check(name + ": values at 50 points", errval < 1e-12);
    check(name + ": derivatives in each variable at 50 points", errder < 1e-11);
    check(name + ": factors in x0 at 50 points", errfac < 1e-12);
    check(
        name +
            ": the derivative in a variable that does not participate is zero",
        P.diff(7).nmon() == 0);

    // Conversion to the other basis: the same function
    int const other =
        (basis == t_SPoly::Options::MONOM ? t_SPoly::Options::CHEB
                                          : t_SPoly::Options::MONOM);
    t_SPoly Q(P);
    Q.convert(other);
    t_SPoly::options.BASIS = other;
    double errcnv          = 0.;
    for (unsigned s = 0; s < 50; s++)
    {
      double x[NX];
      std::map<unsigned, double> xmap;
      for (unsigned i = 0; i < NX; i++) xmap[i] = x[i] = unif(gen);
      errcnv = std::max(errcnv, std::fabs(Q.eval(xmap) - fun(x)));
    }
    check(name + ": converted to the other basis, the same values",
          errcnv < 1e-12);
    // ... where the expression expands into the same polynomial
    t_SPoly Y[NX];
    for (unsigned i = 0; i < NX; i++) Y[i].var(i);
    t_SPoly R = pow(Y[0] + sqr(Y[1]) - 2. * Y[2], 3);
    R -= Q;
    double maxcoef = 0.;
    for (auto const& [mon, coef] : R.mapmon())
      maxcoef = std::max(maxcoef, std::fabs(coef));
    check(name +
              ": converted to the other basis, the coefficients of the "
              "expansion in that basis",
          maxcoef < 1e-12);
  }
  t_SPoly::options.BASIS = t_SPoly::Options::MONOM;

  int const MONOM = t_SPoly::Options::MONOM, CHEB = t_SPoly::Options::CHEB;
  auto sample = [&](double* x, std::map<unsigned, double>& xmap)
  {
    for (unsigned i = 0; i < NX; i++) xmap[i] = x[i] = unif(gen);
  };
  // Largest difference between a polynomial and a function at 50 points
  auto error =
      [&](t_SPoly const& P, std::function<double(double const*)> const& f)
  {
    double err = 0.;
    for (unsigned s = 0; s < 50; s++)
    {
      double x[NX];
      std::map<unsigned, double> xmap;
      sample(x, xmap);
      err = std::max(err, std::fabs(P.eval(xmap) - f(x)));
    }
    return err;
  };
  // Whether an operation throws mc::SPoly::Exceptions::WRONGBASIS
  auto wrongbasis = [](std::function<void()> const& op)
  {
    try
    {
      op();
    }
    catch (t_SPoly::Exceptions& e)
    {
      return e.ierr() == t_SPoly::Exceptions::WRONGBASIS;
    }
    return false;
  };

  std::cout << "\n--- The basis of a polynomial" << std::endl;
  {
    // Variables and a polynomial built with the monomial basis as the default
    t_SPoly::options.BASIS = MONOM;
    t_SPoly X[NX];
    for (unsigned i = 0; i < NX; i++) X[i].var(i);
    t_SPoly const PM = pow(X[0] + sqr(X[1]) - 2. * X[2], 3);
    // ... and the same with the Chebyshev basis as the default
    t_SPoly::options.BASIS = CHEB;
    t_SPoly Y[NX];
    for (unsigned i = 0; i < NX; i++) Y[i].var(i);
    t_SPoly const PC = pow(Y[0] + sqr(Y[1]) - 2. * Y[2], 3);
    check("the basis is the default at the construction",
          PM.basis() == MONOM && PC.basis() == CHEB);
    check(
        "a variable and a constant are the same in both bases, the polynomial "
        "is not",
        X[0].basisfree() && t_SPoly(2.).basisfree() &&
            (X[0] * X[1] + 1.).basisfree() && !PM.basisfree() &&
            !sqr(X[0]).basisfree());
    {
      // A variable constructed in a basis: its powers and products are in that basis, whatever the default
      t_SPoly const XM(0u, 1., MONOM), XC(0u, 1., CHEB), YC(1u, 1., CHEB),
          ZC(2u, 2., CHEB);
      t_SPoly const QC = pow(XC + sqr(YC) - ZC, 3);
      check(
          "a variable constructed in a basis: that basis, with the coefficient "
          "given",
          XM.basis() == MONOM && XC.basis() == CHEB && XM.basisfree() &&
              XC.basisfree() && ZC.nmon() == 1 &&
              ZC.mapmon().begin()->second == 2.);
      check("its powers and products are in that basis, whatever the default",
            sqr(XM).basis() == MONOM && sqr(XC).basis() == CHEB &&
                QC.basis() == CHEB && (QC - PC).nmon() == 0 &&
                (XM * XM * XM).basis() == MONOM);
    }

    // The default changed: every polynomial keeps its basis
    for (int dflt : {CHEB, MONOM})
    {
      std::string const tag =
          (dflt == MONOM ? "default MONOM: " : "default CHEB: ");
      t_SPoly::options.BASIS = dflt;
      check(tag + "values of the two polynomials",
            error(PM, fun) < 1e-12 && error(PC, fun) < 1e-12);
      double errder = 0., errfac = 0.;
      bool basder = true, basfac = true;
      for (auto const* P : {&PM, &PC})
      {
        for (unsigned i = 0; i < NX; i++)
        {
          t_SPoly const D = P->diff(i);
          basder          = basder && D.basis() == P->basis();
          errder          = std::max(
              errder, error(D, [i](double const* x) { return dfun(x, i); }));
        }
        // P = sum_k factor_k(x1,x2) b_k(x0), with b_k the k-th function of the basis of P
        auto const& facmap = P->factor(0);
        for (auto const& [ord, fac] : facmap)
          basfac = basfac && fac.basis() == P->basis();
        for (unsigned s = 0; s < 50; s++)
        {
          double x[NX];
          std::map<unsigned, double> xmap;
          sample(x, xmap);
          double val = 0.;
          for (auto const& [ord, fac] : facmap)
            val += fac.eval(xmap) * (P->basis() == MONOM
                                         ? std::pow(x[0], ord)
                                         : std::cos(ord * std::acos(x[0])));
          errfac = std::max(errfac, std::fabs(val - fun(x)));
        }
      }
      check(tag + "derivatives: values, and the basis of the polynomial",
            errder < 1e-11 && basder);
      check(tag + "factors in x0: values, and the basis of the polynomial",
            errfac < 1e-12 && basfac);
      check(tag + "squares, powers and products keep the basis",
            sqr(PM).basis() == MONOM && sqr(PC).basis() == CHEB &&
                pow(PC, 3).basis() == CHEB && (PM * PM).basis() == MONOM &&
                (2. * PC - 1.).basis() == CHEB && (-PC).basis() == CHEB &&
                error(sqr(PC),
                      [](double const* x) { return fun(x) * fun(x); }) < 1e-10);
      std::ostringstream oM, oC;
      oM << PM;
      oC << PC;
      check(tag + "the display is in the basis of the polynomial",
            oM.str() == t_SPoly::display(PM.mapmon(), MONOM) &&
                oC.str() == t_SPoly::display(PC.mapmon(), CHEB));
    }

    // Constructors with a basis
    t_SPoly::options.BASIS = MONOM;
    t_SPoly const QC(PC.mapmon(), CHEB), QD(PC.mapmon());
    check(
        "constructed from a coefficient map with a basis: that basis, and the "
        "same values",
        QC.basis() == CHEB && error(QC, fun) < 1e-12);
    check("constructed from a coefficient map without one: the default basis",
          QD.basis() == MONOM);
    t_SPoly const T3(std::make_pair(mc::SMon<>(0, 3), 1.), CHEB);
    check("constructed from a monomial with a basis: T3(x0)",
          T3.basis() == CHEB &&
              error(T3, [](double const* x)
                    { return std::cos(3. * std::acos(x[0])); }) < 1e-12);

    // Conversion
    t_SPoly Q(PM);
    Q.convert(MONOM);
    check("conversion to its own basis: no change",
          Q == PM && Q.basis() == MONOM);
    Q.convert(CHEB);
    check("conversion to the Chebyshev basis: that basis, and the same values",
          Q.basis() == CHEB && error(Q, fun) < 1e-12);
    double maxdif = 0.;
    {
      t_SPoly R(Q);
      R -= PC;
      for (auto const& [mon, coef] : R.mapmon())
        maxdif = std::max(maxdif, std::fabs(coef));
    }
    check("... the coefficients of the polynomial built in that basis",
          maxdif < 1e-12);
    Q.convert(MONOM);
    maxdif = 0.;
    {
      t_SPoly R(Q);
      R -= PM;
      for (auto const& [mon, coef] : R.mapmon())
        maxdif = std::max(maxdif, std::fabs(coef));
    }
    check("and back: the coefficients it had",
          Q.basis() == MONOM && maxdif < 1e-12);

    // Monomial terms are read in the basis of the polynomial they are added to or subtracted from
    t_SPoly::options.BASIS = CHEB;
    t_SPoly Acc(t_SPoly::t_poly(), MONOM);
    Acc += std::make_pair(mc::SMon<>(0, 2), 3.);
    Acc -= std::make_pair(mc::SMon<>(1, 3), 2.);
    Acc -= std::make_pair(mc::SMon<>(0, 2), 1.);
    check(
        "monomials added to and subtracted from a polynomial are read in its "
        "basis, whatever the default: 2 x0^2 - 2 x1^3",
        Acc.basis() == MONOM && Acc.nmon() == 2 &&
            error(Acc, [](double const* x)
                  { return 2. * x[0] * x[0] - 2. * x[1] * x[1] * x[1]; }) <
                1e-13);
    t_SPoly::options.BASIS = MONOM;

    // Assignment and swap
    t_SPoly A(PM);
    A = PC;
    check("assignment of a polynomial: its basis", A.basis() == CHEB);
    A = 3.;
    check("assignment of a constant: the basis is kept",
          A.basis() == CHEB && A.nmon() == 1);
    A.var(1);
    check("set to a variable: the basis is kept", A.basis() == CHEB);
    t_SPoly B1(PM), B2(PC);
    B1.swap(B2);
    check("swap exchanges the bases with the coefficients",
          B1.basis() == CHEB && B2.basis() == MONOM && error(B1, fun) < 1e-12 &&
              error(B2, fun) < 1e-12);

    // Comparison
    t_SPoly const SM(PC.mapmon(), MONOM);  // the same coefficients, read in the
                                           // other basis: another function
    mc::lt_SPoly<> lt;
    check("the same coefficients in two bases are not equal, and are ordered",
          SM != PC && !(SM == PC) && (lt(SM, PC) != lt(PC, SM)) &&
              !PC.ismultiple(SM).first);
    check("a variable in two bases is the same polynomial",
          X[0] == Y[0] && !lt(X[0], Y[0]) && !lt(Y[0], X[0]));

    // Operations between polynomials in different bases
    std::cout << "\n--- Operations between polynomials in different bases"
              << std::endl;
    t_SPoly const SmallM = sqr(X[0]),
                  SmallC = sqr(Y[0]);  // fewer monomials than PM and PC
    check(
        "sum, difference and product throw WRONGBASIS, either operand the "
        "larger one",
        wrongbasis([&]() { PM + PC; }) && wrongbasis([&]() { PM - PC; }) &&
            wrongbasis([&]() { PM* PC; }) &&
            wrongbasis([&]() { SmallM + PC; }) &&
            wrongbasis([&]() { SmallM - PC; }) &&
            wrongbasis([&]() { SmallM* PC; }) &&
            wrongbasis([&]() { PM + SmallC; }) &&
            wrongbasis([&]() { PM - SmallC; }) &&
            wrongbasis([&]() { PM* SmallC; }));
    check(
        "so do the compound assignments, which leave the polynomial as it was",
        [&]()
        {
          t_SPoly P(PM);
          bool const thrown = wrongbasis([&]() { P += PC; }) &&
                              wrongbasis([&]() { P -= PC; }) &&
                              wrongbasis([&]() { P *= PC; });
          return thrown && P == PM && P.basis() == MONOM;
        }());
    // A polynomial that is the same in both bases takes the basis of the other one
    auto times0 = [](double const* x) { return fun(x) * x[0]; };
    auto plus01 = [](double const* x) { return fun(x) + x[0] * x[1] - 2.; };
    check(
        "a variable built in the other basis: product on either side, in the "
        "basis of the polynomial",
        (PC * X[0]).basis() == CHEB && (X[0] * PC).basis() == CHEB &&
            (PM * Y[0]).basis() == MONOM && (Y[0] * PM).basis() == MONOM &&
            error(PC * X[0], times0) < 1e-12 &&
            error(X[0] * PC, times0) < 1e-12 &&
            error(PM * Y[0], times0) < 1e-12 &&
            error(Y[0] * PM, times0) < 1e-12);
    check(
        "sums and differences with a polynomial with no power above one, "
        "likewise",
        (PC + (X[0] * X[1] - 2.)).basis() == CHEB &&
            ((X[0] * X[1] - 2.) + PC).basis() == CHEB &&
            error(PC + (X[0] * X[1] - 2.), plus01) < 1e-12 &&
            error((X[0] * X[1] - 2.) + PC, plus01) < 1e-12 &&
            error(-((X[0] * X[1] - 2.) - PC) + 2. * (X[0] * X[1] - 2.),
                  plus01) < 1e-12);
    check(
        "compound assignment to a variable built in the other basis: it takes "
        "the basis of the polynomial",
        [&]()
        {
          t_SPoly P(X[0]);
          P *= PC;
          return P.basis() == CHEB && error(P, times0) < 1e-12;
        }());
    // Both the same in both bases: the basis of the one on the left
    t_SPoly const
        LM = X[0],
        RC = Y[0] + Y[1] +
             1.;  // the right one the larger: the operands are swapped inside
    auto prod = [](double const* x) { return x[0] * (x[0] + x[1] + 1.); };
    check(
        "both with no power above one: the basis of the left one, whichever is "
        "the larger",
        (LM * RC).basis() == MONOM && (RC * LM).basis() == CHEB &&
            (LM + RC).basis() == MONOM && (LM - RC).basis() == MONOM &&
            (RC - LM).basis() == CHEB && error(LM * RC, prod) < 1e-12 &&
            error(RC * LM, prod) < 1e-12);
    // A constant gives way to a variable, whichever side it is on and whatever basis it was built in
    t_SPoly::options.BASIS = MONOM;
    t_SPoly const One(1.), Two(2.);
    check(
        "a constant gives way: 1 + x, x + 1, 2 x, x 2 and x - 1 with x built "
        "in the Chebyshev basis are in that basis",
        One.basis() == MONOM && (One + Y[0]).basis() == CHEB &&
            (Y[0] + One).basis() == CHEB && (Two * Y[0]).basis() == CHEB &&
            (Y[0] * Two).basis() == CHEB && (Y[0] - One).basis() == CHEB &&
            (One - Y[0]).basis() == CHEB && (1. + Y[0]).basis() == CHEB &&
            (2. * Y[0]).basis() == CHEB);
    check("... and so is the square of 1 + x: T2(x0) with coefficient 1/2",
          std::fabs((sqr(One + Y[0])).coef(mc::SMon<>(0, 2)) - 0.5) < 1e-14 &&
              std::fabs(((One + Y[0]) * (One + Y[0])).coef(mc::SMon<>(0, 2)) -
                        0.5) < 1e-14);
    check(
        "... x0 (x0 + x1 + 1): x0^2 with coefficient 1 in the monomial basis, "
        "T2(x0) with 1/2 in the Chebyshev one",
        std::fabs((LM * RC).coef(mc::SMon<>(0, 2)) - 1.) < 1e-14 &&
            std::fabs((RC * LM).coef(mc::SMon<>(0, 2)) - 0.5) < 1e-14 &&
            std::fabs((RC * LM).coef(mc::SMon<>()) - 0.5) < 1e-14);
  }
  t_SPoly::options.BASIS = MONOM;

  std::cout << "\nMonomials: the power zero, the division of the exponents; "
               "products of Chebyshev polynomials\n";
  {
    typedef mc::SMon<> t_SMon;
    // A monomial to the power zero is the constant monomial: no variable left
    // at exponent zero, which the comparisons of monomials do not expect -- it
    // was another key than the constant monomial in a coefficient map
    t_SMon const One, Mon = t_SMon(0, 2) + t_SMon(1, 1);
    t_SMon const Pow0 = Mon * 0u;
    std::map<t_SMon, double, mc::lt_SMon<>> mapmon{{One, 1.}};
    mapmon[Pow0] += 1.;
    check(
        "a monomial to the power zero: the constant monomial, the same key in "
        "a coefficient map",
        Pow0.tord == 0 && Pow0.expr.empty() && Pow0 == One &&
            !mc::lt_SMon<>()(One, Pow0) && !mc::lt_SMon<>()(Pow0, One) &&
            mapmon.size() == 1 && mapmon.begin()->second == 2.);
    check("the powers one and two as before",
          Mon * 1u == Mon && (Mon * 2u).tord == 6 && (Mon * 2u).exp(0) == 4);
    // The division of the exponents by zero was an integer division by zero
    auto throwsDIV = [](t_SMon const& mon, unsigned const k)
    {
      try
      {
        mon / k;
      }
      catch (t_SMon::Exceptions& e)
      {
        return e.ierr() == t_SMon::Exceptions::DIV;
      }
      return false;
    };
    check(
        "the exponents divided by zero, or by more than the least of them: the "
        "exception DIV",
        throwsDIV(Mon, 0) && throwsDIV(Mon, 2) && throwsDIV(t_SMon(0, 2), 3));
    check("the exponents divided by one, by two",
          Mon / 1u == Mon && (Mon * 2u) / 2u == Mon);
    // monom() with the flag of the Chebyshev basis took the Chebyshev
    // polynomial of the first factor only
    t_SPoly const V[3]  = {t_SPoly(0u), t_SPoly(1u), t_SPoly(2u)};
    unsigned const k[3] = {2, 3, 1};
    auto cheb           = [](unsigned const n, double const x)
    { return std::cos(n * std::acos(x)); };
    double errC = 0., errM = 0.;
    for (unsigned s = 0; s < 20; ++s)
    {
      double const x[3] = {unif(gen), unif(gen), unif(gen)};
      std::map<unsigned, double> const pt{{0, x[0]}, {1, x[1]}, {2, x[2]}};
      errC = std::max(errC, std::fabs(mc::monom(3, V, k, true).eval(pt) -
                                      cheb(2, x[0]) * cheb(3, x[1]) * x[2]));
      errM = std::max(errM, std::fabs(mc::monom(3, V, k).eval(pt) -
                                      x[0] * x[0] * std::pow(x[1], 3) * x[2]));
    }
    check(
        "monom with the Chebyshev flag: T2(x0) T3(x1) T1(x2), the Chebyshev "
        "polynomial of every factor",
        errC < 1e-13);
    check("monom without: x0^2 x1^3 x2", errM < 1e-13);
  }

  // Powers through mc::Op, as in the evaluation of a DAG: a non-negative
  // integer exponent, given as an integer or a real, gives the power; a
  // negative or real exponent is refused -- it was converted to unsigned, and
  // x^0.3 gave 1, x^2.7 gave x^2 and x^-3 gave x^4294967293
  {
    typedef mc::Op<t_SPoly> OP;
    t_SPoly const X0(0u), S = X0 + t_SPoly(1u);
    auto refused = [](auto const& f)
    {
      try
      {
        f();
      }
      catch (std::runtime_error const&)
      {
        return true;
      }
      return false;
    };
    check("Op::pow with the exponents 3 and 3.0: the cube",
          OP::pow(S, 3) == S * S * S && OP::pow(S, 3.) == S * S * S &&
              OP::pow(S, 0) == t_SPoly(1.));
    check("Op::pow with the exponents 0.3, 2.7 and -3: refused",
          refused([&] { OP::pow(X0, 0.3); }) &&
              refused([&] { OP::pow(S, 2.7); }) &&
              refused([&] { OP::pow(X0, -3); }) &&
              refused([&] { OP::pow(X0, -3.); }));
  }

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
