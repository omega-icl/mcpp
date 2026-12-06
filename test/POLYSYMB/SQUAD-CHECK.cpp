// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// SQUAD-CHECK.cpp
// Checks of mc::SQuad, the reformulation of sparse polynomials as quadratic
// forms in a vector of monomials:
//  - the options belong to the object: setting those of one environment
//    leaves another unchanged, and they are copied with the object;
//  - environments with different options run side by side in two threads, and
//    give the quadratic forms that they give on their own;
//  - the quadratic forms reproduce the polynomials (mc::SQuad::process with
//    CHECK);
//  - parameters (mc::SQuad::set_parameter): variables treated like
//    coefficients. The monomials of the quadratic forms are those obtained
//    with numbers in place of the parameters; a polynomial is the sum of its
//    quadratic forms multiplied by their parameter monomials
//    (mc::SQuad::ParFct); without parameters there is one form per polynomial;
//  - the basis of the polynomials: a sparse polynomial (mc::SPoly) carries its
//    own basis, which is the one it is processed in unless another is given;
//    the quadratic forms are in the basis of the environment, whatever the
//    default basis of the sparse polynomials (a static option of mc::SPoly),
//    which an environment neither reads nor writes;
//  - a class derived from mc::SQuad with options of its own (as CANON's
//    mc::SQuadOpt, which adds the optimization of the quadratic forms): the
//    members of mc::SQuad read the options of the derived class, which are
//    copied with it.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SQUAD-CHECK SQUAD-CHECK.cpp
//       (with the libraries of spolybnd.hpp: armadillo, lapack, blas, if
//       MC__USE_ARMADILLO is defined) -pthread
// =============================================================================
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "spoly.hpp"
#include "squad.hpp"

typedef mc::SPoly<> t_SPoly;
typedef mc::SQuad<> t_SQuad;

static int nfail = 0, nok = 0;
#define CHECK(cond, msg)                           \
  do                                               \
  {                                                \
    if (cond)                                      \
    {                                              \
      ++nok;                                       \
      std::cout << "  PASS  " << msg << std::endl; \
    }                                              \
    else                                           \
    {                                              \
      ++nfail;                                     \
      std::cout << "  FAIL  " << msg << std::endl; \
    }                                              \
  } while (0)

// Polynomials of the test
static std::vector<t_SPoly>
polynomials()
{
  unsigned const NX = 4;
  std::vector<t_SPoly> X(NX), P;
  for (unsigned i = 0; i < NX; ++i) X[i].var(i);
  P.push_back(pow(X[0] + sqr(X[1]) - 2 * X[2], 3));
  P.push_back(X[0] * X[1] * X[2] - X[1] * X[2] * X[3] - X[0] * X[2] * X[3]);
  P.push_back(pow(X[0], 4) * X[3] + sqr(X[1] * X[2]) - X[3]);
  return P;
}

// Outcome of a quadratization: numbers of monomials and of quadratic forms,
// largest discrepancy
struct Outcome
{
  size_t nmon = 0, nfct = 0, nred = 0;
  double err = 0.;
  bool
  operator==(Outcome const& o) const
  {
    return nmon == o.nmon && nfct == o.nfct && nred == o.nred;
  }
};

static Outcome
quadratize(t_SQuad& SQF, std::vector<t_SPoly> const& P, unsigned const nrep)
{
  Outcome out;
  for (unsigned r = 0; r < nrep; ++r)
  {
    SQF.reset();
    out.err  = SQF.process(P.size(), P.data(), &t_SPoly::mapmon,
                           t_SQuad::Options::MONOM, true);
    out.nmon = SQF.SetMon().size();
    out.nfct = SQF.MatFct().size();
    out.nred = SQF.MatRed().size();
  }
  return out;
}

static void
setopt(t_SQuad& SQF, int const cfg)
{
  SQF.options.BASIS   = t_SQuad::Options::MONOM;
  SQF.options.ORDER   = (cfg ? t_SQuad::Options::INC : t_SQuad::Options::DEC);
  SQF.options.REDUC   = cfg;
  SQF.options.DISPLEN = (cfg ? 9 : 7);
}

// A class derived from mc::SQuad whose options extend those of mc::SQuad
struct SQuadMore : public t_SQuad
{
  struct Options : public t_SQuad::Options
  {
    Options() : EXTRA(3) {}
    int EXTRA;
  };
  Options _moreopt;
  Options& options;
  SQuadMore() : t_SQuad(_moreopt), options(_moreopt) {}
  SQuadMore(SQuadMore const& other)
      : t_SQuad(other, _moreopt), options(_moreopt)
  {
    options = other.options;
  }
  SQuadMore&
  operator=(SQuadMore const& other)
  {
    if (this != &other)
    {
      t_SQuad::operator=(other);
      options = other.options;
    }
    return *this;
  }
};

int
main()
{
  t_SPoly::options.BASIS       = t_SPoly::Options::MONOM;
  std::vector<t_SPoly> const P = polynomials();

  // Options of a derived class
  {
    t_SQuad Ref;
    setopt(Ref, 1);
    Outcome const ref = quadratize(Ref, P, 1);
    t_SQuad Dflt;
    Dflt.options.BASIS = t_SQuad::Options::MONOM;
    Outcome const dflt = quadratize(Dflt, P, 1);
    SQuadMore D;
    D.options.BASIS = t_SQuad::Options::MONOM;
    D.options.ORDER = t_SQuad::Options::INC;
    D.options.REDUC = true;
    D.options.EXTRA = 7;
    t_SQuad& base   = D;
    CHECK(&base.options == &D.options &&
              base.options.ORDER == t_SQuad::Options::INC && base.options.REDUC,
          "derived class with options of its own: mc::SQuad::options refers to "
          "them");
    Outcome const out = quadratize(D, P, 1);
    CHECK(out == ref && !(ref == dflt) && out.err < 1e-10,
          "  the members of mc::SQuad read them: the quadratic forms of these "
          "options, not of the defaults");
    SQuadMore E(D), F;
    F               = D;
    D.options.ORDER = t_SQuad::Options::DEC;
    D.options.EXTRA = 1;
    CHECK(E.options.EXTRA == 7 && E.options.ORDER == t_SQuad::Options::INC &&
              E.options.REDUC && E.SetMon().size() == out.nmon &&
              E.MatFct().size() == out.nfct && E.MatRed().size() == out.nred &&
              F.options.EXTRA == 7 &&
              F.options.ORDER == t_SQuad::Options::INC &&
              F.SetMon().size() == out.nmon &&
              static_cast<t_SQuad&>(E).options.ORDER == t_SQuad::Options::INC,
          "  copies have the options and the quadratic forms, and options of "
          "their own");
    CHECK(E.check(P.size(), P.data(), &t_SPoly::mapmon,
                  t_SQuad::Options::MONOM) < 1e-10,
          "  the quadratic forms of a copy reproduce the polynomials");
  }

  // Options of an object
  {
    t_SQuad A, B;
    setopt(A, 1);
    CHECK(B.options.ORDER == t_SQuad::Options::DEC && !B.options.REDUC &&
              B.options.DISPLEN == 5,
          "options of an environment unchanged by those of another");
    t_SQuad C(A);
    B = A;
    CHECK(C.options.ORDER == t_SQuad::Options::INC && C.options.REDUC &&
              C.options.DISPLEN == 9 &&
              B.options.ORDER == t_SQuad::Options::INC && B.options.REDUC &&
              B.options.DISPLEN == 9,
          "options copied with the environment");
    C.options.ORDER = t_SQuad::Options::DEC;
    CHECK(A.options.ORDER == t_SQuad::Options::INC,
          "the copy has options of its own");
  }

  // On their own
  Outcome ref[2];
  for (int cfg = 0; cfg < 2; ++cfg)
  {
    t_SQuad SQF;
    setopt(SQF, cfg);
    ref[cfg] = quadratize(SQF, P, 1);
    std::cout << "  configuration " << cfg << ": " << ref[cfg].nmon
              << " monomials, " << ref[cfg].nfct << " quadratic forms, "
              << ref[cfg].nred << " reduction constraints, discrepancy "
              << ref[cfg].err << std::endl;
    CHECK(ref[cfg].err < 1e-10,
          "configuration " + std::to_string(cfg) +
              ": quadratic forms reproduce the polynomials");
  }
  CHECK(!(ref[0] == ref[1]),
        "the two configurations give different quadratizations");

  // Side by side: each thread sets the options of its own environment before
  // every run
  Outcome res[2];
  bool same[2]    = {true, true};
  auto const work = [&](int const cfg)
  {
    for (unsigned r = 0; r < 200; ++r)
    {
      t_SQuad SQF;
      setopt(SQF, cfg);
      Outcome const out = quadratize(SQF, P, 1);
      if (!(out == ref[cfg]) || !(out.err < 1e-10)) same[cfg] = false;
      res[cfg] = out;
    }
  };
  std::thread t0(work, 0), t1(work, 1);
  t0.join();
  t1.join();
  for (int cfg = 0; cfg < 2; ++cfg)
    CHECK(same[cfg], "configuration " + std::to_string(cfg) +
                         ": same quadratization in a thread next to the other "
                         "configuration");

  // Parameters: variables 4 and 5 are treated like coefficients
  {
    std::vector<t_SPoly> X(6);
    for (unsigned i = 0; i < 6; ++i) X[i].var(i);
    auto const &x = X[0], &y = X[1], &z = X[2], &p = X[4], &q = X[5];
    auto const polpar = [&](t_SPoly const& p_, t_SPoly const& q_)
    {
      return std::vector<t_SPoly>(
          {p_ * x * y * z - 1. + 2. * x * x * y, x * x * y - z,
           sqr(p_) * q_ * x * y * y + q_ * x * x * x - 3. * p_ * x + p_ * q_,
           x + p_ * y - 3.});
    };
    std::vector<t_SPoly> const PP = polpar(p, q),
                               PN = polpar(t_SPoly(1.5), t_SPoly(0.7));
    auto const mismatch =
        [](t_SQuad const& SQF, std::vector<t_SPoly> const& Pol)
    {
      // largest coefficient of P[i] - sum of its quadratic forms multiplied by
      // their parameter monomials
      std::vector<t_SPoly> R(Pol.size());
      for (unsigned k = 0; k < SQF.MatFct().size(); ++k)
      {
        auto const& [ipol, parmon] = SQF.ParFct()[k];
        R.at(ipol) +=
            t_SPoly(std::make_pair(parmon, 1.)) * SQF.poly(SQF.MatFct()[k]);
      }
      double diff = 0.;
      for (unsigned i = 0; i < Pol.size(); ++i)
      {
        t_SPoly const D = R[i] - Pol[i];
        for (auto const& [mon, coef] : D.mapmon())
          diff = std::max(diff, std::fabs(coef));
      }
      return diff;
    };

    for (int cfg = 0; cfg < 2; ++cfg)
    {
      std::string const tag =
          "parameters, configuration " + std::to_string(cfg) + ": ";
      t_SQuad SQP, SQN, SQV;
      setopt(SQP, cfg);
      setopt(SQN, cfg);
      setopt(SQV, cfg);
      SQP.set_parameter({4, 5});
      double const err = SQP.process(PP.size(), PP.data(), &t_SPoly::mapmon,
                                     t_SQuad::Options::MONOM, true);
      SQN.process(PN.size(), PN.data(), &t_SPoly::mapmon,
                  t_SQuad::Options::MONOM);
      SQV.process(PP.size(), PP.data(), &t_SPoly::mapmon,
                  t_SQuad::Options::MONOM);
      bool consecutive = SQP.ParFct().size() == SQP.MatFct().size();
      for (unsigned k = 1; consecutive && k < SQP.ParFct().size(); ++k)
        consecutive = (SQP.ParFct()[k].first == SQP.ParFct()[k - 1].first ||
                       SQP.ParFct()[k].first == SQP.ParFct()[k - 1].first + 1);
      CHECK(err < 1e-10 && SQP.nFct() == 4 && SQP.MatFct().size() == 9 &&
                consecutive && SQP.SetPar().size() == 2,
            tag << SQP.MatFct().size() << " quadratic forms for " << SQP.nFct()
                << " polynomials, which reproduce the terms of each parameter "
                   "monomial");
      CHECK(mismatch(SQP, PP) < 1e-10 &&
                SQP.check(PP.size(), PP.data(), &t_SPoly::mapmon,
                          t_SQuad::Options::MONOM) < 1e-10,
            tag << "each polynomial is the sum of its quadratic forms "
                   "multiplied by their parameter monomials");
      CHECK(SQP.SetMon() == SQN.SetMon() &&
                SQP.MatRed().size() == SQN.MatRed().size() &&
                SQP.SetMon().size() < SQV.SetMon().size(),
            tag << SQP.SetMon().size()
                << " monomials, those obtained with numbers in place of the "
                   "parameters ("
                << SQV.SetMon().size() << " with the parameters as variables)");
      if (cfg) continue;
      std::ostringstream os;
      os << SQP;
      CHECK(os.str().find("multiplied by") != std::string::npos &&
                os.str().find("2 Parameters") != std::string::npos,
            "parameters: display");
      t_SQuad C(SQP);
      C.erase_fct(1);
      bool renum =
          C.MatFct().size() == 8 && C.nFct() == 3 && SQP.MatFct().size() == 9;
      unsigned const expect[8] = {0, 0, 1, 1, 1, 1, 2, 2};
      for (unsigned k = 0; renum && k < 8; ++k)
        renum = (C.ParFct()[k].first == expect[k]);
      std::vector<t_SPoly> const PE = {PP[0], PP[2], PP[3]};
      CHECK(renum && mismatch(C, PE) < 1e-10,
            "parameters: copy; the quadratic forms of a polynomial erased in "
            "the copy, the polynomials after it move up");
      SQP.reset();
      CHECK(SQP.MatFct().empty() && SQP.ParFct().empty() &&
                SQP.SetPar().size() == 2,
            "parameters: kept by reset");
      SQP.set_parameter();
      SQP.process(PN.size(), PN.data(), &t_SPoly::mapmon,
                  t_SQuad::Options::MONOM);
      bool single = SQP.SetPar().empty() && SQP.MatFct().size() == 4;
      for (unsigned k = 0; single && k < 4; ++k)
        single = (SQP.ParFct()[k].first == k && !SQP.ParFct()[k].second.tord);
      CHECK(single && mismatch(SQP, PN) < 1e-10,
            "without parameters: one quadratic form per polynomial, at its "
            "position");
    }
  }

  // The basis of the polynomials
  {
    int const MONOM = t_SPoly::Options::MONOM, CHEB = t_SPoly::Options::CHEB;
    // the polynomials of the test built with the Chebyshev basis as the
    // default: the same functions
    t_SPoly::options.BASIS        = CHEB;
    std::vector<t_SPoly> const PC = polynomials();
    t_SPoly::options.BASIS        = MONOM;
    CHECK(P[0].basis() == MONOM && PC[0].basis() == CHEB,
          "polynomials built in the monomial and in the Chebyshev basis");
    // largest coefficient of the polynomials less their quadratic forms, the
    // latter converted to the basis of the former
    auto const mismatch =
        [](t_SQuad const& SQF, std::vector<t_SPoly> const& Pol)
    {
      double diff = 0.;
      for (unsigned i = 0; i < Pol.size(); ++i)
      {
        t_SPoly Q = SQF.poly(SQF.MatFct().at(i));
        Q.convert(Pol[i].basis());
        t_SPoly const D = Q - Pol[i];
        for (auto const& [mon, coef] : D.mapmon())
          diff = std::max(diff, std::fabs(coef));
      }
      return diff;
    };

    for (int envbasis : {MONOM, CHEB})
      for (int dflt : {MONOM, CHEB})
      {
        std::string const tag = std::string("environment in the ") +
                                (envbasis == MONOM ? "monomial" : "Chebyshev") +
                                " basis, default " +
                                (dflt == MONOM ? "monomial" : "Chebyshev") +
                                ": ";
        t_SPoly::options.BASIS =
            dflt;  // the default as another part of a program may have left it
        for (auto const* pPol : {&P, &PC})
        {
          std::string const which =
              (pPol == &P ? "polynomials in the monomial basis"
                          : "polynomials in the Chebyshev basis");
          t_SQuad SQF;
          SQF.options.BASIS = envbasis;
          double const err =
              SQF.process(pPol->size(), pPol->data(), &t_SPoly::mapmon, -1,
                          true);  // in their own basis
          bool basis = true;
          for (auto const& quad : SQF.MatFct())
            basis = basis && SQF.poly(quad).basis() == envbasis;
          CHECK(err < 1e-10 &&
                    SQF.check(pPol->size(), pPol->data(), &t_SPoly::mapmon) <
                        1e-10 &&
                    mismatch(SQF, *pPol) < 1e-10 && basis,
                tag << which
                    << ", processed in their own basis: reproduced by the "
                       "quadratic forms, which are in the basis of the "
                       "environment");
          // the same with the basis given: the one of the polynomials
          t_SQuad SQG;
          SQG.options.BASIS = envbasis;
          SQG.process(pPol->size(), pPol->data(), &t_SPoly::mapmon,
                      (*pPol)[0].basis());
          CHECK(SQG.SetMon() == SQF.SetMon() &&
                    SQG.MatFct().size() == SQF.MatFct().size(),
                tag << which << ": the same monomials with their basis given");
        }
        CHECK(t_SPoly::options.BASIS == dflt,
              tag << "the default basis of the sparse polynomials is left as "
                     "it was");
      }
    t_SPoly::options.BASIS = MONOM;

    // With parameters: the polynomials are split in their own basis
    t_SPoly::options.BASIS = CHEB;
    std::vector<t_SPoly> X(6);
    for (unsigned i = 0; i < 6; ++i) X[i].var(i);
    std::vector<t_SPoly> const PPC(
        {X[4] * X[0] * X[1] * X[2] - 1. + 2. * sqr(X[0]) * X[1],
         sqr(X[4]) * X[5] * X[0] * sqr(X[1]) + X[5] * pow(X[0], 3) -
             3. * X[4] * X[0]});
    t_SPoly::options.BASIS = MONOM;
    for (int envbasis : {MONOM, CHEB})
    {
      t_SQuad SQP;
      SQP.options.BASIS = envbasis;
      SQP.set_parameter({4, 5});
      double const err =
          SQP.process(PPC.size(), PPC.data(), &t_SPoly::mapmon, -1, true);
      CHECK(
          err < 1e-10 &&
              SQP.check(PPC.size(), PPC.data(), &t_SPoly::mapmon) < 1e-10 &&
              SQP.nFct() == 2,
          "parameters, polynomials in the Chebyshev basis, environment in the "
              << (envbasis == MONOM ? "monomial" : "Chebyshev")
              << " basis: reproduced by the quadratic forms");
    }
  }

  // Positive semi-definite conditions: the squares of sums and differences
  // of monomials of the vector
  {
    std::vector<t_SPoly> X(2);
    for (unsigned i = 0; i < 2; ++i) X[i].var(i);
    std::vector<t_SPoly> const PS(
        {sqr(X[0]) + X[0] * X[1], X[0] * X[1] + sqr(X[1])});
    auto const value = [](t_SQuad::map_SQuad const& mat, double const* x)
    {
      double v = 0.;
      for (auto const& [ijmon, coef] : mat)
      {
        double term = coef;
        for (auto const* mon : {ijmon.first, ijmon.second})
          for (auto const& [var, ord] : mon->expr)
            term *= std::pow(x[var], (int)ord);
        v += term;
      }
      return v;
    };
    size_t npsd[2];
    bool terms = true;
    double low = 0.;
    for (int three : {0, 1})
    {
      t_SQuad SQF;
      SQF.process(PS.size(), PS.data(), &t_SPoly::mapmon);
      SQF.tighten(three);
      npsd[three] = SQF.MatPSD().size();
      for (auto const& mat : SQF.MatPSD())
      {
        terms = terms && mat.size() >= 3;
        for (unsigned s = 0; s < 50; ++s)
        {
          double const x[2] = {std::cos(1. + 3. * s), std::sin(2. + 5. * s)};
          low               = std::min(low, value(mat, x));
        }
      }
    }
    CHECK(npsd[0] > 0 && npsd[1] > npsd[0] && terms && low > -1e-12,
          "positive semi-definite conditions: "
              << npsd[0] << " on pairs of monomials, " << npsd[1]
              << " with triplets, of three terms or more, not negative at 50 "
                 "points");
  }

  // Positive semi-definite conditions of monomials that are not negative: in
  // the monomial basis the square of a sum of monomials with even exponents
  // only is implied by their signs, and left out; in the Chebyshev basis
  // every square is kept
  {
    std::vector<t_SPoly> X(3);
    for (unsigned i = 0; i < 3; ++i) X[i].var(i);
    // the six-hump camel function: monomials 1, x, y, x^2, y^2, x^4
    std::vector<t_SPoly> const PC({4. * sqr(X[0]) - 2.1 * pow(X[0], 4) +
                                   pow(X[0], 6) / 3. + X[0] * X[1] -
                                   4. * sqr(X[1]) + 4. * pow(X[1], 4)});
    // a quadratic form in x^2, y^2 and z^2
    std::vector<t_SPoly> const PT({pow(X[0], 4) + pow(X[1], 4) + pow(X[2], 4) +
                                   sqr(X[0] * X[1]) - sqr(X[1] * X[2]) +
                                   2. * sqr(X[0] * X[2])});
    // numbers of conditions, of squares of a sum of two monomials whose
    // exponents are all even, and of three
    struct Count
    {
      size_t all = 0, sum2 = 0, sum3 = 0;
    };
    auto const count =
        [](std::vector<t_SPoly> P, int const basis, bool const three)
    {
      for (auto& p : P) p.convert(basis);
      t_SQuad SQF;
      SQF.options.BASIS = basis;
      SQF.process(P.size(), P.data(), &t_SPoly::mapmon, basis);
      SQF.tighten(three);
      Count n;
      n.all = SQF.MatPSD().size();
      for (auto const& mat : SQF.MatPSD())
      {
        bool sum = true;
        for (auto const& [ijmon, coef] : mat)
          if (coef < 0. || ijmon.first->gcexp() % 2 ||
              ijmon.second->gcexp() % 2)
            sum = false;
        if (sum) ++(mat.size() > 3 ? n.sum3 : n.sum2);
      }
      return n;
    };
    int const MONOM = t_SQuad::Options::MONOM, CHEB = t_SQuad::Options::CHEB;
    Count const m2 = count(PC, MONOM, false), c2 = count(PC, CHEB, false),
                m3 = count(PT, MONOM, true), c3 = count(PT, CHEB, true);
    CHECK(m2.all > 0 && m2.sum2 == 0,
          "monomial basis, pairs: "
              << m2.all << " conditions, " << m2.sum2
              << " the square of a sum of two monomials with even exponents "
                 "only");
    CHECK(c2.all > m2.all && c2.all % 2 == 0,
          "Chebyshev basis, pairs: " << c2.all
                                     << " conditions, both squares of every "
                                        "pair");
    CHECK(m3.all > 0 && m3.sum3 == 0 && m3.sum2 == 0,
          "monomial basis, triplets: "
              << m3.all << " conditions, " << m3.sum2 + m3.sum3
              << " the square of a sum of two or three such monomials");
    CHECK(c3.all > m3.all,
          "Chebyshev basis, triplets: " << c3.all << " conditions");
  }

  std::cout << "\n" << nok << " passed, " << nfail << " failed" << std::endl;
  return nfail ? 1 : 0;
}
