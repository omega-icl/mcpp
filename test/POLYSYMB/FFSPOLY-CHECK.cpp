// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// FFSPOLY-CHECK.cpp
// Checks of the sparse polynomials as an external DAG operation (mc::FFSPoly):
// the forms of insertion -- polynomials of DAG variables, or polynomials with
// other keys and their operands, one or several -- in the monomial and
// Chebyshev bases; the polynomials and variables given need not outlive the
// call, and the basis is that of each polynomial whatever the default becomes;
// values, interval bounds with the bounders of mc::SPolyBnd, McCormick
// relaxations and Chebyshev models; symbolic derivatives of first and second
// order; polyhedral relaxations, whose cuts must hold at the points of the
// graph of the polynomial; backward propagation; the lifting arithmetic; the
// polynomial part of the sparse polynomial models; the errors.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o FFSPOLY-CHECK FFSPOLY-CHECK.cpp
//       (with the libraries of ffunc.hpp: armadillo, lapack, blas)
// =============================================================================

#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

#include "cmodel.hpp"
#include "ffdet.hpp"
#include "ffspoly.hpp"
#include "interval.hpp"
#include "mccormick.hpp"
#include "polimage.hpp"
#include "tmodel.hpp"

typedef mc::Interval I;
typedef mc::McCormick<I> MC;
typedef mc::PolVar<I> POLV;
typedef mc::SPoly<mc::FFVar const*, mc::lt_FFVar> FFP;
typedef mc::SPoly<> SP;
typedef mc::SMon<> SM;
typedef mc::FFSPoly<I> FFSP;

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

static char const*
name(int const basis)
{
  return basis ? "Chebyshev basis" : "monomial basis";
}

// Variable <a>i</a> as a polynomial with keys of type KEY, in a basis
template <typename POL, typename KEY>
static POL
var(KEY const& key, int const basis)
{
  return POL(std::make_pair(typename POL::t_mon(key), 1.), basis);
}

// The polynomials of the checks, from three variables
template <typename POL>
static std::vector<POL>
polys(POL const& X, POL const& Y, POL const& Z)
{
  return {sqr(X) - 2. * X * Y + Y + Z * Z * Z, X * Z - 0.5 * sqr(Y) * X + 0.25,
          sqr(X + Y) - 3. * Y * Z + 2. * Z - 1.};
}

// Points of the box [-1,1]^3 scaled into a box
static std::vector<std::vector<double>>
points(std::vector<I> const& box, unsigned const npts = 300)
{
  std::mt19937 gen(11);
  std::uniform_real_distribution<double> unif(0., 1.);
  std::vector<std::vector<double>> pts(npts, std::vector<double>(box.size()));
  for (unsigned s = 0; s < npts; s++)
    for (unsigned i = 0; i < box.size(); i++)
    {
      double const t = (s < (1u << box.size()) ? ((s >> i) & 1) : unif(gen));
      pts[s][i]      = box[i].l() + t * (box[i].u() - box[i].l());
    }
  return pts;
}

static double
value(SP const& P, std::vector<double> const& x)
{
  std::map<unsigned, double> xm;
  for (unsigned i = 0; i < x.size(); i++) xm[i] = x[i];
  return P.eval(xm);
}

// 1. Forms of insertion, values, derivatives
static void
check_forms()
{
  std::cout << "\n--- Insertion, values and derivatives" << std::endl;
  std::vector<I> const box{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)};
  auto const pts = points(box, 40);
  for (int basis : {0, 1})
  {
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(3);
    // The same polynomials with positions as keys, for the reference values
    std::vector<SP> const R =
        polys(var<SP, unsigned>(0, basis), var<SP, unsigned>(1, basis),
              var<SP, unsigned>(2, basis));
    FFSP Op;

    // Polynomials of DAG variables, built from copies of the variables that do
    // not outlive the insertion
    std::vector<mc::FFVar> F;
    mc::FFVar F0;
    {
      std::vector<mc::FFVar> Xloc(X);
      std::vector<FFP> const P =
          polys(var<FFP, mc::FFVar const*>(&Xloc[0], basis),
                var<FFP, mc::FFVar const*>(&Xloc[1], basis),
                var<FFP, mc::FFVar const*>(&Xloc[2], basis));
      F  = Op(P);
      F0 = Op(P[0]);
      for (auto& x : Xloc) x = mc::FFVar();
    }
    // Positions in a vector of operands, and keys with a map to the operands
    std::vector<mc::FFVar> const G = Op(R, X);
    typedef mc::SPoly<int> SPI;
    std::vector<SPI> const Q =
        polys(var<SPI, int>(30, basis), var<SPI, int>(10, basis),
              var<SPI, int>(20, basis));
    std::map<int, mc::FFVar, std::less<unsigned>> const mVar{
        {30, X[0]}, {10, X[1]}, {20, X[2]}};
    std::vector<mc::FFVar> const H = Op(Q, mVar);
    mc::FFVar const H2             = Op(Q[2], mVar);

    // The default basis changes after the insertion
    int const dflt     = SP::options.BASIS;
    SP::options.BASIS  = 1 - basis;
    FFP::options.BASIS = 1 - basis;
    double err = 0., errd = 0., errd2 = 0.;
    std::vector<mc::FFVar> const dF = DAG.FAD(F, X), dFb = DAG.BAD(F, X);
    std::vector<mc::FFVar> const d2F =
        DAG.FAD({dF[0 * 3 + 0], dF[2 * 3 + 1]}, X);
    std::vector<double> f(3), g(3), h(3), f0(1), h2(1), df(9), dfb(9), d2f(6);
    for (auto const& x : pts)
    {
      DAG.eval(F, f, X, x);
      DAG.eval(G, g, X, x);
      DAG.eval(H, h, X, x);
      DAG.eval({F0}, f0, X, x);
      DAG.eval({H2}, h2, X, x);
      DAG.eval(dF, df, X, x);
      DAG.eval(dFb, dfb, X, x);
      DAG.eval(d2F, d2f, X, x);
      for (unsigned k = 0; k < 3; k++)
      {
        double const r = value(R[k], x);
        err = std::max({err, std::fabs(f[k] - r), std::fabs(g[k] - r),
                        std::fabs(h[k] - r)});
        for (unsigned i = 0; i < 3; i++)
        {
          double const d = value(R[k].diff(i), x);
          errd           = std::max({errd, std::fabs(df[k * 3 + i] - d),
                                     std::fabs(dfb[k * 3 + i] - d)});
        }
      }
      err = std::max({err, std::fabs(f0[0] - value(R[0], x)),
                      std::fabs(h2[0] - value(R[2], x))});
      for (unsigned i = 0; i < 3; i++)
        errd2 =
            std::max({errd2, std::fabs(d2f[i] - value(R[0].diff(0).diff(i), x)),
                      std::fabs(d2f[3 + i] - value(R[2].diff(1).diff(i), x))});
    }
    SP::options.BASIS  = dflt;
    FFP::options.BASIS = dflt;
    check(std::string(name(basis)) +
              ": values of the polynomials from the five forms of insertion, "
              "the variables given gone",
          err < 1e-12);
    check(std::string(name(basis)) +
              ": forward and backward symbolic derivatives",
          errd < 1e-12);
    check(std::string(name(basis)) + ": second derivatives", errd2 < 1e-11);
    // The two expression trees of the map: Chebyshev operations, and their
    // expansion by the recurrence
    {
      FFSP OpR;
      OpR(R, X);
      mc::SPolyMap<I> const& map = OpR.map();
      double errx                = 0.;
      std::vector<double> t0(map.nout()), t1(map.nout()), r(map.nout());
      for (auto const& x : pts)
      {
        map.dag()->eval(map.varout(), t0, map.varin(), x);
        map.dag()->eval(map.varout(true), t1, map.varin(), x);
        map.eval(x.data(), r.data());
        for (unsigned k = 0; k < map.nout(); k++)
          errx = std::max(
              {errx, std::fabs(t0[k] - r[k]), std::fabs(t1[k] - r[k])});
      }
      check(std::string(name(basis)) +
                ": the expression trees of the polyhedral relaxation, with "
                "Chebyshev operations and expanded, have the values of the "
                "polynomials",
            errx < 1e-12 && map.nvar() == 3);
    }
    check(std::string(name(basis)) +
              ": one operation with three results on three operands",
          F.size() == 3 && F[0].opdef().first == F[2].opdef().first &&
              F[0].opdef().first->varin.size() == 3 && Op.map().nout() >= 1);
  }
}

// 2. Interval bounds, McCormick relaxations, Chebyshev models
static void
check_bounds()
{
  std::cout << "\n--- Bounds and relaxations" << std::endl;
  {
    // x^2 - 2xy + y on [0,1]^2, of range [0,1]
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    FFP PX(&X[0]), PY(&X[1]);
    FFSP Op;
    mc::FFVar const F = Op(sqr(PX) - 2. * PX * PY + PY);
    std::vector<I> const IX{I(0., 1.), I(0., 1.)};
    std::vector<I> B0(1), B1(1), B2(1);
    // LSB and EIGEN by default
    DAG.eval({F}, B1, X, IX);
    Op.options.BOUNDER.clear();
    DAG.eval({F}, B0, X, IX);
    Op.options.BOUNDER         = {Op.options.LSB, Op.options.EIGEN,
                                  Op.options.BERNSTEIN};
    Op.options.BERNSTEIN_ORDER = 8;
    DAG.eval({F}, B2, X, IX);
    check(
        "x^2 - 2xy + y on [0,1]^2, range [0,1]: " + str(B0[0]) + " termwise, " +
            str(B1[0]) + " with LSB and EIGEN (the default), " + str(B2[0]) +
            " with BERNSTEIN(8) too -- the options are read at each evaluation",
        std::fabs(B0[0].l() + 2.) < 1e-12 &&
            std::fabs(B0[0].u() - 2.) < 1e-12 && B1[0].l() <= 1e-12 &&
            B1[0].u() >= 1. - 1e-12 && B1[0].l() > -2. + 1e-6 &&
            B2[0].l() <= 1e-12 && B2[0].u() >= 1. - 1e-12 && B2[0].l() > -0.2 &&
            B2[0].u() < 1.2 && B2[0].l() >= B1[0].l() - 1e-12);
  }
  {
    // x(1-x) on [0,1]: the Bernstein form at degree 2 and at degree 16
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(1);
    FFSP Op;
    mc::FFVar const F  = Op(SP(0u) * (1. - SP(0u)), X);
    Op.options.BOUNDER = {Op.options.BERNSTEIN};
    std::vector<I> const IX{I(0., 1.)};
    std::vector<I> B2(1), B16(1);
    DAG.eval({F}, B2, X, IX);
    Op.options.BERNSTEIN_ORDER = 16;
    DAG.eval({F}, B16, X, IX);
    check("x(1-x) on [0,1], range [0,0.25]: BERNSTEIN " + str(B2[0]) +
              " at degree 2, " + str(B16[0]) + " at degree 16",
          std::fabs(B2[0].u() - 0.5) < 1e-12 && B16[0].u() >= 0.25 &&
              B16[0].u() < 0.27 && std::fabs(B16[0].l()) < 1e-12);
  }
  std::vector<I> const box{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)};
  auto const pts = points(box);
  for (int basis : {0, 1})
  {
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(3);
    std::vector<SP> const R =
        polys(var<SP, unsigned>(0, basis), var<SP, unsigned>(1, basis),
              var<SP, unsigned>(2, basis));
    FFSP Op;
    Op.options.BOUNDER             = {Op.options.LSB, Op.options.EIGEN,
                                      Op.options.BERNSTEIN};
    std::vector<mc::FFVar> const F = Op(R, X);
    std::vector<I> BF(3);
    DAG.eval(F, BF, X, box);
    // McCormick relaxations at a reference point, and a sparse Chebyshev model
    std::vector<double> const ref{-0.3, 0.5, 0.1};
    std::vector<MC> MX(3), MF(3);
    for (unsigned i = 0; i < 3; i++) MX[i] = MC(box[i], ref[i]);
    DAG.eval(F, MF, X, MX);
    mc::SCModel<I> mod(4);
    std::vector<mc::SCVar<I>> CX(3), CF(3);
    for (unsigned i = 0; i < 3; i++) CX[i].set(&mod, i, box[i]);
    DAG.eval(F, CF, X, CX);
    bool ok = true, okmc = true, okcm = true;
    for (unsigned k = 0; k < 3; k++)
    {
      double lo = 1e300, up = -1e300;
      for (auto const& x : pts)
      {
        double const v = value(R[k], x);
        lo             = std::min(lo, v);
        up             = std::max(up, v);
      }
      double const vref = value(R[k], ref);
      ok   = ok && BF[k].l() <= lo + 1e-9 && BF[k].u() >= up - 1e-9;
      okmc = okmc && MF[k].l() <= lo + 1e-9 && MF[k].u() >= up - 1e-9 &&
             MF[k].cv() <= vref + 1e-9 && MF[k].cc() >= vref - 1e-9;
      okcm = okcm && CF[k].B().l() <= lo + 1e-9 && CF[k].B().u() >= up - 1e-9;
    }
    check(std::string(name(basis)) +
              ": interval bounds enclose the sampled ranges, " + str(BF[0]) +
              " " + str(BF[1]) + " " + str(BF[2]),
          ok);
    check(std::string(name(basis)) +
              ": McCormick relaxations and sparse Chebyshev models",
          okmc && okcm);

    // A variable of the Chebyshev basis at a power above one needs a range
    // within [-1,1]
    bool thrown = false;
    try
    {
      std::vector<I> const wide{I(-1., 1.5), I(-0.6, 1.), I(-0.9, 0.7)};
      DAG.eval(F, BF, X, wide);
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    check(std::string(name(basis)) + ": a range beyond [-1,1] is " +
              (basis ? "refused" : "accepted"),
          thrown == (basis == 1));
  }
}

// 3. Polyhedral relaxations: the cuts in the operands and the result hold on
// the graph of the polynomial
static void
check_relaxations()
{
  std::cout << "\n--- Polyhedral relaxations" << std::endl;
  std::vector<I> const box0{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)};
  std::vector<std::pair<int, std::string>> const relax{
      {FFSP::Options::INT, "INT"},  {FFSP::Options::MC, "MC"},
      {FFSP::Options::AUX, "AUX"},  {FFSP::Options::SB, "SB"},
      {FFSP::Options::SCM, "SCM"},  {FFSP::Options::PWCS, "PWCS"},
      {FFSP::Options::PWLS, "PWLS"}};
  // The cuts of the Chebyshev operations are for operands in [-1,1]: a second
  // pass on that box
  for (int pass : {0, 1, 2})
    for (auto const& [type, tag] : relax)
    {
      int const basis = (pass ? 1 : 0);
      if (pass == 2 && type != FFSP::Options::AUX) continue;
      std::vector<I> const box =
          (pass == 2 ? std::vector<I>{I(-1., 1.), I(-1., 1.), I(-1., 1.)}
                     : box0);
      auto const pts = points(box);
      mc::FFGraph DAG;
      std::vector<mc::FFVar> X = DAG.add_vars(3);
      SP const R =
          polys(var<SP, unsigned>(0, basis), var<SP, unsigned>(1, basis),
                var<SP, unsigned>(2, basis))[0];
      FFSP Op;
      mc::FFVar const F = Op(R, X);
      Op.options.RELAX  = {(typename FFSP::Options::RELAX_TYPE)type};
      std::ostringstream what;
      what << name(basis) << (pass == 2 ? " on [-1,1]^3, " : ", ") << tag
           << ": ";
      try
      {
        mc::PolImg<I> IMG;
        std::vector<POLV> PX, PF(1);
        for (unsigned i = 0; i < 3; i++) PX.push_back(POLV(&IMG, X[i], box[i]));
        DAG.eval({F}, PF, X, PX);
        IMG.generate_cuts(PF);
        // Cuts in the operands and the result only, at the points of the graph
        unsigned ncheck = 0;
        double viol = 0., lo = 1e300, up = -1e300;
        for (auto const& x : pts)
        {
          double const v = value(R, x);
          lo             = std::min(lo, v);
          up             = std::max(up, v);
          for (auto const* cut : IMG.Cuts())
          {
            if (cut->type() > mc::PolCut<I>::GE || cut->nqvar()) continue;
            double lhs = 0.;
            bool own   = true;
            for (unsigned j = 0; own && j < cut->nvar(); j++)
            {
              auto const id = cut->var()[j].id();
              if (id == PF[0].id())
                lhs += cut->coef()[j] * v;
              else
              {
                own = false;
                for (unsigned i = 0; !own && i < 3; i++)
                  if (id == PX[i].id())
                  {
                    lhs += cut->coef()[j] * x[i];
                    own = true;
                  }
              }
            }
            if (!own) continue;
            if (&x == &pts[0]) ++ncheck;
            double const d = lhs - cut->rhs();
            viol           = std::max(viol, cut->type() == mc::PolCut<I>::LE ? d
                                            : cut->type() == mc::PolCut<I>::GE
                                                ? -d
                                                : std::fabs(d));
          }
        }
        what << IMG.Vars().size() << " variables, " << IMG.Cuts().size()
             << " cuts, " << ncheck
             << " in the operands and the result hold on the graph; result in "
             << str(PF[0].range());
        check(what.str(),
              viol < 1e-8 && PF[0].range().l() <= lo + 1e-9 &&
                  PF[0].range().u() >= up - 1e-9 &&
                  (IMG.Cuts().size() > 0 || type == FFSP::Options::INT));
      }
      catch (std::exception const& e)
      {
        what << "exception " << e.what();
        check(what.str(), false);
      }
      catch (mc::PolImg<I>::Exceptions& e)
      {
        what << "exception of the polyhedral image: " << e.what();
        check(what.str(), false);
      }
    }
}

// 3b. Relaxation AUX: monomials shared by the polynomials, products as chains
// of bilinear terms or as multilinear terms

// Whether the linear system A y <= b, y >= 0 has a solution: phase one of
// the simplex method on a dense tableau, with Bland's rule
static bool
feasible(std::vector<std::vector<double>> const& A,
         std::vector<double> const& b)
{
  size_t const m = A.size(), n = (m ? A[0].size() : 0), N = n + 2 * m;
  // columns: the variables, a slack and an artificial variable per row, the
  // right-hand side; last row: reduced costs of the sum of the artificials
  std::vector<std::vector<double>> Tb(m + 1, std::vector<double>(N + 1, 0.));
  std::vector<size_t> basis(m);
  for (size_t i = 0; i < m; i++)
  {
    double const sgn = (b[i] < 0. ? -1. : 1.);
    for (size_t j = 0; j < n; j++) Tb[i][j] = sgn * A[i][j];
    Tb[i][n + i] = sgn;
    Tb[i][N]     = sgn * b[i];
    basis[i]     = n + i;
    if (sgn > 0.) continue;
    Tb[i][n + m + i] = 1.;
    basis[i]         = n + m + i;
    for (size_t j = 0; j <= N; j++)
      if (j < n + m || j == N) Tb[m][j] -= Tb[i][j];
  }
  for (unsigned iter = 0; iter < 100000; iter++)
  {
    size_t e = N;
    for (size_t j = 0; j < n + m && e == N; j++)
      if (Tb[m][j] < -1e-11) e = j;
    if (e == N) break;
    size_t r    = m;
    double best = 0.;
    for (size_t i = 0; i < m; i++)
    {
      if (Tb[i][e] <= 1e-11) continue;
      double const ratio = Tb[i][N] / Tb[i][e];
      if (r == m || ratio < best - 1e-13 ||
          (ratio < best + 1e-13 && basis[i] < basis[r]))
      {
        r    = i;
        best = ratio;
      }
    }
    if (r == m) return false;
    double const piv = Tb[r][e];
    for (size_t j = 0; j <= N; j++) Tb[r][j] /= piv;
    for (size_t i = 0; i <= m; i++)
    {
      if (i == r || Tb[i][e] == 0.) continue;
      double const fac = Tb[i][e];
      for (size_t j = 0; j <= N; j++) Tb[i][j] -= fac * Tb[r][j];
    }
    basis[r] = e;
  }
  return -Tb[m][N] < 1e-7;
}

struct AuxImage
{
  mc::FFGraph DAG;
  mc::PolImg<I> IMG;
  std::vector<mc::FFVar> X, F;
  std::vector<POLV> PX, PF;
  bool thrown = false;
  typedef std::pair<int, unsigned> t_key;
  typedef std::function<void(FFSP&)> t_setup;

  static t_key
  key(POLV const& v)
  {
    return t_key((int)v.id().first, v.id().second);
  }

  // relaxation AUX of one operation per group of polynomials, with the
  // options set by <a>setup</a> if any; products of two variables kept in
  // the cuts with <a>keepquad</a>
  AuxImage(std::vector<std::vector<SP>> const& groups,
           std::vector<I> const& box, int const product,
           t_setup const& setup = nullptr, bool const keepquad = false)
  {
    X = DAG.add_vars(box.size());
    for (auto const& pols : groups)
    {
      FFSP Op;
      for (auto const& Fj : Op(pols, X)) F.push_back(Fj);
      Op.options.RELAX   = {Op.options.AUX};
      Op.options.PRODUCT = (FFSP::Options::PRODUCT_TYPE)product;
      if (setup) setup(Op);
    }
    if (keepquad) IMG.options.AGGREG_LQ = IMG.options.ALLOW_QUAD = true;
    for (unsigned i = 0; i < box.size(); i++)
      PX.push_back(POLV(&IMG, X[i], box[i]));
    try
    {
      DAG.eval(F, PF, X, PX);
      IMG.generate_cuts(PF);
    }
    catch (...)
    {
      thrown = true;
    }
  }

  // The cuts as A y <= b, 0 <= y <= w in the variables without a value in
  // <a>val</a>, shifted to their lower bounds; false if a cut is not linear
  bool
  system(std::map<t_key, double> const& val,
         std::vector<std::vector<double>>& A, std::vector<double>& b,
         std::map<t_key, unsigned>& pos, std::vector<double>& low) const
  {
    std::vector<double> wid;
    for (auto const* cut : IMG.Cuts())
      for (unsigned k = 0; k < cut->nvar(); k++)
      {
        POLV const& v = cut->var()[k];
        if (val.count(key(v)) || pos.count(key(v))) continue;
        pos[key(v)] = low.size();
        low.push_back(v.range().l());
        wid.push_back(v.range().u() - v.range().l());
      }
    for (auto const* cut : IMG.Cuts())
    {
      if (cut->type() > mc::PolCut<I>::GE || cut->nqvar()) return false;
      std::vector<double> row(low.size(), 0.);
      double rhs = cut->rhs(), scale = 1. + std::fabs(cut->rhs());
      for (unsigned k = 0; k < cut->nvar(); k++)
      {
        POLV const& v  = cut->var()[k];
        double const a = cut->coef()[k];
        auto it        = val.find(key(v));
        if (it != val.end())
          rhs -= a * it->second;
        else
        {
          row[pos[key(v)]] += a;
          rhs -= a * low[pos[key(v)]];
        }
      }
      if (cut->type() != mc::PolCut<I>::GE)
      {
        A.push_back(row);
        b.push_back(rhs + 1e-9 * scale);
      }
      if (cut->type() != mc::PolCut<I>::LE)
      {
        for (double& a : row) a = -a;
        A.push_back(row);
        b.push_back(-rhs + 1e-9 * scale);
      }
    }
    for (unsigned k = 0; k < low.size(); k++)
    {
      std::vector<double> row(low.size(), 0.);
      row[k] = 1.;
      A.push_back(row);
      b.push_back(wid[k]);
    }
    return true;
  }

  // Whether the cuts have a solution in the auxiliary variables, within
  // their ranges, at points of the graph of the polynomials, and the ranges
  // of the results hold there
  bool
  holds(std::vector<SP> const& pols, std::vector<I> const& box) const
  {
    if (thrown) return false;
    for (auto const& x : points(box, 40))
    {
      std::map<t_key, double> val;
      for (unsigned i = 0; i < x.size(); i++) val[key(PX[i])] = x[i];
      for (unsigned j = 0; j < pols.size(); j++)
      {
        double const v  = value(pols[j], x);
        val[key(PF[j])] = v;
        if (PF[j].range().l() > v + 1e-9 || PF[j].range().u() < v - 1e-9)
          return false;
      }
      std::map<t_key, unsigned> pos;
      std::vector<std::vector<double>> A;
      std::vector<double> b, low;
      if (!system(val, A, b, pos, low) || !feasible(A, b)) return false;
    }
    return true;
  }

  // Bounds of a combination of the results over the relaxation: the least
  // and greatest values for which the cuts have a solution, by bisection
  I
  bound(std::vector<double> const& w) const
  {
    std::map<t_key, unsigned> pos;
    std::vector<std::vector<double>> A;
    std::vector<double> b, low;
    double const nan = std::numeric_limits<double>::quiet_NaN();
    if (thrown || !system({}, A, b, pos, low) || !feasible(A, b)) return I(nan);
    // the combination, of weights that are not negative, in the shifted
    // variables, and the width of its range
    std::vector<double> row(low.size(), 0.);
    double shift = 0., wid = 0.;
    for (unsigned j = 0; j < w.size(); j++)
    {
      if (w[j] == 0.) continue;
      auto const it = pos.find(key(PF[j]));
      if (w[j] < 0. || it == pos.end()) return I(nan);
      row[it->second] += w[j];
      shift += w[j] * low[it->second];
      wid += w[j] * (PF[j].range().u() - PF[j].range().l());
    }
    double side[2];
    for (int upper : {0, 1})
    {
      // combination >= t for the upper bound, <= t for the lower one
      std::vector<double> ctr(row);
      if (upper)
        for (double& a : ctr) a = -a;
      A.push_back(ctr);
      double in = (upper ? 0. : wid), out = (upper ? wid : 0.);
      b.push_back(upper ? -out : out);
      if (feasible(A, b))
        in = out;
      else
        for (unsigned iter = 0; iter < 26; iter++)
        {
          double const t              = 0.5 * (in + out);
          b.back()                    = (upper ? -t : t);
          (feasible(A, b) ? in : out) = t;
        }
      side[upper] = shift + in;
      A.pop_back();
      b.pop_back();
    }
    return I(side[0], side[1]);
  }

  // Bounds of result <a>j</a> over the relaxation
  I
  bound(unsigned const j) const
  {
    std::vector<double> w(PF.size(), 0.);
    w[j] = 1.;
    return bound(w);
  }

  // Number of products of two variables in the cuts
  unsigned
  nquad() const
  {
    unsigned n = 0;
    for (auto const* cut : IMG.Cuts()) n += cut->nqvar();
    return n;
  }
};

static void
check_products()
{
  std::cout << "\n--- Relaxation AUX: shared monomials, products" << std::endl;
  check("mc::FFSPoly derives from mc::FFEXTERN on the map of the polynomials",
        (std::is_base_of<mc::FFEXTERN<I, mc::SPolyMap<I>>, FFSP>::value));
  {
    FFSP Op;
    check("default product of the basis functions: BILINEAR",
          Op.options.PRODUCT == FFSP::Options::BILINEAR);
  }

  int const BIL = FFSP::Options::BILINEAR, MUL = FFSP::Options::MULTILINEAR;
  std::vector<I> const U4(4, I(-1., 1.)),
      B4{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7), I(0.2, 1.)},
      C4{I(-1., 1.), I(-0.5, 0.5), I(-2., 2.), I(-1., 1.)};
  auto pols = [](int const basis)
  {
    std::vector<SP> V;
    for (unsigned i = 0; i < 4; i++) V.push_back(var<SP, unsigned>(i, basis));
    return std::vector<SP>{
        V[0] * V[1] * V[2] * V[3] + sqr(V[0]) * V[1] * V[2] - V[3],
        V[0] * V[1] * V[2] * V[3] - 2. * V[1] * V[2] * V[3] + sqr(V[2])};
  };

  for (int basis : {0, 1})
  {
    auto const P = pols(basis);
    // One operation for both polynomials, or one each
    AuxImage const joint({P}, U4, BIL), apart({{P[0]}, {P[1]}}, U4, BIL);
    bool const okj = joint.holds(P, U4), oka = apart.holds(P, U4);
    check(std::string(name(basis)) +
              ", two polynomials with a monomial in four operands in common, "
              "[-1,1]^4: " +
              std::to_string(joint.IMG.Aux().size()) + " auxiliaries and " +
              std::to_string(joint.IMG.Cuts().size()) +
              " cuts in one operation, " +
              std::to_string(apart.IMG.Aux().size()) + " and " +
              std::to_string(apart.IMG.Cuts().size()) + " in two",
          !joint.thrown && !apart.thrown &&
              joint.IMG.Aux().size() < apart.IMG.Aux().size() &&
              joint.IMG.Cuts().size() < apart.IMG.Cuts().size());
    check(
        "  the cuts of both have a solution in their auxiliary variables at "
        "the points of the graph of the polynomials",
        okj && oka);

    // Multilinear terms where the basis functions are centred at zero
    for (auto const& [box, tag, hull] :
         std::vector<std::tuple<std::vector<I>, std::string, bool>>{
             {U4, "[-1,1]^4", true},
             {C4, "a box centred at zero", true},
             {B4, "a box that is not centred", false}})
    {
      AuxImage const bil({P}, box, BIL), mul({P}, box, MUL);
      bool const ok = bil.holds(P, box) && mul.holds(P, box);
      // the monomials whose basis functions all have ranges centred at
      // zero get the envelopes of a multilinear term: those without an even
      // power over a centred box, and those with the Chebyshev polynomial
      // of order two of an operand that ranges over [-1,1]; none over a box
      // that is not centred
      std::ostringstream what;
      what << "  " << tag << ": chains " << bil.IMG.Aux().size()
           << " auxiliaries, " << bil.IMG.Cuts().size()
           << " cuts; multilinear terms " << mul.IMG.Aux().size() << ", "
           << mul.IMG.Cuts().size();
      bool same = (bil.IMG.Aux().size() == mul.IMG.Aux().size() &&
                   bil.IMG.Cuts().size() == mul.IMG.Cuts().size());
      for (unsigned j = 0; same && j < P.size(); j++)
        same = (bil.PF[j].range().l() == mul.PF[j].range().l() &&
                bil.PF[j].range().u() == mul.PF[j].range().u());
      if (!hull)
      {
        what << " -- the same relaxation";
        check(what.str(), ok && same);
      }
      else
      {
        what << " -- fewer auxiliaries, more cuts";
        check(what.str(), ok && mul.IMG.Aux().size() < bil.IMG.Aux().size() &&
                              mul.IMG.Cuts().size() > bil.IMG.Cuts().size());
      }
    }
  }

  // Polynomials in different bases in one operation
  {
    std::vector<SP> V0, V1;
    for (unsigned i = 0; i < 3; i++)
    {
      V0.push_back(var<SP, unsigned>(i, 0));
      V1.push_back(var<SP, unsigned>(i, 1));
    }
    std::vector<SP> const P{V0[0] * V0[1] * V0[2] + sqr(V0[0]),
                            V1[0] * V1[1] * V1[2] + sqr(V1[0]) * V1[1]};
    std::vector<I> const U3(3, I(-1., 1.));
    AuxImage const img({P}, U3, MUL);
    check("polynomials in different bases in one operation: " +
              std::to_string(img.IMG.Cuts().size()) +
              " cuts, with a solution on the graph",
          img.holds(P, U3) && img.IMG.Cuts().size() > 0);
  }

  // An operand at a point is a constant in the products
  {
    auto const P = pols(1);
    std::vector<I> const box{I(-1., 1.), I(0.5, 0.5), I(-1., 1.), I(-1., 1.)};
    AuxImage const bil({P}, box, BIL), mul({P}, box, MUL);
    check("an operand at a point: both products relax, " +
              std::to_string(bil.IMG.Cuts().size()) + " and " +
              std::to_string(mul.IMG.Cuts().size()) +
              " cuts, with a solution on the graph",
          bil.holds(P, box) && mul.holds(P, box));
  }
}

// 3c. Relaxation AUX: polynomials as quadratic forms in their monomials
static void
check_quadratic()
{
  std::cout << "\n--- Relaxation AUX: quadratic forms" << std::endl;
  typedef FFSP::Options OPT;
  {
    FFSP Op;
    check(
        "default form of the polynomials: MONOM, products of two "
        "monomials separately, without positive semi-definite cuts",
        Op.options.AUXFORM == std::set<OPT::AUXFORM_TYPE>{OPT::MONOM} &&
            Op.options.DCCUTS == 0 && Op.options.PSDCUTS == 0 &&
            Op.options.DCTOL == 1e-12 && Op.options.DCMAXRATIO == 10. &&
            !Op.options.SQUAD.REDUC);
  }

  int const BIL = OPT::BILINEAR;
  struct Config
  {
    std::string tag;
    bool monom, quad;
    unsigned dc, psd;
    bool reduc;
  };
  auto const setup = [](Config const& cfg)
  {
    return [cfg](FFSP& Op)
    {
      Op.options.AUXFORM.clear();
      if (cfg.monom) Op.options.AUXFORM.insert(OPT::MONOM);
      if (cfg.quad) Op.options.AUXFORM.insert(OPT::QUAD);
      Op.options.DCCUTS      = cfg.dc;
      Op.options.PSDCUTS     = cfg.psd;
      Op.options.SQUAD.REDUC = cfg.reduc;
    };
  };
  Config const MONOM{"MONOM", true, false, 0, 0, false},
      QUAD{"QUAD", false, true, 0, 0, false},
      DC1{"QUAD, DCCUTS 1", false, true, 1, 0, false},
      DC2{"QUAD, DCCUTS 2", false, true, 2, 0, false},
      PSD1{"QUAD, PSDCUTS 1", false, true, 0, 1, false},
      PSD2{"QUAD, PSDCUTS 2", false, true, 0, 2, false},
      REDUC{"QUAD, SQUAD.REDUC", false, true, 0, 0, true},
      ALLQ{"QUAD, DCCUTS 2, PSDCUTS 2", false, true, 2, 2, false},
      BOTH{"MONOM and QUAD", true, true, 0, 0, false},
      ALL{"MONOM and QUAD, DCCUTS 2, PSDCUTS 1", true, true, 2, 1, false};
  std::vector<Config> const configs{MONOM, QUAD,  DC1,  DC2,  PSD1,
                                    PSD2,  REDUC, ALLQ, BOTH, ALL};
  auto const within = [](I const& A, I const& B, double const tol = 1e-5)
  { return A.l() >= B.l() - tol && A.u() <= B.u() + tol; };

  for (int basis : {0, 1})
  {
    SP const X = var<SP, unsigned>(0u, basis), Y = var<SP, unsigned>(1u, basis);

    // Two polynomials whose sum is a square: the positive semi-definite
    // conditions on the pairs of monomials see it
    {
      std::vector<SP> const P{sqr(X) + X * Y, X * Y + sqr(Y)};
      std::vector<I> const box(2, I(-1., 1.));
      AuxImage const monom({P}, box, BIL, setup(MONOM)),
          quad({P}, box, BIL, setup(QUAD)), psd({P}, box, BIL, setup(PSD1));
      I const Bm = monom.bound({1., 1.}), Bq = quad.bound({1., 1.}),
              Bp = psd.bound({1., 1.});
      check(std::string(name(basis)) +
                ", x^2+xy and xy+y^2 over [-1,1]^2, bounds of their sum "
                "(x+y)^2: " +
                str(Bm) + " with MONOM, " + str(Bq) + " with QUAD, " + str(Bp) +
                " with PSDCUTS",
            monom.holds(P, box) && quad.holds(P, box) && psd.holds(P, box) &&
                Bm.l() < -0.5 && Bq.l() < -0.5 && std::fabs(Bp.l()) < 1e-5 &&
                psd.IMG.Cuts().size() > quad.IMG.Cuts().size() &&
                psd.IMG.Aux().size() == quad.IMG.Aux().size());
    }

    // A polynomial with a part that decomposes into squares
    {
      std::vector<SP> const P{sqr(X) * sqr(Y) - 2. * X * Y + sqr(X) * X * Y};
      std::vector<I> const box{I(-1., 2.), I(0., 1.5)};
      AuxImage const quad({P}, box, BIL, setup(QUAD)),
          dc1({P}, box, BIL, setup(DC1)), dc2({P}, box, BIL, setup(DC2));
      I const Bq = quad.bound(0), B1 = dc1.bound(0), B2 = dc2.bound(0);
      check(std::string(name(basis)) +
                ", x^2 y^2 - 2 x y + x^3 y over [-1,2]x[0,1.5]: " + str(Bq) +
                " with QUAD (" + std::to_string(quad.IMG.Cuts().size()) +
                " cuts), " + str(B1) + " with DCCUTS 1 (" +
                std::to_string(dc1.IMG.Cuts().size()) + "), " + str(B2) +
                " with DCCUTS 2 (" + std::to_string(dc2.IMG.Cuts().size()) +
                ")",
            quad.holds(P, box) && dc1.holds(P, box) && dc2.holds(P, box) &&
                within(B2, Bq) && within(B2, B1) &&
                dc1.IMG.Cuts().size() > quad.IMG.Cuts().size() &&
                dc2.IMG.Cuts().size() > dc1.IMG.Cuts().size() &&
                (basis == 0 || B1.l() > Bq.l() + 1.));
    }
  }

  // Polynomials of degree four in four operands
  std::vector<I> const U4(4, I(-1., 1.)),
      B4{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7), I(0.2, 1.)},
      W4{I(-2., 1.), I(-0.5, 1.5), I(-1., 3.), I(0.5, 2.)};
  for (int basis : {0, 1})
  {
    std::vector<SP> V;
    for (unsigned i = 0; i < 4; i++) V.push_back(var<SP, unsigned>(i, basis));
    std::vector<SP> const P{
        V[0] * V[1] * V[2] * V[3] + sqr(V[0]) * V[1] * V[2] - V[3],
        V[0] * V[1] * V[2] * V[3] - 2. * V[1] * V[2] * V[3] + sqr(V[2])};
    for (auto const& [box, tag] :
         std::vector<std::pair<std::vector<I>, char const*>>{
             {U4, "[-1,1]^4"},
             {B4, "a box within [-1,1]^4"},
             {W4, "a box beyond [-1,1]^4"}})
    {
      bool ok = true;
      for (auto const& cfg : configs)
      {
        AuxImage const img({P}, box, BIL, setup(cfg));
        bool const okc = img.holds(P, box);
        ok             = ok && okc;
        std::cout << "        " << cfg.tag << ": " << img.IMG.Aux().size()
                  << " auxiliaries, " << img.IMG.Cuts().size() << " cuts"
                  << (okc ? "" : " -- FAILED") << std::endl;
      }
      check(std::string(name(basis)) + ", two polynomials of degree four, " +
                tag + ": the cuts of " + std::to_string(configs.size()) +
                " settings have a solution on the graph",
            ok);
    }

    // Both forms together enclose the polynomials at least as tightly as
    // each of them
    AuxImage const monom({P}, B4, BIL, setup(MONOM)),
        quad({P}, B4, BIL, setup(QUAD)), both({P}, B4, BIL, setup(BOTH)),
        reduc({P}, B4, BIL, setup(REDUC));
    bool ok = true, tighter = false;
    std::ostringstream what;
    what << "  box within [-1,1]^4, bounds of the first polynomial: ";
    for (unsigned j = 0; j < P.size(); j++)
    {
      I const Bm = monom.bound(j), Bq = quad.bound(j), Bb = both.bound(j),
              Br = reduc.bound(j);
      if (!j)
        what << str(Bm) << " with MONOM, " << str(Bq) << " with QUAD, "
             << str(Bb) << " with both";
      ok      = ok && within(Bb, Bm) && within(Bb, Bq) && within(Br, Bq);
      tighter = tighter || Bb.l() > Bm.l() + 1e-3 || Bb.u() < Bm.u() - 1e-3;
    }
    check(what.str(), ok && tighter);
    check(
        "  the reduction constraints of mc::SQuad add cuts: " +
            std::to_string(reduc.IMG.Cuts().size()) + " for " +
            std::to_string(quad.IMG.Cuts().size()),
        reduc.IMG.Cuts().size() > quad.IMG.Cuts().size() && reduc.holds(P, B4));

    // Products of two monomials kept in the cuts where the image has them
    AuxImage const kept({P}, B4, BIL, setup(QUAD), true);
    check("  an image that keeps quadratic terms: " +
              std::to_string(kept.nquad()) + " products in " +
              std::to_string(kept.IMG.Cuts().size()) + " cuts, " +
              std::to_string(kept.IMG.Aux().size()) + " auxiliaries for " +
              std::to_string(quad.IMG.Aux().size()),
          !kept.thrown && kept.nquad() > 0 && !quad.nquad() &&
              kept.IMG.Aux().size() < quad.IMG.Aux().size());
  }

  // The options of an operation in a DAG are those of its next relaxation
  {
    mc::FFGraph DAG;
    auto X = DAG.add_vars(2);
    FFSP Op;
    SP const x(0u), y(1u);
    mc::FFVar F      = Op(sqr(x) * sqr(y) - 2. * x * y + sqr(x) * x * y, X);
    Op.options.RELAX = {Op.options.AUX};
    auto const ncuts = [&]()
    {
      mc::PolImg<I> IMG;
      std::vector<POLV> PX{POLV(&IMG, X[0], I(-1., 2.)),
                           POLV(&IMG, X[1], I(0., 1.5))},
          PF;
      DAG.eval(std::vector<mc::FFVar>{F}, PF, X, PX);
      IMG.generate_cuts(PF);
      return IMG.Cuts().size();
    };
    size_t const n0        = ncuts();
    Op.options.AUXFORM     = {OPT::QUAD};
    size_t const n1        = ncuts();
    Op.options.PSDCUTS     = 1;
    size_t const n2        = ncuts();
    Op.options.SQUAD.ORDER = mc::SQuad<>::Options::INC;
    size_t const n3        = ncuts();
    Op.options.AUXFORM     = {};
    Op.options.PSDCUTS     = 0;
    size_t const n4        = ncuts();
    check("options changed between two relaxations of an operation: " +
              std::to_string(n0) + " cuts with MONOM, " + std::to_string(n1) +
              " with QUAD, " + std::to_string(n2) + " with PSDCUTS, " +
              std::to_string(n3) + " in increasing order, " +
              std::to_string(n4) + " with no form (MONOM)",
          n1 != n0 && n2 > n1 && n4 == n0 && n3 > 0);
  }
}

// 4. Backward propagation of interval bounds
static void
check_reval()
{
  std::cout << "\n--- Backward propagation" << std::endl;
  for (int basis : {0, 1})
  {
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    SP const PX = var<SP, unsigned>(0, basis), PY = var<SP, unsigned>(1, basis);
    FFSP Op;
    // x + 2y + x^2 in [0,0.5] for x in [0,1], y in [0,1]: x <= 0.5, y <= 0.25
    mc::FFVar const F = Op(PX + 2. * PY + sqr(PX), X);
    std::vector<I> IX{I(0., 1.), I(0., 1.)}, IF{I(0., 0.5)};
    int const flag = DAG.reval({F}, IF, X, IX, I(-1e10, 1e10), 10);
    check(std::string(name(basis)) +
              ": x + 2y + x^2 in [0,0.5] contracts x to " + str(IX[0]) +
              " and y to " + str(IX[1]),
          flag >= 0 && IX[0].l() <= 1e-12 && IX[0].u() >= 0.366 &&
              IX[0].u() <= 0.5 + 1e-9 && IX[1].l() <= 1e-12 &&
              IX[1].u() >= 0.25 - 1e-9 && IX[1].u() <= 0.25 + 1e-9);
    std::vector<I> JX{I(0.5, 1.), I(0.5, 1.)}, JF{I(0., 0.5)};
    check(std::string(name(basis)) +
              ": no point of [0.5,1]^2 gives a value in [0,0.5]",
          DAG.reval({F}, JF, X, JX, I(-1e10, 1e10), 10) < 0);
    Op.options.REVAL = false;
    std::vector<I> KX{I(0., 1.), I(0., 1.)}, KF{I(0., 0.5)};
    int const flag2 = DAG.reval({F}, KF, X, KX, I(-1e10, 1e10), 10);
    check(std::string(name(basis)) +
              ": without the option REVAL the operands are left as they are",
          flag2 >= 0 && KX[0].u() == 1. && KX[1].u() == 1.);
  }
}

// 5. Lifting arithmetic: the polynomial is expanded, or lifted as a whole
static void
check_lift()
{
  std::cout << "\n--- Lifting arithmetic" << std::endl;
  for (bool keepfact : {false, true})
  {
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    FFSP Op;
    mc::FFVar const F = Op(sqr(SP(0u)) * SP(1u) - 3. * SP(1u), X);
    mc::SLiftEnv env(&DAG);
    env.options.KEEPFACT = keepfact;
    std::vector<mc::SLiftVar> SX{mc::SLiftVar(&env, X[0]),
                                 mc::SLiftVar(&env, X[1])},
        SF(1);
    DAG.eval({F}, SF, X, SX);
    check(keepfact ? "factors kept: the operation is lifted as a whole, an "
                     "auxiliary variable"
                   : "factors expanded: the polynomial x^2 y - 3y in the "
                     "lifting arithmetic",
          keepfact ? SF[0].numer().maxord() == 1 && SF[0].numer().nmon() == 1
                   : SF[0].numer().maxord() == 3 && SF[0].numer().nmon() == 2);
  }
}

// 6. Polynomial part of the sparse polynomial models
template <typename U>
static U
fun(U const& x, U const& y)
{
  return exp(x) * y - y * y * x + cos(x - y);
}

static void
check_models()
{
  std::cout << "\n--- Polynomial part of the sparse polynomial models"
            << std::endl;
  std::vector<I> const box{I(-1., 1.5), I(-0.7, 1.7)};
  auto const pts = points(box, 100);
  for (unsigned basis : {(unsigned)mc::SCModel<I>::Options::CHEB,
                         (unsigned)mc::SCModel<I>::Options::MONOM})
  {
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    std::map<unsigned, mc::FFVar> const mVar{{3, X[0]}, {7, X[1]}};
    FFSP Op;
    {
      mc::SCModel<I> mod(4);
      mod.options.BASIS = basis;
      mc::SCVar<I> CX(&mod, 3, box[0]), CY(&mod, 7, box[1]);
      mc::SCVar<I> const CF = fun(CX, CY);
      mc::FFVar const F     = Op(FFSP::polynomial(CF), FFSP::scaled(mod, mVar));
      double err = 0., out = 0.;
      std::vector<double> f(1);
      for (auto const& x : pts)
      {
        DAG.eval({F}, f, X, x);
        err = std::max(err, std::fabs(f[0] - CF.P(std::map<unsigned, double>{
                                                 {3, x[0]}, {7, x[1]}})));
        double const v = fun(x[0], x[1]);
        out = std::max({out, f[0] + CF.R().l() - v, v - f[0] - CF.R().u()});
      }
      check(std::string(name(basis)) +
                ", SCModel: the operation on the scaled variables is the "
                "polynomial part; with the "
                "remainder it encloses the function",
            err < 1e-11 && out < 1e-9 &&
                FFSP::polynomial(CF).basis() == (int)basis);
    }
    {
      mc::SICModel<I> mod(4);
      mod.options.BASIS = basis;
      mc::SICVar<I> CX(&mod, 3, box[0]), CY(&mod, 7, box[1]);
      mc::SICVar<I> const CF = fun(CX, CY);
      I rem;
      mc::FFVar const F =
          Op(FFSP::polynomial(CF, rem), FFSP::scaled(mod, mVar));
      double out = 0.;
      std::vector<double> f(1);
      for (auto const& x : pts)
      {
        DAG.eval({F}, f, X, x);
        I const IP = CF.IP(std::map<unsigned, double>{{3, x[0]}, {7, x[1]}});
        out = std::max({out, f[0] + rem.l() - IP.l(), IP.u() - f[0] - rem.u()});
      }
      check(std::string(name(basis)) +
                ", SICModel: the midpoint polynomial with the bound " +
                str(rem) + " of the rest encloses the interval polynomial",
            out < 1e-9);
    }
  }

  // The dense models: Chebyshev (dense and sparse storage) and Taylor
  std::cout << "\n--- Polynomial part of the dense polynomial models"
            << std::endl;
  for (bool sparse : {false, true})
  {
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    mc::CModel<I> mod(2, 4, sparse);
    mc::CVar<I> CX(&mod, 0, box[0]), CY(&mod, 1, box[1]);
    mc::CVar<I> const CF = fun(CX, CY);
    SP const P           = FFSP::polynomial(CF);
    mc::FFVar const F    = FFSP()(P, FFSP::scaled(mod, X));
    double err = 0., out = 0.;
    std::vector<double> f(1);
    for (auto const& x : pts)
    {
      DAG.eval({F}, f, X, x);
      err            = std::max(err, std::fabs(f[0] - CF.P(x.data())));
      double const v = fun(x[0], x[1]);
      out = std::max({out, f[0] + CF.R().l() - v, v - f[0] - CF.R().u()});
    }
    check(std::string("CModel, ") + (sparse ? "sparse" : "dense") +
              " storage: the operation on the scaled variables is the "
              "polynomial part, in the Chebyshev basis; with the remainder it "
              "encloses the function",
          err < 1e-11 && out < 1e-9 && P.basis() == SP::Options::CHEB &&
              P.nmon() > 5 && P.maxord() <= 4);
  }
  {
    mc::FFGraph DAG;
    std::vector<mc::FFVar> X = DAG.add_vars(2);
    mc::TModel<I> mod(2, 4);
    mc::TVar<I> TX(&mod, 0, box[0]), TY(&mod, 1, box[1]);
    mc::TVar<I> const TF = fun(TX, TY);
    SP const P           = FFSP::polynomial(TF);
    mc::FFVar const F    = FFSP()(P, FFSP::scaled(mod, X));
    double err = 0., out = 0.;
    std::vector<double> f(1);
    for (auto const& x : pts)
    {
      DAG.eval({F}, f, X, x);
      err            = std::max(err, std::fabs(f[0] - TF.P(x.data())));
      double const v = fun(x[0], x[1]);
      out = std::max({out, f[0] + TF.R().l() - v, v - f[0] - TF.R().u()});
    }
    check(
        "TModel: the operation on the scaled variables is the polynomial "
        "part, in the monomial basis; with the remainder it encloses the "
        "function",
        err < 1e-11 && out < 1e-9 && P.basis() == SP::Options::MONOM &&
            P.nmon() > 5 && P.maxord() <= 4);
    // a linear model: the terms that are zero are not terms of the polynomial
    mc::TVar<I> const TL = 2. * TX - 1.;
    SP const L           = FFSP::polynomial(TL);
    check("a linear model: two terms, the others are not carried",
          L.nmon() == 2 && L.maxord() == 1 && L.nvar() == 1);
    check("a variable without a model: a constant",
          FFSP::polynomial(mc::CVar<I>(3.)) == SP(3.) &&
              FFSP::polynomial(mc::TVar<I>(0.)).nmon() == 0);
    bool thrown = false;
    try
    {
      FFSP::scaled(mod, std::vector<mc::FFVar>(1, X[0]));
    }
    catch (std::runtime_error const&)
    {
      thrown = true;
    }
    check("as many DAG variables as the model has variables", thrown);
  }
}

// 7. Errors
static void
check_errors()
{
  std::cout << "\n--- Errors" << std::endl;
  mc::FFGraph DAG;
  std::vector<mc::FFVar> X = DAG.add_vars(2);
  FFSP Op;
  auto thrown = [](auto const& call)
  {
    try
    {
      call();
    }
    catch (std::runtime_error const&)
    {
      return true;
    }
    return false;
  };
  check("a polynomial without a variable", thrown([&]() { Op(FFP(2.)); }));
  check("a variable beyond the operands",
        thrown([&]() { Op(SP(0u) + SP(2u), X); }));
  check("no DAG variable for a key",
        thrown(
            [&]() {
              Op(SP(0u) + SP(1u), std::map<unsigned, mc::FFVar>{{0, X[0]}});
            }));

  // Operands of two DAGs: the variables of the other DAG were made operands
  // of the operation as they were
  mc::FFGraph DAG2;
  std::vector<mc::FFVar> Y = DAG2.add_vars(2);
  auto refused             = [](auto const& call)
  {
    try
    {
      call();
    }
    catch (mc::FFBase::Exceptions& e)
    {
      return e.ierr() == mc::FFBase::Exceptions::DAG;
    }
    return false;
  };
  size_t const nops = DAG.Ops().size(), nops2 = DAG2.Ops().size();
  check(
      "operands of two DAGs, in either order: the exception DAG of the "
      "graph",
      refused(
          [&]()
          {
            FFSP()
            (SP(0u) * SP(1u), {X[0], Y[1]});
          }) &&
          refused(
              [&]()
              {
                FFSP()
                (SP(0u) * SP(1u), {Y[0], X[1]});
              }));
  check("... in a dictionary, and with a constant among them",
        refused(
            [&]()
            {
              FFSP()
              (SP(0u) * SP(1u) + SP(2u),
               std::map<unsigned, mc::FFVar>{
                   {0, X[0]}, {1, mc::FFVar(2.)}, {2, Y[1]}});
            }));
  check("... in another operation: the determinant",
        refused([&]() { mc::FFDet<I>()({X[0], Y[1], mc::FFVar(1.), X[1]}); }));
  check("nothing was inserted in either DAG",
        DAG.Ops().size() == nops && DAG2.Ops().size() == nops2);
  check("operands of one DAG with constants are accepted",
        !refused(
            [&]()
            {
              FFSP()
              (SP(0u) * SP(1u), {X[0], mc::FFVar(2.)});
            }));
}

int
main()
{
  check_forms();
  check_bounds();
  check_relaxations();
  check_products();
  check_quadratic();
  check_reval();
  check_lift();
  check_models();
  check_errors();

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
