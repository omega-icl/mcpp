// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

// =============================================================================
// SPOLYREL-CHECK.cpp
// Checks of the polyhedral relaxations of the sparse polynomials
// (mc::SPolyBnd): the coefficients in the Bernstein basis on boxes where some
// of them are zero or where a variable is at a point; the corner cuts as
// data, which must hold on the graph of the polynomial and be the tangent
// planes at the vertices of the box; the monomials in an arithmetic, shared
// between polynomials, with their products as chains of bilinear terms or as
// multilinear terms; the envelopes of a multilinear term in a polyhedral
// image (mc::PolImg::append_cuts_PROD and the product operation of a DAG);
// the cuts appended to a polyhedral image -- Bernstein, linear in the
// monomials, and for quadratic forms in the monomials, with products as
// quadratic terms or auxiliary variables and with the decomposition of a
// form by its eigenvalues -- with a remainder; and the relaxation SCM of the
// external operations, which is made of the Bernstein cuts: for an
// expression tree through its sparse Chebyshev model (mc::FFEXTERN), and for
// sparse polynomials from their own coefficients (mc::FFSPoly).
//
// The cuts are checked at points of the graph, where the auxiliary variables
// of an image take known values: the scaled variables and the linear terms
// from the equalities that define them, the monomials and their products
// from the polynomial.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SPOLYREL-CHECK SPOLYREL-CHECK.cpp
//       (with the libraries of ffunc.hpp: armadillo, lapack, blas)
// =============================================================================

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "ffdagext.hpp"
#include "ffspoly.hpp"
#include "interval.hpp"
#include "polimage.hpp"
#include "spolybnd.hpp"

typedef mc::Interval I;
typedef mc::SPoly<> SP;
typedef mc::SMon<> SM;
typedef mc::SPolyBnd<I> SPB;
typedef mc::FFVar FV;
typedef mc::PolImg<I> IMG;
typedef mc::PolVar<I> POLV;
typedef mc::PolCut<I> CUT;
typedef mc::FFSPoly<I> FFSP;
typedef std::map<SM, double, mc::lt_SMon<>> t_coef;
typedef std::pair<int, unsigned> t_key;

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
  o << std::setprecision(6) << "[" << B.l() << ", " << B.u() << "]";
  return o.str();
}

static bool
encloses(I const& B, I const& R)
{
  double const tol = 1e-9 * (1. + std::max(std::fabs(R.l()), std::fabs(R.u())));
  return B.l() <= R.l() + tol && B.u() >= R.u() - tol;
}

// Variables of the sparse polynomials in a basis
static std::vector<SP>
vars(unsigned const n, int const basis)
{
  std::vector<SP> V;
  for (unsigned i = 0; i < n; i++)
    V.push_back(SP(std::make_pair(SM(i), 1.), basis));
  return V;
}

// Points of a box: its vertices, then random points
static std::vector<std::vector<double>>
points(std::vector<I> const& box, unsigned const nrand = 60)
{
  unsigned const n = box.size();
  std::vector<std::vector<double>> P;
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> unif(0., 1.);
  for (unsigned s = 0; s < (1u << n) + nrand; s++)
  {
    std::vector<double> x(n);
    for (unsigned i = 0; i < n; i++)
      x[i] = box[i].l() + (s < (1u << n) ? ((s >> i) & 1) : unif(gen)) *
                              mc::Op<I>::diam(box[i]);
    P.push_back(x);
  }
  return P;
}

static double
value(SP const& pol, std::vector<double> const& x)
{
  std::map<unsigned, double> xm;
  for (unsigned i = 0; i < x.size(); i++) xm[i] = x[i];
  return pol.eval(xm);
}

static SPB::t_range
range(std::vector<I> const& box)
{
  SPB::t_range R;
  for (unsigned i = 0; i < box.size(); i++)
    R[i] = std::make_pair(box[i].l(), box[i].u());
  return R;
}

// Interval that the corner cuts leave to the value of the polynomial at x:
// cut k reads sum_i slopes[k][i] u_i + slopes[k][n] z <= shifts[k]
static I
zrange(std::vector<std::vector<double>> const& A, std::vector<double> const& b,
       std::map<unsigned, unsigned> const& deg, std::vector<I> const& box,
       std::vector<double> const& x)
{
  double lo = -1e300, up = 1e300;
  unsigned const n = deg.size();
  for (unsigned k = 0; k < A.size(); k++)
  {
    double s   = b[k];
    unsigned i = 0;
    for (auto const& [var, d] : deg)
    {
      s -= A[k][i] * (x[var] - box[var].l()) / mc::Op<I>::diam(box[var]);
      ++i;
    }
    if (A[k][n] > 0.)
      up = std::min(up, s / A[k][n]);
    else
      lo = std::max(lo, s / A[k][n]);
  }
  return I(lo, up);
}

////////////////////////////////////////////////////////////////////////////////
// Coefficients in the Bernstein basis
static void
check_bernstein()
{
  std::cout << "\nCoefficients in the Bernstein basis\n";
  auto const V = vars(3, 0);
  {
    // xy on [0,1]^2: three of the four coefficients are zero
    SP const P = V[0] * V[1];
    std::vector<I> const box{I(0., 1.), I(0., 1.)};
    auto const [cb, deg] = SPB::to_bernstein(P.mapmon(), 0, 0, range(box));
    I const H            = SPB::hull<double, I>(cb);
    check(
        "x*y on [0,1]^2: the four coefficients, three of them zero, and "
        "their hull [0,1]: " +
            std::to_string(cb.size()) + ", " + str(H),
        cb.size() == 4 && H.l() == 0. && H.u() == 1.);
    auto const bb = SPB::basis(P.mapmon(), 0,
                               std::map<unsigned, I>{{0, box[0]}, {1, box[1]}});
    I const B     = SPB::bernstein(P.mapmon(), 0, bb);
    check("its Bernstein bound encloses its range: " + str(B),
          encloses(B, I(0., 1.)));
  }
  {
    // boxes with an end at zero, both bases: the bound encloses the values
    bool ok = true;
    for (int basis : {0, 1})
    {
      auto const W = vars(3, basis);
      std::vector<SP> const pols{
          W[0] * W[1] * W[2], W[0] * sqr(W[1]) - W[2],
          sqr(W[0]) * W[2] - 2. * W[0] * W[1] + W[1] * W[2] * W[2]};
      for (auto const& box :
           {std::vector<I>{I(0., 1.), I(0., 1.), I(0., 1.)},
            std::vector<I>{I(-1., 0.), I(0., 0.5), I(-0.3, 0.)},
            std::vector<I>{I(0., 0.7), I(-1., 1.), I(-0.5, 0.)}})
        for (auto const& P : pols)
          for (unsigned ord : {0u, 2u, 4u})
          {
            auto const [cb, deg] =
                SPB::to_bernstein(P.mapmon(), basis, ord, range(box));
            I const H    = SPB::hull<double, I>(cb);
            size_t ngrid = 1;
            for (auto const& [v, d] : deg) ngrid *= d + 1;
            ok = ok && cb.size() == ngrid;
            for (auto const& x : points(box))
              ok = ok && encloses(H, I(value(P, x)));
          }
    }
    check(
        "boxes with an end at zero, both bases, degrees 0, 2 and 4: all the "
        "coefficients are returned and their hull encloses the values",
        ok);
  }
  {
    // a variable at a point
    SP const P =
        sqr(V[0]) * V[1] - 2. * V[0] * V[2] + V[2] * V[2] * V[2] + V[1];
    std::vector<I> const box{I(0.3, 0.3), I(-0.6, 1.), I(-0.9, 0.7)};
    auto const [cb, deg] = SPB::to_bernstein(P.mapmon(), 0, 0, range(box));
    I const H            = SPB::hull<double, I>(cb);
    bool ok              = !deg.count(0) && deg.size() == 2;
    for (auto const& x : points(box)) ok = ok && encloses(H, I(value(P, x)));
    check(
        "a variable at a point is not a variable of the result, whose hull "
        "encloses the values there",
        ok);
    auto const W = vars(3, 1);
    SP const Q   = W[0] * W[0] * W[0] * W[1] - sqr(W[1]) * W[0] + W[2];
    std::vector<I> const boxc{I(-0.4, -0.4), I(-1., 1.), I(0.2, 0.2)};
    auto const [cc, dc] = SPB::to_bernstein(Q.mapmon(), 1, 3, range(boxc));
    I const Hc          = SPB::hull<double, I>(cc);
    ok                  = dc.size() == 1 && dc.count(1);
    for (auto const& x : points(boxc)) ok = ok && encloses(Hc, I(value(Q, x)));
    check("the same in the Chebyshev basis with two variables at a point", ok);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Corner cuts as data
static void
check_cuts()
{
  std::cout << "\nCorner cuts from the Bernstein coefficients\n";
  {
    bool valid = true, sized = true;
    unsigned ncase = 0;
    for (int basis : {0, 1})
    {
      auto const W = vars(3, basis);
      std::vector<SP> const pols{
          sqr(W[0]) - 2. * W[0] * W[1] + W[1] + W[2] * W[2] * W[2],
          W[0] * W[1] * W[2] - sqr(W[1]),
          W[0] * W[0] * W[0] * W[0] * W[0] - 2. * W[0] * W[0] * W[0] * W[1] +
              1.5 * W[0] * sqr(sqr(W[1])) - sqr(W[1]) + 0.5 * W[0] + 1.};
      for (auto const& box :
           {std::vector<I>{I(-1., 1.), I(-1., 1.), I(-1., 1.)},
            std::vector<I>{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)},
            std::vector<I>{I(0., 1.), I(0., 0.5), I(-0.3, 0.)}})
        for (auto const& P : pols)
          for (unsigned ord : {0u, 3u, 6u})
          {
            ++ncase;
            auto const [cb, deg] =
                SPB::to_bernstein(P.mapmon(), basis, ord, range(box));
            std::vector<std::vector<double>> A;
            std::vector<double> b;
            SPB::bernstein_cuts(cb, deg, A, b);
            unsigned const n = deg.size();
            sized = sized && A.size() == (2u << n) && b.size() == A.size();
            for (auto const& cut : A) sized = sized && cut.size() == n + 1;
            for (auto const& x : points(box))
            {
              double const z = value(P, x);
              I const Z      = zrange(A, b, deg, box, x);
              valid          = valid && encloses(Z, I(z));
            }
          }
    }
    check("two cuts per vertex of the box, in the variables and the value: " +
              std::to_string(ncase) + " cases in both bases",
          sized);
    check(
        "the cuts hold on the graph of the polynomial, at the vertices and "
        "at random points",
        valid);
  }
  {
    // bilinear term: the tangent planes at the vertices are its envelopes
    auto const V = vars(2, 0);
    SP const P   = V[0] * V[1];
    std::vector<I> const box{I(-1., 1.), I(-1., 1.)};
    bool exact = true;
    I Zc;
    for (unsigned ord : {0u, 3u})
    {
      auto const [cb, deg] = SPB::to_bernstein(P.mapmon(), 0, ord, range(box));
      std::vector<std::vector<double>> A;
      std::vector<double> b;
      SPB::bernstein_cuts(cb, deg, A, b);
      for (unsigned c = 0; c < 4; c++)
      {
        std::vector<double> const x{c & 1 ? 1. : -1., c & 2 ? 1. : -1.};
        I const Z = zrange(A, b, deg, box, x);
        exact     = exact && std::fabs(Z.l() - x[0] * x[1]) < 1e-12 &&
                std::fabs(Z.u() - x[0] * x[1]) < 1e-12;
      }
      Zc = zrange(A, b, deg, box, {0.5, 0.5});
      exact =
          exact && std::fabs(Zc.l()) < 1e-12 && std::fabs(Zc.u() - 1.) < 1e-12;
    }
    check(
        "x*y on [-1,1]^2 at degrees 1 and 3: exact at the vertices, and the "
        "bilinear envelopes elsewhere: " +
            str(Zc) + " at (0.5,0.5)",
        exact);
  }
  {
    // multilinear: the planes are tangent at every vertex
    auto const V = vars(3, 0);
    SP const P   = V[0] * V[1] * V[2] - 2. * V[0] * V[2] + V[1];
    std::vector<I> const box{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)};
    auto const [cb, deg] = SPB::to_bernstein(P.mapmon(), 0, 0, range(box));
    std::vector<std::vector<double>> A;
    std::vector<double> b;
    SPB::bernstein_cuts(cb, deg, A, b);
    // plane of vertex c at vertex c: the value there, shifted by a deviation
    // of one sign
    bool ok = true;
    for (unsigned c = 0; c < 8; c++)
    {
      std::vector<double> x(3);
      double hc = 0.;
      for (unsigned i = 0; i < 3; i++)
      {
        x[i] = (c >> i) & 1 ? box[i].u() : box[i].l();
        hc += -A[2 * c][i] * ((c >> i) & 1 ? 1. : 0.);
      }
      double const z = value(P, x);
      // over: z <= H(u) + maxdev, with H(c) = z: b - hc - z = maxdev >= 0
      double const maxdev = b[2 * c] - (z - hc);
      double const mindev = -b[2 * c + 1] - (z - hc);
      ok                  = ok && maxdev > -1e-12 && mindev < 1e-12;
      // the slopes: those of the polynomial along the edges from the vertex
      for (unsigned i = 0; i < 3; i++)
      {
        std::vector<double> y = x;
        y[i]                  = (c >> i) & 1 ? box[i].l() : box[i].u();
        double const slope    = (value(P, y) - z) * ((c >> i) & 1 ? -1. : 1.);
        ok                    = ok && std::fabs(-A[2 * c][i] - slope) < 1e-12 &&
             std::fabs(A[2 * c + 1][i] - slope) < 1e-12;
      }
    }
    check(
        "multilinear polynomial: the plane of each vertex goes through the "
        "value there with the slopes of the polynomial along the edges",
        ok);
  }
  {
    // coefficients given without their zeros
    t_coef cb;
    cb[SM(2, std::map<unsigned, unsigned>{{0, 1}, {1, 1}})] =
        1.;  // x*y on [0,1]^2
    std::map<unsigned, unsigned> const deg{{0, 1}, {1, 1}};
    std::vector<std::vector<double>> A;
    std::vector<double> b;
    SPB::bernstein_cuts(cb, deg, A, b);
    std::vector<I> const box{I(0., 1.), I(0., 1.)};
    bool ok = true;
    for (auto const& x : points(box))
      ok = ok && encloses(zrange(A, b, deg, box, x), I(x[0] * x[1]));
    check(
        "a coefficient that is not given is zero: x*y on [0,1]^2 from its "
        "one coefficient that is not",
        ok);
  }
  {
    // interval coefficients: the cuts enclose every polynomial
    auto const V = vars(2, 0);
    SP const P =
        sqr(V[0]) * V[1] - V[0] * V[1] + 0.5 * V[1] * V[1] * V[1] + V[0];
    std::map<SM, I, mc::lt_SMon<>> icoef;
    for (auto const& [mon, coef] : P.mapmon())
      icoef[mon] = coef + I(-0.1, 0.25) * (1. + 0.5 * mon.tord);
    std::vector<I> const box{I(-0.7, 1.), I(-1., 0.4)};
    auto const [cb, deg] = SPB::to_bernstein(icoef, 0, 4, range(box));
    std::vector<std::vector<double>> A;
    std::vector<double> b;
    SPB::bernstein_cuts(cb, deg, A, b);
    bool ok = true;
    std::mt19937 gen(11);
    std::uniform_real_distribution<double> unif(0., 1.);
    for (unsigned s = 0; s < 40; s++)
    {
      t_coef real;
      for (auto const& [mon, coef] : icoef)
        real[mon] = coef.l() + (s < 2 ? s : unif(gen)) * mc::Op<I>::diam(coef);
      SP const Q(real, 0);
      for (auto const& x : points(box, 20))
        ok = ok && encloses(zrange(A, b, deg, box, x), I(value(Q, x)));
    }
    check(
        "interval coefficients: the cuts hold for the polynomials with "
        "coefficients in the intervals",
        ok);
  }
  {
    t_coef cst;
    cst[SM()] = 2.;
    std::vector<std::vector<double>> A(3, std::vector<double>(3));
    std::vector<double> b(3);
    SPB::bernstein_cuts(cst, std::map<unsigned, unsigned>(), A, b);
    check("no cut for a polynomial without a variable", A.empty() && b.empty());
    t_coef cb;
    cb[SM(3, std::map<unsigned, unsigned>{{0, 3}})] = 1.;
    int ierr                                        = 0;
    try
    {
      SPB::bernstein_cuts(cb, std::map<unsigned, unsigned>{{0, 2}}, A, b);
    }
    catch (SPB::Exceptions const& e)
    {
      ierr = e.ierr();
    }
    check("a Bernstein index above the degree is refused (SIZE)",
          ierr == SPB::Exceptions::SIZE);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Monomials in an arithmetic
static void
check_monomials()
{
  std::cout << "\nMonomials in an arithmetic\n";
  std::vector<double> const x{0.7, -1.3, 0.4};
  std::map<unsigned, double> const xm{{0, x[0]}, {1, x[1]}, {2, x[2]}};
  for (int basis : {0, 1})
  {
    auto const W = vars(3, basis);
    SP const P   = 3. + sqr(W[0]) - 2. * W[0] * W[1] + W[1] +
                 W[2] * W[2] * W[2] * W[0] + W[1] * W[1] * W[1] * W[1] * W[2];
    std::map<SM, double, mc::lt_SMon<>> mon, monx;
    SPB::monomials(P.mapmon(), basis, xm, mon);
    SPB::monomials(P.mapmon(), basis, xm, monx, true);
    bool ok = mon.size() == P.mapmon().size() - 1 && monx.size() == mon.size();
    double sum = P.mapmon().begin()->second, sumx = sum;
    for (auto const& [m, coef] : P.mapmon())
    {
      if (!m.tord) continue;
      ok = ok && mon.count(m) && monx.count(m);
      sum += coef * mon.at(m);
      sumx += coef * monx.at(m);
    }
    ok = ok && std::fabs(sum - value(P, x)) < 1e-12 &&
         std::fabs(sumx - sum) < 1e-12;
    check(std::string(basis ? "Chebyshev" : "monomial") +
              " basis: one entry per monomial but the constant; the "
              "polynomial is their combination, with the basis functions as "
              "operations or from their recurrence",
          ok);

    // shared: only the missing ones are added
    SP const Q          = sqr(W[0]) + W[0] * W[2] - W[1] * sqr(W[2]);
    mon.begin()->second = 123.;
    size_t const before = mon.size();
    size_t nnew         = 0;
    for (auto const& [m, coef] : Q.mapmon())
      if (m.tord && !mon.count(m)) ++nnew;
    SPB::monomials(Q.mapmon(), basis, xm, mon);
    check(
        "  a second polynomial adds the " + std::to_string(nnew) +
            " of its monomials that are new and leaves the others as they are",
        nnew && mon.size() == before + nnew && mon.begin()->second == 123.);
  }
  {
    // in a DAG
    mc::FFGraph DAG;
    std::vector<FV> X = DAG.add_vars(3);
    std::map<unsigned, FV> const Xm{{0, X[0]}, {1, X[1]}, {2, X[2]}};
    bool ok = true, structure = true;
    for (int basis : {0, 1})
      for (bool expand : {false, true})
      {
        auto const W = vars(3, basis);
        SP const P =
            sqr(W[0]) - 2. * W[0] * W[1] + W[2] * W[2] * W[2] * W[0] + W[1];
        std::map<SM, FV, mc::lt_SMon<>> mon;
        SPB::monomials(P.mapmon(), basis, Xm, mon, expand);
        FV F = 0.;
        for (auto const& [m, coef] : P.mapmon())
          F += (m.tord ? coef * mon.at(m) : FV(coef));
        std::vector<double> dF;
        DAG.eval({F}, dF, X, x);
        ok = ok && std::fabs(dF[0] - value(P, x)) < 1e-12;
        // Chebyshev operations in the expression
        unsigned ncheb = 0;
        for (auto const* op : DAG.subgraph(std::vector<FV>{F}).l_op)
          if (op->type == mc::FFOp::CHEB) ++ncheb;
        structure = structure && (basis && !expand ? ncheb > 0 : !ncheb);
      }
    check(
        "in a DAG: the expression of the polynomial from its monomials "
        "evaluates as the polynomial, both bases, with and without the "
        "recurrence",
        ok);
    check(
        "  with Chebyshev operations in the Chebyshev basis, and none with "
        "the recurrence",
        structure);
  }
  {
    auto const W = vars(3, 0);
    SP const P   = W[0] * W[2];
    std::map<SM, double, mc::lt_SMon<>> mon;
    int ierr = 0;
    try
    {
      SPB::monomials(P.mapmon(), 0, std::map<unsigned, double>{{0, 1.}}, mon);
    }
    catch (SPB::Exceptions const& e)
    {
      ierr = e.ierr();
    }
    check("a variable of the polynomial that is not given is refused (NOVAR)",
          ierr == SPB::Exceptions::NOVAR);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Cuts of an image at a point of the graph
static t_key
key(POLV const& v)
{
  return t_key((int)v.id().first, v.id().second);
}

struct Tally
{
  unsigned ncut = 0, nviol = 0, nopen = 0;
};

// Left-hand side of a cut without the terms in the variable skip, and the
// coefficient of that variable; false if another variable has no value
static bool
lhs(CUT const* cut, std::map<t_key, double> const& val, t_key const* skip,
    double& sum, double& coefskip, double& scale)
{
  sum = coefskip = 0.;
  for (unsigned j = 0; j < cut->nvar(); j++)
  {
    if (skip && key(cut->var()[j]) == *skip)
    {
      coefskip += cut->coef()[j];
      continue;
    }
    auto it = val.find(key(cut->var()[j]));
    if (it == val.end()) return false;
    sum += cut->coef()[j] * it->second;
    scale += std::fabs(cut->coef()[j] * it->second);
  }
  // quadratic terms: in variables with values
  for (unsigned j = 0; j < cut->nqvar(); j++)
  {
    auto it1 = val.find(key(cut->qvar1()[j]));
    auto it2 = val.find(key(cut->qvar2()[j]));
    if (it1 == val.end() || it2 == val.end()) return false;
    sum += cut->qcoef()[j] * it1->second * it2->second;
    scale += std::fabs(cut->qcoef()[j] * it1->second * it2->second);
  }
  return true;
}

// Values of the auxiliaries that an equality defines from known values
static void
propagate(IMG const& img, std::map<t_key, double>& val)
{
  for (bool more = true; more;)
  {
    more = false;
    for (auto const* cut : img.Cuts())
    {
      if (cut->type() != CUT::EQ) continue;
      // one linear variable without a value
      int unknown = -1;
      unsigned nu = 0;
      for (unsigned j = 0; j < cut->nvar(); j++)
        if (!val.count(key(cut->var()[j])))
        {
          unknown = j;
          ++nu;
        }
      if (nu != 1) continue;
      t_key const k = key(cut->var()[unknown]);
      double sum, coef, scale = 0.;
      if (!lhs(cut, val, &k, sum, coef, scale) || coef == 0.) continue;
      val[k] = (cut->rhs() - sum) / coef;
      more   = true;
    }
  }
}

// Cuts that do not hold at the values; nopen counts the cuts with a variable
// that has no value
static Tally
tally(IMG const& img, std::map<t_key, double> val)
{
  propagate(img, val);
  Tally t;
  for (auto const* cut : img.Cuts())
  {
    ++t.ncut;
    double sum, coef, scale = 1. + std::fabs(cut->rhs());
    if (!lhs(cut, val, nullptr, sum, coef, scale))
    {
      ++t.nopen;
      continue;
    }
    double const viol = (cut->type() == CUT::EQ   ? std::fabs(sum - cut->rhs())
                         : cut->type() == CUT::LE ? sum - cut->rhs()
                                                  : cut->rhs() - sum);
    if (viol > 1e-9 * scale) ++t.nviol;
  }
  return t;
}

// Interval that the cuts of an image leave to the variable z, the others known
static I
zrange(IMG const& img, std::map<t_key, double> val, POLV const& Z)
{
  // the auxiliaries that do not depend on z first
  t_key const kz = key(Z);
  val.erase(kz);
  for (bool more = true; more;)
  {
    more = false;
    for (auto const* cut : img.Cuts())
    {
      if (cut->type() != CUT::EQ) continue;
      int unknown = -1;
      unsigned nu = 0;
      bool hasz   = false;
      for (unsigned j = 0; j < cut->nvar(); j++)
      {
        if (key(cut->var()[j]) == kz)
          hasz = true;
        else if (!val.count(key(cut->var()[j])))
        {
          unknown = j;
          ++nu;
        }
      }
      if (hasz || nu != 1) continue;
      t_key const k = key(cut->var()[unknown]);
      double sum, coef, scale = 0.;
      if (!lhs(cut, val, &k, sum, coef, scale) || coef == 0.) continue;
      val[k] = (cut->rhs() - sum) / coef;
      more   = true;
    }
  }
  double lo = -1e300, up = 1e300;
  for (auto const* cut : img.Cuts())
  {
    double sum, az, scale = 0.;
    if (!lhs(cut, val, &kz, sum, az, scale) || az == 0.) continue;
    double const s   = cut->rhs() - sum;
    bool const upper = (cut->type() == CUT::LE) == (az > 0.);
    if (cut->type() == CUT::EQ || upper) up = std::min(up, s / az);
    if (cut->type() == CUT::EQ || !upper) lo = std::max(lo, s / az);
  }
  return I(lo, up);
}

////////////////////////////////////////////////////////////////////////////////
// Variables of monomials appended to an image without a DAG operation

// Cuts of an image in the operand X and one other variable, sorted: type,
// right-hand side, coefficients of the two, number of quadratic terms
static std::vector<std::vector<double>>
cuts_of(IMG const& img, POLV const& X)
{
  std::vector<std::vector<double>> C;
  for (auto const* cut : img.Cuts())
  {
    double ax = 0., ar = 0.;
    for (unsigned j = 0; j < cut->nvar(); j++)
      (key(cut->var()[j]) == key(X) ? ax : ar) += cut->coef()[j];
    C.push_back(
        {(double)cut->type(), cut->rhs(), ax, ar, (double)cut->nqvar()});
  }
  std::sort(C.begin(), C.end());
  return C;
}

static void
check_variables()
{
  std::cout << "\nVariables of monomials without a DAG operation\n";

  // Powers and Chebyshev polynomials: the cuts of the DAG operations, and
  // linear cuts whatever the nonlinear operations that the image allows
  {
    bool same = true, linear = true;
    unsigned ncase = 0, ncut = 0;
    for (auto const& rng : {I(-1., 1.), I(-0.5, 2.), I(0.5, 2.), I(-2., -0.5)})
      for (int cheb : {0, 1})
        for (unsigned k = 2; k <= 6; k++)
        {
          if (cheb && (rng.l() != -1. || rng.u() != 1.)) continue;
          mc::FFGraph DAG;
          std::vector<FV> X = DAG.add_vars(1),
                          F{cheb ? mc::cheb(X[0], k) : mc::pow(X[0], (int)k)};
          IMG A;
          std::vector<POLV> AX{POLV(&A, X[0], rng)}, AF;
          DAG.eval(F, AF, X, AX);
          A.generate_cuts(AF);
          I const R =
              (cheb ? mc::Op<I>::cheb(rng, k) : mc::Op<I>::pow(rng, (int)k));
          std::vector<std::vector<double>> cutsB[2];
          for (int nlin : {0, 1})
          {
            IMG B;
            if (nlin) B.options.ALLOW_NLIN = {mc::FFOp::IPOW, mc::FFOp::CHEB};
            POLV BX(&B, X[0], rng), BR(&B, R, true);
            if (cheb)
              B.append_cuts_CHEB(BR, BX, k);
            else
              B.append_cuts_IPOW(BR, BX, (int)k);
            cutsB[nlin] = cuts_of(B, BX);
          }
          same   = same && !cutsB[0].empty() && cutsB[0] == cuts_of(A, AX[0]);
          linear = linear && cutsB[1] == cutsB[0];
          ++ncase;
          ncut += cutsB[0].size();
        }
    check(
        "powers and Chebyshev polynomials of orders 2 to 6 appended "
        "without an operation, " +
            std::to_string(ncase) + " cases: the " + std::to_string(ncut) +
            " cuts of the DAG operations",
        same);
    check(
        "  the same linear cuts in an image that allows the power and "
        "Chebyshev operations as nonlinear",
        linear);
  }

  // The cuts of a Chebyshev polynomial are those over [-1,1]: an operand
  // with another range is refused, as an operation of a DAG and without one
  {
    unsigned ncase = 0, nthrown = 0;
    for (unsigned k : {3u, 4u})
      for (auto const& rng :
           {I(-1., 0.8), I(-0.5, 1.), I(0., 1.), I(-0.3, 0.6)})
        for (bool dagop : {true, false})
        {
          ++ncase;
          mc::FFGraph DAG;
          std::vector<FV> X = DAG.add_vars(1), F{mc::cheb(X[0], k)};
          IMG img;
          std::vector<POLV> PX{POLV(&img, X[0], rng)}, PF;
          try
          {
            if (dagop)
            {
              DAG.eval(F, PF, X, PX);
              img.generate_cuts(PF);
            }
            else
            {
              POLV R(&img, I(-1., 1.), true);
              img.append_cuts_CHEB(R, PX[0], k);
            }
          }
          catch (IMG::Exceptions& e)
          {
            if (e.ierr() == IMG::Exceptions::CHEB) ++nthrown;
          }
        }
    check(
        "Chebyshev polynomials of an operand that does not range over "
        "[-1,1], with one end at -1 or 1 or none: refused in " +
            std::to_string(nthrown) + " cases of " + std::to_string(ncase),
        nthrown == ncase);
  }

  // Monomials of polynomials: variables for all of them, cuts that hold on
  // the graph, basis functions and partial products shared
  std::vector<I> const U3(3, I(-1., 1.)),
      B3{I(-1., 0.8), I(-0.6, 1.), I(0.2, 1.)},
      W3{I(-2., 1.), I(-0.5, 1.5), I(0.5, 2.)},
      M3{I(-1., 1.), I(-0.6, 1.), I(0.5, 2.)};
  for (int basis : {0, 1})
  {
    auto const W = vars(3, basis);
    SP const P   = 3. + sqr(W[0]) - 2. * W[0] * W[1] + W[1] +
                 W[2] * W[2] * W[2] * W[0] + sqr(W[1]) * sqr(W[1]) * W[2] +
                 W[0] * W[1] * W[2] * W[2];
    SP const Q = sqr(W[0]) + W[0] * W[1] * W[2] - W[1] * sqr(W[2]);
    for (auto const& [box, tag] :
         std::vector<std::pair<std::vector<I>, char const*>>{
             {U3, "[-1,1]^3"},
             {B3, "a box within [-1,1]^3"},
             {W3, "a box beyond [-1,1]^3"},
             {M3, "a box with one side [-1,1]"}})
    {
      auto const pts = points(box, 20);
      // values of the variables of a map of monomials at a point; whether
      // they are within the ranges
      auto const values = [&](std::map<unsigned, POLV> const& PX,
                              std::map<SM, POLV, mc::lt_SMon<>> const& mon,
                              std::vector<double> const& x, bool& inrange)
      {
        std::map<unsigned, double> xm;
        std::map<t_key, double> val;
        for (unsigned i = 0; i < 3; i++)
        {
          xm[i]              = x[i];
          val[key(PX.at(i))] = x[i];
        }
        for (auto const& [m, V] : mon)
        {
          double const v = SPB::monomial(m, basis, xm);
          val[key(V)]    = v;
          double const t = 1e-9 * (1. + std::fabs(v));
          if (V.range().l() > v + t || V.range().u() < v - t) inrange = false;
        }
        return val;
      };
      for (int product : {(int)SPB::BILINEAR, (int)SPB::MULTILINEAR})
      {
        mc::FFGraph DAG;
        auto const X = DAG.add_vars(3);
        size_t naux[3], ncut = 0;
        bool all = true, inrange = true;
        unsigned nviol = 0, nopen = 0;
        // 0: P then Q in one map; 1: P alone; 2: Q alone
        for (int run : {0, 1, 2})
        {
          IMG img;
          std::map<unsigned, POLV> PX;
          for (unsigned i = 0; i < 3; i++)
            PX.emplace(i, POLV(&img, X[i], box[i]));
          std::map<SM, POLV, mc::lt_SMon<>> mon;
          if (run != 2)
            SPB::add_monomial_variables(&img, P.mapmon(), basis, PX, mon,
                                        product);
          if (run != 1)
            SPB::add_monomial_variables(&img, Q.mapmon(), basis, PX, mon,
                                        product);
          naux[run] = img.Aux().size();
          if (run) continue;
          ncut = img.Cuts().size();
          for (auto const* pol : {&P, &Q})
            for (auto const& [m, coef] : pol->mapmon())
              all = all && (!m.tord || mon.count(m));
          for (auto const& x : pts)
          {
            Tally const t = tally(img, values(PX, mon, x, inrange));
            nviol += t.nviol;
            nopen += t.nopen;
          }
        }
        std::ostringstream what;
        what << (basis ? "Chebyshev" : "monomial") << " basis, " << tag << ", "
             << (product == SPB::BILINEAR ? "chains" : "multilinear terms")
             << ": " << naux[0] << " auxiliaries and " << ncut
             << " cuts for two polynomials (" << naux[1] << " and " << naux[2]
             << " apart), which hold at " << pts.size()
             << " points of the graph";
        check(what.str(), all && inrange && !nviol && !nopen && ncut > 0 &&
                              naux[0] < naux[1] + naux[2]);
      }

      // Without cuts: the monomials of order one are the variables, the
      // others auxiliary variables with their ranges
      {
        mc::FFGraph DAG;
        auto const X = DAG.add_vars(3);
        IMG img;
        std::map<unsigned, POLV> PX;
        for (unsigned i = 0; i < 3; i++)
          PX.emplace(i, POLV(&img, X[i], box[i]));
        std::map<SM, POLV, mc::lt_SMon<>> mon;
        SPB::add_monomial_variables(&img, P.mapmon(), basis, PX, mon,
                                    SPB::BILINEAR, false);
        bool ok = img.Cuts().empty() && mon.size() == P.mapmon().size() - 1,
             inrange = true;
        size_t nvar  = 0;
        std::map<unsigned, I> rng;
        for (unsigned i = 0; i < 3; i++) rng[i] = box[i];
        for (auto const& [m, V] : mon)
        {
          I const R = SPB::monomial_range(m, basis, rng);
          ok        = ok && V.range().l() == R.l() && V.range().u() == R.u();
          if (m.tord != 1) continue;
          ok = ok && key(V) == key(PX.at(m.expr.begin()->first));
          ++nvar;
        }
        for (auto const& x : pts) values(PX, mon, x, inrange);
        check(std::string("  without cuts: ") +
                  std::to_string(img.Aux().size()) +
                  " auxiliary variables with the ranges of the monomials, "
                  "which hold them, " +
                  std::to_string(nvar) + " monomials that are the variables",
              ok && inrange && img.Aux().size() == mon.size() - nvar);
      }
    }
  }

  // Linearization cuts of the convex side of a univariate term with
  // breakpoints: they are added to those of the sandwich rule
  // (SANDWICH_ADDBKPT, the default), or take their place within
  // SANDWICH_MAXCUT
  {
    I const rng(-1.5, 2.);
    // points of the tangents of x^2: cuts z - 2 x0 x >= -x0^2
    auto const tangents =
        [&](std::vector<double> const& bkpts, bool const add, size_t& ncut)
    {
      mc::FFGraph DAG;
      std::vector<FV> X = DAG.add_vars(1), F{mc::sqr(X[0])};
      IMG img;
      img.options.SANDWICH_ADDBKPT = add;
      std::vector<POLV> PX{POLV(&img, X[0], rng)}, PF;
      for (double const b : bkpts) PX[0].add_breakpt(b);
      DAG.eval(F, PF, X, PX);
      img.generate_cuts(PF);
      ncut = img.Cuts().size();
      std::set<double> pts;
      for (auto const* cut : img.Cuts())
      {
        if (cut->type() != CUT::GE || cut->nvar() != 2) continue;
        for (int k : {0, 1})
        {
          double const az = cut->coef()[k], ax = cut->coef()[1 - k];
          if (key(cut->var()[k]) != key(PF[0]) || az <= 0.) continue;
          double const x0 = -ax / (2. * az);
          if (std::fabs(cut->rhs() / az + x0 * x0) < 1e-9 * (1. + x0 * x0))
            pts.insert(x0);
        }
      }
      return pts;
    };
    auto const holds = [](std::set<double> const& A, std::set<double> const& B)
    {
      for (double const b : B)
      {
        bool found = false;
        for (double const a : A) found = found || std::fabs(a - b) < 1e-9;
        if (!found) return false;
      }
      return true;
    };
    size_t n0, n1, n2, m1, m2, md;
    std::set<double> const B1{-1.25}, B2{-1.25, -1.075};
    auto const T0 = tangents({}, false, n0), R1 = tangents({-1.25}, false, n1),
               R2 = tangents({-1.25, -1.075}, false, n2),
               A1 = tangents({-1.25}, true, m1),
               A2 = tangents({-1.25, -1.075}, true, m2),
               // a breakpoint where the sandwich rule has a cut already
        AD = tangents({0.25}, true, md);
    std::ostringstream what;
    what << "tangents of a square with one and two breakpoints: " << A1.size()
         << " and " << A2.size()
         << " (SANDWICH_ADDBKPT, the default), those without breakpoints ("
         << T0.size() << ") among them; " << R1.size() << " and " << R2.size()
         << " without the option, which they displace";
    check(what.str(), IMG().options.SANDWICH_ADDBKPT && T0.size() == 5 &&
                          R1.size() == 5 && R2.size() == 5 && holds(R1, B1) &&
                          holds(R2, B2) && !holds(R1, T0) && !holds(R2, T0) &&
                          A1.size() == 6 && A2.size() == 7 && holds(A1, T0) &&
                          holds(A1, B1) && holds(A2, A1) && holds(A2, B2) &&
                          m1 == n1 + 1 && m2 == n2 + 2);
    check("  a breakpoint at a point of the sandwich rule adds no cut",
          AD.size() == T0.size() && holds(AD, T0));
  }

  // Variables of the monomials made by the program: variables of a DAG,
  // which keep their breakpoints from an image to the next
  {
    auto const W = vars(3, 0);
    SP const P =
        sqr(W[0]) * W[1] + W[0] * W[1] * W[2] + sqr(W[1]) * sqr(W[2]) - W[2];
    std::vector<I> const& box = B3;
    auto const pts            = points(box, 20);
    mc::FFGraph DAG;
    auto const X = DAG.add_vars(3);
    typedef std::map<SM, POLV, mc::lt_SMon<>> t_monvar;
    IMG img;
    std::map<SM, FV, mc::lt_SMon<>> dagmon;
    unsigned ncall    = 0;
    auto const newvar = [&](SM const& m, I const& rng)
    {
      ++ncall;
      auto it = dagmon.find(m);
      if (it == dagmon.end()) it = dagmon.emplace(m, FV(&DAG)).first;
      return POLV(&img, it->second, rng);
    };
    // the image of the monomials, with auxiliary variables or with those of
    // the DAG; whether its cuts hold on the graph
    auto const build = [&](bool const dagvar, t_monvar& mon, bool& holds)
    {
      img.reset_cuts();
      mon.clear();
      std::map<unsigned, POLV> PX;
      for (unsigned i = 0; i < 3; i++) PX.emplace(i, POLV(&img, X[i], box[i]));
      if (dagvar)
        SPB::add_monomial_variables(&img, P.mapmon(), 0, PX, mon, SPB::BILINEAR,
                                    true, newvar);
      else
        SPB::add_monomial_variables(&img, P.mapmon(), 0, PX, mon);
      holds = true;
      for (auto const& x : pts)
      {
        std::map<unsigned, double> xm;
        std::map<t_key, double> val;
        for (unsigned i = 0; i < 3; i++)
        {
          xm[i]              = x[i];
          val[key(PX.at(i))] = x[i];
        }
        for (auto const& [m, V] : mon) val[key(V)] = SPB::monomial(m, 0, xm);
        Tally const t = tally(img, val);
        holds         = holds && !t.nviol && !t.nopen;
      }
    };
    // monomials of order two or more of a map, and those that are auxiliary
    auto const count = [](t_monvar const& mon)
    {
      size_t n = 0, naux = 0;
      for (auto const& [m, V] : mon)
      {
        if (m.tord < 2) continue;
        ++n;
        if (V.id().first == POLV::AUXCONT) ++naux;
      }
      return std::make_pair(n, naux);
    };

    t_monvar monA, monD;
    bool holdsA, holdsD;
    build(false, monA, holdsA);
    size_t const ncutA = img.Cuts().size(), nauxA = img.Aux().size();
    auto const [nA, nauxmonA] = count(monA);
    // a breakpoint on an auxiliary variable is not kept
    SM const sq1(1, 2);
    monA.at(sq1).add_breakpt(0.3);
    bool const nobkptA = monA.at(sq1).breakpts().empty();

    build(true, monD, holdsD);
    size_t const ncutD = img.Cuts().size(), nauxD = img.Aux().size();
    auto const [nD, nauxmonD] = count(monD);
    check("variables of the monomials made by the program, in the DAG: " +
              std::to_string(nD) +
              " monomials, basis functions and partial "
              "products, and no auxiliary variable (" +
              std::to_string(nauxA) + " without); the same " +
              std::to_string(ncutD) + " cuts, which hold on the graph",
          holdsA && holdsD && nA == nD && nauxmonA == nA && nauxA == nA &&
              !nauxmonD && !nauxD && ncall == nD && dagmon.size() == nD &&
              ncutD == ncutA && ncutD > 0);

    // a breakpoint on the square of a variable, a factor of a product of two
    // squares: kept from an image to the next, and used by the cuts
    monD.at(sq1).add_breakpt(0.3);
    t_monvar monB;
    bool holdsB;
    build(true, monB, holdsB);
    size_t const ncutB = img.Cuts().size(), nauxB = img.Aux().size();
    auto const itsq1 = img.Vars().find(dagmon.at(sq1).id());
    check(
        "  a breakpoint on such a variable is kept in the next image, "
        "which the same variables are in: " +
            std::to_string(ncutB) + " cuts and " + std::to_string(nauxB) +
            " variables of the partition; an auxiliary variable holds none",
        nobkptA && itsq1 != img.Vars().end() &&
            itsq1->second->breakpts().size() == 1 && ncutB > ncutD &&
            nauxB > 0 && dagmon.size() == nD && count(monB).second == 0);

    // a variable that is not in the image is refused
    IMG other;
    bool thrown = false;
    try
    {
      img.reset_cuts();
      std::map<unsigned, POLV> PX;
      for (unsigned i = 0; i < 3; i++) PX.emplace(i, POLV(&img, X[i], box[i]));
      t_monvar mon;
      SPB::add_monomial_variables(&img, P.mapmon(), 0, PX, mon, SPB::BILINEAR,
                                  true, [&](SM const&, I const& rng)
                                  { return POLV(&other, rng, true); });
    }
    catch (SPB::Exceptions const& e)
    {
      thrown = (e.ierr() == SPB::Exceptions::IMAGE);
    }
    check("  a variable made in another image is an error", thrown);
  }

  // A Chebyshev polynomial is relaxed as the operation for a variable that
  // ranges over [-1,1], and by its recurrence for another, variable by
  // variable
  {
    auto const W     = vars(3, 1);
    auto const sizes = [&](SP const& P, std::vector<I> const& box)
    {
      mc::FFGraph DAG;
      auto const X = DAG.add_vars(3);
      IMG img;
      std::map<unsigned, POLV> PX;
      for (unsigned i = 0; i < 3; i++) PX.emplace(i, POLV(&img, X[i], box[i]));
      std::map<SM, POLV, mc::lt_SMon<>> mon;
      SPB::add_monomial_variables(&img, P.mapmon(), 1, PX, mon);
      return std::make_pair(img.Aux().size(), img.Cuts().size());
    };
    SP const P0 = W[0] * W[0] * W[0] * W[0], P2 = W[2] * W[2] * W[2] * W[2];
    auto const u0 = sizes(P0, U3), m0 = sizes(P0, M3), w0 = sizes(P0, W3),
               m2 = sizes(P2, M3), w2 = sizes(P2, W3), u2 = sizes(P2, U3);
    std::ostringstream what;
    what << "Chebyshev polynomials of orders two and four, variable by "
            "variable: "
         << m0.first << " auxiliaries and " << m0.second
         << " cuts for a variable over [-1,1], as in [-1,1]^3 (" << w0.first
         << ", " << w0.second << " by the recurrence); " << m2.first << " and "
         << m2.second << " for another, by the recurrence";
    check(what.str(), m0 == u0 && m0 != w0 && m2 == w2 && m2 != u2 &&
                          m0.first == 2 && m2.first > 2);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Cuts appended to a polyhedral image
static void
check_image()
{
  std::cout << "\nCuts appended to a polyhedral image\n";
  auto const V = vars(3, 0);
  SP const P   = sqr(V[0]) - 2. * V[0] * V[1] + V[1] + V[2] * V[2] * V[2] + 0.5;
  SP const Q   = V[0] * sqr(V[2]) - V[2];
  std::vector<I> const box{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)};
  {
    mc::FFGraph DAG;
    std::vector<FV> X = DAG.add_vars(3);
    IMG img;
    std::vector<POLV> PX;
    for (unsigned i = 0; i < 3; i++) PX.push_back(POLV(&img, X[i], box[i]));
    auto getvar = [&PX](unsigned const i) -> POLV const& { return PX[i]; };
    std::map<unsigned, POLV> scaled;
    I const rem(-0.1, 0.2);

    auto const [cbP, degP] = SPB::to_bernstein(P.mapmon(), 0, 0, range(box));
    std::vector<std::vector<double>> A;
    std::vector<double> b;
    SPB::bernstein_cuts(cbP, degP, A, b);
    POLV ZP;
    ZP.set(&img, SPB::hull<double, I>(cbP) + rem, true);
    SPB::add_bernstein_cuts(&img, nullptr, ZP, rem, degP, getvar, scaled, A, b);
    unsigned const ncutP = img.Cuts().size();
    check(
        "Bernstein cuts of a polynomial in three variables: three scaled "
        "variables with their equalities and 16 cuts",
        scaled.size() == 3 && ncutP == 3 + 16);

    auto const [cbQ, degQ] = SPB::to_bernstein(Q.mapmon(), 0, 0, range(box));
    SPB::bernstein_cuts(cbQ, degQ, A, b);
    POLV ZQ;
    ZQ.set(&img, SPB::hull<double, I>(cbQ), true);
    SPB::add_bernstein_cuts(&img, nullptr, ZQ, I(0.), degQ, getvar, scaled, A,
                            b);
    check(
        "a second polynomial in two of them takes their scaled variables: "
        "8 cuts and no equality more",
        scaled.size() == 3 && img.Cuts().size() == ncutP + 8);

    bool ok = true, tight = true;
    for (auto const& x : points(box))
      for (double r : {-0.1, 0.05, 0.2})
      {
        std::map<t_key, double> val;
        for (unsigned i = 0; i < 3; i++) val[key(PX[i])] = x[i];
        val[key(ZP)]  = value(P, x) + r;
        val[key(ZQ)]  = value(Q, x);
        Tally const t = tally(img, val);
        ok            = ok && !t.nviol && !t.nopen;
      }
    // without the remainder the cuts are those of the polynomial
    {
      IMG img0;
      std::vector<POLV> PX0;
      for (unsigned i = 0; i < 3; i++) PX0.push_back(POLV(&img0, X[i], box[i]));
      std::map<unsigned, POLV> scaled0;
      SPB::bernstein_cuts(cbP, degP, A, b);
      POLV Z0;
      Z0.set(&img0, SPB::hull<double, I>(cbP), true);
      SPB::add_bernstein_cuts(
          &img0, nullptr, Z0, I(0.), degP,
          [&PX0](unsigned const i) -> POLV const& { return PX0[i]; }, scaled0,
          A, b);
      for (auto const& x : points(box, 10))
      {
        std::map<t_key, double> val, val0;
        for (unsigned i = 0; i < 3; i++)
        {
          val[key(PX[i])]   = x[i];
          val0[key(PX0[i])] = x[i];
        }
        val[key(ZQ)] = value(Q, x);
        I const Zr = zrange(img, val, ZP), Z = zrange(img0, val0, Z0);
        tight = tight && std::fabs(Zr.l() - (Z.l() - 0.1)) < 1e-12 &&
                std::fabs(Zr.u() - (Z.u() + 0.2)) < 1e-12;
      }
    }
    check(
        "the cuts hold on the graphs, for values within the remainder of the "
        "first polynomial",
        ok);
    check(
        "the remainder shifts the cuts by its bounds, the lower cuts down "
        "and the upper cuts up",
        tight);

    int ierr = 0;
    try
    {
      std::vector<std::vector<double>> Abad(4, std::vector<double>(2));
      std::vector<double> bbad(4);
      SPB::add_bernstein_cuts(&img, nullptr, ZP, rem, degP, getvar, scaled,
                              Abad, bbad);
    }
    catch (SPB::Exceptions const& e)
    {
      ierr = e.ierr();
    }
    check("cuts whose size does not match the variables are refused (SIZE)",
          ierr == SPB::Exceptions::SIZE);
  }
  {
    // cuts linear in the monomials
    mc::FFGraph DAG;
    std::vector<FV> X = DAG.add_vars(3);
    std::map<unsigned, FV> const Xm{{0, X[0]}, {1, X[1]}, {2, X[2]}};
    std::map<SM, FV, mc::lt_SMon<>> mon;
    SPB::monomials(P.mapmon(), 0, Xm, mon);
    SPB::monomials(Q.mapmon(), 0, Xm, mon);
    IMG img;
    std::vector<POLV> PX;
    for (unsigned i = 0; i < 3; i++) PX.push_back(POLV(&img, X[i], box[i]));
    std::vector<FV> vMon;
    std::vector<SM> kMon;
    for (auto const& [m, F] : mon)
    {
      kMon.push_back(m);
      vMon.push_back(F);
    }
    std::vector<POLV> pMon;
    DAG.eval(vMon, pMon, X, PX);
    std::map<SM, POLV, mc::lt_SMon<>> polmon;
    for (unsigned k = 0; k < kMon.size(); k++) polmon[kMon[k]] = pMon[k];

    size_t const n0 = img.Cuts().size();
    POLV ZP, ZQ;
    I const rem(-0.1, 0.2);
    ZP.set(&img, I(-10., 10.), true);
    ZQ.set(&img, I(-10., 10.), true);
    SPB::add_monomial_cuts(&img, nullptr, ZP, rem, P.mapmon(), polmon);
    size_t const n1 = img.Cuts().size();
    SPB::add_monomial_cuts(&img, nullptr, ZQ, I(0.), Q.mapmon(), polmon);
    size_t const n2 = img.Cuts().size();
    check(
        "cuts linear in the monomials: two inequalities with a remainder, "
        "one equality without",
        n1 == n0 + 2 && n2 == n1 + 1);

    bool ok = true, exact = true;
    for (auto const& x : points(box))
    {
      std::map<unsigned, double> const xm{{0, x[0]}, {1, x[1]}, {2, x[2]}};
      std::map<t_key, double> val;
      for (auto const& [m, pv] : polmon) val[key(pv)] = m.eval(xm, 0);
      for (unsigned i = 0; i < 3; i++) val[key(PX[i])] = x[i];
      val[key(ZQ)] = value(Q, x);
      I const ZPr  = zrange(img, val, ZP);
      exact = exact && std::fabs(ZPr.l() - (value(P, x) - 0.1)) < 1e-12 &&
              std::fabs(ZPr.u() - (value(P, x) + 0.2)) < 1e-12;
      val.erase(key(ZQ));
      val[key(ZP)] = value(P, x);
      I const ZQr  = zrange(img, val, ZQ);
      exact        = exact && std::fabs(ZQr.l() - value(Q, x)) < 1e-12 &&
              std::fabs(ZQr.u() - value(Q, x)) < 1e-12;
      val[key(ZQ)] = value(Q, x);
      ok           = ok && !tally(img, val).nviol;
    }
    check(
        "with the monomials at their values, they leave the value of the "
        "polynomial and its remainder, constant term included",
        ok && exact);

    int ierr = 0;
    try
    {
      SP const R = P + V[1] * V[1] * V[1] * V[1];
      SPB::add_monomial_cuts(&img, nullptr, ZP, rem, R.mapmon(), polmon);
    }
    catch (SPB::Exceptions const& e)
    {
      ierr = e.ierr();
    }
    check("a monomial without a variable in the image is refused (NOMON)",
          ierr == SPB::Exceptions::NOMON);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Envelopes of multilinear terms
static void
check_multilinear()
{
  std::cout << "\nEnvelopes of multilinear terms in a polyhedral image\n";
  {
    // product of m variables over boxes centred at zero
    bool count = true, valid = true, exact = true, same = true;
    for (unsigned m = 3; m <= 7; m++)
    {
      mc::FFGraph DAG;
      std::vector<FV> X = DAG.add_vars(m);
      std::vector<I> box;
      for (unsigned i = 0; i < m; i++)
        box.push_back(I(-1. - 0.25 * i, 1. + 0.25 * i));

      // through the public method, and as the product operation of the DAG
      IMG img, imgd;
      std::vector<POLV> PX, PXd, PFd;
      for (unsigned i = 0; i < m; i++)
      {
        PX.push_back(POLV(&img, X[i], box[i]));
        PXd.push_back(POLV(&imgd, X[i], box[i]));
      }
      I range(1.);
      for (unsigned i = 0; i < m; i++) range *= box[i];
      POLV Z;
      Z.set(&img, range, true);
      img.append_cuts_PROD(Z, PX);
      FV const F = prod(m, X.data());
      DAG.eval({F}, PFd, X, PXd);
      imgd.generate_cuts(PFd);

      count      = count && img.Cuts().size() == (1u << m);
      same       = same && imgd.Cuts().size() == img.Cuts().size();
      unsigned s = 0;
      for (auto const& x : points(box, 200))
      {
        double z = 1.;
        std::map<t_key, double> val, vald;
        for (unsigned i = 0; i < m; i++)
        {
          val[key(PX[i])]   = x[i];
          vald[key(PXd[i])] = x[i];
          z *= x[i];
        }
        I const R = zrange(img, val, Z), Rd = zrange(imgd, vald, PFd[0]);
        valid = valid && encloses(R, I(z)) && encloses(Rd, I(z));
        same  = same && std::fabs(R.l() - Rd.l()) < 1e-12 &&
               std::fabs(R.u() - Rd.u()) < 1e-12;
        if (s++ < (1u << m))
          exact = exact && std::fabs(R.l() - z) < 1e-9 * (1. + std::fabs(z)) &&
                  std::fabs(R.u() - z) < 1e-9 * (1. + std::fabs(z));
      }
    }
    check(
        "product of 3 to 7 variables over centred boxes: one cut per sign "
        "vector, 8 to 128",
        count);
    check("the cuts hold on the graph, at the vertices and at random points",
          valid);
    check("they leave the product only at every vertex of the box", exact);
    check("the product operation of a DAG has the same cuts", same);
  }
  {
    // an even number of factors at a point where the two sides matter
    mc::FFGraph DAG;
    std::vector<FV> X = DAG.add_vars(4);
    IMG img;
    std::vector<POLV> PX;
    for (unsigned i = 0; i < 4; i++) PX.push_back(POLV(&img, X[i], I(-1., 1.)));
    POLV Z;
    Z.set(&img, I(-1., 1.), true);
    img.append_cuts_PROD(Z, PX);
    std::map<t_key, double> val;
    for (unsigned i = 0; i < 4; i++) val[key(PX[i])] = (i < 3 ? 1. : 0.);
    I const R = zrange(img, val, Z);
    check(
        "x0*x1*x2*x3 on [-1,1]^4 at (1,1,1,0): the cuts leave the value 0 "
        "only: " +
            str(R),
        std::fabs(R.l()) < 1e-12 && std::fabs(R.u()) < 1e-12);
  }
  {
    // constants and operands at a point go into a scaling factor
    mc::FFGraph DAG;
    std::vector<FV> X = DAG.add_vars(4);
    std::vector<I> const box{I(-2., 2.), I(0.5, 0.5), I(-1., 1.), I(-0.5, 0.5)};
    IMG img;
    std::vector<POLV> PX;
    for (unsigned i = 0; i < 4; i++) PX.push_back(POLV(&img, X[i], box[i]));
    std::vector<POLV> fac = PX;
    fac.push_back(POLV(-3.));
    POLV Z;
    Z.set(&img, I(-1.5, 1.5), true);
    img.append_cuts_PROD(Z, fac);
    bool ok    = img.Cuts().size() == 8;
    unsigned s = 0;
    for (auto const& x : points(box, 100))
    {
      double const z = -3. * x[0] * x[1] * x[2] * x[3];
      std::map<t_key, double> val;
      for (unsigned i = 0; i < 4; i++) val[key(PX[i])] = x[i];
      I const R = zrange(img, val, Z);
      ok        = ok && encloses(R, I(z));
      if (s++ < 16)
        ok = ok && std::fabs(R.l() - z) < 1e-9 && std::fabs(R.u() - z) < 1e-9;
    }
    check(
        "a constant operand and an operand at a point scale the term in the "
        "three others: 8 cuts, valid, exact at the vertices",
        ok);

    // nothing left but constants
    IMG img1;
    POLV P1(&img1, X[1], I(0.5, 0.5)), Z1;
    Z1.set(&img1, I(-2., 2.), true);
    img1.append_cuts_PROD(Z1, {P1, POLV(-3.)});
    I const R1 = zrange(img1, std::map<t_key, double>{{key(P1), 0.5}}, Z1);
    check(
        "operands that are all constants or at a point: the result is "
        "their product",
        img1.Cuts().size() == 1 && std::fabs(R1.l() + 1.5) < 1e-12 &&
            std::fabs(R1.u() + 1.5) < 1e-12);

    // range that is not centred: a chain of binary products, with an
    // auxiliary variable for the partial product
    IMG img2;
    std::vector<POLV> PY;
    for (unsigned i = 0; i < 3; i++)
      PY.push_back(POLV(&img2, X[i], I(-1., i ? 1. : 2.)));
    POLV Z2;
    Z2.set(&img2, I(-2., 2.), true);
    bool thrown = false;
    try
    {
      img2.append_cuts_PROD(Z2, PY);
    }
    catch (IMG::Exceptions&)
    {
      thrown = true;
    }
    // one auxiliary, whose value is the product of the first two operands:
    // the cuts hold at the points of the graph
    bool holds = !thrown && img2.Aux().size() == 2;
    for (auto const& x :
         points(std::vector<I>{I(-1., 2.), I(-1., 1.), I(-1., 1.)}))
    {
      if (!holds) break;
      std::map<t_key, double> val{{key(PY[0]), x[0]},
                                  {key(PY[1]), x[1]},
                                  {key(PY[2]), x[2]},
                                  {key(Z2), x[0] * x[1] * x[2]}};
      for (auto const* aux : img2.Aux())
        if (!(key(*aux) == key(Z2))) val[key(*aux)] = x[0] * x[1];
      Tally const t = tally(img2, val);
      holds         = !t.nviol && !t.nopen;
    }
    check(
        "an operand whose range is not centred at zero: a chain of bilinear "
        "terms with an auxiliary variable, " +
            std::to_string(img2.Cuts().size()) + " cuts that hold on the graph",
        holds);
  }
  {
    // products of a monomial in a DAG: chain or single operation
    mc::FFGraph DAG;
    std::vector<FV> X = DAG.add_vars(4);
    std::map<unsigned, FV> const Xm{{0, X[0]}, {1, X[1]}, {2, X[2]}, {3, X[3]}};
    std::vector<double> const x{0.7, -1.3, 0.4, 1.1};
    bool ok = true, structure = true, relax = true;
    for (int basis : {0, 1})
      for (int product : {(int)SPB::BILINEAR, (int)SPB::MULTILINEAR})
      {
        SM const mon(
            7, std::map<unsigned, unsigned>{{0, 2}, {1, 1}, {2, 3}, {3, 1}});
        FV const F = SPB::monomial(mon, basis, Xm, false, product);
        std::vector<double> dF;
        DAG.eval({F}, dF, X, x);
        ok =
            ok && std::fabs(dF[0] -
                            mon.eval(
                                std::map<unsigned, double>{
                                    {0, x[0]}, {1, x[1]}, {2, x[2]}, {3, x[3]}},
                                basis)) < 1e-12;
        unsigned nprod = 0, ntimes = 0;
        for (auto const* op : DAG.subgraph(std::vector<FV>{F}).l_op)
        {
          if (op->type == mc::FFOp::PROD) ++nprod;
          if (op->type == mc::FFOp::TIMES) ++ntimes;
        }
        structure =
            structure && (product == SPB::MULTILINEAR ? nprod == 1 && !ntimes
                                                      : !nprod && ntimes == 3);

        // relaxation over [-1,1]^4, and over a box that is not centred:
        // the chain only, and no Chebyshev operation
        for (bool centred : {true, false})
        {
          IMG img;
          std::vector<POLV> PX, PF;
          for (unsigned i = 0; i < 4; i++)
            PX.push_back(POLV(&img, X[i], centred ? I(-1., 1.) : I(-0.5, 1.)));
          bool thrown = false;
          try
          {
            DAG.eval({F}, PF, X, PX);
            img.generate_cuts(PF);
          }
          catch (IMG::Exceptions&)
          {
            thrown = true;
          }
          // the single product has the envelopes of a multilinear term where
          // its factors are centred at zero -- Chebyshev polynomials of
          // variables in [-1,1], not the even powers -- and a chain of
          // bilinear terms with auxiliary variables otherwise
          bool const hull =
              (product == SPB::MULTILINEAR && centred && basis == 1);
          // the Chebyshev operations are relaxed over [-1,1] only
          bool const refused = (basis == 1 && !centred);
          relax              = relax && thrown == refused &&
                  (refused || ((img.Aux().size() > 0) ==
                                   (product == SPB::MULTILINEAR && !hull) &&
                               (!hull || img.Cuts().size() >= 16)));
        }
      }
    check(
        "a monomial in four variables in a DAG, both bases: the same value "
        "as a chain of products or as one product",
        ok);
    check(
        "  three binary products in the first case, one product operation "
        "in the second",
        structure);
    check(
        "  the image relaxes both: the single product by the envelopes of "
        "the multilinear term in the Chebyshev basis over [-1,1]^4, where "
        "its factors are centred at zero, and by a chain with auxiliary "
        "variables otherwise; the Chebyshev operations are refused over "
        "another box",
        relax);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Cuts for quadratic forms in the monomials

// Quadratic forms as those of CANON's mc::SQuad: pairs of pointers to
// monomials, the constant monomial for the linear and constant terms
typedef std::pair<SM const*, SM const*> t_pair;
struct lt_pair
{
  bool
  operator()(t_pair const& a, t_pair const& b) const
  {
    mc::lt_SMon<> lt;
    if (lt(*a.first, *b.first)) return true;
    if (lt(*b.first, *a.first)) return false;
    return lt(*a.second, *b.second);
  }
};
typedef std::map<t_pair, double, lt_pair> t_form;
typedef std::map<t_pair, POLV, lt_pair> t_prod;

static void
check_quadratic()
{
  std::cout << "\nCuts for quadratic forms in the monomials\n";
  // monomials 1, x, y, w, x*y
  std::set<SM, mc::lt_SMon<>> setmon;
  SM const* const m1 = &*setmon.insert(SM()).first;
  SM const* const mx = &*setmon.insert(SM(0u)).first;
  SM const* const my = &*setmon.insert(SM(1u)).first;
  SM const* const mw = &*setmon.insert(SM(2u)).first;
  SM const* const mxy =
      &*setmon.insert(SM(2, std::map<unsigned, unsigned>{{0, 1}, {1, 1}}))
            .first;
  std::vector<I> const box{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)};

  // p = 2 + 3x - y + 0.5 x^2 - 2 x*y + y*(xy);  q = x*y - (xy) + w^2 - w
  t_form const P{{{m1, m1}, 2.},  {{m1, mx}, 3.},  {{m1, my}, -1.},
                 {{mx, mx}, 0.5}, {{mx, my}, -2.}, {{my, mxy}, 1.}};
  t_form const Q{
      {{mx, my}, 1.}, {{m1, mxy}, -1.}, {{mw, mw}, 1.}, {{m1, mw}, -1.}};
  auto pval = [](std::vector<double> const& x)
  {
    return 2. + 3. * x[0] - x[1] + 0.5 * x[0] * x[0] - 2. * x[0] * x[1] +
           x[1] * x[0] * x[1];
  };
  auto qval = [](std::vector<double> const& x) { return x[2] * x[2] - x[2]; };

  // image with the monomials as variables
  struct Img
  {
    mc::FFGraph DAG;
    std::vector<FV> X;
    IMG img;
    std::map<SM, POLV, mc::lt_SMon<>> mon;
    t_prod prod;
    Img(std::vector<I> const& box, bool const quad)
    {
      img.options.AGGREG_LQ  = quad;
      img.options.ALLOW_QUAD = quad;
      X                      = DAG.add_vars(3);
      for (unsigned i = 0; i < 3; i++) mon[SM(i)] = POLV(&img, X[i], box[i]);
      mon[SM(2, std::map<unsigned, unsigned>{{0, 1}, {1, 1}})].set(
          &img, box[0] * box[1], true);
    }
    // values of the monomials and of the products that have a variable
    std::map<t_key, double>
    at(std::vector<double> const& x) const
    {
      std::map<unsigned, double> const xm{{0, x[0]}, {1, x[1]}, {2, x[2]}};
      std::map<t_key, double> val;
      for (auto const& [m, pv] : mon) val[key(pv)] = m.eval(xm, 0);
      for (auto const& [ij, pv] : prod)
        val[key(pv)] = ij.first->eval(xm, 0) * ij.second->eval(xm, 0);
      return val;
    }
  };

  for (bool quad : {false, true})
  {
    Img G(box, quad);
    POLV ZP, ZQ;
    ZP.set(&G.img, I(-20., 20.), true);
    ZQ.set(&G.img, I(-20., 20.), true);
    I const rem(-0.1, 0.2);
    SPB::add_quadratic_cuts(&G.img, nullptr, ZP, rem, P, G.mon, G.prod);
    size_t const nprodP = G.prod.size();
    SPB::add_quadratic_cuts(&G.img, nullptr, ZQ, I(0.), Q, G.mon, G.prod);
    unsigned nq = 0, nfun = 0;
    for (auto const* cut : G.img.Cuts())
    {
      nq += cut->nqvar();
      for (unsigned j = 0; j < cut->nvar(); j++)
        if (key(cut->var()[j]) == key(ZP) || key(cut->var()[j]) == key(ZQ))
          ++nfun;
    }
    if (quad)
      check(
          "products kept as quadratic terms where the image allows them: "
          "no auxiliary variable, 2x3 and 2 quadratic terms, two "
          "inequalities with a remainder and one equality without",
          G.prod.empty() && nq == 8 && nfun == 3 && G.img.Cuts().size() == 3);
    else
      check(
          "products as auxiliary variables: three for the first form, one "
          "more for the second, which shares x*y",
          nprodP == 3 && G.prod.size() == 4 && !nq && nfun == 3);
    bool ok = true, exact = true;
    for (auto const& x : points(box))
    {
      auto val     = G.at(x);
      val[key(ZQ)] = qval(x);
      I const RP   = zrange(G.img, val, ZP);
      exact        = exact && std::fabs(RP.l() - (pval(x) - 0.1)) < 1e-10 &&
              std::fabs(RP.u() - (pval(x) + 0.2)) < 1e-10;
      val.erase(key(ZQ));
      val[key(ZP)] = pval(x);
      I const RQ   = zrange(G.img, val, ZQ);
      exact        = exact && std::fabs(RQ.l() - qval(x)) < 1e-10 &&
              std::fabs(RQ.u() - qval(x)) < 1e-10;
      val[key(ZQ)]  = qval(x);
      Tally const t = tally(G.img, val);
      ok            = ok && !t.nviol && !t.nopen;
    }
    if (!quad)
    {
      // the auxiliary variables of the products have their own cuts: those
      // of a square or of a bilinear term, exact at the vertices of the box
      bool tied  = true;
      unsigned s = 0;
      for (auto const& x : points(box, 0))
      {
        std::map<unsigned, double> const xm{{0, x[0]}, {1, x[1]}, {2, x[2]}};
        std::map<t_key, double> val;
        for (auto const& [m, pv] : G.mon) val[key(pv)] = m.eval(xm, 0);
        for (auto const& [ij, pv] : G.prod)
        {
          double const z = ij.first->eval(xm, 0) * ij.second->eval(xm, 0);
          I const R      = zrange(G.img, val, pv);
          tied           = tied && std::fabs(R.l() - z) < 1e-9 &&
                 std::fabs(R.u() - z) < 1e-9;
        }
        ++s;
      }
      check(
          "  each product variable is tied to its monomials: its cuts "
          "leave the product only at the " +
              std::to_string(s) + " vertices of the box",
          tied);
    }
    check(std::string("  with the monomials") +
              (quad ? "" : " and their products") +
              " at their values, all the cuts hold and leave the value of "
              "the form and its remainder",
          ok && exact);
  }
  {
    // the form compared with zero
    Img G(box, true);
    t_form const R{{{mx, my}, 1.}, {{m1, mxy}, -1.}};
    t_form const S{{{mx, mx}, 1.}, {{mx, my}, -2.}, {{my, my}, 1.}};
    SPB::add_quadratic_cuts(&G.img, nullptr, CUT::EQ, R, G.mon, G.prod);
    SPB::add_quadratic_cuts(&G.img, nullptr, CUT::GE, S, G.mon, G.prod);
    bool ok = G.img.Cuts().size() == 2;
    for (auto const& x : points(box, 20))
      ok = ok && !tally(G.img, G.at(x)).nviol;
    auto bad                 = G.at({0.5, 0.5, 0.});
    bad[key(G.mon.at(*mxy))] = 0.3;
    check(
        "a form compared with zero: the equality x*y - (xy) = 0 and the "
        "inequality (x-y)^2 >= 0 hold at the values of the monomials, the "
        "first not elsewhere",
        ok && tally(G.img, bad).nviol == 1);
  }
  {
    // separable parts and eigenvalues
    t_form const F{{{mx, mx}, 1.}, {{mx, my}, 2.},  {{my, my}, 1.},
                   {{mw, mw}, 3.}, {{m1, mw}, -1.}, {{m1, m1}, 4.}};
    auto const parts = SPB::separate(F);
    size_t nterm     = 0;
    bool ok          = parts.size() == 3;
    for (auto const& part : parts)
    {
      nterm += part.size();
      for (auto const& [ij, c] : part) ok = ok && F.count(ij) && F.at(ij) == c;
    }
    check(
        "separable parts: the terms in x and y, those in w, and the "
        "constant",
        ok && nterm == F.size());
    t_form const E{{{mx, mx}, 1.}, {{mx, my}, 2.}, {{my, my}, 1.}};
    auto const eig = SPB::factorize(E);
    ok             = eig.size() == 2 && std::fabs(eig.begin()->first) < 1e-12 &&
         std::fabs(eig.rbegin()->first - 2.) < 1e-12;
    for (auto const& x : points(box, 20))
    {
      std::map<unsigned, double> const xm{{0, x[0]}, {1, x[1]}, {2, x[2]}};
      double sum = 0.;
      for (auto const& [lambda, lin] : eig)
      {
        double v = 0.;
        for (auto const& [m, c] : lin) v += c * m.eval(xm, 0);
        sum += lambda * v * v;
      }
      ok = ok && std::fabs(sum - (x[0] + x[1]) * (x[0] + x[1])) < 1e-12;
    }
    check(
        "eigenvalues of x^2 + 2xy + y^2: 0 and 2, and the form is the "
        "combination of the squares of their terms",
        ok);
  }
  {
    // The decomposition is Armadillo's where MC++ is compiled with it, and
    // by Jacobi rotations otherwise: random forms of up to 16 monomials,
    // full, diagonal, with repeated eigenvalues, sparse and badly scaled
    std::mt19937 gen(11);
    std::uniform_real_distribution<double> unif(-1., 1.);
    double rec = 0., ort = 0.;
    bool sorted = true, sized = true;
    for (unsigned kase = 0; kase < 40; ++kase)
    {
      unsigned const n = 1 + kase % 16;
      std::vector<SM> mon;
      for (unsigned i = 0; i < n; ++i) mon.push_back(SM(i));
      std::vector<double> A(n * n, 0.);
      t_form F;
      double norm = 0.;
      for (unsigned i = 0; i < n; ++i)
        for (unsigned j = i; j < n; ++j)
        {
          double a = unif(gen);
          if (kase % 5 == 1 && i != j) a = 0.;
          if (kase % 5 == 2) a = (i == j ? 1. : 0.5);
          if (kase % 5 == 3 && (i + j) % 3) a = 0.;
          if (kase % 5 == 4) a *= std::pow(10., (int)(i % 7) - 3);
          if (a == 0.) continue;
          A[i * n + j] = A[j * n + i] = a;
          F[{&mon[i], &mon[j]}]       = (i == j ? a : 2. * a);
          norm                        = std::max(norm, std::fabs(a));
        }
      std::set<unsigned> used;
      for (auto const& [ij, c] : F)
      {
        used.insert(ij.first->expr.begin()->first);
        used.insert(ij.second->expr.begin()->first);
      }
      auto const eig = SPB::factorize(F);
      sized          = sized && eig.size() == used.size();
      std::vector<double> R(n * n, 0.);
      std::vector<std::vector<double>> V;
      double prev = -1e300;
      for (auto const& [lambda, lin] : eig)
      {
        sorted = sorted && lambda >= prev;
        prev   = lambda;
        std::vector<double> v(n, 0.);
        for (auto const& [m, c] : lin) v[m.expr.begin()->first] = c;
        for (unsigned i = 0; i < n; ++i)
          for (unsigned j = 0; j < n; ++j) R[i * n + j] += lambda * v[i] * v[j];
        V.push_back(v);
      }
      for (unsigned i = 0; norm > 0. && i < n * n; ++i)
        rec = std::max(rec, std::fabs(R[i] - A[i]) / norm);
      for (unsigned k = 0; k < V.size(); ++k)
        for (unsigned l = 0; l < V.size(); ++l)
        {
          double d = 0.;
          for (unsigned i = 0; i < n; ++i) d += V[k][i] * V[l][i];
          ort = std::max(ort, std::fabs(d - (k == l ? 1. : 0.)));
        }
    }
    check(
        "eigenvalue decompositions of 40 forms: one pair per monomial, "
        "eigenvalues in ascending order, orthonormal vectors, and the form "
        "recovered to 1e-12",
        sized && sorted && rec < 1e-12 && ort < 1e-12);
  }
  {
    // decomposition by the eigenvalues
    t_form const D{{{mx, mx}, 1.},
                   {{mx, my}, 2.},
                   {{my, my}, 1.},
                   {{m1, mw}, -1.},
                   {{m1, m1}, 0.5}};
    auto dval = [](std::vector<double> const& x)
    { return (x[0] + x[1]) * (x[0] + x[1]) - x[2] + 0.5; };
    SPB::QuadOptions opt;
    opt.DCCUTS = true;
    Img G(box, true), G0(box, true);
    POLV Z, Z0;
    Z.set(&G.img, I(-20., 20.), true);
    Z0.set(&G0.img, I(-20., 20.), true);
    SPB::add_quadratic_cuts(&G.img, nullptr, Z, I(0.), D, G.mon, G.prod, opt);
    SPB::add_quadratic_cuts(&G0.img, nullptr, Z0, I(0.), D, G0.mon, G0.prod);
    bool ok = G0.img.Cuts().size() == 1 && G.img.Cuts().size() > 4 &&
              G.img.Aux().size() == G0.img.Aux().size() + 3;
    for (auto const& x : points(box))
    {
      // the part (x+y)^2 has a variable, the linear term x+y another, and
      // its square a third: equalities give the first two, and the last
      // from the cut of the decomposition
      auto val      = G.at(x);
      val[key(Z)]   = dval(x);
      Tally const t = tally(G.img, val);
      ok            = ok && !t.nviol && !t.nopen;
    }
    check(
        "with the decomposition: a variable for the part (x+y)^2, one for "
        "x+y and one for its square, and cuts that hold on the graph",
        ok);

    // a part whose squares are much wider than it is left as it is
    SPB::QuadOptions wide = opt;
    wide.DCMAXRATIO       = 1e-3;
    Img G1(box, true);
    POLV Z1;
    Z1.set(&G1.img, I(-20., 20.), true);
    SPB::add_quadratic_cuts(&G1.img, nullptr, Z1, I(0.), D, G1.mon, G1.prod,
                            wide);
    check(
        "  no decomposition where the squares are wider than DCMAXRATIO "
        "times the part",
        G1.img.Cuts().size() == 1 &&
            G1.img.Aux().size() == G0.img.Aux().size());
  }
  {
    Img G(box, false);
    SM const stranger(3, std::map<unsigned, unsigned>{{2, 3}});
    t_form const N{{{m1, &stranger}, 1.}};
    POLV Z;
    Z.set(&G.img, I(-1., 1.), true);
    int ierr = 0;
    try
    {
      SPB::add_quadratic_cuts(&G.img, nullptr, Z, I(0.), N, G.mon, G.prod);
    }
    catch (SPB::Exceptions const& e)
    {
      ierr = e.ierr();
    }
    check("a monomial without a variable in the image is refused (NOMON)",
          ierr == SPB::Exceptions::NOMON);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Relaxation SCM of the external operations

struct Image
{
  mc::FFGraph DAG;
  std::vector<FV> X, F;
  IMG img;
  std::vector<POLV> PX, PF;
  std::vector<I> box;
  std::string error;

  // relaxation of the results that build inserts, over the box
  Image(std::vector<I> const& box_,
        std::function<std::vector<FV>(mc::FFGraph&,
                                      std::vector<FV> const&)> const& build)
      : box(box_)
  {
    X = DAG.add_vars(box.size());
    F = build(DAG, X);
    for (unsigned i = 0; i < box.size(); i++)
      PX.push_back(POLV(&img, X[i], box[i]));
    try
    {
      DAG.eval(F, PF, X, PX);
      img.generate_cuts(PF);
    }
    catch (std::exception const& e)
    {
      error = e.what();
    }
    catch (...)
    {
      error = "exception";
    }
  }

  std::map<t_key, double>
  at(std::vector<double> const& x) const
  {
    std::map<t_key, double> val;
    for (unsigned i = 0; i < x.size(); i++) val[key(PX[i])] = x[i];
    return val;
  }

  // range of result j after the cuts
  I
  bound(unsigned const j) const
  {
    for (auto const* cut : img.Cuts())
      for (unsigned k = 0; k < cut->nvar(); k++)
        if (key(cut->var()[k]) == key(PF[j])) return cut->var()[k].range();
    return PF[j].range();
  }

  // cuts hold at the points of the graph
  bool
  valid(std::function<std::vector<double>(std::vector<double> const&)> const&
            ref) const
  {
    if (!error.empty()) return false;
    for (auto const& x : points(box))
    {
      auto val     = at(x);
      auto const y = ref(x);
      for (unsigned j = 0; j < y.size(); j++)
      {
        val[key(PF[j])] = y[j];
        if (!encloses(bound(j), I(y[j]))) return false;
      }
      Tally const t = tally(img, val);
      if (t.nviol || t.nopen) return false;
    }
    return true;
  }
};

// expression tree as an external operation, relaxed through its model
static std::function<std::vector<FV>(mc::FFGraph&, std::vector<FV> const&)>
tree(std::function<std::vector<FV>(std::vector<FV> const&)> const& f,
     unsigned const ord = 3, unsigned const bern = 0)
{
  return [=](mc::FFGraph& DAG, std::vector<FV> const& X)
  {
    static std::vector<std::shared_ptr<mc::DAGEXT<I>>> keep;
    std::vector<FV> Y = f(X);
    keep.push_back(std::make_shared<mc::DAGEXT<I>>(&DAG, X, Y));
    mc::FFDAGEXT<I> Expr;
    std::vector<FV> F      = Expr(X, keep.back().get());
    Expr.options.RELAX     = {Expr.options.SCM};
    Expr.options.SCMODORD  = ord;
    Expr.options.SCBERNORD = bern;
    return F;
  };
}

// sparse polynomials as an external operation
static std::function<std::vector<FV>(mc::FFGraph&, std::vector<FV> const&)>
poly(std::vector<SP> const& pols, unsigned const ord = 3,
     unsigned const bern = 0)
{
  return [=](mc::FFGraph& DAG, std::vector<FV> const& X)
  {
    FFSP Op;
    std::vector<FV> F    = Op(pols, X);
    Op.options.RELAX     = {Op.options.SCM};
    Op.options.SCMODORD  = ord;
    Op.options.SCBERNORD = bern;
    return F;
  };
}

static std::function<std::vector<double>(std::vector<double> const&)>
ref(std::vector<SP> const& pols)
{
  return [=](std::vector<double> const& x)
  {
    std::vector<double> y;
    for (auto const& P : pols) y.push_back(value(P, x));
    return y;
  };
}

static void
check_extern()
{
  std::cout << "\nRelaxation SCM of an expression tree (mc::FFEXTERN)\n";
  std::vector<I> const B2{I(-1., 0.8), I(-0.6, 1.)},
      B3{I(-1., 0.8), I(-0.6, 1.), I(-0.9, 0.7)};
  {
    Image R(B2,
            tree([](std::vector<FV> const& X)
                 { return std::vector<FV>{exp(X[0]) * X[1] - sqr(X[0])}; }));
    check(
        "exp(x0)*x1 - x0^2: two scaled variables and 8 cuts, which hold on "
        "the graph",
        R.img.Cuts().size() == 2 + 8 &&
            R.valid(
                [](std::vector<double> const& x) {
                  return std::vector<double>{std::exp(x[0]) * x[1] -
                                             x[0] * x[0]};
                }));
  }
  {
    // bilinear term: the model is exact and the cuts are its envelopes
    Image R(B2, tree([](std::vector<FV> const& X)
                     { return std::vector<FV>{X[0] * X[1]}; }));
    bool ok = R.error.empty();
    for (unsigned c = 0; c < 4 && ok; c++)
    {
      std::vector<double> const x{c & 1 ? B2[0].u() : B2[0].l(),
                                  c & 2 ? B2[1].u() : B2[1].l()};
      I const Z = zrange(R.img, R.at(x), R.PF[0]);
      ok        = ok && std::fabs(Z.l() - x[0] * x[1]) < 1e-9 &&
           std::fabs(Z.u() - x[0] * x[1]) < 1e-9;
    }
    std::vector<double> const xc{-0.1, 0.2};
    I const Zc = ok ? zrange(R.img, R.at(xc), R.PF[0]) : I(0.);
    // bilinear envelopes at xc
    double const lo =
        std::max(B2[0].l() * xc[1] + xc[0] * B2[1].l() - B2[0].l() * B2[1].l(),
                 B2[0].u() * xc[1] + xc[0] * B2[1].u() - B2[0].u() * B2[1].u());
    double const up =
        std::min(B2[0].u() * xc[1] + xc[0] * B2[1].l() - B2[0].u() * B2[1].l(),
                 B2[0].l() * xc[1] + xc[0] * B2[1].u() - B2[0].l() * B2[1].u());
    ok = ok && std::fabs(Zc.l() - lo) < 1e-9 && std::fabs(Zc.u() - up) < 1e-9;
    check(
        "x0*x1: exact at the vertices of the box, and the bilinear "
        "envelopes inside: " +
            str(Zc) + " for [" + std::to_string(lo) + ", " +
            std::to_string(up) + "]",
        ok);
  }
  {
    auto q = [](std::vector<double> const& x)
    { return std::vector<double>{x[1] * x[2] + x[2] * x[2]}; };
    Image R(
        B3,
        tree([](std::vector<FV> const& X)
             { return std::vector<FV>{X[1] * X[2] + sqr(X[2]) + 0. * X[0]}; }));
    check(
        "a result that does not depend on the first operand: the cuts are "
        "in the other two and hold on the graph",
        R.img.Cuts().size() == 2 + 8 && R.valid(q));
  }
  {
    auto q = [](std::vector<double> const& x)
    { return std::vector<double>{x[0] * x[0], x[0] * x[1] * x[2]}; };
    Image R(B3,
            tree([](std::vector<FV> const& X)
                 { return std::vector<FV>{sqr(X[0]), X[0] * X[1] * X[2]}; }));
    check(
        "two results in different operands: 4 and 16 cuts on three scaled "
        "variables, which hold on the graphs" +
            (R.error.empty() ? "" : " -- " + R.error),
        R.img.Cuts().size() == 3 + 4 + 16 && R.valid(q));
  }
  {
    auto f = [](std::vector<FV> const& X)
    { return std::vector<FV>{X[0] * X[1] + sqr(X[1])}; };
    auto q = [](std::vector<double> const& x)
    { return std::vector<double>{x[0] * x[1] + x[1] * x[1]}; };
    Image R(std::vector<I>{I(0.5, 0.5), I(-0.6, 1.)}, tree(f));
    I const Z =
        R.error.empty() ? zrange(R.img, R.at({0.5, 1.}), R.PF[0]) : I(0.);
    check(
        "an operand at a point: the cuts are in the other one, exact at its "
        "ends",
        R.img.Cuts().size() == 1 + 4 && R.valid(q) &&
            std::fabs(Z.l() - 1.5) < 1e-9 && std::fabs(Z.u() - 1.5) < 1e-9);
    Image S(std::vector<I>{I(0.5, 0.5), I(0.25, 0.25)}, tree(f));
    check("all the operands at a point: no cut, and the result at its value" +
              (S.error.empty() ? "" : " -- " + S.error),
          S.error.empty() && S.img.Cuts().empty() &&
              std::fabs(S.PF[0].range().l() - 0.1875) < 1e-12 &&
              std::fabs(S.PF[0].range().u() - 0.1875) < 1e-12);
  }

  std::cout << "\nRelaxation SCM of sparse polynomials (mc::FFSPoly)\n";
  auto const V = vars(3, 0);
  {
    // degree above the order of the models: not truncated
    SP const& x = V[0];
    SP const& y = V[1];
    SP const P  = x * x * x * x * x - 2. * x * x * x * y +
                 1.5 * x * sqr(sqr(y)) - sqr(y) + 0.5 * x + 1.;
    Image R(B2, poly({P}));
    I const H = SPB::bernstein(
        P.mapmon(), 0,
        SPB::basis(P.mapmon(), 0,
                   std::map<unsigned, I>{{0, B2[0]}, {1, B2[1]}}),
        3);
    I const Z = R.bound(0);
    check(
        "a polynomial of degree 5 with models of order 3: 8 cuts, which "
        "hold on the graph",
        R.img.Cuts().size() == 2 + 8 && R.valid(ref({P})));
    check(
        "  its bounds are within the hull of its own Bernstein "
        "coefficients, at degree 5 in the first variable: " +
            str(Z) + " in " + str(H),
        R.error.empty() && encloses(H, Z));
    Image R8(B2, poly({P}, 3, 8));
    Image T(B2, tree(
                    [](std::vector<FV> const& X)
                    {
                      FV const& x = X[0];
                      FV const& y = X[1];
                      return std::vector<FV>{pow(x, 5) - 2. * pow(x, 3) * y +
                                             1.5 * x * pow(y, 4) - sqr(y) +
                                             0.5 * x + 1.};
                    }));
    check(
        "  those at a higher Bernstein degree (SCBERNORD = 8) are within "
        "them: " +
            str(R8.bound(0)),
        R8.valid(ref({P})) && encloses(Z, R8.bound(0)));
    check(
        "  and they are within those of the same expression through a "
        "model of order 3: " +
            str(T.bound(0)),
        T.valid(ref({P})) && encloses(T.bound(0), Z));
  }
  {
    // degree within the order of the models: the cuts of the model route
    SP const P = sqr(V[0]) - 2. * V[0] * V[1] + V[1] + V[2] * V[2] * V[2];
    Image R(B3, poly({P}));
    Image T(B3, tree(
                    [](std::vector<FV> const& X)
                    {
                      return std::vector<FV>{sqr(X[0]) - 2. * X[0] * X[1] +
                                             X[1] + pow(X[2], 3)};
                    }));
    bool ok = R.valid(ref({P})) && T.valid(ref({P})) &&
              R.img.Cuts().size() == T.img.Cuts().size();
    double dmax = 0.;
    if (ok)
    {
      auto itT = T.img.Cuts().begin();
      for (auto itR = R.img.Cuts().begin(); itR != R.img.Cuts().end();
           ++itR, ++itT)
      {
        ok = ok && (*itR)->nvar() == (*itT)->nvar() &&
             (*itR)->type() == (*itT)->type();
        if (!ok) break;
        dmax = std::max(dmax, std::fabs((*itR)->rhs() - (*itT)->rhs()));
        for (unsigned j = 0; j < (*itR)->nvar(); j++)
          dmax =
              std::max(dmax, std::fabs((*itR)->coef()[j] - (*itT)->coef()[j]));
      }
    }
    std::ostringstream o;
    o << std::scientific << std::setprecision(1) << dmax;
    check(
        "a polynomial of degree 3 with models of order 3: the cuts of the "
        "same expression through its model, within " +
            o.str(),
        ok && dmax < 1e-10);
  }
  {
    std::vector<SP> const pols{sqr(V[1]) - V[1] * V[2],
                               V[0] * V[1] * V[2] + V[0] * V[0] * V[0],
                               2. * V[0] - V[2], SP(1.5)};
    Image R(B3, poly(pols));
    check(
        "four polynomials in different operands, one linear and one "
        "constant: 8, 16, 8 and no cuts on three scaled variables, which "
        "hold on the graphs" +
            (R.error.empty() ? "" : " -- " + R.error),
        R.img.Cuts().size() == 3 + 8 + 16 + 8 && R.valid(ref(pols)));
  }
  {
    SP const P = sqr(V[0]) - 2. * V[0] * V[1] + V[1] + V[2] * V[2] * V[2];
    Image R(std::vector<I>{I(0.3, 0.3), I(-0.6, 1.), I(-0.9, 0.7)}, poly({P}));
    check(
        "an operand at a point: 8 cuts in the other two, which hold on the "
        "graph",
        R.img.Cuts().size() == 2 + 8 && R.valid(ref({P})));
  }
  {
    // Chebyshev basis, with a range beyond [-1,1]: no interval bound, but
    // Bernstein coefficients all the same
    auto const W = vars(2, 1);
    SP const P   = W[0] * W[0] * W[0] - 2. * sqr(W[0]) * W[1] + W[1];
    Image R(std::vector<I>{I(-1.5, 2.), I(-0.5, 0.5)}, poly({P}));
    check(
        "Chebyshev basis with an operand beyond [-1,1]: the cuts hold on "
        "the graph" +
            (R.error.empty() ? "" : " -- " + R.error),
        R.img.Cuts().size() == 2 + 8 && R.valid(ref({P})));
    Image U(std::vector<I>{I(-1., 1.), I(-1., 1.)}, poly({P}));
    check("  and with the operands in [-1,1]", U.valid(ref({P})));
  }
  {
    // a second image of the same operation over another box
    SP const P = sqr(V[0]) * V[1] - V[1] * V[1] * V[1];
    mc::FFGraph DAG;
    std::vector<FV> X = DAG.add_vars(2);
    FFSP Op;
    FV const F       = Op(P, X);
    Op.options.RELAX = {Op.options.SCM};
    bool ok          = true;
    for (auto const& box : {B2, std::vector<I>{I(0., 0.5), I(-1., -0.2)}, B2})
    {
      IMG img;
      std::vector<POLV> PX, PF;
      for (unsigned i = 0; i < 2; i++) PX.push_back(POLV(&img, X[i], box[i]));
      DAG.eval({F}, PF, X, PX);
      img.generate_cuts(PF);
      ok = ok && img.Cuts().size() == 2 + 8;
      for (auto const& x : points(box))
      {
        std::map<t_key, double> val{
            {key(PX[0]), x[0]}, {key(PX[1]), x[1]}, {key(PF[0]), value(P, x)}};
        Tally const t = tally(img, val);
        ok            = ok && !t.nviol && !t.nopen;
      }
    }
    check(
        "the same operation in three images over two boxes: the cuts of "
        "each hold on the graph over its box",
        ok);
  }
}

int
main()
{
  check_bernstein();
  check_cuts();
  check_monomials();
  check_variables();
  check_image();
  check_multilinear();
  check_quadratic();
  check_extern();

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
