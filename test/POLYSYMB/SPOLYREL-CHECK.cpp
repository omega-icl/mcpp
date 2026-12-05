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
// between polynomials; the cuts appended to a polyhedral image, Bernstein
// and linear in the monomials, with a remainder; and the relaxation SCM of
// the external operations, which is made of them: for an expression tree
// through its sparse Chebyshev model (mc::FFEXTERN), and for sparse
// polynomials from their own coefficients (mc::FFSPoly).
//
// The cuts are checked at points of the graph, where the auxiliary variables
// of an image take known values: the scaled variables from the equalities
// that define them, the monomials from the polynomial.
//
// It exits non-zero when a check fails.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++20 -O2 -I<path-to-mc++> -o SPOLYREL-CHECK SPOLYREL-CHECK.cpp
//       (with the libraries of ffunc.hpp: armadillo, lapack, blas)
// =============================================================================

#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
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
// cut k reads sum_i slopes(i,k) u_i + slopes(n,k) z <= shifts(k)
static I
zrange(arma::mat const& A, arma::vec const& b,
       std::map<unsigned, unsigned> const& deg, std::vector<I> const& box,
       std::vector<double> const& x)
{
  double lo = -1e300, up = 1e300;
  unsigned const n = deg.size();
  for (unsigned k = 0; k < A.n_cols; k++)
  {
    double s   = b(k);
    unsigned i = 0;
    for (auto const& [var, d] : deg)
    {
      s -= A(i, k) * (x[var] - box[var].l()) / mc::Op<I>::diam(box[var]);
      ++i;
    }
    if (A(n, k) > 0.)
      up = std::min(up, s / A(n, k));
    else
      lo = std::max(lo, s / A(n, k));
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
            arma::mat A;
            arma::vec b;
            SPB::bernstein_cuts(cb, deg, A, b);
            unsigned const n = deg.size();
            sized = sized && A.n_rows == n + 1 && A.n_cols == (2u << n) &&
                    b.n_elem == A.n_cols;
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
      arma::mat A;
      arma::vec b;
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
    arma::mat A;
    arma::vec b;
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
        hc += -A(i, 2 * c) * ((c >> i) & 1 ? 1. : 0.);
      }
      double const z = value(P, x);
      // over: z <= H(u) + maxdev, with H(c) = z: b - hc - z = maxdev >= 0
      double const maxdev = b(2 * c) - (z - hc);
      double const mindev = -b(2 * c + 1) - (z - hc);
      ok                  = ok && maxdev > -1e-12 && mindev < 1e-12;
      // the slopes: those of the polynomial along the edges from the vertex
      for (unsigned i = 0; i < 3; i++)
      {
        std::vector<double> y = x;
        y[i]                  = (c >> i) & 1 ? box[i].l() : box[i].u();
        double const slope    = (value(P, y) - z) * ((c >> i) & 1 ? -1. : 1.);
        ok                    = ok && std::fabs(-A(i, 2 * c) - slope) < 1e-12 &&
             std::fabs(A(i, 2 * c + 1) - slope) < 1e-12;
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
    arma::mat A;
    arma::vec b;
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
    arma::mat A;
    arma::vec b;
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
    arma::mat A(3, 3);
    arma::vec b(3);
    SPB::bernstein_cuts(cst, std::map<unsigned, unsigned>(), A, b);
    check("no cut for a polynomial without a variable", !A.n_elem && !b.n_elem);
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

// Values of the auxiliaries that an equality defines from known values, then
// the cuts that do not hold; nopen counts the cuts with an unknown variable
static Tally
tally(IMG const& img, std::map<t_key, double> val)
{
  for (bool more = true; more;)
  {
    more = false;
    for (auto const* cut : img.Cuts())
    {
      if (cut->type() != CUT::EQ) continue;
      int unknown = -1;
      double s    = cut->rhs();
      unsigned nu = 0;
      for (unsigned j = 0; j < cut->nvar(); j++)
      {
        auto it = val.find(key(cut->var()[j]));
        if (it == val.end())
        {
          unknown = j;
          ++nu;
        }
        else
          s -= cut->coef()[j] * it->second;
      }
      if (nu != 1 || cut->coef()[unknown] == 0.) continue;
      val[key(cut->var()[unknown])] = s / cut->coef()[unknown];
      more                          = true;
    }
  }
  Tally t;
  for (auto const* cut : img.Cuts())
  {
    ++t.ncut;
    double lhs = 0., scale = 1. + std::fabs(cut->rhs());
    bool known = true;
    for (unsigned j = 0; j < cut->nvar() && known; j++)
    {
      auto it = val.find(key(cut->var()[j]));
      if (it == val.end())
        known = false;
      else
      {
        lhs += cut->coef()[j] * it->second;
        scale += std::fabs(cut->coef()[j] * it->second);
      }
    }
    if (!known)
    {
      ++t.nopen;
      continue;
    }
    double const viol = (cut->type() == CUT::EQ   ? std::fabs(lhs - cut->rhs())
                         : cut->type() == CUT::LE ? lhs - cut->rhs()
                                                  : cut->rhs() - lhs);
    if (viol > 1e-9 * scale) ++t.nviol;
  }
  return t;
}

// Interval that the cuts of an image leave to the variable z, the others known
static I
zrange(IMG const& img, std::map<t_key, double> val, POLV const& Z)
{
  // the scaled auxiliaries first
  val[key(Z)] = 0.;
  for (bool more = true; more;)
  {
    more = false;
    for (auto const* cut : img.Cuts())
    {
      if (cut->type() != CUT::EQ) continue;
      int unknown = -1;
      double s    = cut->rhs();
      unsigned nu = 0;
      for (unsigned j = 0; j < cut->nvar(); j++)
      {
        auto it = val.find(key(cut->var()[j]));
        if (it == val.end())
        {
          unknown = j;
          ++nu;
        }
        else
          s -= cut->coef()[j] * it->second;
      }
      if (nu != 1 || cut->coef()[unknown] == 0.) continue;
      val[key(cut->var()[unknown])] = s / cut->coef()[unknown];
      more                          = true;
    }
  }
  val.erase(key(Z));
  double lo = -1e300, up = 1e300;
  for (auto const* cut : img.Cuts())
  {
    double s = cut->rhs(), az = 0.;
    bool known = true;
    for (unsigned j = 0; j < cut->nvar() && known; j++)
    {
      if (key(cut->var()[j]) == key(Z))
      {
        az += cut->coef()[j];
        continue;
      }
      auto it = val.find(key(cut->var()[j]));
      if (it == val.end())
        known = false;
      else
        s -= cut->coef()[j] * it->second;
    }
    if (!known || az == 0.) continue;
    bool const upper = (cut->type() == CUT::LE) == (az > 0.);
    if (cut->type() == CUT::EQ || upper) up = std::min(up, s / az);
    if (cut->type() == CUT::EQ || !upper) lo = std::max(lo, s / az);
  }
  return I(lo, up);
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
    arma::mat A;
    arma::vec b;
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
      arma::mat Abad(2, 4);
      arma::vec bbad(4);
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
  check_image();
  check_extern();

  std::cout << "\n"
            << (nfail ? "FAILED: " + std::to_string(nfail) + " check(s)"
                      : "All checks passed")
            << std::endl;
  return nfail ? 1 : 0;
}
