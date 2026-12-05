// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

/*!
\page page_SPOLYBND Range Bounders for Sparse Multivariate Polynomials
\author Benoit Chachuat
\date 2026
\bug No known bugs.

The class mc::SPolyBnd provides range bounders for multivariate polynomials in
sparse format, that is, for maps from monomials (mc::SMon) to coefficients. The
monomials are read either in the monomial (power) basis or in the Chebyshev
basis. The same bounders serve the sparse polynomials (mc::SPoly) and the
polynomial part of the sparse polynomial models (mc::SCModel, mc::SICModel).

The class is templated in the interval type <a>T</a> of the bounds, in the type
<a>KEY</a> of the variables and in their order <a>COMP</a>. The bounders
themselves are templated in the type <a>C</a> of the coefficients -- real or
interval -- and in the arithmetic <a>U</a> in which the bound is computed: the
interval type <a>T</a>, or another set arithmetic of MC++ such as McCormick
relaxations.


\section sec_SPOLYBND_bounders Which bounders are available?

<TABLE border="1">
<CAPTION><EM>Bounders in mc::SPolyBnd::Options::BOUNDER_TYPE</EM></CAPTION>
<TR><TH><b>Name</b> <TD><b>Description</b>
<TR><TH><tt>NAIVE</tt> <TD>Sum of the bounds of the terms, each term the
product of the bounds of its basis functions
<TR><TH><tt>LSB</tt> <TD>Lin & Stadtherr bounder: the square and the linear
term in each variable are bounded together by completing the square; the other
terms as in <tt>NAIVE</tt>
<TR><TH><tt>BERNSTEIN</tt> <TD>Hull of the coefficients of the polynomial in
the Bernstein basis over the box of the variables, at the degree of the
polynomial in each variable or at a higher one (degree elevation)
<TR><TH><tt>EIGEN</tt> <TD>Eigenvalue decomposition of the quadratic part: the
quadratic and linear terms are bounded together by completing the square along
each eigenvector, one block of coupled variables at a time; the terms of order
three and higher as in <tt>NAIVE</tt>
</TABLE>

Every bounder returns an enclosure of the range of the polynomial; none
dominates the others, and the bounds of several bounders may be intersected.
The computations are in double precision without directed rounding, as in the
polynomial models.


\section sec_SPOLYBND_use How do I bound the range of a sparse polynomial?

Consider the polynomial \f$p(x,y) = x^2 - 3x + 2y^2 + y - \frac{1}{2}xy\f$ for
\f$(x,y)\in[-1,2]\times[0,1]\f$, in the default interval type mc::Interval:

\code
      #include "interval.hpp"
      #include "spolybnd.hpp"
      typedef mc::Interval I;
      typedef mc::SPoly<> SP;
      typedef mc::SPolyBnd<I> SPB;

      SP X(0u), Y(1u);
      SP P = sqr(X) - 3.*X + 2.*sqr(Y) + Y - 0.5*X*Y;
\endcode

An object of mc::SPolyBnd carries the selection of the bounders in its
<a>options</a>; the bounds of the selected bounders are intersected:

\code
      SPB bnd;
      bnd.options.BOUNDER = { SPB::Options::LSB, SPB::Options::EIGEN };
      std::map<unsigned,I> box{ {0, I(-1.,2.)}, {1, I(0.,1.)} };
      I B = bnd.bound( P, box );
\endcode

Every variable of the polynomial needs a range. Without the ranges, as in
<tt>bnd.bound( P )</tt>, all the variables are taken in \f$[-1,1]\f$. In the
Chebyshev basis, a variable at a power above one needs a range within
\f$[-1,1]\f$.

The bounders are also available as static functions of the coefficient map, the
basis and the bounds of the basis functions in each variable -- one vector per
variable, with the bound of the basis function of order <a>k</a> in position
<a>k</a> -- which mc::SPolyBnd::basis computes from the ranges of the variables:

\code
      auto bndbasis = SPB::basis( P.mapmon(), P.basis(), box );
      I BN = SPB::naive( P.mapmon(), P.basis(), bndbasis );
      I BL = SPB::LSB( P.mapmon(), P.basis(), bndbasis );
      I BE = SPB::eigen( P.mapmon(), P.basis(), bndbasis );
      I BB = SPB::bernstein( P.mapmon(), P.basis(), bndbasis, 4 );
      I BH = SPB::bound( P.mapmon(), P.basis(), bndbasis,
                         { SPB::Options::LSB, SPB::Options::BERNSTEIN }, 4 );
\endcode

An empty map of bounds of the basis functions stands for variables in
\f$[-1,1]\f$, as in the sparse polynomial models, whose variables are scaled.


\section sec_SPOLYBND_opt What are the options and how are they set?

<TABLE border="1">
<CAPTION><EM>Options in mc::SPolyBnd::Options: name, type and
description</EM></CAPTION>
<TR><TH><b>Name</b> <TD><b>Type</b> <TD><b>Default</b> <TD><b>Description</b>
<TR><TH><tt>BOUNDER</tt>
<TD><tt>std::set\<mc::SPolyBnd::Options::BOUNDER_TYPE\></tt> <TD>{LSB}
<TD>Bounders whose bounds are intersected; the naive bounder if empty
<TR><TH><tt>BERNSTEIN_ORDER</tt> <TD><tt>unsigned int</tt> <TD>0
<TD>Degree of the Bernstein basis in each variable for the bounder
<tt>BERNSTEIN</tt>; the degree of the polynomial in the variable if lower
</TABLE>


\section sec_SPOLYBND_err What errors can I encounter?

An object of type mc::SPolyBnd::Exceptions is thrown:

<TABLE border="1">
<CAPTION><EM>Errors from class mc::SPolyBnd::Exceptions</EM></CAPTION>
<TR><TH><b>Number</b> <TD><b>Description</b>
<TR><TH><tt>1</tt> <TD>Basis other than the monomial or Chebyshev basis
<TR><TH><tt>2</tt> <TD>Variable in the Chebyshev basis with a range outside
[-1,1]
<TR><TH><tt>3</tt> <TD>No range, or no bound of the basis functions, for a
variable of the polynomial
<TR><TH><tt>4</tt> <TD>Bounds of the basis functions needed in an arithmetic
other than the interval type
<TR><TH><tt>-33</tt> <TD>Internal error
</TABLE>

Further exceptions may be thrown by the template parameter classes.
*/

#ifndef MC__SPOLYBND_H
#define MC__SPOLYBND_H

#include <armadillo>
#include <cfloat>
#include <cmath>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "mcop.hpp"
#include "smon.hpp"
#include "spoly.hpp"

namespace mc
{

//! @brief C++ class for range bounders of sparse multivariate polynomials
////////////////////////////////////////////////////////////////////////
//! mc::SPolyBnd is a C++ class for bounding the range of multivariate
//! polynomials in sparse format, in the monomial or the Chebyshev basis. See
//! \ref page_SPOLYBND.
////////////////////////////////////////////////////////////////////////
template <typename T, typename KEY = unsigned,
          typename COMP = std::less<unsigned>>
class SPolyBnd
{
 public:
  // Monomial representation: SMon := <total order, <variable, order>>
  typedef SMon<KEY, COMP> t_mon;
  typedef lt_SMon<COMP> lt_mon;
  //! @brief Degree, or Bernstein degree, in each variable
  typedef std::map<KEY, unsigned, COMP> t_deg;
  //! @brief Range of each variable: lower and upper bounds
  typedef std::map<KEY, std::pair<double, double>, COMP> t_range;

  //! @brief Exceptions of mc::SPolyBnd
  class Exceptions
  {
   public:
    //! @brief Enumeration type for mc::SPolyBnd exception handling
    enum TYPE
    {
      BASIS = 1,      //!< Basis other than the monomial or Chebyshev basis
      RANGE,          //!< Variable in the Chebyshev basis with a range outside
                      //!< [-1,1]
      NOVAR,          //!< No range, or no bound of the basis functions, for a
                      //!< variable of the polynomial
      NOBASIS,        //!< Bounds of the basis functions needed in an arithmetic
                      //!< other than the interval type
      INTERNAL = -33  //!< Internal error
    };
    //! @brief Constructor for error <a>ierr</a>
    Exceptions(TYPE ierr) : _ierr(ierr) {}
    //! @brief Error flag
    int
    ierr() const
    {
      return _ierr;
    }
    //! @brief Error description
    std::string
    what() const
    {
      switch (_ierr)
      {
        case BASIS:
          return "mc::SPolyBnd\t Basis other than the monomial or Chebyshev "
                 "basis";
        case RANGE:
          return "mc::SPolyBnd\t Variable in the Chebyshev basis with a range "
                 "outside [-1,1]";
        case NOVAR:
          return "mc::SPolyBnd\t No range for a variable of the polynomial";
        case NOBASIS:
          return "mc::SPolyBnd\t Bounds of the basis functions needed in this "
                 "arithmetic";
        case INTERNAL:
        default:
          return "mc::SPolyBnd\t Internal error";
      }
    }

   private:
    TYPE _ierr;
  };

  //! @brief Options of mc::SPolyBnd
  struct Options
  {
    //! @brief Range bounders
    enum BOUNDER_TYPE
    {
      NAIVE = 0,  //!< Naive bounder: sum of the bounds of the terms
      LSB,        //!< Lin & Stadtherr bounder
      BERNSTEIN,  //!< Bernstein bounder
      EIGEN       //!< Eigenvalue decomposition-based bounder
    };
    //! @brief Bases of the monomials
    enum BASIS_TYPE
    {
      MONOM = 0,  //!< Monomial basis
      CHEB        //!< Chebyshev basis
    };
    //! @brief Default constructor
    Options() { reset(); }
    //! @brief Assignment of the options of another class with the same fields
    template <typename OPT>
    Options&
    operator=(OPT const& opt)
    {
      BOUNDER.clear();
      for (auto const& b : opt.BOUNDER)
        BOUNDER.insert(static_cast<BOUNDER_TYPE>(b));
      BERNSTEIN_ORDER = opt.BERNSTEIN_ORDER;
      return *this;
    }
    //! @brief Reset options
    void
    reset()
    {
      BOUNDER         = {LSB};
      BERNSTEIN_ORDER = 0;
    }
    //! @brief Bounders whose bounds are intersected; the naive bounder if empty
    std::set<BOUNDER_TYPE> BOUNDER;
    //! @brief Degree of the Bernstein basis in each variable for the bounder
    //! BERNSTEIN; the degree of the polynomial in the variable if lower
    unsigned BERNSTEIN_ORDER;
    //! @brief Names of the bounders (for display)
    static const std::string BOUNDER_NAME[4];
  } options;

  //! @brief Default constructor
  SPolyBnd() {}

  /** @defgroup SPOLYBND Range bounders for sparse multivariate polynomials
   *  @{
   */
  //! @brief Bounds of the basis functions of orders 0 to <a>maxord</a> for a
  //! variable with bound <a>bndvar</a> in U arithmetic
  template <typename U>
  static std::vector<U> basis(unsigned const maxord, U const& bndvar,
                              int const BASIS);

  //! @brief Bounds of the basis functions in the variables of the polynomial
  //! with coefficient map <a>coefmon</a>, up to the degree of the polynomial
  //! in each variable, for the bounds of the variables <a>bndvar</a> in U
  //! arithmetic
  template <typename C, typename U>
  static std::map<KEY, std::vector<U>, COMP> basis(
      std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
      std::map<KEY, U, COMP> const& bndvar);

  //! @brief Naive bounder: sum of the bounds of the terms of total order
  //! <a>minord</a> or higher, for the bounds of the basis functions
  //! <a>bndbasis</a> in U arithmetic -- variables in [-1,1] if empty
  template <typename C, typename U>
  static U naive(std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
                 std::map<KEY, std::vector<U>, COMP> const& bndbasis,
                 unsigned const minord = 0);

  //! @brief Lin & Stadtherr bounder, for the bounds of the basis functions
  //! <a>bndbasis</a> in U arithmetic -- variables in [-1,1] if empty
  template <typename C, typename U>
  static U LSB(std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
               std::map<KEY, std::vector<U>, COMP> const& bndbasis);

  //! @brief Eigenvalue decomposition-based bounder, for the bounds of the
  //! basis functions <a>bndbasis</a> in U arithmetic -- variables in [-1,1] if
  //! empty
  template <typename C, typename U>
  static U eigen(std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
                 std::map<KEY, std::vector<U>, COMP> const& bndbasis);

  //! @brief Bernstein bounder at degree <a>ORDER</a> in each variable (the
  //! degree of the polynomial in the variable if lower), over the box of the
  //! first-order basis functions in <a>bndbasis</a> -- variables in [-1,1] if
  //! empty
  template <typename C, typename U>
  static U bernstein(std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
                     std::map<KEY, std::vector<U>, COMP> const& bndbasis,
                     unsigned const ORDER = 0);

  //! @brief Coefficients in the Bernstein basis of the polynomial with
  //! coefficient map <a>coefmon</a>, at degree <a>ORDER</a> in each variable
  //! (the degree of the polynomial in the variable if lower), over the box
  //! <a>range</a> of the variables -- [-1,1] for all of them if empty. The
  //! exponents of the returned monomials are the Bernstein indices; the second
  //! entry holds the Bernstein degree in each variable
  template <typename C>
  static std::pair<std::map<t_mon, C, lt_mon>, t_deg> to_bernstein(
      std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
      unsigned const ORDER = 0, t_range const& range = t_range());

  //! @brief Hull of the coefficients in <a>coefbern</a> in U arithmetic
  template <typename C, typename U>
  static U hull(std::map<t_mon, C, lt_mon> const& coefbern);

  //! @brief Intersection of the bounds from the bounders in <a>types</a> --
  //! the naive bounder if empty -- for the bounds of the basis functions
  //! <a>bndbasis</a> in U arithmetic -- variables in [-1,1] if empty
  template <typename C, typename U>
  static U bound(std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
                 std::map<KEY, std::vector<U>, COMP> const& bndbasis,
                 std::set<typename Options::BOUNDER_TYPE> const& types,
                 unsigned const BERNSTEIN_ORDER = 0);

  //! @brief Intersection of the bounds from the bounders in options.BOUNDER,
  //! for the bounds of the basis functions <a>bndbasis</a> in U arithmetic --
  //! variables in [-1,1] if empty
  template <typename C, typename U>
  U
  bound(std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
        std::map<KEY, std::vector<U>, COMP> const& bndbasis) const
  {
    return bound(coefmon, BASIS, bndbasis, options.BOUNDER,
                 options.BERNSTEIN_ORDER);
  }

  //! @brief Bound of the sparse polynomial <a>pol</a>, in its own basis, for
  //! the bounds of the variables <a>bndvar</a> in U arithmetic, from the
  //! bounders in options.BOUNDER
  template <typename U>
  U
  bound(SPoly<KEY, COMP> const& pol, std::map<KEY, U, COMP> const& bndvar) const
  {
    return bound(pol.mapmon(), pol.basis(),
                 basis(pol.mapmon(), pol.basis(), bndvar));
  }

  //! @brief Bound of the sparse polynomial <a>pol</a>, in its own basis, for
  //! variables in [-1,1], from the bounders in options.BOUNDER
  T
  bound(SPoly<KEY, COMP> const& pol) const
  {
    return bound(pol.mapmon(), pol.basis(),
                 std::map<KEY, std::vector<T>, COMP>());
  }
  /** @} */

 private:
  //! @brief Threshold on a second-order coefficient or an eigenvalue for
  //! completing the square
  static constexpr double _TOL = 1e-8;

  //! @brief Interval [-1,1] in T arithmetic
  static T const&
  _TOne()
  {
    static T const TOne = 2. * Op<T>::zeroone() - 1.;
    return TOne;
  }

  //! @brief Interval [0,1] in T arithmetic
  static T const&
  _TZeroOne()
  {
    static T const TZeroOne = Op<T>::zeroone();
    return TZeroOne;
  }

  //! @brief Check the basis
  static void
  _check(int const BASIS)
  {
    if (BASIS != Options::MONOM && BASIS != Options::CHEB)
      throw Exceptions(Exceptions::BASIS);
  }

  //! @brief Midpoint of a coefficient
  template <typename C>
  static double
  _mid(C const& coef)
  {
    if constexpr (std::is_arithmetic_v<C>)
      return coef;
    else
      return Op<C>::mid(coef);
  }

  //! @brief Bound in U arithmetic of the basis function of order <a>ord</a>,
  //! 1 or 2, in a variable in [-1,1]
  template <typename U>
  static U
  _unit(int const BASIS, unsigned const ord)
  {
    if constexpr (std::is_constructible_v<U, T const&>)
      return U(BASIS == Options::CHEB || ord % 2 ? _TOne() : _TZeroOne());
    else
      throw Exceptions(Exceptions::NOBASIS);
  }

  //! @brief Bound of the basis function of order <a>ord</a>, 1 or 2, in
  //! variable <a>var</a>: from <a>bndbasis</a>, or for a variable in [-1,1] if
  //! empty
  template <typename U>
  static U
  _bnd(std::map<KEY, std::vector<U>, COMP> const& bndbasis, KEY const& var,
       int const BASIS, unsigned const ord)
  {
    if (bndbasis.empty()) return _unit<U>(BASIS, ord);
    auto it = bndbasis.find(var);
    if (it == bndbasis.end() || it->second.size() <= ord)
      throw Exceptions(Exceptions::NOVAR);
    return it->second[ord];
  }

  //! @brief Bernstein coefficients, at their natural degrees, of the basis
  //! functions over [-1,1], per basis
  struct BernsteinCache
  {
    std::mutex mtx;
    std::vector<arma::vec> vec[2];
  };

  //! @brief Cache of the Bernstein coefficients of the basis functions over
  //! [-1,1]
  static BernsteinCache&
  _cache()
  {
    static BernsteinCache cache;
    return cache;
  }

  //! @brief Bernstein coefficients at degree n+1 of a polynomial with the
  //! Bernstein coefficients <a>src</a> at degree n
  static arma::vec _elevate(arma::vec const& src);

  //! @brief Bernstein coefficients at degree <a>target</a> of a polynomial
  //! with the Bernstein coefficients <a>src</a> at a lower degree
  static arma::vec _elevate(arma::vec const& src, unsigned const target);

  //! @brief Bernstein coefficients at degree n+1 of the product of a
  //! polynomial with the Bernstein coefficients <a>src</a> at degree n by the
  //! variable, which ranges from <a>a</a> to <a>b</a>
  static arma::vec _times_var(arma::vec const& src, double const& a,
                              double const& b);

  //! @brief Append to <a>vec</a> the Bernstein coefficients, at their natural
  //! degrees, of the basis functions up to order <a>maxdeg</a> in a variable
  //! that ranges from <a>a</a> to <a>b</a>
  static void _bernstein_basis(std::vector<arma::vec>& vec, int const BASIS,
                               unsigned const maxdeg, double const& a,
                               double const& b);
};

template <typename T, typename KEY, typename COMP>
inline const std::string SPolyBnd<T, KEY, COMP>::Options::BOUNDER_NAME[4] = {
    "NAIVE", "LSB", "BERNSTEIN", "EIGEN"};

template <typename T, typename KEY, typename COMP>
template <typename U>
inline std::vector<U>
SPolyBnd<T, KEY, COMP>::basis(unsigned const maxord, U const& bndvar,
                              int const BASIS)
{
  _check(BASIS);
  std::vector<U> bndpow;
  bndpow.reserve(maxord + 1);
  bndpow.push_back(U(1.));
  if (!maxord) return bndpow;
  bndpow.push_back(bndvar);
  if (maxord < 2) return bndpow;

  // The Chebyshev polynomials are bounded on [-1,1] only
  static double const TOLRNG = 1e2 * DBL_EPSILON;
  if (BASIS == Options::CHEB &&
      (Op<U>::l(bndvar) < -1. - TOLRNG || Op<U>::u(bndvar) > 1. + TOLRNG))
    throw Exceptions(Exceptions::RANGE);

  for (unsigned i = 2; i <= maxord; i++)
    bndpow.push_back(BASIS == Options::CHEB ? Op<U>::cheb(bndvar, i)
                                            : Op<U>::pow(bndvar, (int)i));
  return bndpow;
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline std::map<KEY, std::vector<U>, COMP>
SPolyBnd<T, KEY, COMP>::basis(std::map<t_mon, C, lt_mon> const& coefmon,
                              int const BASIS,
                              std::map<KEY, U, COMP> const& bndvar)
{
  _check(BASIS);
  t_deg degreemax;
  for (auto const& [mon, coef] : coefmon)
    for (auto const& [var, ord] : mon.expr)
      if (ord > degreemax[var]) degreemax[var] = ord;

  std::map<KEY, std::vector<U>, COMP> bndbasis;
  for (auto const& [var, deg] : degreemax)
  {
    auto it = bndvar.find(var);
    if (it == bndvar.end()) throw Exceptions(Exceptions::NOVAR);
    bndbasis.emplace(var, basis(deg, it->second, BASIS));
  }
  return bndbasis;
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline U
SPolyBnd<T, KEY, COMP>::naive(
    std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
    std::map<KEY, std::vector<U>, COMP> const& bndbasis, unsigned const minord)
{
  _check(BASIS);

  // Empty model
  if (coefmon.empty() || coefmon.rbegin()->first.tord < minord) return 0.;
  auto it = coefmon.lower_bound(t_mon(minord, std::map<KEY, unsigned, COMP>()));

  // Polynomial bounding in T arithmetic, variables in [-1,1]
  if (bndbasis.empty())
  {
    if constexpr (!std::is_constructible_v<U, T const&>)
      throw Exceptions(Exceptions::NOBASIS);
    else if (BASIS == Options::CHEB)
    {
      if constexpr (std::is_arithmetic_v<C>)
      {
        double bndcst = 0., bndcoef = 0.;
        if (!it->first.tord)
        {
          bndcst = it->second;
          ++it;
        }
        for (; it != coefmon.end(); ++it) bndcoef += std::fabs(it->second);
        return U(bndcoef * _TOne() + bndcst);
      }
      else
      {
        T bndpol = 0.;
        if (!it->first.tord)
        {
          bndpol = it->second;
          ++it;
        }
        for (; it != coefmon.end(); ++it) bndpol += it->second * _TOne();
        return U(bndpol);
      }
    }
    else
    {
      T bndpol = 0.;
      if (!it->first.tord)
      {
        bndpol = it->second;
        ++it;
      }
      for (; it != coefmon.end(); ++it)
        bndpol += it->second * (it->first.gcexp() % 2 ? _TOne() : _TZeroOne());
      return U(bndpol);
    }
  }

  // Polynomial bounding in U arithmetic
  U bndpol(0.);
  if (!it->first.tord)
  {
    bndpol = it->second;
    ++it;
  }
  for (; it != coefmon.end(); ++it)
  {
    U bndmon(1.);
    for (auto const& [var, ord] : it->first.expr)
    {
      auto itb = bndbasis.find(var);
      if (itb == bndbasis.end() || itb->second.size() <= ord)
        throw Exceptions(Exceptions::NOVAR);
      bndmon *= itb->second[ord];
    }
    bndpol += it->second * bndmon;
  }
  return bndpol;
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline U
SPolyBnd<T, KEY, COMP>::LSB(std::map<t_mon, C, lt_mon> const& coefmon,
                            int const BASIS,
                            std::map<KEY, std::vector<U>, COMP> const& bndbasis)
{
  _check(BASIS);

  // Constant or linear model
  if (coefmon.empty() || coefmon.rbegin()->first.tord < 2)
    return naive(coefmon, BASIS, bndbasis);

  // Quadratic terms in combination with linear terms
  U bndpol = coefmon.cbegin()->first.tord ? 0. : coefmon.cbegin()->second;
  auto it1 = coefmon.lower_bound(t_mon(1, std::map<KEY, unsigned, COMP>()));
  auto it2 = coefmon.lower_bound(t_mon(2, std::map<KEY, unsigned, COMP>()));
  auto it3 = coefmon.lower_bound(t_mon(3, std::map<KEY, unsigned, COMP>()));
  std::map<t_mon, C, lt_mon> coeflin;
  coeflin.insert(it1, it2);

  for (; it2 != it3; ++it2)
  {
    auto ie2 = it2->first.expr.begin();
    if (ie2->second == 1)
    {  // off-diagonal quadratic terms
      if (bndbasis.empty())
        bndpol += it2->second * _unit<U>(BASIS, 1);
      else
      {
        KEY const& var1 = ie2->first;
        KEY const& var2 = (++ie2)->first;
        bndpol += it2->second * (_bnd(bndbasis, var1, BASIS, 1) *
                                 _bnd(bndbasis, var2, BASIS, 1));
      }
      continue;
    }
    KEY const& var = ie2->first;
    t_mon explin(1, std::map<KEY, unsigned, COMP>());
    explin.expr.insert(std::make_pair(var, 1));
    it1 = coeflin.find(explin);

    // Square and linear terms in the variable together, around the midpoints
    // of their coefficients
    double const aii = _mid(it2->second);
    if (it1 != coeflin.end() && std::fabs(aii) > _TOL)
    {
      double const ai = _mid(it1->second);
      if constexpr (std::is_arithmetic_v<C>)
      {
        if (BASIS == Options::CHEB)
          bndpol += (2. * aii) * Op<U>::sqr(_bnd(bndbasis, var, BASIS, 1) +
                                            ai / (aii * 4.)) -
                    aii - ai * ai / 8. / aii;
        else
          bndpol += aii * Op<U>::sqr(_bnd(bndbasis, var, BASIS, 1) +
                                     ai / (2. * aii)) -
                    ai * ai / (aii * 4.);
      }
      else
      {
        if (BASIS == Options::CHEB)
          bndpol += (it2->second - aii) * _bnd(bndbasis, var, BASIS, 2) +
                    (it1->second - ai) * _bnd(bndbasis, var, BASIS, 1) +
                    (2. * aii) * Op<U>::sqr(_bnd(bndbasis, var, BASIS, 1) +
                                            ai / (aii * 4.)) -
                    aii - ai * ai / (8. * aii);
        else
          bndpol += (it2->second - aii) * _bnd(bndbasis, var, BASIS, 2) +
                    (it1->second - ai) * _bnd(bndbasis, var, BASIS, 1) +
                    aii * Op<U>::sqr(_bnd(bndbasis, var, BASIS, 1) +
                                     ai / (aii * 2.)) -
                    ai * ai / (aii * 4.);
      }
      coeflin.erase(it1);
    }
    else if (it1 != coeflin.end())
    {
      bndpol += it2->second * _bnd(bndbasis, var, BASIS, 2) +
                it1->second * _bnd(bndbasis, var, BASIS, 1);
      coeflin.erase(it1);
    }
    else
      bndpol += it2->second * _bnd(bndbasis, var, BASIS, 2);
  }

  // Remaining linear terms
  for (it1 = coeflin.begin(); it1 != coeflin.end(); ++it1)
  {
    auto ie1 = it1->first.expr.begin();
    bndpol += it1->second * _bnd(bndbasis, ie1->first, BASIS, 1);
  }

  // Third and higher-order terms
  if (coefmon.rbegin()->first.tord > 2)
    bndpol += naive(coefmon, BASIS, bndbasis, 3);

  return bndpol;
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline U
SPolyBnd<T, KEY, COMP>::eigen(
    std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
    std::map<KEY, std::vector<U>, COMP> const& bndbasis)
{
  _check(BASIS);

  // Constant or linear model
  if (coefmon.empty() || coefmon.rbegin()->first.tord < 2)
    return naive(coefmon, BASIS, bndbasis);

  U bndpol = coefmon.cbegin()->first.tord ? 0. : coefmon.cbegin()->second;
  auto it1 = coefmon.lower_bound(t_mon(1, std::map<KEY, unsigned, COMP>()));
  auto it2 = coefmon.lower_bound(t_mon(2, std::map<KEY, unsigned, COMP>()));
  auto it3 = coefmon.lower_bound(t_mon(3, std::map<KEY, unsigned, COMP>()));

  // Variables of the quadratic terms
  std::map<KEY, unsigned, COMP> ndxvar;
  std::vector<KEY const*> ptrvar;
  for (auto it = it2; it != it3; ++it)
    for (auto const& [var, ord] : it->first.expr)
      if (ndxvar.emplace(var, ptrvar.size()).second)
        ptrvar.push_back(&ndxvar.find(var)->first);
  unsigned const nvar = ptrvar.size();

  // Quadratic form x'Ax + a'x in the first-order basis functions, at the
  // midpoints of the coefficients; the rest of an interval coefficient
  // multiplies the bound of its term
  arma::mat Amat(nvar, nvar, arma::fill::zeros);
  arma::vec avec(nvar, arma::fill::zeros);
  std::vector<std::vector<unsigned>> adjvar(nvar);
  for (auto it = it2; it != it3; ++it)
  {
    auto ie           = it->first.expr.begin();
    double const coef = _mid(it->second);
    if (ie->second == 2)
    {  // square term: in the Chebyshev basis, T2(x) = 2x^2 - 1
      unsigned const i = ndxvar.at(ie->first);
      if (BASIS == Options::CHEB)
      {
        Amat(i, i) = 2. * coef;
        bndpol -= coef;
      }
      else
        Amat(i, i) = coef;
      if constexpr (!std::is_arithmetic_v<C>)
        bndpol += (it->second - coef) * _bnd(bndbasis, ie->first, BASIS, 2);
      continue;
    }
    KEY const& var1  = ie->first;
    KEY const& var2  = (++ie)->first;
    unsigned const i = ndxvar.at(var1), j = ndxvar.at(var2);
    Amat(i, j) = Amat(j, i) = coef / 2.;
    adjvar[i].push_back(j);
    adjvar[j].push_back(i);
    if constexpr (!std::is_arithmetic_v<C>)
    {
      if (bndbasis.empty())
        bndpol += (it->second - coef) * _unit<U>(BASIS, 1);
      else
        bndpol += (it->second - coef) * (_bnd(bndbasis, var1, BASIS, 1) *
                                         _bnd(bndbasis, var2, BASIS, 1));
    }
  }
  for (auto it = it1; it != it2; ++it)
  {
    KEY const& var = it->first.expr.begin()->first;
    auto itv       = ndxvar.find(var);
    // Linear term in a variable without a quadratic term
    if (itv == ndxvar.end())
    {
      bndpol += it->second * _bnd(bndbasis, var, BASIS, 1);
      continue;
    }
    double const coef = _mid(it->second);
    avec(itv->second) = coef;
    if constexpr (!std::is_arithmetic_v<C>)
      bndpol += (it->second - coef) * _bnd(bndbasis, var, BASIS, 1);
  }

  // One eigenvalue decomposition per block of variables coupled by the
  // bilinear terms
  std::vector<bool> seen(nvar, false);
  std::vector<unsigned> block, stack;
  for (unsigned i0 = 0; i0 < nvar; i0++)
  {
    if (seen[i0]) continue;
    block.clear();
    stack.assign(1, i0);
    seen[i0] = true;
    while (!stack.empty())
    {
      unsigned const i = stack.back();
      stack.pop_back();
      block.push_back(i);
      for (unsigned const j : adjvar[i])
        if (!seen[j])
        {
          seen[j] = true;
          stack.push_back(j);
        }
    }
    unsigned const nblk = block.size();

    arma::mat Ablk(nblk, nblk, arma::fill::none);
    for (unsigned k = 0; k < nblk; k++)
      for (unsigned l = 0; l < nblk; l++) Ablk(k, l) = Amat(block[k], block[l]);
    arma::vec Dvec;
    arma::mat Umat;
    if (!arma::eig_sym(Dvec, Umat, Ablk)) return LSB(coefmon, BASIS, bndbasis);

    // Along each eigenvector: D y^2 + l y, with y = u'x and l = u'a
    for (unsigned k = 0; k < nblk; k++)
    {
      double linaux = 0.;
      U bndaux(0.);
      for (unsigned l = 0; l < nblk; l++)
      {
        linaux += Umat(l, k) * avec(block[l]);
        bndaux += Umat(l, k) * _bnd(bndbasis, *ptrvar[block[l]], BASIS, 1);
      }
      if (std::fabs(Dvec(k)) > _TOL)
        bndpol += Dvec(k) * Op<U>::sqr(linaux / Dvec(k) / 2. + bndaux) -
                  linaux * linaux / Dvec(k) / 4.;
      else
        bndpol += linaux * bndaux + Dvec(k) * Op<U>::sqr(bndaux);
    }
  }

  // Third and higher-order terms
  if (coefmon.rbegin()->first.tord > 2)
    bndpol += naive(coefmon, BASIS, bndbasis, 3);

  return bndpol;
}

template <typename T, typename KEY, typename COMP>
inline arma::vec
SPolyBnd<T, KEY, COMP>::_elevate(arma::vec const& src)
{
  unsigned n = src.n_elem - 1;
  arma::vec dest(n + 2, arma::fill::zeros);

  // dest[i] = i/(n+1) * src[i-1] + (n+1-i)/(n+1) * src[i]
  arma::vec idx   = arma::regspace(0, n + 1);  // 0, 1, ..., n+1
  arma::vec alpha = idx / (double)(n + 1);     // weights

  // Contribution from src[i] (right term): indices 0 to n get (1-alpha) * src
  dest.head(n + 1) += (1.0 - alpha.head(n + 1)) % src;

  // Contribution from src[i-1] (left term): indices 1 to n+1 get alpha * src
  dest.tail(n + 1) += alpha.tail(n + 1) % src;

  return dest;
}

template <typename T, typename KEY, typename COMP>
inline arma::vec
SPolyBnd<T, KEY, COMP>::_elevate(arma::vec const& src, unsigned const target)
{
  arma::vec dest = src;
  while (dest.n_elem < target + 1) dest = _elevate(dest);
  return dest;
}

template <typename T, typename KEY, typename COMP>
inline arma::vec
SPolyBnd<T, KEY, COMP>::_times_var(arma::vec const& src, double const& a,
                                   double const& b)
{
  // With u in [0,1] and x = a + (b-a) u, the Bernstein coefficients of x at
  // degree 1 are (a, b): the coefficient of B_{n+1,k} in the product is
  // b * src[k-1] * k/(n+1) + a * src[k] * (n+1-k)/(n+1)
  unsigned n = src.n_elem - 1;
  arma::vec dest(n + 2, arma::fill::zeros);

  arma::vec reg1  = arma::regspace(1, n + 1);
  arma::vec term1 = src % (reg1 / (double)(n + 1));
  dest.tail(n + 1) += b * term1;

  arma::vec reg2  = arma::regspace(0, n);
  arma::vec term2 = src % ((n + 1 - reg2) / (double)(n + 1));
  dest.head(n + 1) += a * term2;

  return dest;
}

template <typename T, typename KEY, typename COMP>
inline void
SPolyBnd<T, KEY, COMP>::_bernstein_basis(std::vector<arma::vec>& vec,
                                         int const BASIS, unsigned const maxdeg,
                                         double const& a, double const& b)
{
  if (vec.size() > maxdeg) return;
  unsigned const start = vec.size();
  vec.resize(maxdeg + 1);

  // Initial conditions
  if (start == 0) vec[0] = arma::vec({1.0});
  if (start <= 1 && maxdeg >= 1) vec[1] = arma::vec({a, b});

  for (unsigned k = std::max(start, 2u); k <= maxdeg; ++k)
  {
    // Chebyshev recurrence: T_k = 2 x T_{k-1} - T_{k-2}, with T_{k-2}
    // elevated from degree k-2 to degree k
    if (BASIS == Options::CHEB)
    {
      arma::vec term1 = _times_var(vec[k - 1], a, b) * 2.0;
      arma::vec term2 = _elevate(vec[k - 2], k);
      vec[k]          = term1 - term2;
    }
    // Monomial recurrence: M_k = x M_{k-1}
    else
      vec[k] = _times_var(vec[k - 1], a, b);
  }
}

template <typename T, typename KEY, typename COMP>
template <typename C>
inline std::pair<std::map<typename SPolyBnd<T, KEY, COMP>::t_mon, C,
                          typename SPolyBnd<T, KEY, COMP>::lt_mon>,
                 typename SPolyBnd<T, KEY, COMP>::t_deg>
SPolyBnd<T, KEY, COMP>::to_bernstein(std::map<t_mon, C, lt_mon> const& coefmon,
                                     int const BASIS, unsigned const ORDER,
                                     t_range const& range)
{
  _check(BASIS);

  // Create copy of monomial-coefficient map
  std::map<t_mon, C, lt_mon> coefbern = coefmon;
  t_deg degreemax;
  if (coefbern.empty()) return std::make_pair(coefbern, degreemax);

  // 1. Determine maximum degree for each variable in the polynomial
  unsigned maxdeg = 0;
  for (auto const& term : coefbern)
    for (auto const& factor : term.first.expr)
      if (factor.second > degreemax[factor.first])
      {
        degreemax[factor.first] = factor.second;
        if (factor.second > maxdeg) maxdeg = factor.second;
      }

  // 2. Prepare basis vectors: the basis functions over [-1,1] come from the
  // cache, those over another range are computed for the range
  std::vector<arma::vec> unitbasis;
  auto unit = [&]() -> std::vector<arma::vec> const&
  {
    if (unitbasis.empty())
    {
      BernsteinCache& cache = _cache();
      std::lock_guard<std::mutex> lock(cache.mtx);
      _bernstein_basis(cache.vec[BASIS], BASIS, maxdeg, -1., 1.);
      unitbasis.assign(cache.vec[BASIS].begin(),
                       cache.vec[BASIS].begin() + maxdeg + 1);
    }
    return unitbasis;
  };

  std::map<KEY, std::vector<arma::vec>, COMP> basis_map;
  std::vector<arma::vec> varbasis;
  for (auto& [var, max_deg] : degreemax)
  {
    unsigned target_deg = (ORDER > max_deg ? ORDER : max_deg);
    auto& basis_var     = basis_map[var];
    basis_var.resize(max_deg + 1);

    std::vector<arma::vec> const* natural = nullptr;
    if (range.empty())
      natural = &unit();
    else
    {
      auto it = range.find(var);
      if (it == range.end()) throw Exceptions(Exceptions::NOVAR);
      double const& a = it->second.first;
      double const& b = it->second.second;
      if (a == -1. && b == 1.)
        natural = &unit();
      else
      {
        varbasis.clear();
        _bernstein_basis(varbasis, BASIS, max_deg, a, b);
        natural = &varbasis;
      }
    }

    // Elevate natural basis vectors to the specific target degree required
    for (unsigned k = 0; k <= max_deg; ++k)
      basis_var[k] = _elevate((*natural)[k], target_deg);

    // Update max_deg to account for elevation
    max_deg = target_deg;
  }

  // 3. Tensor Product Expansion using Sparse Map
  // We iterate variable by variable to expand the coefficients
  for (auto const& [var_id, max_deg] : degreemax)
  {
    std::map<t_mon, C, lt_mon> coefnext;
    auto const& basis_var = basis_map[var_id];

    for (auto const& [mon, val] : coefbern)
    {
      // Get degree of current variable in this monomial
      unsigned k  = 0;
      auto it_deg = mon.expr.find(var_id);
      if (it_deg != mon.expr.end()) k = it_deg->second;

      // Armadillo vector of coefficients for this basis function
      arma::vec const& b_poly = basis_var[k];

      // Distribute value
      for (unsigned j = 0; j < b_poly.n_elem; ++j)
      {
        if (b_poly[j] == 0.0) continue;

        t_mon new_mon        = mon;
        new_mon.expr[var_id] = j;         // Bernstein index, not degree
        new_mon.tord = mon.tord - k + j;  // Update total order heuristic

        // Efficient map insertion/update
        auto [it, ins] =
            coefnext.insert(std::make_pair(new_mon, val * b_poly[j]));
        if (!ins) it->second += val * b_poly[j];
      }
    }
    coefbern = std::move(coefnext);
  }

  return std::make_pair(coefbern, degreemax);
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline U
SPolyBnd<T, KEY, COMP>::hull(std::map<t_mon, C, lt_mon> const& coefbern)
{
  bool first = true;
  U bound_hull(0.);
  for (auto const& term : coefbern)
  {
    // term.second is of type C (real or interval), convertible to U
    if (first)
    {
      bound_hull = U(term.second);
      first      = false;
    }
    else
      bound_hull = Op<U>::hull(bound_hull, U(term.second));
  }
  return bound_hull;
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline U
SPolyBnd<T, KEY, COMP>::bernstein(
    std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
    std::map<KEY, std::vector<U>, COMP> const& bndbasis, unsigned const ORDER)
{
  _check(BASIS);

  // Constant or linear model
  if (coefmon.empty() || coefmon.rbegin()->first.tord < 2)
    return naive(coefmon, BASIS, bndbasis);

  // Box of the variables, from the bounds of the first-order basis functions
  t_range range;
  if (!bndbasis.empty())
    for (auto const& [mon, coef] : coefmon)
      for (auto const& [var, ord] : mon.expr)
      {
        if (range.count(var)) continue;
        auto it = bndbasis.find(var);
        if (it == bndbasis.end() || it->second.size() < 2)
          throw Exceptions(Exceptions::NOVAR);
        range.emplace(var, std::make_pair(Op<U>::l(it->second[1]),
                                          Op<U>::u(it->second[1])));
      }

  // Transform to Bernstein basis and compute the hull of the coefficients
  auto const& [coefbern, degreemax] =
      to_bernstein(coefmon, BASIS, ORDER, range);
  return hull<C, U>(coefbern);
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline U
SPolyBnd<T, KEY, COMP>::bound(
    std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
    std::map<KEY, std::vector<U>, COMP> const& bndbasis,
    std::set<typename Options::BOUNDER_TYPE> const& types,
    unsigned const BERNSTEIN_ORDER)
{
  if (types.empty()) return naive(coefmon, BASIS, bndbasis);

  auto bound1 = [&](typename Options::BOUNDER_TYPE const type) -> U
  {
    switch (type)
    {
      case Options::LSB:
        return LSB(coefmon, BASIS, bndbasis);
      case Options::BERNSTEIN:
        return bernstein(coefmon, BASIS, bndbasis, BERNSTEIN_ORDER);
      case Options::EIGEN:
        return eigen(coefmon, BASIS, bndbasis);
      case Options::NAIVE:
      default:
        return naive(coefmon, BASIS, bndbasis);
    }
  };

  // The first bound stands when an intersection comes out empty, which
  // round-off only can cause
  auto it  = types.begin();
  U bndpol = bound1(*it);
  for (++it; it != types.end(); ++it)
  {
    U bndinter;
    if (Op<U>::inter(bndinter, bndpol, bound1(*it))) bndpol = bndinter;
  }
  return bndpol;
}

}  // namespace mc

#endif
