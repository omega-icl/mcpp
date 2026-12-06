// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

/*!
\page page_SPOLYBND Range Bounders and Relaxations for Sparse Polynomials
\author Benoit Chachuat
\date 2026
\bug No known bugs.

The class mc::SPolyBnd provides range bounders for multivariate polynomials in
sparse format, that is, for maps from monomials (mc::SMon) to coefficients. The
monomials are read either in the monomial (power) basis or in the Chebyshev
basis. The same bounders serve the sparse polynomials (mc::SPoly) and the
polynomial part of the sparse polynomial models (mc::SCModel, mc::SICModel).

The class also holds the polyhedral relaxations of these polynomials, with or
without a remainder: \ref sec_SPOLYBND_relax.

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
The class needs no library: the eigenvalue decompositions -- of the bounder
<tt>EIGEN</tt>, and of the quadratic forms of \ref sec_SPOLYBND_relax -- are
Armadillo's where MC++ is compiled with it (<tt>MC__USE_ARMADILLO</tt>), and
are computed by cyclic Jacobi rotations otherwise.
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

The Bernstein bounder is the hull of the coefficients that
mc::SPolyBnd::to_bernstein returns: all of them, one per point of the grid of
the Bernstein indices, and those equal to zero too. A variable whose range is
a point is taken at that point.


\section sec_SPOLYBND_relax How do I relax a sparse polynomial by linear cuts?

Three relaxations are available, for a polynomial and for a function within a
remainder of a polynomial, as a polynomial model is. They append cuts to a
polyhedral image (mc::PolImg, \ref page_POLYHEDRAL), whose header
<tt>polimage.hpp</tt> the caller includes -- <tt>spolybnd.hpp</tt> does not,
so that the polynomial models need neither the DAG nor the images. The
external operations of mc::FFEXTERN and mc::FFSPoly are made of the first; the
second and the third are those of the polynomial models in CANON.

<b>Bernstein corner cuts.</b> From the coefficients of the polynomial in the
Bernstein basis over the box of its variables, mc::SPolyBnd::bernstein_cuts
gives two cuts per vertex of the box: the tangent plane of the polynomial at
the vertex, shifted down and up so as to enclose the control points. The cuts
are in the variables scaled to \f$[0,1]\f$ over the box and in the value of
the polynomial; mc::SPolyBnd::add_bernstein_cuts appends them to an image with
the scaled variables as its only auxiliaries, shifted by the bounds of a
remainder. The number of coefficients and of cuts is exponential in the number
of variables of the polynomial. For the polynomial <a>P</a> above:

\code
      #include "polimage.hpp"
      typedef mc::PolVar<I> PV;

      mc::FFGraph DAG;
      std::vector<mc::FFVar> V = DAG.add_vars( 2 );
      mc::PolImg<I> IMG;
      std::vector<PV> PX{ PV( &IMG, V[0], I(-1.,2.) ),
                          PV( &IMG, V[1], I(0.,1.) ) };

      // Bernstein coefficients over the box, and the corner cuts
      SPB::t_range range{ {0, {-1.,2.}}, {1, {0.,1.}} };
      auto [coefbern, degmax] =
        SPB::to_bernstein( P.mapmon(), P.basis(), 0, range );
      std::vector<std::vector<double>> slopes;
      std::vector<double> shifts;
      SPB::bernstein_cuts( coefbern, degmax, slopes, shifts );

      // Polyhedral variable of the polynomial, and its cuts in the image
      PV PZ;
      PZ.set( &IMG, SPB::hull<double,I>( coefbern ), true );
      std::map<unsigned,PV> scaled;
      SPB::add_bernstein_cuts( &IMG, nullptr, PZ, I(0.), degmax,
                               [&]( unsigned i ) -> PV const& { return PX[i]; },
                               scaled, slopes, shifts );
\endcode

The map <a>scaled</a> holds the scaled variables of the image: a second
polynomial in the same variables takes them from it.

<b>Cuts linear in the monomials.</b> mc::SPolyBnd::monomials gives the
monomials of a polynomial in an arithmetic -- in a DAG, with <a>U</a> =
mc::FFVar, as expressions that the polynomials in the same variables share --
and mc::SPolyBnd::add_monomial_cuts appends the cuts that tie the value of the
polynomial to the polyhedral variables of its monomials: an equality, or two
inequalities with a remainder. The relaxation of the monomials themselves is
that of their expressions in the image:

\code
      // Monomials as DAG expressions, and their polyhedral variables
      std::map<unsigned,mc::FFVar> Vmap{ {0,V[0]}, {1,V[1]} };
      std::map<mc::SMon<>,mc::FFVar,mc::lt_SMon<>> mon;
      SPB::monomials( P.mapmon(), P.basis(), Vmap, mon );
      std::vector<mc::FFVar> vMon;
      for( auto const& [m,F] : mon ) vMon.push_back( F );
      std::vector<PV> pMon;
      DAG.eval( vMon, pMon, V, PX );
      std::map<mc::SMon<>,PV,mc::lt_SMon<>> polmon;
      unsigned k = 0;
      for( auto const& [m,F] : mon ) polmon[m] = pMon[k++];

      // Polyhedral variable of the polynomial, its cut, those of the monomials
      PV PY;
      PY.set( &IMG, bnd.bound( P, box ), true );
      SPB::add_monomial_cuts( &IMG, nullptr, PY, I(0.), P.mapmon(), polmon );
      IMG.generate_cuts( pMon );
\endcode

No DAG is needed for this: mc::SPolyBnd::add_monomial_variables appends the
variables of the monomials to the image with the cuts of their basis functions
and products, from the polyhedral variables of the variables, and fills the
map that mc::SPolyBnd::add_monomial_cuts and add_quadratic_cuts take. The basis
functions and the partial products of the chains are entered in the map under
their own monomials, so that polynomials given one after the other share them:

\code
      std::map<unsigned,PV> PXmap{ {0,PX[0]}, {1,PX[1]} };
      std::map<mc::SMon<>,PV,mc::lt_SMon<>> polmon;
      SPB::add_monomial_variables( &IMG, P.mapmon(), P.basis(), PXmap, polmon );
      SPB::add_monomial_cuts( &IMG, nullptr, PY, I(0.), P.mapmon(), polmon );
\endcode

The cuts of a power or of a Chebyshev polynomial are those of the operations
of a DAG (mc::PolImg::append_cuts_IPOW, append_cuts_CHEB), always linear: the
option <tt>ALLOW_NLIN</tt> of the image, which leaves an operation of a DAG to
a solver, does not apply where no operation names the function. A Chebyshev
polynomial of a variable that does not range over \f$[-1,1]\f$ comes from its
recurrence. With the argument
<a>relax</a> off, the monomials of order two or more are auxiliary variables
with their ranges and no cut, for the equalities of quadratic forms to define.

An auxiliary variable lasts as long as the cuts of the image, and holds no
breakpoints. A program that refines a relaxation with breakpoints on the
monomials, from an image to the next, gives them variables of a DAG instead,
through a last argument that makes the variable of a monomial from its range
(mc::PolVar::add_breakpt then applies to it):

\code
      std::map<mc::SMon<>,mc::FFVar,mc::lt_SMon<>> dagmon;
      auto newvar = [&]( mc::SMon<> const& mon, I const& rng )
      { auto it = dagmon.find( mon );
        if( it == dagmon.end() )
          it = dagmon.emplace( mon, mc::FFVar( &DAG ) ).first;
        return PV( &IMG, it->second, rng ); };
      SPB::add_monomial_variables( &IMG, P.mapmon(), P.basis(), PXmap, polmon,
                                   SPB::BILINEAR, true, newvar );
\endcode

The product of the basis functions of a monomial is a chain of binary
products, relaxed by bilinear envelopes one after the other over any ranges,
or -- with the last argument <tt>SPB::MULTILINEAR</tt> of
mc::SPolyBnd::monomials -- one product operation, relaxed by the envelopes of
the multilinear term: one cut per sign vector, which the image has for ranges
centred at zero, as those of the Chebyshev polynomials of variables in
\f$[-1,1]\f$; for other ranges the image relaxes the operation as a chain of
binary products with auxiliary variables (mc::PolImg::append_cuts_PROD). Over
ranges centred at zero the chain encloses a monomial as tightly as the
envelopes do, with an auxiliary variable for each partial product in place of
a number of cuts that doubles with each basis function.

<b>Cuts for quadratic forms in the monomials.</b> A polynomial may be written
as a quadratic form in a vector of its monomials -- mc::SQuad (\ref
page_SQUAD) finds such forms, with a short vector -- that is, a map from pairs
of pointers to
monomials to coefficients, the constant monomial standing for the linear and
constant terms. mc::SPolyBnd::add_quadratic_cuts appends the cuts that tie the
value of a function, within a remainder, to such a form, or that compare a
form with zero. A product of two monomials is a quadratic term of the cut
where the image keeps such terms (its options <tt>AGGREG_LQ</tt> and
<tt>ALLOW_QUAD</tt>), or else an auxiliary variable with the cuts of a square
or of a bilinear term, which the forms of an image share. With the option
<tt>DCCUTS</tt> of mc::SPolyBnd::QuadOptions, each separable part of a form
(mc::SPolyBnd::separate) is given a variable and is decomposed by the
eigenvalues of its matrix (mc::SPolyBnd::factorize) into a combination of
squares of linear terms in the monomials, each with the cuts of a square.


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
<TR><TH><tt>5</tt> <TD>No variable for a monomial of the polynomial
<TR><TH><tt>6</tt> <TD>Cuts whose size does not match the variables
<TR><TH><tt>-33</tt> <TD>Internal error
</TABLE>

Further exceptions may be thrown by the template parameter classes.
*/

#ifndef MC__SPOLYBND_H
#define MC__SPOLYBND_H

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <list>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// The eigenvalue decompositions are Armadillo's where MC++ is compiled with
// it, and by Jacobi rotations otherwise: nothing else here needs a library
#ifdef MC__USE_ARMADILLO
#include <armadillo>
#endif

#include "mcop.hpp"
#include "smon.hpp"
#include "spoly.hpp"

namespace mc
{

// The polyhedral images are defined in polimage.hpp, which is not included
// here: the polynomial models include this header and need neither the DAG
// nor the images. The relaxations below need polimage.hpp where they are
// called
class FFOp;
template <typename T>
class PolImg;
template <typename T>
class PolVar;
template <typename T>
class PolCut;

//! @brief C++ class for range bounders and polyhedral relaxations of sparse
//! multivariate polynomials
////////////////////////////////////////////////////////////////////////
//! mc::SPolyBnd is a C++ class for bounding the range of multivariate
//! polynomials in sparse format, in the monomial or the Chebyshev basis, and
//! for their relaxations in a polyhedral image. See \ref page_SPOLYBND.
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
  //! @brief Sparse polynomials that the class bounds and relaxes: a basis
  //! argument is one of their bases, t_spoly::Options::MONOM or
  //! t_spoly::Options::CHEB
  typedef SPoly<KEY, COMP> t_spoly;

  //! @brief Products of the basis functions in a monomial (see monomial)
  enum PRODUCT_TYPE
  {
    BILINEAR = 0,  //!< Chain of binary products: bilinear envelopes, one
                   //!< after the other, in a polyhedral image
    MULTILINEAR    //!< One product of all the basis functions: in a
                   //!< polyhedral image, the envelopes of the multilinear
                   //!< term for ranges centred at zero, a chain otherwise
  };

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
      NOMON,          //!< No variable for a monomial of the polynomial
      SIZE,           //!< Cuts whose size does not match the variables
      IMAGE,          //!< Variable made for a monomial that is not in the
                      //!< polyhedral image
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
        case NOMON:
          return "mc::SPolyBnd\t No variable for a monomial of the polynomial";
        case SIZE:
          return "mc::SPolyBnd\t Cuts whose size does not match the variables";
        case IMAGE:
          return "mc::SPolyBnd\t Variable made for a monomial that is not in "
                 "the polyhedral image";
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
  //! entry holds the Bernstein degree in each variable. All the coefficients
  //! are returned, those equal to zero too: one per point of the grid of the
  //! indices. A variable whose range is a point is taken at that point: it
  //! is not a variable of the result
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

  /** @defgroup SPOLYREL Polyhedral relaxations of sparse multivariate
   * polynomials
   *  @{
   */
  //! @brief Corner cuts of the polynomial with the coefficients
  //! <a>coefbern</a> in the Bernstein basis at the degrees <a>degmax</a>, as
  //! to_bernstein returns them: two cuts per vertex of the box of its
  //! variables, the tangent plane of the polynomial at the vertex shifted up
  //! and down to enclose the control points. With u the variables scaled to
  //! [0,1] over the box, in the order of <a>degmax</a>, and z the value of the
  //! polynomial, cut k reads slopes[k][0] u_0 + ... + slopes[k][n-1]
  //! u_{n-1} + slopes[k][n] z <= shifts[k]. For interval coefficients the
  //! planes are those of the midpoints and the cuts enclose all the
  //! polynomials. No cut for a polynomial without a variable
  template <typename C>
  static void bernstein_cuts(std::map<t_mon, C, lt_mon> const& coefbern,
                             t_deg const& degmax,
                             std::vector<std::vector<double>>& slopes,
                             std::vector<double>& shifts);

  //! @brief Append to the polyhedral image <a>img</a> the cuts <a>slopes</a>,
  //! <a>shifts</a> from bernstein_cuts for the polyhedral variable <a>Res</a>
  //! of a function within <a>rem</a> of the polynomial with the degrees
  //! <a>degmax</a>. <a>getvar</a> gives the polyhedral variable of a variable
  //! of the polynomial. <a>scaled</a> holds the auxiliary variables in [0,1]
  //! for the scaled variables: those missing are added to the image with the
  //! equality that defines them, so that one map serves the polynomials of an
  //! image in the same variables
  template <typename GETVAR>
  static void add_bernstein_cuts(PolImg<T>* img, FFOp const* pOp,
                                 PolVar<T> const& Res, T const& rem,
                                 t_deg const& degmax, GETVAR const& getvar,
                                 std::map<KEY, PolVar<T>, COMP>& scaled,
                                 std::vector<std::vector<double>> const& slopes,
                                 std::vector<double> const& shifts);

  //! @brief Monomial <a>mon</a> in U arithmetic: the product of the basis
  //! functions of the variables <a>var</a>. In the Chebyshev basis the basis
  //! functions are Chebyshev operations, or come from their recurrence if
  //! <a>expand</a>. The product of several basis functions is a chain of
  //! binary products (BILINEAR) or a single product of all of them
  //! (MULTILINEAR): in a DAG (U = mc::FFVar) the first is relaxed by
  //! bilinear envelopes one after the other, over any ranges, and the second
  //! by the envelopes of the multilinear term, which a polyhedral image has
  //! for ranges centred at zero -- those of the Chebyshev polynomials of
  //! variables in [-1,1] -- and as a chain with auxiliary variables for
  //! other ranges
  template <typename U>
  static U monomial(t_mon const& mon, int const BASIS,
                    std::map<KEY, U, COMP> const& var,
                    bool const expand = false, int const product = BILINEAR);

  //! @brief Add to <a>mapmon</a> the monomials of the polynomial with
  //! coefficient map <a>coefmon</a> that it does not hold yet, the constant
  //! one aside, in U arithmetic (see monomial). One map serves several
  //! polynomials in the same variables: in a DAG (U = mc::FFVar), their
  //! monomials are shared
  template <typename C, typename U>
  static void monomials(std::map<t_mon, C, lt_mon> const& coefmon,
                        int const BASIS, std::map<KEY, U, COMP> const& var,
                        std::map<t_mon, U, lt_mon>& mapmon,
                        bool const expand = false,
                        int const product = BILINEAR);

  //! @brief Append to the polyhedral image <a>img</a> the cuts that enclose
  //! the polyhedral variable <a>Res</a> of a function within <a>rem</a> of the
  //! polynomial with coefficient map <a>coefmon</a>, linear in the polyhedral
  //! variables <a>mapmon</a> of its monomials: an equality where the bounds of
  //! <a>rem</a> are equal, two inequalities otherwise. The relaxation of the
  //! monomials themselves is left to the image
  static void add_monomial_cuts(
      PolImg<T>* img, FFOp const* pOp, PolVar<T> const& Res, T const& rem,
      std::map<t_mon, double, lt_mon> const& coefmon,
      std::map<t_mon, PolVar<T>, lt_mon> const& mapmon);

  //! @brief Range of the monomial <a>mon</a> for the ranges <a>rng</a> of
  //! the variables: the product of the ranges of its basis functions -- for
  //! a Chebyshev polynomial, its range over a variable within [-1,1], and
  //! the bound of its recurrence otherwise
  static T monomial_range(t_mon const& mon, int const BASIS,
                          std::map<KEY, T, COMP> const& rng);

  //! @brief Append to the polyhedral image <a>img</a> the polyhedral
  //! variables of the monomials of the polynomial with coefficient map
  //! <a>coefmon</a> that <a>mapmon</a> does not hold yet, the constant one
  //! aside, for the polyhedral variables <a>var</a> of the variables: no
  //! operation of a DAG is needed. A monomial of order one is its variable.
  //! With <a>relax</a>, a monomial is the product of the basis functions of
  //! its variables, each an auxiliary variable with its cuts: a power; a
  //! Chebyshev polynomial for a variable that ranges over [-1,1], and its
  //! recurrence for another. These cuts are linear whatever
  //! options.ALLOW_NLIN of the image (mc::PolImg::append_cuts_IPOW,
  //! append_cuts_CHEB). The product is a chain of binary products in the
  //! order of the variables, with an auxiliary variable for each partial
  //! product (BILINEAR), or one auxiliary variable with the envelopes of the
  //! multilinear term where three basis functions or more are not at a point
  //! and all have ranges centred at zero (MULTILINEAR, a chain otherwise).
  //! The basis functions and the partial products are entered in
  //! <a>mapmon</a> under their own monomials, so that the monomials of one
  //! map share them, whichever polynomials they come from. Without
  //! <a>relax</a>, a monomial of order two or more is an auxiliary variable
  //! with its range (monomial_range) and no cut, for equalities between
  //! products of monomials to define (see add_quadratic_cuts)
  template <typename C>
  static void add_monomial_variables(PolImg<T>* img,
                                     std::map<t_mon, C, lt_mon> const& coefmon,
                                     int const BASIS,
                                     std::map<KEY, PolVar<T>, COMP> const& var,
                                     std::map<t_mon, PolVar<T>, lt_mon>& mapmon,
                                     int const product = BILINEAR,
                                     bool const relax  = true);

  //! @brief The same for a set of monomials, e.g. the vector of monomials of
  //! quadratic forms (mc::SQuad::SetMon)
  static void add_monomial_variables(PolImg<T>* img,
                                     std::set<t_mon, lt_mon> const& setmon,
                                     int const BASIS,
                                     std::map<KEY, PolVar<T>, COMP> const& var,
                                     std::map<t_mon, PolVar<T>, lt_mon>& mapmon,
                                     int const product = BILINEAR,
                                     bool const relax  = true);

  //! @brief The same, with the variables of the monomials of order two or
  //! more, their basis functions and partial products included, made by
  //! <a>newvar</a> in place of auxiliary variables:
  //! <tt>PolVar<T> newvar(t_mon const& mon, T const& range)</tt> returns the
  //! variable of the image <a>img</a> for the monomial <a>mon</a>, with that
  //! range. A program gives the monomials variables of a DAG this way: they
  //! keep their identity and their breakpoints (mc::PolVar::add_breakpt) from
  //! an image to the next, which auxiliary variables do not. The
  //! intermediate variables of the recurrence of a Chebyshev polynomial
  //! remain auxiliary
  template <typename C, typename NEWVAR>
  static void add_monomial_variables(PolImg<T>* img,
                                     std::map<t_mon, C, lt_mon> const& coefmon,
                                     int const BASIS,
                                     std::map<KEY, PolVar<T>, COMP> const& var,
                                     std::map<t_mon, PolVar<T>, lt_mon>& mapmon,
                                     int const product, bool const relax,
                                     NEWVAR const& newvar);

  //! @brief The same for a set of monomials
  template <typename NEWVAR>
  static void add_monomial_variables(PolImg<T>* img,
                                     std::set<t_mon, lt_mon> const& setmon,
                                     int const BASIS,
                                     std::map<KEY, PolVar<T>, COMP> const& var,
                                     std::map<t_mon, PolVar<T>, lt_mon>& mapmon,
                                     int const product, bool const relax,
                                     NEWVAR const& newvar);

  //! @brief Options of the cuts for quadratic forms in the monomials
  struct QuadOptions
  {
    //! @brief Constructor
    QuadOptions() { reset(); }
    //! @brief Reset the options to their default values
    void
    reset()
    {
      DCCUTS     = false;
      DCTOL      = 1e-12;
      DCMAXRATIO = 10.;
      INF        = 1e30;
    }
    //! @brief Whether each separable part of a form with several terms is
    //! given a variable and decomposed, by the eigenvalues of its matrix,
    //! into a combination of squares of linear terms in the monomials
    //! (difference of convex terms)
    bool DCCUTS;
    //! @brief Eigenvalue below which, relative to the largest one in
    //! magnitude, a square gets no variable: its range goes into the
    //! right-hand side
    double DCTOL;
    //! @brief Width of a square above which, relative to the width of the
    //! part, the part is not decomposed
    double DCMAXRATIO;
    //! @brief Bound taken as infinite
    double INF;
  };

  //! @brief Separable parts of the quadratic form <a>mat</a> in the
  //! monomials: the terms that share a monomial, the constant one aside, are
  //! in the same part. A form maps pairs of pointers to monomials to
  //! coefficients, a pointer to the constant monomial for a linear or
  //! constant term (the forms of mc::SQuad)
  template <typename FORM>
  static std::list<FORM> separate(FORM const& mat);

  //! @brief Eigenvalue decomposition of the quadratic form <a>mat</a>: its
  //! eigenvalues, each with the linear combination of the monomials whose
  //! square it multiplies; empty if the decomposition fails
  template <typename FORM>
  static std::multimap<double, std::map<t_mon, double, lt_mon>> factorize(
      FORM const& mat);

  //! @brief Add the terms of the quadratic form <a>mat</a> in the monomials
  //! to the cuts <a>cut1</a> and <a>cut2</a> of the polyhedral image
  //! <a>img</a> -- those that are not null: the constant goes to their
  //! right-hand sides, a monomial is its polyhedral variable in
  //! <a>mapmon</a>, and a product of two monomials is a quadratic term of the
  //! cuts where the image keeps such terms (its options AGGREG_LQ and
  //! ALLOW_QUAD), or else an auxiliary variable with the cuts of a square or
  //! of a bilinear term, kept in <a>mapprod</a> for the other forms of the
  //! image. With opt.DCCUTS, see QuadOptions
  template <typename FORM>
  static void add_quadratic_terms(
      PolImg<T>* img, FFOp const* pOp, FORM const& mat,
      std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
      std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
          mapprod,
      PolCut<T>* cut1, PolCut<T>* cut2 = nullptr,
      QuadOptions const& opt = QuadOptions());

  //! @brief Append to the polyhedral image <a>img</a> the cuts that enclose
  //! the polyhedral variable <a>Res</a> of a function within <a>rem</a> of
  //! the quadratic form <a>mat</a> in the monomials: an equality where the
  //! bounds of <a>rem</a> are equal, two inequalities otherwise (see
  //! add_quadratic_terms)
  template <typename FORM>
  static void add_quadratic_cuts(
      PolImg<T>* img, FFOp const* pOp, PolVar<T> const& Res, T const& rem,
      FORM const& mat, std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
      std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
          mapprod,
      QuadOptions const& opt = QuadOptions());

  //! @brief Append to the polyhedral image <a>img</a> the cut that compares
  //! the quadratic form <a>mat</a> in the monomials with zero: <a>type</a>
  //! is mc::PolCut<T>::EQ, LE or GE (see add_quadratic_terms)
  template <typename FORM>
  static void add_quadratic_cuts(
      PolImg<T>* img, FFOp const* pOp, int const type, FORM const& mat,
      std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
      std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
          mapprod,
      QuadOptions const& opt = QuadOptions());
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
    if (BASIS != t_spoly::Options::MONOM && BASIS != t_spoly::Options::CHEB)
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

  //! @brief Lower bound of a coefficient
  template <typename C>
  static double
  _lo(C const& coef)
  {
    if constexpr (std::is_arithmetic_v<C>)
      return coef;
    else
      return Op<C>::l(coef);
  }

  //! @brief Upper bound of a coefficient
  template <typename C>
  static double
  _up(C const& coef)
  {
    if constexpr (std::is_arithmetic_v<C>)
      return coef;
    else
      return Op<C>::u(coef);
  }

  //! @brief Polyhedral variable of a monomial
  static PolVar<T> const&
  _monvar(std::map<t_mon, PolVar<T>, lt_mon> const& mapmon, t_mon const& mon)
  {
    auto it = mapmon.find(mon);
    if (it == mapmon.end()) throw Exceptions(Exceptions::NOMON);
    return it->second;
  }

  //! @brief Range of the basis function of order <a>ord</a> for a
  //! variable with range <a>x</a> (see monomial_range)
  static T _basis_range(T const& x, unsigned const ord, int const BASIS);

  //! @brief Polyhedral variable of the basis function of order <a>ord</a>
  //! in variable <a>key</a>, appended to the image with its cuts and entered
  //! in <a>mapmon</a> if it is not there (see add_monomial_variables)
  template <typename NEWVAR>
  static PolVar<T> const& _add_basis_variable(
      PolImg<T>* img, KEY const& key, unsigned const ord, int const BASIS,
      std::map<KEY, PolVar<T>, COMP> const& var,
      std::map<t_mon, PolVar<T>, lt_mon>& mapmon, NEWVAR const& newvar);

  //! @brief Polyhedral variable of the monomial <a>mon</a>, appended to the
  //! image and entered in <a>mapmon</a> if it is not there (see
  //! add_monomial_variables)
  template <typename NEWVAR>
  static void _add_monomial_variable(PolImg<T>* img, t_mon const& mon,
                                     int const BASIS,
                                     std::map<KEY, PolVar<T>, COMP> const& var,
                                     std::map<KEY, T, COMP> const& rng,
                                     std::map<t_mon, PolVar<T>, lt_mon>& mapmon,
                                     int const product, bool const relax,
                                     NEWVAR const& newvar);

  //! @brief Variable of the monomial <a>mon</a> with range <a>range</a> made
  //! by <a>newvar</a>, which must be in the image <a>img</a>
  template <typename NEWVAR>
  static PolVar<T>
  _new_variable(PolImg<T>* img, t_mon const& mon, T const& range,
                NEWVAR const& newvar)
  {
    PolVar<T> R = newvar(mon, range);
    if (R.image() != img) throw Exceptions(Exceptions::IMAGE);
    return R;
  }

  //! @brief Monomial in U arithmetic, with the Chebyshev polynomials already
  //! computed by their recurrence in <a>recur</a>
  template <typename U>
  static U _monomial(t_mon const& mon, int const BASIS,
                     std::map<KEY, U, COMP> const& var, bool const expand,
                     int const product,
                     std::map<KEY, std::vector<U>, COMP>& recur);

  //! @brief Terms of a quadratic form added to cuts, without decomposition
  template <typename FORM>
  static void _add_quadratic_terms(
      PolImg<T>* img, FORM const& mat,
      std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
      std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
          mapprod,
      PolCut<T>* cut1, PolCut<T>* cut2);

  //! @brief Range of a quadratic form from those of its monomials
  template <typename FORM>
  static T _range_quadratic(FORM const& mat,
                            std::map<t_mon, PolVar<T>, lt_mon> const& mapmon);

  //! @brief Range of a linear combination of monomials
  static T _range_linear(std::map<t_mon, double, lt_mon> const& lin,
                         std::map<t_mon, PolVar<T>, lt_mon> const& mapmon);

  //! @brief Bound in U arithmetic of the basis function of order <a>ord</a>,
  //! 1 or 2, in a variable in [-1,1]
  template <typename U>
  static U
  _unit(int const BASIS, unsigned const ord)
  {
    if constexpr (std::is_constructible_v<U, T const&>)
      return U(BASIS == t_spoly::Options::CHEB || ord % 2 ? _TOne()
                                                          : _TZeroOne());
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
    std::vector<std::vector<double>> vec[2];
  };

  //! @brief Cache of the Bernstein coefficients of the basis functions over
  //! [-1,1]
  static BernsteinCache&
  _cache()
  {
    static BernsteinCache cache;
    return cache;
  }

  //! @brief Value at <a>x</a> of the basis function of order <a>ord</a>
  static double
  _basis_value(int const BASIS, unsigned const ord, double const& x)
  {
    if (!ord) return 1.;
    if (BASIS != t_spoly::Options::CHEB) return std::pow(x, (int)ord);
    // Chebyshev recurrence: T_k = 2 x T_{k-1} - T_{k-2}
    double Tkm1 = 1., Tk = x;
    for (unsigned k = 2; k <= ord; ++k)
    {
      double const Tkp1 = 2. * x * Tk - Tkm1;
      Tkm1              = Tk;
      Tk                = Tkp1;
    }
    return Tk;
  }

  //! @brief Bernstein coefficients at degree n+1 of a polynomial with the
  //! Bernstein coefficients <a>src</a> at degree n
  static std::vector<double> _elevate(std::vector<double> const& src);

  //! @brief Bernstein coefficients at degree <a>target</a> of a polynomial
  //! with the Bernstein coefficients <a>src</a> at a lower degree
  static std::vector<double> _elevate(std::vector<double> const& src,
                                      unsigned const target);

  //! @brief Bernstein coefficients at degree n+1 of the product of a
  //! polynomial with the Bernstein coefficients <a>src</a> at degree n by the
  //! variable, which ranges from <a>a</a> to <a>b</a>
  static std::vector<double> _times_var(std::vector<double> const& src,
                                        double const& a, double const& b);

  //! @brief Append to <a>vec</a> the Bernstein coefficients, at their natural
  //! degrees, of the basis functions up to order <a>maxdeg</a> in a variable
  //! that ranges from <a>a</a> to <a>b</a>
  static void _bernstein_basis(std::vector<std::vector<double>>& vec,
                               int const BASIS, unsigned const maxdeg,
                               double const& a, double const& b);

  //! @brief Eigenvalues <a>D</a>, in ascending order, and orthonormal
  //! eigenvectors -- eigenvector k in <a>U</a>[i*n+k], i = 0,...,n-1 -- of
  //! the symmetric matrix <a>A</a> of size <a>n</a>, entry (i,j) in
  //! A[i*n+j]: Armadillo's eig_sym where MC++ is compiled with Armadillo
  //! (MC__USE_ARMADILLO), cyclic Jacobi rotations otherwise. Returns false if
  //! the decomposition failed
  static bool _eigsym(unsigned const n, std::vector<double> const& A,
                      std::vector<double>& D, std::vector<double>& U);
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
  if (BASIS == t_spoly::Options::CHEB &&
      (Op<U>::l(bndvar) < -1. - TOLRNG || Op<U>::u(bndvar) > 1. + TOLRNG))
    throw Exceptions(Exceptions::RANGE);

  for (unsigned i = 2; i <= maxord; i++)
    bndpow.push_back(BASIS == t_spoly::Options::CHEB
                         ? Op<U>::cheb(bndvar, i)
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
    else if (BASIS == t_spoly::Options::CHEB)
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
        if (BASIS == t_spoly::Options::CHEB)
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
        if (BASIS == t_spoly::Options::CHEB)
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
  std::vector<double> Amat(nvar * nvar, 0.), avec(nvar, 0.);
  std::vector<std::vector<unsigned>> adjvar(nvar);
  for (auto it = it2; it != it3; ++it)
  {
    auto ie           = it->first.expr.begin();
    double const coef = _mid(it->second);
    if (ie->second == 2)
    {  // square term: in the Chebyshev basis, T2(x) = 2x^2 - 1
      unsigned const i = ndxvar.at(ie->first);
      if (BASIS == t_spoly::Options::CHEB)
      {
        Amat[i * nvar + i] = 2. * coef;
        bndpol -= coef;
      }
      else
        Amat[i * nvar + i] = coef;
      if constexpr (!std::is_arithmetic_v<C>)
        bndpol += (it->second - coef) * _bnd(bndbasis, ie->first, BASIS, 2);
      continue;
    }
    KEY const& var1  = ie->first;
    KEY const& var2  = (++ie)->first;
    unsigned const i = ndxvar.at(var1), j = ndxvar.at(var2);
    Amat[i * nvar + j] = Amat[j * nvar + i] = coef / 2.;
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
    avec[itv->second] = coef;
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

    std::vector<double> Ablk(nblk * nblk), Dvec, Umat;
    for (unsigned k = 0; k < nblk; k++)
      for (unsigned l = 0; l < nblk; l++)
        Ablk[k * nblk + l] = Amat[block[k] * nvar + block[l]];
    if (!_eigsym(nblk, Ablk, Dvec, Umat)) return LSB(coefmon, BASIS, bndbasis);

    // Along each eigenvector: D y^2 + l y, with y = u'x and l = u'a
    for (unsigned k = 0; k < nblk; k++)
    {
      double linaux = 0.;
      U bndaux(0.);
      for (unsigned l = 0; l < nblk; l++)
      {
        linaux += Umat[l * nblk + k] * avec[block[l]];
        bndaux +=
            Umat[l * nblk + k] * _bnd(bndbasis, *ptrvar[block[l]], BASIS, 1);
      }
      if (std::fabs(Dvec[k]) > _TOL)
        bndpol += Dvec[k] * Op<U>::sqr(linaux / Dvec[k] / 2. + bndaux) -
                  linaux * linaux / Dvec[k] / 4.;
      else
        bndpol += linaux * bndaux + Dvec[k] * Op<U>::sqr(bndaux);
    }
  }

  // Third and higher-order terms
  if (coefmon.rbegin()->first.tord > 2)
    bndpol += naive(coefmon, BASIS, bndbasis, 3);

  return bndpol;
}

template <typename T, typename KEY, typename COMP>
inline bool
SPolyBnd<T, KEY, COMP>::_eigsym(unsigned const n, std::vector<double> const& A,
                                std::vector<double>& D, std::vector<double>& U)
{
  D.assign(n, 0.);
  U.assign(n * n, 0.);
  if (!n) return true;

#ifdef MC__USE_ARMADILLO
  arma::mat Amat(n, n, arma::fill::none);
  for (unsigned i = 0; i < n; i++)
    for (unsigned j = 0; j < n; j++) Amat(i, j) = A[i * n + j];
  arma::vec Dvec;
  arma::mat Umat;
  if (!arma::eig_sym(Dvec, Umat, Amat)) return false;
  for (unsigned k = 0; k < n; k++)
  {
    D[k] = Dvec(k);
    for (unsigned i = 0; i < n; i++) U[i * n + k] = Umat(i, k);
  }
  return true;

#else
  // Cyclic Jacobi rotations: each one zeroes an entry off the diagonal, and
  // the sum of squares of these entries decreases to zero quadratically
  std::vector<double> a(A), v(n * n, 0.);
  for (unsigned i = 0; i < n; i++) v[i * n + i] = 1.;
  double norm = 0.;
  for (double const& aij : a) norm += aij * aij;
  unsigned const MAXSWEEP = 64;
  bool done               = false;
  for (unsigned sweep = 0; !done && sweep < MAXSWEEP; sweep++)
  {
    double off = 0.;
    for (unsigned p = 0; p < n; p++)
      for (unsigned q = p + 1; q < n; q++) off += a[p * n + q] * a[p * n + q];
    if (!(off > DBL_EPSILON * DBL_EPSILON * norm))
    {
      // also where an entry is not a number: no progress to be made
      done = true;
      break;
    }
    for (unsigned p = 0; p < n; p++)
      for (unsigned q = p + 1; q < n; q++)
      {
        double const apq = a[p * n + q];
        if (apq == 0.) continue;
        // rotation in the plane (p,q) that zeroes entry (p,q)
        double const theta = (a[q * n + q] - a[p * n + p]) / (2. * apq);
        double const t     = (theta >= 0. ? 1. : -1.) /
                         (std::fabs(theta) + std::sqrt(theta * theta + 1.));
        double const c = 1. / std::sqrt(t * t + 1.), sn = t * c;
        for (unsigned k = 0; k < n; k++)
        {
          double const akp = a[k * n + p], akq = a[k * n + q];
          a[k * n + p] = c * akp - sn * akq;
          a[k * n + q] = sn * akp + c * akq;
        }
        for (unsigned k = 0; k < n; k++)
        {
          double const apk = a[p * n + k], aqk = a[q * n + k];
          a[p * n + k] = c * apk - sn * aqk;
          a[q * n + k] = sn * apk + c * aqk;
        }
        for (unsigned k = 0; k < n; k++)
        {
          double const vkp = v[k * n + p], vkq = v[k * n + q];
          v[k * n + p] = c * vkp - sn * vkq;
          v[k * n + q] = sn * vkp + c * vkq;
        }
      }
  }
  if (!done) return false;
  for (unsigned i = 0; i < n; i++)
    if (!std::isfinite(a[i * n + i])) return false;

  // Eigenvalues in ascending order, as Armadillo gives them
  std::vector<unsigned> order(n);
  for (unsigned k = 0; k < n; k++) order[k] = k;
  std::sort(order.begin(), order.end(), [&a, n](unsigned k1, unsigned k2)
            { return a[k1 * n + k1] < a[k2 * n + k2]; });
  for (unsigned k = 0; k < n; k++)
  {
    D[k] = a[order[k] * n + order[k]];
    for (unsigned i = 0; i < n; i++) U[i * n + k] = v[i * n + order[k]];
  }
  return true;
#endif
}

template <typename T, typename KEY, typename COMP>
inline std::vector<double>
SPolyBnd<T, KEY, COMP>::_elevate(std::vector<double> const& src)
{
  unsigned const n = src.size() - 1;
  std::vector<double> dest(n + 2, 0.);

  // dest[i] = i/(n+1) * src[i-1] + (n+1-i)/(n+1) * src[i]
  // Contribution from src[i] (right term): indices 0 to n
  for (unsigned i = 0; i <= n; i++)
    dest[i] += (1.0 - (double)i / (double)(n + 1)) * src[i];
  // Contribution from src[i-1] (left term): indices 1 to n+1
  for (unsigned i = 1; i <= n + 1; i++)
    dest[i] += ((double)i / (double)(n + 1)) * src[i - 1];

  return dest;
}

template <typename T, typename KEY, typename COMP>
inline std::vector<double>
SPolyBnd<T, KEY, COMP>::_elevate(std::vector<double> const& src,
                                 unsigned const target)
{
  std::vector<double> dest = src;
  while (dest.size() < target + 1) dest = _elevate(dest);
  return dest;
}

template <typename T, typename KEY, typename COMP>
inline std::vector<double>
SPolyBnd<T, KEY, COMP>::_times_var(std::vector<double> const& src,
                                   double const& a, double const& b)
{
  // With u in [0,1] and x = a + (b-a) u, the Bernstein coefficients of x at
  // degree 1 are (a, b): the coefficient of B_{n+1,k} in the product is
  // b * src[k-1] * k/(n+1) + a * src[k] * (n+1-k)/(n+1)
  unsigned const n = src.size() - 1;
  std::vector<double> dest(n + 2, 0.);

  for (unsigned i = 0; i <= n; i++)
    dest[i + 1] += b * (src[i] * ((double)(i + 1) / (double)(n + 1)));
  for (unsigned i = 0; i <= n; i++)
    dest[i] += a * (src[i] * ((double)(n + 1 - i) / (double)(n + 1)));

  return dest;
}

template <typename T, typename KEY, typename COMP>
inline void
SPolyBnd<T, KEY, COMP>::_bernstein_basis(std::vector<std::vector<double>>& vec,
                                         int const BASIS, unsigned const maxdeg,
                                         double const& a, double const& b)
{
  if (vec.size() > maxdeg) return;
  unsigned const start = vec.size();
  vec.resize(maxdeg + 1);

  // Initial conditions
  if (start == 0) vec[0] = std::vector<double>({1.0});
  if (start <= 1 && maxdeg >= 1) vec[1] = std::vector<double>({a, b});

  for (unsigned k = std::max(start, 2u); k <= maxdeg; ++k)
  {
    // Chebyshev recurrence: T_k = 2 x T_{k-1} - T_{k-2}, with T_{k-2}
    // elevated from degree k-2 to degree k
    if (BASIS == t_spoly::Options::CHEB)
    {
      std::vector<double> const term1 = _times_var(vec[k - 1], a, b);
      std::vector<double> const term2 = _elevate(vec[k - 2], k);
      vec[k].resize(k + 1);
      for (unsigned i = 0; i <= k; i++) vec[k][i] = term1[i] * 2.0 - term2[i];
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

  // 0. A variable whose range is a point is a constant of the polynomial: its
  // basis functions go into the coefficients, and it has no Bernstein degree
  if (!range.empty())
  {
    std::set<KEY, COMP> point;
    for (auto const& term : coefmon)
      for (auto const& factor : term.first.expr)
      {
        auto it = range.find(factor.first);
        if (it != range.end() && it->second.first == it->second.second)
          point.insert(factor.first);
      }
    if (!point.empty())
    {
      std::map<t_mon, C, lt_mon> coefred;
      for (auto const& [mon, coef] : coefmon)
      {
        t_mon monred = mon;
        C coefred1   = coef;
        for (auto const& var : point)
        {
          auto it = monred.expr.find(var);
          if (it == monred.expr.end()) continue;
          coefred1 = coefred1 * _basis_value(BASIS, it->second,
                                             range.find(var)->second.first);
          monred.tord -= it->second;
          monred.expr.erase(it);
        }
        auto [itred, ins] = coefred.insert(std::make_pair(monred, coefred1));
        if (!ins) itred->second += coefred1;
      }
      return to_bernstein(coefred, BASIS, ORDER, range);
    }
  }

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
  std::vector<std::vector<double>> unitbasis;
  auto unit = [&]() -> std::vector<std::vector<double>> const&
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

  std::map<KEY, std::vector<std::vector<double>>, COMP> basis_map;
  std::vector<std::vector<double>> varbasis;
  for (auto& [var, max_deg] : degreemax)
  {
    unsigned target_deg = (ORDER > max_deg ? ORDER : max_deg);
    auto& basis_var     = basis_map[var];
    basis_var.resize(max_deg + 1);

    std::vector<std::vector<double>> const* natural = nullptr;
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

      // Coefficients for this basis function
      std::vector<double> const& b_poly = basis_var[k];

      // Distribute value
      for (unsigned j = 0; j < b_poly.size(); ++j)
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

  // 4. A coefficient to which every term contributes zero was skipped above.
  // It is a control point as the others: the hull and the cuts need it
  size_t ngrid = 1;
  for (auto const& [var_id, max_deg] : degreemax) ngrid *= max_deg + 1;
  if (coefbern.size() < ngrid)
  {
    // the indices of all the variables are listed in the monomials above,
    // those equal to zero too
    t_deg ndx;
    for (auto const& [var_id, max_deg] : degreemax) ndx[var_id] = 0;
    for (size_t p = 0; p < ngrid; ++p)
    {
      unsigned tord = 0;
      for (auto const& [var_id, k] : ndx) tord += k;
      coefbern.emplace(t_mon(tord, ndx), C(0.));
      // next point of the grid
      for (auto& [var_id, k] : ndx)
      {
        if (++k <= degreemax[var_id]) break;
        k = 0;
      }
    }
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

// Corner cuts from the Bernstein coefficients, in the variables scaled to
// [0,1] over the box and the value z of the polynomial.
//
// For each vertex c of the box:
// 1. Tangent plane at the vertex, H(u) = b_c + S'(u-c): its slopes are the
//    differences of the Bernstein coefficients next to the vertex
// 2. Least and greatest deviations of the control points from the plane
// 3. Cuts:
//    Cut 2c:   z <= H(u) + max_dev  =>  -S'u + z <=  K + max_dev
//    Cut 2c+1: z >= H(u) + min_dev  =>   S'u - z <= -K - min_dev
//    with K = b_c - S'c
template <typename T, typename KEY, typename COMP>
template <typename C>
inline void
SPolyBnd<T, KEY, COMP>::bernstein_cuts(
    std::map<t_mon, C, lt_mon> const& coefbern, t_deg const& degmax,
    std::vector<std::vector<double>>& slopes, std::vector<double>& shifts)
{
  slopes.clear();
  shifts.clear();
  if (coefbern.empty() || degmax.empty()) return;

  // Resize variables
  const size_t nVar = degmax.size();
  if (nVar >= 8 * sizeof(size_t)) throw Exceptions(Exceptions::SIZE);
  const size_t nVer = (size_t(1) << nVar);
  const size_t nCut = nVer * 2;
  // the last coefficient of a cut is that of the function value 'z'
  slopes.assign(nCut, std::vector<double>(nVar + 1, 0.));
  shifts.assign(nCut, 0.);
  std::vector<double> hslope(nVar);

  // Variables, with their degrees and their strides in the grid of the
  // Bernstein indices
  std::vector<KEY> Vars;
  std::vector<unsigned> Deg;
  std::vector<size_t> Str;
  Vars.reserve(nVar);
  Deg.reserve(nVar);
  Str.reserve(nVar);
  size_t nGrid = 1;
  for (const auto& [var, deg] : degmax)
  {
    Vars.push_back(var);
    Deg.push_back(deg);
    Str.push_back(nGrid);
    nGrid *= deg + 1;
  }

  // Control points on the grid: midpoint, lower and upper values of the
  // Bernstein coefficients; a coefficient that is not given is zero. The
  // index of a variable is read from the monomial whether or not an index of
  // zero is listed in it
  std::vector<double> gmid(nGrid, 0.), glow(nGrid, 0.), gupp(nGrid, 0.);
  for (auto const& [mon, coef] : coefbern)
  {
    size_t p = 0;
    for (size_t i = 0; i < nVar; ++i)
    {
      auto it_deg = mon.expr.find(Vars[i]);
      if (it_deg == mon.expr.end()) continue;
      if (it_deg->second > Deg[i]) throw Exceptions(Exceptions::SIZE);
      p += it_deg->second * Str[i];
    }
    gmid[p] = _mid(coef);
    glow[p] = _lo(coef);
    gupp[p] = _up(coef);
  }

  // Positions of the control points in the scaled variables
  std::vector<double> pos(nVar * nGrid);
  for (size_t p = 0; p < nGrid; ++p)
    for (size_t i = 0; i < nVar; ++i)
      pos[p * nVar + i] =
          Deg[i] ? (double)((p / Str[i]) % (Deg[i] + 1)) / (double)Deg[i] : 0.;

  // Process All Corners
  std::vector<double> uval(nVar);
  for (size_t c = 0; c < nVer; ++c)
  {
    // 1. Identify Corner Value
    size_t pc = 0;
    for (size_t i = 0; i < nVar; ++i)
    {
      bool const upper = (c >> i) & 1;
      uval[i]          = upper ? 1.0 : 0.0;
      if (upper) pc += Deg[i] * Str[i];
    }
    double const cval = gmid[pc];

    // 2. Slopes of the tangent plane at the corner (Normalized Domain [0,1]):
    // from the control point next to it in each variable
    hslope.assign(nVar, 0.);
    for (size_t i = 0; i < nVar; ++i)
    {
      if (!Deg[i]) continue;
      if ((c >> i) & 1)
        hslope[i] = (cval - gmid[pc - Str[i]]) * Deg[i];
      else
        hslope[i] = (gmid[pc + Str[i]] - cval) * Deg[i];
    }

    // 3. Compute Deviations (Point - Plane)
    // Hyperplane H(u) = cval + Sum( slope_i * (u_i - c_i) )
    double min_dev = 0.0;
    double max_dev = 0.0;
    for (size_t p = 0; p < nGrid; ++p)
    {
      double hval = cval;
      for (size_t i = 0; i < nVar; ++i)
        hval += hslope[i] * (pos[p * nVar + i] - uval[i]);

      double const dev_low = glow[p] - hval, dev_upp = gupp[p] - hval;
      if (dev_low < min_dev) min_dev = dev_low;
      if (dev_upp > max_dev) max_dev = dev_upp;
    }

    // 4. Fill Matrix A and Vector b
    size_t o = c * 2;      // overestimator cut
    size_t u = c * 2 + 1;  // underestimator cut

    // We compute the constant part of the plane equation:
    // hshift = cval - Sum(slope_i * uval_i)
    double hshift = cval;
    for (size_t i = 0; i < nVar; ++i) hshift -= hslope[i] * uval[i];

    // Overestimator
    // z <= Sum(s_i * u_i) + hshift + max_dev
    // => -Sum(s_i * u_i) + z <= hshift + max_dev
    for (size_t i = 0; i < nVar; ++i) slopes[o][i] = -hslope[i];
    slopes[o][nVar] = 1.0;  // Coeff for z
    shifts[o]       = hshift + max_dev;

    // Underestimator
    // z >= Sum(s_i * u_i) + K + min_dev
    // => Sum(s_i * u_i) - z <= -K - min_dev
    for (size_t i = 0; i < nVar; ++i) slopes[u][i] = hslope[i];
    slopes[u][nVar] = -1.0;  // Coeff for z
    shifts[u]       = -(hshift + min_dev);
  }
}

template <typename T, typename KEY, typename COMP>
template <typename GETVAR>
inline void
SPolyBnd<T, KEY, COMP>::add_bernstein_cuts(
    PolImg<T>* img, FFOp const* pOp, PolVar<T> const& Res, T const& rem,
    t_deg const& degmax, GETVAR const& getvar,
    std::map<KEY, PolVar<T>, COMP>& scaled,
    std::vector<std::vector<double>> const& slopes,
    std::vector<double> const& shifts)
{
  size_t const nVar = degmax.size();
  size_t const nCut = slopes.size();
  if (!nCut) return;
  if (shifts.size() != nCut) throw Exceptions(Exceptions::SIZE);
  for (auto const& cut : slopes)
    if (cut.size() != nVar + 1) throw Exceptions(Exceptions::SIZE);

  // Auxiliaries for the scaled variables of the polynomial: x = l + d*u
  std::vector<PolVar<T>> vVSca;
  vVSca.reserve(nVar);
  for (auto const& [var, deg] : degmax)
  {
    auto it = scaled.find(var);
    if (it == scaled.end())
    {
      PolVar<T> const& Var = getvar(var);
      it                   = scaled.emplace(var, PolVar<T>()).first;
      it->second.set(img, Op<T>::zeroone(), true);
      double const d = Op<T>::diam(Var.range()), l = Op<T>::l(Var.range());
      img->add_cut(pOp, PolCut<T>::EQ, l, it->second, -d, Var, 1.);
    }
    vVSca.push_back(it->second);
  }

  // Add Bernstein corner cuts, shifted by the remainder
  for (unsigned k = 0; k < nCut; ++k)
  {
    double const* coefVar = slopes[k].data();
    if (coefVar[nVar] < 0.)
      img->add_cut(pOp, PolCut<T>::LE, shifts[k] - Op<T>::l(rem), nVar,
                   vVSca.data(), coefVar, Res, coefVar[nVar]);
    else
      img->add_cut(pOp, PolCut<T>::LE, shifts[k] + Op<T>::u(rem), nVar,
                   vVSca.data(), coefVar, Res, coefVar[nVar]);
  }
}

template <typename T, typename KEY, typename COMP>
template <typename U>
inline U
SPolyBnd<T, KEY, COMP>::_monomial(t_mon const& mon, int const BASIS,
                                  std::map<KEY, U, COMP> const& var,
                                  bool const expand, int const product,
                                  std::map<KEY, std::vector<U>, COMP>& recur)
{
  // Chebyshev polynomials of a variable by their recurrence, as far as needed
  auto cheb = [&](KEY const& key, U const& x, unsigned const ord) -> U const&
  {
    std::vector<U>& B = recur[key];
    if (B.empty())
    {
      B.push_back(U(1.));
      B.push_back(x);
    }
    for (unsigned k = B.size(); k <= ord; ++k)
    {
      if (k == 2)
        B.push_back(2. * Op<U>::sqr(x) - 1.);
      else
        B.push_back(2. * x * B[k - 1] - B[k - 2]);
    }
    return B[ord];
  };

  std::vector<U> factors;
  factors.reserve(mon.expr.size());
  for (auto const& [key, ord] : mon.expr)
  {
    auto it = var.find(key);
    if (it == var.end()) throw Exceptions(Exceptions::NOVAR);
    if (ord == 1)
      factors.push_back(it->second);
    else if (BASIS != t_spoly::Options::CHEB)
      factors.push_back(Op<U>::pow(it->second, (int)ord));
    else if (expand)
      factors.push_back(cheb(key, it->second, ord));
    else
      factors.push_back(Op<U>::cheb(it->second, ord));
  }
  if (factors.empty()) return U(1.);
  if (factors.size() == 1) return factors[0];

  // One product of all the basis functions
  if (product == MULTILINEAR)
    return Op<U>::prod(factors.size(), factors.data());

  // Chain of binary products
  U prod = factors[0];
  for (size_t i = 1; i < factors.size(); ++i) prod *= factors[i];
  return prod;
}

template <typename T, typename KEY, typename COMP>
template <typename U>
inline U
SPolyBnd<T, KEY, COMP>::monomial(t_mon const& mon, int const BASIS,
                                 std::map<KEY, U, COMP> const& var,
                                 bool const expand, int const product)
{
  _check(BASIS);
  std::map<KEY, std::vector<U>, COMP> recur;
  return _monomial(mon, BASIS, var, expand, product, recur);
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename U>
inline void
SPolyBnd<T, KEY, COMP>::monomials(std::map<t_mon, C, lt_mon> const& coefmon,
                                  int const BASIS,
                                  std::map<KEY, U, COMP> const& var,
                                  std::map<t_mon, U, lt_mon>& mapmon,
                                  bool const expand, int const product)
{
  _check(BASIS);
  std::map<KEY, std::vector<U>, COMP> recur;
  for (auto const& [mon, coef] : coefmon)
  {
    if (!mon.tord || mapmon.count(mon)) continue;
    mapmon.emplace(mon, _monomial(mon, BASIS, var, expand, product, recur));
  }
}

template <typename T, typename KEY, typename COMP>
inline void
SPolyBnd<T, KEY, COMP>::add_monomial_cuts(
    PolImg<T>* img, FFOp const* pOp, PolVar<T> const& Res, T const& rem,
    std::map<t_mon, double, lt_mon> const& coefmon,
    std::map<t_mon, PolVar<T>, lt_mon> const& mapmon)
{
  // Res = cst + sum_m coef_m * mon_m + r, with r in rem
  double cst = 0.;
  std::vector<PolVar<T>> vMon;
  std::vector<double> vCoef;
  vMon.reserve(coefmon.size());
  vCoef.reserve(coefmon.size());
  for (auto const& [mon, coef] : coefmon)
  {
    if (!mon.tord)
    {
      cst = coef;
      continue;
    }
    auto it = mapmon.find(mon);
    if (it == mapmon.end()) throw Exceptions(Exceptions::NOMON);
    vMon.push_back(it->second);
    vCoef.push_back(coef);
  }

  double const l = Op<T>::l(rem), u = Op<T>::u(rem);
  if (l == u)
    img->add_cut(pOp, PolCut<T>::EQ, -u - cst, vMon.size(), vMon.data(),
                 vCoef.data(), Res, -1.);
  else
  {
    img->add_cut(pOp, PolCut<T>::GE, -u - cst, vMon.size(), vMon.data(),
                 vCoef.data(), Res, -1.);
    img->add_cut(pOp, PolCut<T>::LE, -l - cst, vMon.size(), vMon.data(),
                 vCoef.data(), Res, -1.);
  }
}

template <typename T, typename KEY, typename COMP>
inline T
SPolyBnd<T, KEY, COMP>::_basis_range(T const& x, unsigned const ord,
                                     int const BASIS)
{
  if (!ord) return T(1.);
  if (ord == 1) return x;
  if (BASIS != t_spoly::Options::CHEB) return Op<T>::pow(x, (int)ord);
  if (Op<T>::l(x) >= -1. && Op<T>::u(x) <= 1.) return Op<T>::cheb(x, ord);
  // recurrence 2 x T_{n-1} - T_{n-2}, from 2 x^2 - 1
  T Tm2 = x, Tm1 = 2. * Op<T>::sqr(x) - 1.;
  for (unsigned k = 3; k <= ord; ++k)
  {
    T const Tk = 2. * x * Tm1 - Tm2;
    Tm2        = Tm1;
    Tm1        = Tk;
  }
  return Tm1;
}

template <typename T, typename KEY, typename COMP>
inline T
SPolyBnd<T, KEY, COMP>::monomial_range(t_mon const& mon, int const BASIS,
                                       std::map<KEY, T, COMP> const& rng)
{
  _check(BASIS);
  T bnd(1.);
  bool first = true;
  for (auto const& [key, ord] : mon.expr)
  {
    auto const itrng = rng.find(key);
    if (itrng == rng.end()) throw Exceptions(Exceptions::NOVAR);
    if (first)
      bnd = _basis_range(itrng->second, ord, BASIS);
    else
      bnd *= _basis_range(itrng->second, ord, BASIS);
    first = false;
  }
  return bnd;
}

template <typename T, typename KEY, typename COMP>
template <typename NEWVAR>
inline PolVar<T> const&
SPolyBnd<T, KEY, COMP>::_add_basis_variable(
    PolImg<T>* img, KEY const& key, unsigned const ord, int const BASIS,
    std::map<KEY, PolVar<T>, COMP> const& var,
    std::map<t_mon, PolVar<T>, lt_mon>& mapmon, NEWVAR const& newvar)
{
  t_mon const mon(key, ord);
  auto const itmon = mapmon.find(mon);
  if (itmon != mapmon.end()) return itmon->second;
  auto const itvar = var.find(key);
  if (itvar == var.end()) throw Exceptions(Exceptions::NOVAR);
  PolVar<T> const& X = itvar->second;
  if (ord == 1) return mapmon.emplace(mon, X).first->second;
  PolVar<T> const R =
      _new_variable(img, mon, _basis_range(X.range(), ord, BASIS), newvar);

  // Power
  if (BASIS != t_spoly::Options::CHEB) img->append_cuts_IPOW(R, X, (int)ord);

  // Chebyshev polynomial of a variable that ranges over [-1,1]
  else if (Op<T>::l(X.range()) == -1. && Op<T>::u(X.range()) == 1.)
    img->append_cuts_CHEB(R, X, ord);

  // Chebyshev polynomial of order two of another variable: 2 x^2 - 1
  else if (ord == 2)
  {
    PolVar<T> S(img, Op<T>::sqr(X.range()), true);
    img->append_cuts_SQR(S, X);
    img->add_cut(nullptr, PolCut<T>::EQ, -1., R, 1., S, -2.);
  }

  // and of a higher order, by the recurrence 2 x T_{n-1} - T_{n-2}
  else
  {
    PolVar<T> const T1 =
        _add_basis_variable(img, key, ord - 1, BASIS, var, mapmon, newvar);
    PolVar<T> const T2 =
        _add_basis_variable(img, key, ord - 2, BASIS, var, mapmon, newvar);
    PolVar<T> P(img, X.range() * T1.range(), true);
    img->append_cuts_TIMES(P, X, T1);
    auto itcut = img->add_cut(nullptr, PolCut<T>::EQ, 0., R, 1., P, -2.);
    (*itcut)->append(T2, 1.);
  }
  return mapmon.emplace(mon, R).first->second;
}

template <typename T, typename KEY, typename COMP>
template <typename NEWVAR>
inline void
SPolyBnd<T, KEY, COMP>::_add_monomial_variable(
    PolImg<T>* img, t_mon const& mon, int const BASIS,
    std::map<KEY, PolVar<T>, COMP> const& var,
    std::map<KEY, T, COMP> const& rng,
    std::map<t_mon, PolVar<T>, lt_mon>& mapmon, int const product,
    bool const relax, NEWVAR const& newvar)
{
  if (!mon.tord || mapmon.count(mon)) return;

  // A monomial of order one is its variable
  if (mon.tord == 1)
  {
    auto const itvar = var.find(mon.expr.begin()->first);
    if (itvar == var.end()) throw Exceptions(Exceptions::NOVAR);
    mapmon.emplace(mon, itvar->second);
    return;
  }

  // A variable with its range, and no cut
  if (!relax)
  {
    mapmon.emplace(
        mon, _new_variable(img, mon, monomial_range(mon, BASIS, rng), newvar));
    return;
  }

  // Basis functions of the variables; a monomial in one variable is its
  // basis function
  std::vector<PolVar<T>> vFac;
  vFac.reserve(mon.expr.size());
  for (auto const& [key, ord] : mon.expr)
    vFac.push_back(
        _add_basis_variable(img, key, ord, BASIS, var, mapmon, newvar));
  if (vFac.size() == 1) return;

  // Envelopes of the multilinear term: three basis functions or more that
  // are not at a point, all with ranges centred at zero
  if (product == MULTILINEAR && vFac.size() > 2)
  {
    unsigned nfac = 0;
    bool centred  = true;
    T bnd(1.);
    for (auto const& Fac : vFac)
    {
      bnd *= Fac.range();
      if (isequal(Op<T>::diam(Fac.range()), 0.)) continue;
      ++nfac;
      if (!isequal(Op<T>::mid(Fac.range()), 0.)) centred = false;
    }
    if (centred && nfac > 2)
    {
      PolVar<T> const R = _new_variable(img, mon, bnd, newvar);
      img->append_cuts_PROD(R, vFac);
      mapmon.emplace(mon, R);
      return;
    }
  }

  // Chain of binary products in the order of the variables: the partial
  // products are monomials of the map
  auto itexp = mon.expr.begin();
  t_mon part(itexp->first, itexp->second);
  PolVar<T> Prev = vFac[0];
  for (size_t i = 1; i < vFac.size(); ++i)
  {
    ++itexp;
    part += t_mon(itexp->first, itexp->second);
    auto const itpart = mapmon.find(part);
    if (itpart != mapmon.end())
    {
      Prev = itpart->second;
      continue;
    }
    PolVar<T> const R =
        _new_variable(img, part, Prev.range() * vFac[i].range(), newvar);
    img->append_cuts_TIMES(R, Prev, vFac[i]);
    mapmon.emplace(part, R);
    Prev = R;
  }
}

template <typename T, typename KEY, typename COMP>
template <typename C, typename NEWVAR>
inline void
SPolyBnd<T, KEY, COMP>::add_monomial_variables(
    PolImg<T>* img, std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
    std::map<KEY, PolVar<T>, COMP> const& var,
    std::map<t_mon, PolVar<T>, lt_mon>& mapmon, int const product,
    bool const relax, NEWVAR const& newvar)
{
  _check(BASIS);
  std::map<KEY, T, COMP> rng;
  for (auto const& [key, X] : var) rng.emplace(key, X.range());
  for (auto const& [mon, coef] : coefmon)
    _add_monomial_variable(img, mon, BASIS, var, rng, mapmon, product, relax,
                           newvar);
}

template <typename T, typename KEY, typename COMP>
template <typename NEWVAR>
inline void
SPolyBnd<T, KEY, COMP>::add_monomial_variables(
    PolImg<T>* img, std::set<t_mon, lt_mon> const& setmon, int const BASIS,
    std::map<KEY, PolVar<T>, COMP> const& var,
    std::map<t_mon, PolVar<T>, lt_mon>& mapmon, int const product,
    bool const relax, NEWVAR const& newvar)
{
  _check(BASIS);
  std::map<KEY, T, COMP> rng;
  for (auto const& [key, X] : var) rng.emplace(key, X.range());
  for (auto const& mon : setmon)
    _add_monomial_variable(img, mon, BASIS, var, rng, mapmon, product, relax,
                           newvar);
}

template <typename T, typename KEY, typename COMP>
template <typename C>
inline void
SPolyBnd<T, KEY, COMP>::add_monomial_variables(
    PolImg<T>* img, std::map<t_mon, C, lt_mon> const& coefmon, int const BASIS,
    std::map<KEY, PolVar<T>, COMP> const& var,
    std::map<t_mon, PolVar<T>, lt_mon>& mapmon, int const product,
    bool const relax)
{
  add_monomial_variables(img, coefmon, BASIS, var, mapmon, product, relax,
                         [img](t_mon const&, T const& range)
                         { return PolVar<T>(img, range, true); });
}

template <typename T, typename KEY, typename COMP>
inline void
SPolyBnd<T, KEY, COMP>::add_monomial_variables(
    PolImg<T>* img, std::set<t_mon, lt_mon> const& setmon, int const BASIS,
    std::map<KEY, PolVar<T>, COMP> const& var,
    std::map<t_mon, PolVar<T>, lt_mon>& mapmon, int const product,
    bool const relax)
{
  add_monomial_variables(img, setmon, BASIS, var, mapmon, product, relax,
                         [img](t_mon const&, T const& range)
                         { return PolVar<T>(img, range, true); });
}

template <typename T, typename KEY, typename COMP>
template <typename FORM>
inline std::list<FORM>
SPolyBnd<T, KEY, COMP>::separate(FORM const& mat)
{
  // Whether an entry shares a monomial, the constant one aside, with a term
  auto isconnected = [](typename FORM::key_type const& entry, FORM const& sub)
  {
    for (auto const& [ijmon, coef] : sub)
    {
      if (entry.first->tord &&
          (entry.first == ijmon.first || entry.first == ijmon.second))
        return true;
      if (entry.second->tord &&
          (entry.second == ijmon.first || entry.second == ijmon.second))
        return true;
    }
    return false;
  };

  std::list<FORM> submat;
  for (auto const& [ijmon, coef] : mat)
  {
    auto itsubmat = submat.end();
    // Search connections between entry <a>ijmon</a> and existing terms
    for (auto it = submat.begin(); it != submat.end();)
    {
      // not connected to term
      if (!isconnected(ijmon, *it))
      {
        ++it;
      }
      // merge terms if more than one connection
      else if (itsubmat != submat.end())
      {
        itsubmat->insert(it->begin(), it->end());
        it = submat.erase(it);
      }
      // first connection to term
      else
      {
        (*it)[ijmon] = coef;
        itsubmat     = it;
        ++it;
      }
    }
    if (itsubmat != submat.end()) continue;
    // Create new independent term if no connections
    submat.push_back(FORM());
    submat.back()[ijmon] = coef;
  }
  return submat;
}

template <typename T, typename KEY, typename COMP>
template <typename FORM>
inline std::multimap<double,
                     std::map<typename SPolyBnd<T, KEY, COMP>::t_mon, double,
                              typename SPolyBnd<T, KEY, COMP>::lt_mon>>
SPolyBnd<T, KEY, COMP>::factorize(FORM const& mat)
{
  std::multimap<double, std::map<t_mon, double, lt_mon>> eigdec;

  // Populate sparse symmetric coefficient matrix
  std::map<t_mon, unsigned, lt_mon> indexmap;
  unsigned index = 0;
  for (auto const& [ijmon, coef] : mat)
  {
    auto itimon = indexmap.find(*ijmon.first);
    if (itimon == indexmap.end())
    {
      itimon = indexmap.insert(std::make_pair(*ijmon.first, index++)).first;
    }
    if (ijmon.first != ijmon.second)
    {
      auto itjmon = indexmap.find(*ijmon.second);
      if (itjmon == indexmap.end())
        itjmon = indexmap.insert(std::make_pair(*ijmon.second, index++)).first;
    }
  }

  unsigned const nmon = indexmap.size();
  std::vector<double> coefmat(nmon * nmon, 0.);
  for (auto const& [ijmon, coef] : mat)
  {
    auto itimon = indexmap.find(*ijmon.first);
    auto itjmon = indexmap.find(*ijmon.second);
    if (itimon->second == itjmon->second)
      coefmat[itimon->second * nmon + itjmon->second] = coef;
    else
      coefmat[itimon->second * nmon + itjmon->second] =
          coefmat[itjmon->second * nmon + itimon->second] = 0.5 * coef;
  }

  // Perform eigenvalue decomposition
  std::vector<double> eigval, eigvec;
  if (!_eigsym(nmon, coefmat, eigval, eigvec)) return eigdec;

  // Populate decomposition map
  for (unsigned i = 0; i < nmon; ++i)
  {
    std::map<t_mon, double, lt_mon> eigterm;
    for (auto const& [mon, index] : indexmap)
      eigterm[mon] = eigvec[index * nmon + i];
    eigdec.insert(std::make_pair(eigval[i], eigterm));
  }
  return eigdec;
}

template <typename T, typename KEY, typename COMP>
template <typename FORM>
inline T
SPolyBnd<T, KEY, COMP>::_range_quadratic(
    FORM const& mat, std::map<t_mon, PolVar<T>, lt_mon> const& mapmon)
{
  T range = 0.;
  for (auto const& [ijmon, coef] : mat)
  {
    // Constant term
    if (!ijmon.first->tord && !ijmon.second->tord) range += coef;
    // Linear term
    else if (!ijmon.first->tord)
      range += _monvar(mapmon, *ijmon.second).range() * coef;
    else if (!ijmon.second->tord)
      range += _monvar(mapmon, *ijmon.first).range() * coef;
    // Quadratic term
    else
      range += _monvar(mapmon, *ijmon.first).range() *
               _monvar(mapmon, *ijmon.second).range() * coef;
  }
  return range;
}

template <typename T, typename KEY, typename COMP>
inline T
SPolyBnd<T, KEY, COMP>::_range_linear(
    std::map<t_mon, double, lt_mon> const& lin,
    std::map<t_mon, PolVar<T>, lt_mon> const& mapmon)
{
  T range = 0.;
  for (auto const& [mon, coef] : lin)
  {
    if (!mon.tord)
      range += coef;
    else
      range += _monvar(mapmon, mon).range() * coef;
  }
  return range;
}

template <typename T, typename KEY, typename COMP>
template <typename FORM>
inline void
SPolyBnd<T, KEY, COMP>::_add_quadratic_terms(
    PolImg<T>* img, FORM const& mat,
    std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
    std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
        mapprod,
    PolCut<T>* cut1, PolCut<T>* cut2)
{
  for (auto const& [ijmon, coef] : mat)
  {
    // Constant term
    if (!ijmon.first->tord && !ijmon.second->tord)
    {
      if (cut1) cut1->rhs() -= coef;
      if (cut2) cut2->rhs() -= coef;
    }
    // Linear term
    else if (!ijmon.first->tord)
    {
      PolVar<T> const& Xmon = _monvar(mapmon, *ijmon.second);
      if (cut1) cut1->append(Xmon, coef);
      if (cut2) cut2->append(Xmon, coef);
    }
    else if (!ijmon.second->tord)
    {
      PolVar<T> const& Xmon = _monvar(mapmon, *ijmon.first);
      if (cut1) cut1->append(Xmon, coef);
      if (cut2) cut2->append(Xmon, coef);
    }
    // Quadratic term kept in the cuts
    else if (img->options.AGGREG_LQ && img->options.ALLOW_QUAD)
    {
      PolVar<T> const& Xmon1 = _monvar(mapmon, *ijmon.first);
      PolVar<T> const& Xmon2 = _monvar(mapmon, *ijmon.second);
      if (cut1) cut1->append(Xmon1, Xmon2, coef);
      if (cut2) cut2->append(Xmon1, Xmon2, coef);
    }
    // Quadratic term as an auxiliary variable: search for the pair, and
    // append it with the cuts of a square or of a product if it is new
    else
    {
      auto itijmon = mapprod.find(ijmon);
      if (itijmon == mapprod.end())
      {
        PolVar<T> const& Xmon1 = _monvar(mapmon, *ijmon.first);
        if (ijmon.first == ijmon.second)
        {
          PolVar<T> POLprod(img, Op<T>::sqr(Xmon1.range()), true);
          img->append_cuts_SQR(POLprod, Xmon1);
          itijmon = (mapprod.insert(std::make_pair(ijmon, POLprod))).first;
        }
        else
        {
          PolVar<T> const& Xmon2 = _monvar(mapmon, *ijmon.second);
          PolVar<T> POLprod(img, Xmon1.range() * Xmon2.range(), true);
          img->append_cuts_TIMES(POLprod, Xmon1, Xmon2);
          itijmon = (mapprod.insert(std::make_pair(ijmon, POLprod))).first;
        }
      }
      PolVar<T> const POLprod = itijmon->second;
      if (cut1) cut1->append(POLprod, coef);
      if (cut2) cut2->append(POLprod, coef);
    }
  }
}

template <typename T, typename KEY, typename COMP>
template <typename FORM>
inline void
SPolyBnd<T, KEY, COMP>::add_quadratic_terms(
    PolImg<T>* img, FFOp const* pOp, FORM const& mat,
    std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
    std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
        mapprod,
    PolCut<T>* cut1, PolCut<T>* cut2, QuadOptions const& opt)
{
  // DC decomposition not required
  if (!opt.DCCUTS)
    return _add_quadratic_terms(img, mat, mapmon, mapprod, cut1, cut2);

  // DC decomposition required
  for (auto const& matsep : separate(mat))
  {
    // Append monomial if single term
    if (matsep.size() == 1)
    {
      _add_quadratic_terms(img, matsep, mapmon, mapprod, cut1, cut2);
      continue;
    }

    // Eigenvalue decomposition: matsep = sum of eigval * eigterm^2; no DC cut
    // if it fails
    auto const eigdec = factorize(matsep);
    if (eigdec.empty())
    {
      _add_quadratic_terms(img, matsep, mapmon, mapprod, cut1, cut2);
      continue;
    }

    // An eigen-term whose eigenvalue is negligible against the largest one in
    // magnitude is not given a variable and cuts: its range goes into the
    // right-hand side of the DC cut
    double const eigtol =
        opt.DCTOL * std::max(std::fabs(eigdec.cbegin()->first),
                             std::fabs(eigdec.crbegin()->first));

    // No DC cut either if a retained eigen-term varies over a range much
    // wider than the form: the decomposition then cancels out wide terms, and
    // its cuts would hardly be tighter than the bounds of the form while
    // making the relaxation badly scaled
    T const rangesep      = _range_quadratic(matsep, mapmon);
    double const maxwidth = opt.DCMAXRATIO * Op<T>::diam(rangesep);
    bool wide             = false;
    for (auto const& [eigval, eigterm] : eigdec)
    {
      if (std::fabs(eigval) < eigtol) continue;
      if (std::fabs(eigval) *
              Op<T>::diam(Op<T>::sqr(_range_linear(eigterm, mapmon))) <=
          maxwidth)
        continue;
      wide = true;  // also if a width is not a number
      break;
    }
    if (wide)
    {
      _add_quadratic_terms(img, matsep, mapmon, mapprod, cut1, cut2);
      continue;
    }

    // Introduce auxiliary variable in cuts and new auxiliary cut
    PolVar<T> POLsep(img, rangesep, true);
    if (cut1) cut1->append(POLsep, 1.);
    if (cut2) cut2->append(POLsep, 1.);
    PolCut<T>* cutR = *img->add_cut(pOp, PolCut<T>::EQ, 0., POLsep, -1.);
    _add_quadratic_terms(img, matsep, mapmon, mapprod, cutR, nullptr);
    T rangeneg(0.);
    for (auto const& [eigval, eigterm] : eigdec)
      if (eigval != 0. && std::fabs(eigval) < eigtol)
        rangeneg += eigval * Op<T>::sqr(_range_linear(eigterm, mapmon));
    double const negL = Op<T>::l(rangeneg), negU = Op<T>::u(rangeneg);

    // Introduce auxiliary cuts for DC factorization: POLsep = sum of retained
    // terms + neglected terms, an equality if nothing is neglected and
    // otherwise the sides with a finite bound
    PolCut<T>*cutDC1 = nullptr, *cutDC2 = nullptr;
    if (negL == 0. && negU == 0.)
      cutDC1 = *img->add_cut(pOp, PolCut<T>::EQ, 0., POLsep, -1.);
    else
    {
      if (negU < opt.INF)
        cutDC1 = *img->add_cut(pOp, PolCut<T>::GE, -negU, POLsep, -1.);
      if (negL > -opt.INF)
        cutDC2 = *img->add_cut(pOp, PolCut<T>::LE, -negL, POLsep, -1.);
    }
    if (!cutDC1 && !cutDC2) continue;

    for (auto const& [eigval, eigterm] : eigdec)
    {
      if (std::fabs(eigval) < eigtol) continue;

      // New auxiliary variable and cut for linear combination of monomials
      PolCut<T>* cutEV = *img->add_cut(pOp, PolCut<T>::EQ, 0.);
      T rangeEV        = 0.;
      for (auto const& [mon, coef] : eigterm)
      {
        if (!mon.tord)
        {
          rangeEV += coef;
          cutEV->rhs() -= coef;
          continue;
        }
        PolVar<T> const& POLmon = _monvar(mapmon, mon);
        rangeEV += POLmon.range() * coef;
        cutEV->append(POLmon, coef);
      }
      PolVar<T> POLEV(img, rangeEV, true);
      cutEV->append(POLEV, -1.);

      // New auxiliary variable and cut for square term
      PolVar<T> POLEVSQ(img, Op<T>::sqr(rangeEV), true);
      img->append_cuts_SQR(POLEVSQ, POLEV);
      if (cutDC1) cutDC1->append(POLEVSQ, eigval);
      if (cutDC2) cutDC2->append(POLEVSQ, eigval);
    }
  }
}

template <typename T, typename KEY, typename COMP>
template <typename FORM>
inline void
SPolyBnd<T, KEY, COMP>::add_quadratic_cuts(
    PolImg<T>* img, FFOp const* pOp, PolVar<T> const& Res, T const& rem,
    FORM const& mat, std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
    std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
        mapprod,
    QuadOptions const& opt)
{
  // form - Res + r = 0, with r in rem
  double const l = Op<T>::l(rem), u = Op<T>::u(rem);
  PolCut<T>*cut1 = nullptr, *cut2 = nullptr;
  if (l == u)
    cut1 = *img->add_cut(pOp, PolCut<T>::EQ, -l + 0., Res, -1.);
  else
  {
    cut1 = *img->add_cut(pOp, PolCut<T>::LE, -l, Res, -1.);
    cut2 = *img->add_cut(pOp, PolCut<T>::GE, -u, Res, -1.);
  }
  add_quadratic_terms(img, pOp, mat, mapmon, mapprod, cut1, cut2, opt);
}

template <typename T, typename KEY, typename COMP>
template <typename FORM>
inline void
SPolyBnd<T, KEY, COMP>::add_quadratic_cuts(
    PolImg<T>* img, FFOp const* pOp, int const type, FORM const& mat,
    std::map<t_mon, PolVar<T>, lt_mon> const& mapmon,
    std::map<typename FORM::key_type, PolVar<T>, typename FORM::key_compare>&
        mapprod,
    QuadOptions const& opt)
{
  PolCut<T>* cut =
      *img->add_cut(pOp, static_cast<typename PolCut<T>::TYPE>(type), 0.);
  add_quadratic_terms(img, pOp, mat, mapmon, mapprod, cut, nullptr, opt);
}

}  // namespace mc

#endif
