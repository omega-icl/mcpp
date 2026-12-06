// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

/*!
\page page_FFSPOLY Sparse polynomials as an external operation
\author Benoit Chachuat

The class mc::FFSPoly inserts sparse multivariate polynomials (mc::SPoly) in
a DAG as a single external operation, with one result per polynomial, in
place of the powers, products and sums of their terms:

\code
  #include "ffspoly.hpp"
  typedef mc::Interval I;

  mc::FFGraph DAG;
  std::vector<mc::FFVar> X = DAG.add_vars( 2 );

  // a polynomial keyed by the positions of its variables in X
  mc::SPoly<> x( 0u ), y( 1u );
  mc::SPoly<> p = sqr( x ) - 2. * x * y + y;

  mc::FFSPoly<I> Op;
  mc::FFVar F = Op( p, X );

  // options of the polynomials and of their relaxations
  Op.options.BOUNDER = { Op.options.LSB, Op.options.BERNSTEIN };
  Op.options.RELAX   = { Op.options.SCM };
\endcode

The operation knows that it is a polynomial. Its interval bounds come from
the range bounders of mc::SPolyBnd (\ref page_SPOLYBND), its polyhedral
relaxations from the polynomial in the Bernstein basis if so wished, and
its derivatives are polynomials inserted as another such operation. It
derives from mc::FFEXTERN on the map mc::SPolyMap, as mc::FFDAGEXT does on
an expression tree: its options are those of mc::SPolyMap::Options together
with the relaxation options of mc::FFEXTERN_OPTIONS, they are shared with
the operations that differentiation makes from it, and they can be changed
after the insertion.

\section sec_FFSPOLY_insert How do I insert polynomials in a DAG?

A polynomial is given in one of three ways:
- with DAG variables as its keys (mc::SPoly<FFVar const*,lt_FFVar>), whose
  variables are then the operands: <tt>Op( P )</tt>;
- with unsigned keys and a vector of operands, the keys being positions in
  the vector: <tt>Op( p, X )</tt>;
- with keys of any type and a map from the keys to DAG variables, the
  operands being the variables of the polynomial: <tt>Op( p, M )</tt>.

The operands of the last two may be expressions of the DAG as well as
variables. Each form takes a vector of polynomials in place of one, and makes
one operation on the variables of all of them, with a vector of results:

\code
  // with DAG variables as keys
  typedef mc::SPoly<mc::FFVar const*, mc::lt_FFVar> FFPoly;
  FFPoly PX( &X[0] ), PY( &X[1] );
  mc::FFVar F1 = mc::FFSPoly<I>()( sqr( PX ) - 2. * PX * PY + PY );

  // with a map from the keys to DAG variables or expressions
  std::map<unsigned, mc::FFVar> M{ { 0, X[0] + X[1] }, { 1, exp( X[1] ) } };
  mc::FFVar F2 = mc::FFSPoly<I>()( p, M );

  // several polynomials as one operation
  std::vector<mc::FFVar> F3 = mc::FFSPoly<I>()( { p, p.diff( 0 ) }, X );
\endcode

The operation keeps a copy of the polynomials keyed by the positions of its
operands, each in the basis it was built in -- monomial or Chebyshev -- and
nothing of what was given, which need not outlive the call.

\section sec_FFSPOLY_bound How are the polynomials bounded and relaxed?

In interval arithmetic the bound of a polynomial is the sum of the bounds of
its terms, intersected with those of the range bounders in options.BOUNDER:
mc::SPolyBnd's NAIVE, LSB, BERNSTEIN and EIGEN, the second and the last by
default, with the degree of the Bernstein basis in options.BERNSTEIN_ORDER.
A variable at a power above one in a polynomial in the Chebyshev basis needs
a range within [-1,1].

The polyhedral relaxations are those of mc::FFEXTERN, selected by
options.RELAX:
- MC (default): the McCormick relaxation of the polynomial, as cuts in its
  operands;
- AUX: an auxiliary variable for each monomial, shared by the polynomials
  of the operation: each polynomial is one equality, linear in its
  monomials, and each monomial is relaxed as the product of the basis
  functions of its operands -- a chain of bilinear terms, whose partial
  products the monomials share, or the envelopes of the multilinear term
  where the ranges of the basis functions are centred at zero
  (options.PRODUCT, BILINEAR by default). This is the form MONOM of
  options.AUXFORM; the form QUAD, in its place or with it, is below;
- SCM: the polynomial itself in the Bernstein basis over the ranges of the
  operands, as cuts at the vertices of that box
  (mc::SPolyBnd::bernstein_cuts), without a remainder. The degree of the
  basis in each operand is the higher of options.SCMODORD and
  options.SCBERNORD, or the degree of the polynomial in the operand if
  higher. The number of coefficients and of cuts is exponential in the
  number of operands of a polynomial;
- INT, SB, PWCS and PWLS, as for the other external operations.

The backward propagation of interval bounds contracts the operands through
the expression of the terms (options.REVAL).

\section sec_FFSPOLY_quad How do I relax the polynomials as quadratic forms?

With QUAD in options.AUXFORM, the relaxation AUX takes the polynomials of
the operation in a basis as quadratic forms in a vector of monomials, which
mc::SQuad builds for all of them (\ref page_SQUAD): one equality per
polynomial, quadratic in the monomials, and one for each auxiliary monomial
of the vector, the product of two others. Every product of two monomials in
these equalities is an auxiliary variable with the cuts of a bilinear term
or of a square -- or stays a quadratic term of the cuts in a polyhedral
image that keeps them (both ALLOW_QUAD and AGGREG_LQ of its options). The
monomials are variables with the ranges of their basis functions; with both
MONOM and QUAD in options.AUXFORM, the cuts of the two forms are on the same
variables for the monomials they have in common, and the relaxation is at
least as tight as each.
\code
      mc::FFSPoly<I> Op;
      mc::FFVar F = Op( P, X );
      Op.options.RELAX   = { Op.options.AUX };
      Op.options.AUXFORM = { Op.options.QUAD };  // or { MONOM, QUAD }
      Op.options.DCCUTS  = 2;
      Op.options.PSDCUTS = 1;
\endcode
The options of this form:
- options.SQUAD, those of mc::SQuad: the order in which the monomials are
  processed (ORDER), and the reduction constraints (REDUC), further
  equalities between products of the monomials of the vector;
- options.DCCUTS: with 1, each separable part of a form that has several
  terms is decomposed, by the eigenvalues of its matrix, into a combination
  of squares of linear terms in the monomials, each with the cuts of a
  square, in place of the separate products; with 2, both are appended.
  options.DCTOL and options.DCMAXRATIO are the eigenvalue below which a
  square is left out and the width beyond which a part is not decomposed
  (mc::SPolyBnd::QuadOptions);
- options.PSDCUTS: with 1, the cuts of the positive semi-definite conditions
  on pairs of monomials, that the squares of their sum and of their
  difference are not negative; with 2, those on triplets too
  (mc::SQuad::tighten).

The quadratic forms relate products of monomials that the form MONOM
relaxes apart. The six-hump camel function over [-2,2]x[-1,1], whose range
is [-1.03,5.73], is bounded by [-38.7,42.4] with MONOM and by [-11.8,7.4]
with QUAD, through <tt>x^4 = (x^2)^2</tt> and <tt>x^6 = x^2 x^4</tt>. The
polynomial <tt>(x^2-y)^2 + (x-1)^2</tt>, expanded, over [-1.5,1.5]x[-0.5,2]
is bounded from below by -3.88 with MONOM, -2.80 with QUAD, -0.73 with
DCCUTS and 0 with PSDCUTS. Neither form is the tighter in general:
<tt>x^2 y - x y^2 + x^2 y^2 - x y</tt> over [-1,1]^2 is bounded from below
by -2 with MONOM and by -3 with QUAD.

\section sec_FFSPOLY_diff How are the polynomials differentiated?

The forward and backward differentiation of the DAG insert the derivative
polynomials that are not zero as one more mc::FFSPoly operation on the same
operands, with the options of the first: the derivatives have the same
bounders and relaxations, and can be differentiated again.

\code
  auto dFdX = DAG.SBAD( { F }, X );     // the derivative polynomials
\endcode

\section sec_FFSPOLY_models How do I insert the polynomial part of a
polynomial model?

The polynomial part of a variable of a polynomial model -- a dense Chebyshev
or Taylor model (mc::CVar, mc::TVar), a sparse Chebyshev model (mc::SCVar,
mc::SICVar) -- is a polynomial in the scaled variables of the model.
mc::FFSPoly::polynomial gives it as a sparse polynomial, in the basis of the
model, and mc::FFSPoly::scaled gives the scaled variables as expressions of
the DAG variables: together, the polynomial part as an operation of the DAG.
The remainder of the model is not part of it.

\code
  #include "cmodel.hpp"

  mc::CModel<I> CM( 2, 4 );                  // two variables, order 4
  mc::CVar<I> CX( &CM, 0, I(-1.,1.5) ), CY( &CM, 1, I(0.,2.) );
  mc::CVar<I> CF = exp( CX ) * CY;           // model of a function

  mc::FFVar FP = mc::FFSPoly<I>()( mc::FFSPoly<I>::polynomial( CF ),
                                   mc::FFSPoly<I>::scaled( CM, X ) );
  I const R = CF.R();                        // exp(x)*y is in FP + R
\endcode

For the dense models the keys of the polynomial are the positions of the
variables in the model, and the scaled variables are a vector in that order;
for the sparse models they are the keys of the model, and the scaled
variables a map. For a model with interval coefficients (mc::SICVar),
<tt>polynomial( CV, rem )</tt> gives the polynomial of the midpoints and the
bound <a>rem</a> of the rest of the coefficients.

\section sec_FFSPOLY_python What about Python?

In pymcpp, <tt>FFSPoly</tt> takes the same three forms -- an <tt>FFPoly</tt>,
an <tt>SPoly</tt> with a list of DAG variables, an <tt>SPoly</tt> with a
dictionary -- and lists of polynomials, and has the same options;
<tt>FFSPoly.polynomial</tt> and <tt>FFSPoly.scaled</tt> are there for the
polynomial models; <tt>SPolyBnd</tt> bounds an <tt>SPoly</tt> or an
<tt>FFPoly</tt> over a box.
The notebook <tt>notebook/ffspoly.ipynb</tt> goes through both.
*/

#ifndef MC__FFSPOLY_HPP
#define MC__FFSPOLY_HPP

#include <cfloat>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "ffextern.hpp"
#include "ffhome.hpp"
#include "interval.hpp"
#include "sicmodel.hpp"
#include "spolybnd.hpp"
#include "squad.hpp"

namespace mc
{

// Dense polynomial models (cmodel.hpp, tmodel.hpp), whose polynomial parts
// mc::FFSPoly::polynomial converts: their headers are for the caller to include
template <typename U>
class CVar;
template <typename U>
class TVar;

//! @brief C++ class for a vector of sparse polynomials as a map of their
//! variables, for the external operation mc::FFSPoly
////////////////////////////////////////////////////////////////////////
//! mc::SPolyMap holds sparse polynomials (mc::SPoly) in the same operands,
//! keyed by the position of the operand, each in the basis it was given in
//! -- monomial or Chebyshev -- with what the operation needs of them:
//! evaluation in the arithmetics of MC++, Jacobian, directional derivative
//! and adjoint from the derivative polynomials, expression tree of the
//! termwise expansion and backward propagation of interval bounds through
//! that tree, and the monomials of the polynomials as expressions of the
//! operands (monomials), for the relaxation in auxiliary variables. Its
//! interval bounds are the termwise ones intersected with those of the
//! bounders of mc::SPolyBnd in Options::BOUNDER.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class SPolyMap
////////////////////////////////////////////////////////////////////////
{
 public:
  //! @brief Sparse polynomial in the operands, keyed by their position
  typedef SPoly<unsigned> t_spoly;
  //! @brief Range bounders of the polynomials
  typedef SPolyBnd<T> t_bnd;

  //! @brief Options of mc::SPolyMap
  struct Options
  {
    //! @brief Range bounders (see mc::SPolyBnd)
    typedef typename t_bnd::Options::BOUNDER_TYPE BOUNDER_TYPE;
    static constexpr BOUNDER_TYPE NAIVE     = t_bnd::Options::NAIVE;
    static constexpr BOUNDER_TYPE LSB       = t_bnd::Options::LSB;
    static constexpr BOUNDER_TYPE BERNSTEIN = t_bnd::Options::BERNSTEIN;
    static constexpr BOUNDER_TYPE EIGEN     = t_bnd::Options::EIGEN;
    //! @brief Products of the basis functions of a monomial (see
    //! mc::SPolyBnd::monomial)
    typedef typename t_bnd::PRODUCT_TYPE PRODUCT_TYPE;
    static constexpr PRODUCT_TYPE BILINEAR    = t_bnd::BILINEAR;
    static constexpr PRODUCT_TYPE MULTILINEAR = t_bnd::MULTILINEAR;
    //! @brief Forms of the polynomials in the relaxation AUX
    enum AUXFORM_TYPE
    {
      MONOM = 0,  //!< Each polynomial is linear in its monomials, which are
                  //!< relaxed as products of the basis functions of the
                  //!< operands
      QUAD        //!< Each polynomial is a quadratic form in a vector of
                  //!< monomials (mc::SQuad), whose auxiliary monomials are
                  //!< defined by quadratic equalities
    };
    //! @brief Constructor
    Options() { reset(); }
    //! @brief Reset the options to their default values
    void
    reset()
    {
      BOUNDER         = {LSB, EIGEN};
      BERNSTEIN_ORDER = 0;
      REVAL           = true;
      AUXFORM         = {MONOM};
      PRODUCT         = BILINEAR;
      SQUAD.reset();
      DCCUTS     = 0;
      DCTOL      = 1e-12;
      DCMAXRATIO = 10.;
      PSDCUTS    = 0;
    }
    //! @brief Bounders whose interval bounds are intersected with the
    //! termwise bound of a polynomial; none if empty. Default: LSB and
    //! EIGEN. The Bernstein bounder forms a number of coefficients that is
    //! exponential in the number of variables of the polynomial
    std::set<BOUNDER_TYPE> BOUNDER;
    //! @brief Degree of the Bernstein basis in each variable for the bounder
    //! BERNSTEIN; the degree of the polynomial in the variable if lower
    unsigned BERNSTEIN_ORDER;
    //! @brief Whether the backward propagation of interval bounds contracts
    //! the operands through the termwise expansion (otherwise it only
    //! intersects the bounds of the results)
    bool REVAL;
    //! @brief Relaxation AUX: how a monomial with three basis functions or
    //! more is relaxed. BILINEAR: a chain of binary products in the order of
    //! the operands, each with its bilinear envelopes and an auxiliary
    //! variable; the monomials share the partial products that they have in
    //! common. MULTILINEAR: the envelopes of the multilinear term, without
    //! auxiliary variables for partial products and with a number of cuts
    //! that doubles with each basis function. These envelopes are those of
    //! a box centred at zero: they are used where the ranges of the basis
    //! functions are all centred at zero -- as the Chebyshev polynomials of
    //! operands that range over [-1,1] are, and the odd powers of operands
    //! with ranges centred at zero -- and the chain otherwise. Over such a
    //! box the chain encloses a monomial as tightly as its envelopes do,
    //! and the partial products that the chains share relate the monomials
    //! to one another, which the envelopes do not. Default: BILINEAR
    PRODUCT_TYPE PRODUCT;
    //! @brief Relaxation AUX: forms of the polynomials whose cuts are
    //! appended, on the same variables for the monomials that the forms have
    //! in common. MONOM: one equality per polynomial, linear in its
    //! monomials, each monomial with the cuts of the product of the basis
    //! functions of its operands (see PRODUCT). QUAD: one equality per
    //! polynomial, quadratic in a vector of monomials that mc::SQuad builds
    //! for all the polynomials of the operation in a basis, together with
    //! the quadratic equalities that define its auxiliary monomials; every
    //! product of two monomials is an auxiliary variable with the cuts of a
    //! bilinear term or of a square -- or stays a quadratic term of the cuts
    //! where the image keeps such terms (both ALLOW_QUAD and AGGREG_LQ of
    //! its options). MONOM if empty. Default: MONOM
    std::set<AUXFORM_TYPE> AUXFORM;
    //! @brief Relaxation AUX, form QUAD: options of the decomposition into
    //! quadratic forms (mc::SQuad::Options: ORDER, PREPROC, REDUC, ...); the
    //! basis is that of the polynomials, whatever SQUAD.BASIS
    SQuad<unsigned>::Options SQUAD;
    //! @brief Relaxation AUX, form QUAD: cuts of the quadratic forms. 0: the
    //! products of two monomials separately; 1: each separable part of a
    //! form with several terms decomposed, by the eigenvalues of its matrix,
    //! into a combination of squares of linear terms in the monomials
    //! (difference of convex terms), in place of its separate products; 2:
    //! both. Default: 0
    unsigned DCCUTS;
    //! @brief Eigenvalue below which, relative to the largest one in
    //! magnitude, a square of the DC cuts gets no variable (see
    //! mc::SPolyBnd::QuadOptions). Default: 1e-12
    double DCTOL;
    //! @brief Width of a square of the DC cuts above which, relative to the
    //! width of the part, the part is not decomposed (see
    //! mc::SPolyBnd::QuadOptions). Default: 10
    double DCMAXRATIO;
    //! @brief Relaxation AUX, form QUAD: positive semi-definite conditions
    //! on the vector of monomials, as cuts. 0: none; 1: on pairs of
    //! monomials; 2: on triplets too (mc::SQuad::tighten). Default: 0
    unsigned PSDCUTS;
  };

 private:
  //! @brief Storage of the options: of the map's own, or those of the home of
  //! the operation in a DAG (see mc::ffhome_traits<SPolyMap<T>>)
  std::shared_ptr<Options> _popt;

 public:
  //! @brief Options of the map: its own, or, for the copy that a DAG holds,
  //! those of the operations on it (mc::FFSPoly::options)
  Options& options;

 private:
  //! @brief Number of operands
  size_t _nvar;
  //! @brief Polynomials, keyed by the positions of the operands
  std::vector<t_spoly> _pol;
  //! @brief Stamp of the content (mc::ffhome_uid)
  size_t _uid;

  //! @brief Protection of the derivative polynomials and of the expression
  //! tree, both made on demand
  mutable std::mutex _mtx;
  //! @brief Derivative polynomials, row-major: of polynomial k in operand i
  //! at k*nvar()+i
  mutable std::vector<t_spoly> _jac;
  //! @brief Expression tree of the termwise expansion, for the polyhedral
  //! relaxation with auxiliary variables and the backward propagation
  mutable FFGraph* _dag;
  mutable std::vector<FFVar> _varin, _varout;
  mutable FFSubgraph _codelist;
  mutable std::vector<PolVar<T>> _wkPOL;
  mutable std::vector<T> _wkI;
  //! @brief Operands at a power above one in a polynomial in the Chebyshev
  //! basis, and the dependents of the expression tree with the Chebyshev
  //! polynomials of these operands expanded by their recurrence: for the
  //! polyhedral relaxation where the range of such an operand is not [-1,1],
  //! which the cuts of a Chebyshev operation are made for
  mutable std::set<unsigned> _chebvar;
  mutable std::vector<FFVar> _varoutx;
  mutable FFSubgraph _codelistx;
  mutable std::vector<PolVar<T>> _wkPOLx;

 public:
  //! @brief Monomial of the polynomials, and their order
  typedef typename t_bnd::t_mon t_mon;
  typedef typename t_bnd::lt_mon lt_mon;

  //! @brief Monomials of the polynomials in one basis as expressions of the
  //! operands, in the expression tree of the map (see monomials)
  struct Monomials
  {
    //! @brief Expression of each monomial of order one or more, and of the
    //! basis functions of the monomials in several operands: an operand
    //! for a monomial of order one, an operation otherwise
    std::map<t_mon, FFVar, lt_mon> mapmon;
    //! @brief Monomials of order two or more, and their expressions
    std::vector<t_mon> vmon;
    std::vector<FFVar> vdep;
    //! @brief Operations of the expressions in vdep
    FFSubgraph codelist;
  };

  //! @brief Decomposition into quadratic forms
  typedef SQuad<unsigned> t_quad;

  //! @brief Quadratic forms of the polynomials in one basis (see quadratic)
  struct Quadratic
  {
    //! @brief Monomials and quadratic forms (mc::SQuad)
    t_quad env;
    //! @brief Polynomial of each quadratic form in env.MatFct()
    std::vector<unsigned> pol;
    //! @brief Options that the forms were made with
    int order;
    bool preproc, reduc;
    unsigned psd;
  };

 private:
  //! @brief Monomials of the polynomials, made on demand: by basis, and
  //! whether the Chebyshev polynomials are expanded
  mutable std::unique_ptr<Monomials> _dict[4];
  //! @brief Quadratic forms of the polynomials in each basis, made on demand
  mutable std::unique_ptr<Quadratic> _quad[2];

  //! @brief Passes and threshold of the backward propagation
  static constexpr unsigned _CPMAX = 5;
  static constexpr double _CPTHRES = 1e4 * DBL_EPSILON;
  static constexpr double _CPINF   = 1e30;

  //! @brief Check that the variables of the polynomials are operands
  void
  _check() const
  {
    for (auto const& pol : _pol)
      if (!pol.setvar().empty() && *pol.setvar().rbegin() >= _nvar)
        throw std::runtime_error("mc::SPolyMap ** Variable " +
                                 std::to_string(*pol.setvar().rbegin()) +
                                 " of a polynomial beyond its " +
                                 std::to_string(_nvar) + " operands\n");
  }

  //! @brief Values in x of the variables of a polynomial
  template <typename U>
  static std::map<unsigned, U>
  _operands(t_spoly const& pol, U const* x)
  {
    std::map<unsigned, U> xm;
    for (auto const& var : pol.setvar()) xm.emplace(var, x[var]);
    return xm;
  }

  //! @brief Value of a polynomial at x in the arithmetic of x: sum of its
  //! terms
  template <typename U>
  U
  _value(t_spoly const& pol, U const* x) const
  {
    return pol.eval(_operands(pol, x));
  }

  //! @brief Interval bound of a polynomial: the termwise bound, intersected
  //! with the bounds of the bounders in Options::BOUNDER
  T _value(t_spoly const& pol, T const* x) const;

  //! @brief Value of a polynomial at x in the arithmetic of x, with the
  //! Chebyshev polynomials of the variables expanded by their recurrence
  template <typename U>
  U _value_expanded(t_spoly const& pol, U const* x) const;

  //! @brief Derivative polynomials
  void _set_jac() const;

  //! @brief Build the expression tree of the termwise expansion
  void _set_dag() const;

 public:
  //! @brief Constructor for the polynomials <a>vPol</a> in <a>nvar</a>
  //! operands, keyed by their position
  explicit SPolyMap(std::vector<t_spoly> const& vPol = std::vector<t_spoly>(),
                    size_t const nvar                = 0)
      : _popt(std::make_shared<Options>()),
        options(*_popt),
        _nvar(nvar),
        _pol(vPol),
        _uid(ffhome_uid()),
        _dag(nullptr)
  {
    _check();
  }

  //! @brief Constructor for the polynomial <a>pol</a> in <a>nvar</a>
  //! operands, keyed by their position
  SPolyMap(t_spoly const& pol, size_t const nvar)
      : _popt(std::make_shared<Options>()),
        options(*_popt),
        _nvar(nvar),
        _pol(1, pol),
        _uid(ffhome_uid()),
        _dag(nullptr)
  {
    _check();
  }

  //! @brief Copy constructor: the copy keeps the stamp, has a copy of the
  //! options, and builds an expression tree of its own
  SPolyMap(SPolyMap const& other)
      : _popt(std::make_shared<Options>(other.options)),
        options(*_popt),
        _nvar(other._nvar),
        _pol(other._pol),
        _uid(other._uid),
        _dag(nullptr)
  {
  }

  //! @brief Copy that reads its options from <a>popt</a>: the options of the
  //! operations on it, for the copy that a DAG holds
  SPolyMap(SPolyMap const& other, std::shared_ptr<Options> const& popt)
      : _popt(popt ? popt : std::make_shared<Options>(other.options)),
        options(*_popt),
        _nvar(other._nvar),
        _pol(other._pol),
        _uid(other._uid),
        _dag(nullptr)
  {
  }

  //! @brief Assignment operator
  SPolyMap&
  operator=(SPolyMap const& other)
  {
    if (this == &other) return *this;
    options = other.options;
    _nvar   = other._nvar;
    _pol    = other._pol;
    _uid    = other._uid;
    _jac.clear();
    delete _dag;
    _dag = nullptr;
    _varin.clear();
    _varout.clear();
    _codelist.clear();
    _wkPOL.clear();
    _wkI.clear();
    _chebvar.clear();
    _varoutx.clear();
    _codelistx.clear();
    _wkPOLx.clear();
    for (auto& dict : _dict) dict.reset();
    for (auto& quad : _quad) quad.reset();
    return *this;
  }

  virtual ~SPolyMap() { delete _dag; }

  //! @brief Polynomials of the map, keyed by the positions of the operands
  std::vector<t_spoly> const&
  polynomials() const
  {
    return _pol;
  }

  //! @brief Number of operands of the map
  size_t
  nvar() const
  {
    return _nvar;
  }

  //! @brief Number of results of the map: the polynomials
  size_t
  nout() const
  {
    return _pol.size();
  }

  //! @brief Stamp of the content (mc::ffhome_uid), kept by the copies
  size_t
  uid() const
  {
    return _uid;
  }

  //! @brief Name of the external operations on the map
  static std::string
  tag()
  {
    return "SPOLY";
  }

  //! @brief Values of the polynomials at x in the arithmetic of x: sum of the
  //! terms; in the interval type, intersected with the bounds of the
  //! bounders in Options::BOUNDER
  template <typename U>
  void
  eval(U const* x, U* y) const
  {
    for (size_t k = 0; k < _pol.size(); ++k) y[k] = _value(_pol[k], x);
  }

  //! @brief Polyhedral image through the expression tree of the termwise
  //! expansion: an auxiliary variable for each basis function and product
  void
  eval(PolVar<T> const* x, PolVar<T>* y)
  {
    _set_dag();
    // The cuts of a Chebyshev operation are for an operand in [-1,1]
    bool native = true;
    for (auto const& var : _chebvar)
      if (Op<T>::l(x[var].range()) != -1. || Op<T>::u(x[var].range()) != 1.)
      {
        native = false;
        break;
      }
    if (native)
      _dag->eval(_codelist, _wkPOL, _varout.size(), _varout.data(), y,
                 _varin.size(), _varin.data(), x);
    else
      _dag->eval(_codelistx, _wkPOLx, _varoutx.size(), _varoutx.data(), y,
                 _varin.size(), _varin.data(), x);
  }

  //! @brief Contract the bounds x on the operands and y on the polynomials:
  //! false if no point of x has its values in y
  bool reval(T* x, T* y) const;

  //! @brief Jacobian at x in the arithmetic of x (row-major), from the
  //! derivative polynomials, and the values in y if given
  template <typename U>
  void
  grad(U const* x, U* J, U* y = nullptr) const
  {
    _set_jac();
    for (size_t k = 0; k < _jac.size(); ++k) J[k] = _value(_jac[k], x);
    if (y) eval(x, y);
  }

  //! @brief Directional derivative along dx, and the values in y if given
  template <typename U>
  void
  tang(U const* x, U const* dx, U* dy, U* y = nullptr) const
  {
    std::vector<U> G(_pol.size() * _nvar);
    grad(x, G.data(), y);
    for (size_t k = 0; k < _pol.size(); ++k)
    {
      U s = G[k * _nvar] * dx[0];
      for (size_t i = 1; i < _nvar; ++i) s = s + G[k * _nvar + i] * dx[i];
      dy[k] = s;
    }
  }

  //! @brief Product of the transposed Jacobian with the weights ay of the
  //! polynomials, and the values in y if given
  template <typename U>
  void
  adj(U const* x, U const* ay, U* ax, U* y = nullptr) const
  {
    std::vector<U> G(_pol.size() * _nvar);
    grad(x, G.data(), y);
    for (size_t i = 0; i < _nvar; ++i)
    {
      U s = ay[0] * G[i];
      for (size_t k = 1; k < _pol.size(); ++k) s = s + ay[k] * G[k * _nvar + i];
      ax[i] = s;
    }
  }

  //! @brief Variables of the expression tree: the operands
  std::vector<FFVar> const&
  varin() const
  {
    _set_dag();
    return _varin;
  }

  //! @brief Dependents of the expression tree: the polynomials -- with the
  //! Chebyshev polynomials of the operands as Chebyshev operations, or
  //! expanded by their recurrence if <a>expanded</a>
  std::vector<FFVar> const&
  varout(bool const expanded = false) const
  {
    _set_dag();
    return expanded ? _varoutx : _varout;
  }

  //! @brief Expression tree of the termwise expansion
  FFGraph*
  dag() const
  {
    _set_dag();
    return _dag;
  }

  //! @brief Operands at a power above one in a polynomial in the Chebyshev
  //! basis: a Chebyshev operation on one of them is relaxed for a range
  //! [-1,1] of the operand
  std::set<unsigned> const&
  chebvar() const
  {
    _set_dag();
    return _chebvar;
  }

  //! @brief Monomials of the polynomials that are in the basis
  //! <a>basis</a>, as expressions of the operands varin() in the expression
  //! tree of the map: chains of binary products of the basis functions of
  //! the operands, in the order of the operands, with the Chebyshev
  //! polynomials as Chebyshev operations, or expanded by their recurrence
  //! if <a>expand</a> (see mc::SPolyBnd::monomials). The polynomials of the
  //! map share the monomials, and the monomials their common partial
  //! products. The basis functions of the monomials in several operands
  //! come with them. Made on the first call for each set of arguments
  Monomials const&
  monomials(int const basis, bool const expand) const
  {
    _set_dag();
    bool const cheb  = (basis == t_spoly::Options::CHEB);
    size_t const pos = (cheb ? 1 : 0) + (cheb && expand ? 2 : 0);
    std::lock_guard<std::mutex> lock(_mtx);
    if (_dict[pos]) return *_dict[pos];

    auto dict = std::make_unique<Monomials>();
    std::map<unsigned, FFVar> var;
    for (unsigned i = 0; i < _nvar; ++i) var.emplace(i, _varin[i]);
    try
    {
      for (auto const& pol : _pol)
      {
        if (pol.basis() != basis) continue;
        t_bnd::monomials(pol.mapmon(), basis, var, dict->mapmon, cheb && expand,
                         Options::BILINEAR);
        // the basis functions of the monomials in several operands
        std::map<t_mon, double, lt_mon> factors;
        for (auto const& [mon, coef] : pol.mapmon())
          if (mon.expr.size() > 1)
            for (auto const& [ivar, ord] : mon.expr)
              factors.emplace(t_mon(ivar, ord), 1.);
        t_bnd::monomials(factors, basis, var, dict->mapmon, cheb && expand,
                         Options::BILINEAR);
      }
    }
    catch (typename t_bnd::Exceptions const& e)
    {
      throw std::runtime_error("mc::SPolyMap::monomials ** " + e.what() + "\n");
    }
    for (auto const& [mon, expr] : dict->mapmon)
    {
      if (mon.tord < 2) continue;
      dict->vmon.push_back(mon);
      dict->vdep.push_back(expr);
    }
    if (!dict->vdep.empty())
      dict->codelist = _dag->subgraph(dict->vdep.size(), dict->vdep.data());
    _dict[pos] = std::move(dict);
    return *_dict[pos];
  }

  //! @brief Quadratic forms of the polynomials that are in the basis
  //! <a>basis</a>: a vector of monomials for all of them, one quadratic form
  //! per polynomial, the quadratic equalities that define the auxiliary
  //! monomials and, with Options::PSDCUTS, positive semi-definite conditions
  //! (mc::SQuad with the options Options::SQUAD). Made on the first call,
  //! and again after a change of these options
  Quadratic const&
  quadratic(int const basis) const
  {
    std::lock_guard<std::mutex> lock(_mtx);
    auto& quad = _quad[basis == t_spoly::Options::CHEB ? 1 : 0];
    if (quad && quad->order == options.SQUAD.ORDER &&
        quad->preproc == options.SQUAD.PREPROC &&
        quad->reduc == options.SQUAD.REDUC && quad->psd == options.PSDCUTS)
      return *quad;

    quad                    = std::make_unique<Quadratic>();
    quad->order             = options.SQUAD.ORDER;
    quad->preproc           = options.SQUAD.PREPROC;
    quad->reduc             = options.SQUAD.REDUC;
    quad->psd               = options.PSDCUTS;
    quad->env.options       = options.SQUAD;
    quad->env.options.BASIS = basis;
    std::vector<t_spoly> vPol;
    for (unsigned k = 0; k < _pol.size(); ++k)
    {
      if (_pol[k].basis() != basis) continue;
      vPol.push_back(_pol[k]);
      quad->pol.push_back(k);
    }
    if (vPol.empty()) return *quad;
    try
    {
      quad->env.process(vPol.size(), vPol.data(), &t_spoly::mapmon, basis);
      if (options.PSDCUTS) quad->env.tighten(options.PSDCUTS > 1);
    }
    catch (typename t_quad::Exceptions& e)
    {
      quad.reset();
      throw std::runtime_error("mc::SPolyMap::quadratic ** " + e.what() + "\n");
    }
    return *quad;
  }
};

template <typename T>
inline T
SPolyMap<T>::_value(t_spoly const& pol, T const* x) const
{
  try
  {
    // The bounds of the basis functions serve the termwise bound and the
    // bounders; a variable of the Chebyshev basis at a power above one needs
    // its range within [-1,1]
    auto const bndbasis =
        t_bnd::basis(pol.mapmon(), pol.basis(), _operands(pol, x));
    T bnd = t_bnd::naive(pol.mapmon(), pol.basis(), bndbasis);
    if (options.BOUNDER.empty() || pol.maxord() < 2) return bnd;
    T bndinter;
    if (Op<T>::inter(bndinter, bnd,
                     t_bnd::bound(pol.mapmon(), pol.basis(), bndbasis,
                                  options.BOUNDER, options.BERNSTEIN_ORDER)))
      bnd = bndinter;
    return bnd;
  }
  catch (typename t_bnd::Exceptions const& e)
  {
    throw std::runtime_error("mc::SPolyMap::eval ** " + e.what() + "\n");
  }
}

template <typename T>
template <typename U>
inline U
SPolyMap<T>::_value_expanded(t_spoly const& pol, U const* x) const
{
  if (pol.setvar().empty())
    return U(pol.mapmon().empty() ? 0. : pol.mapmon().begin()->second);
  std::map<unsigned, unsigned> degree;
  for (auto const& [mon, coef] : pol.mapmon())
    for (auto const& [var, ord] : mon.expr)
      if (ord > degree[var]) degree[var] = ord;
  bool const cheb = (pol.basis() == t_spoly::Options::CHEB);
  std::map<unsigned, std::vector<U>> basis;
  for (auto const& [var, deg] : degree)
  {
    std::vector<U>& B = basis[var];
    B.push_back(U(1.));
    B.push_back(x[var]);
    for (unsigned k = 2; k <= deg; ++k)
    {
      if (!cheb)
        B.push_back(Op<U>::pow(x[var], (int)k));
      else if (k == 2)
        B.push_back(2. * Op<U>::sqr(x[var]) - 1.);
      else
        B.push_back(2. * x[var] * B[k - 1] - B[k - 2]);
    }
  }
  return t_bnd::naive(pol.mapmon(), pol.basis(), basis);
}

template <typename T>
inline void
SPolyMap<T>::_set_jac() const
{
  std::lock_guard<std::mutex> lock(_mtx);
  if (!_jac.empty() || _pol.empty() || !_nvar) return;
  std::vector<t_spoly> jac(_pol.size() * _nvar);
  for (size_t k = 0; k < _pol.size(); ++k)
    for (auto const& var : _pol[k].setvar())
      jac[k * _nvar + var] = _pol[k].diff(var);
  _jac.swap(jac);
}

template <typename T>
inline void
SPolyMap<T>::_set_dag() const
{
  std::lock_guard<std::mutex> lock(_mtx);
  if (_dag) return;
  _dag   = new FFGraph;
  _varin = _dag->add_vars(_nvar, "X");
  _varout.resize(_pol.size());
  for (size_t k = 0; k < _pol.size(); ++k)
    _varout[k] = _value(_pol[k], _varin.data());
  _codelist.clear();

  // The same with the Chebyshev polynomials expanded, where there are some
  _chebvar.clear();
  for (auto const& pol : _pol)
    if (pol.basis() == t_spoly::Options::CHEB)
      for (auto const& [mon, coef] : pol.mapmon())
        for (auto const& [var, ord] : mon.expr)
          if (ord > 1) _chebvar.insert(var);
  _varoutx = _varout;
  if (!_chebvar.empty())
    for (size_t k = 0; k < _pol.size(); ++k)
      if (_pol[k].basis() == t_spoly::Options::CHEB)
        _varoutx[k] = _value_expanded(_pol[k], _varin.data());
  _codelistx.clear();
}

template <typename T>
inline bool
SPolyMap<T>::reval(T* x, T* y) const
{
  // forward: bounds on the polynomials
  for (size_t k = 0; k < _pol.size(); ++k)
    if (!Op<T>::inter(y[k], y[k], _value(_pol[k], x))) return false;
  if (!options.REVAL || _pol.empty()) return true;

  // backward: through the termwise expansion
  _set_dag();
  T const inf = (2. * Op<T>::zeroone() - 1.) * _CPINF;
  return _dag->reval(_codelist, _wkI, _varout.size(), _varout.data(), y,
                     _varin.size(), _varin.data(), x, inf, _CPMAX,
                     _CPTHRES) >= 0;
}

//! @brief Options of the operations on sparse polynomials (mc::FFSPoly): those
//! of their relaxations (mc::FFEXTERN_OPTIONS) and those of the map
//! (mc::SPolyMap::Options)
template <typename T>
struct FFEXTERN_OPTIONS<T, SPolyMap<T>> : public FFEXTERN_OPTIONS<T, void>,
                                          public SPolyMap<T>::Options
{
  //! @brief Default constructor
  FFEXTERN_OPTIONS() { reset(); }
  //! @brief Reset options
  void
  reset()
  {
    FFEXTERN_OPTIONS<T, void>::reset();
    SPolyMap<T>::Options::reset();
  }
};

//! @brief Copies of an mc::SPolyMap for a DAG: the copy that a home holds
//! reads the options of that home (see mc::ffhome_traits)
template <typename T>
struct ffhome_traits<SPolyMap<T>>
{
  static std::shared_ptr<SPolyMap<T>>
  copy(SPolyMap<T> const& obj)
  {
    return std::make_shared<SPolyMap<T>>(obj);
  }
  template <typename OPT>
  static auto
  copy(SPolyMap<T> const& obj, std::shared_ptr<OPT> const& popt)
      -> decltype(std::shared_ptr<typename SPolyMap<T>::Options>(popt),
                  std::shared_ptr<SPolyMap<T>>())
  {
    return std::make_shared<SPolyMap<T>>(
        obj, std::shared_ptr<typename SPolyMap<T>::Options>(popt));
  }
};

//! @brief C++ class for sparse polynomials as an external DAG operation
////////////////////////////////////////////////////////////////////////
//! mc::FFSPoly is one or several sparse polynomials (mc::SPoly) of DAG
//! variables as an external operation. It derives from
//! mc::FFEXTERN<T,mc::SPolyMap<T>>, as mc::FFDAGEXT does for an expression
//! tree: mc::FFEXTERN gives the relaxations, and mc::FFHOME below it the
//! options and one home of the polynomials per DAG; the evaluation, the
//! differentiation and the relaxations that are specific to polynomials
//! are its own. The template parameter is the interval type.
//!
//! <b>Insertion.</b> A polynomial is given either with DAG variables as its
//! keys (mc::SPoly<FFVar const*,lt_FFVar>, FFPoly in Python), its variables
//! then being the operands; or with keys of another type together with the
//! operands -- a vector, for keys that are the positions in it, or a map
//! from the keys. The operation keeps a copy of the polynomials keyed by
//! the positions of its operands, in the basis of each polynomial, and
//! nothing of the polynomials or the variables given, which need not outlive
//! the call. A vector of polynomials makes one operation with one result
//! per polynomial, on the variables of all of them.
//!
//! <b>Evaluation.</b> Termwise in every arithmetic. The interval bounds are
//! the termwise ones intersected with those of the bounders in
//! options.BOUNDER (mc::SPolyBnd; options.BERNSTEIN_ORDER). A variable at a
//! power above one in a polynomial in the Chebyshev basis needs interval
//! bounds within [-1,1].
//!
//! <b>Relaxations and propagation.</b> Those of mc::FFEXTERN, selected by
//! options.RELAX. The relaxation AUX has an auxiliary variable for each
//! monomial of the polynomials, shared by the polynomials of the operation:
//! each polynomial is one equality, linear in its monomials, and each
//! monomial is relaxed as the product of the basis functions of its
//! operands, themselves auxiliary variables with the cuts of a power or of
//! a Chebyshev polynomial. The product is a chain of bilinear terms or a
//! multilinear term (options.PRODUCT). This is the form MONOM of
//! options.AUXFORM. With the form QUAD, in its place or with it, the
//! polynomials in a basis are quadratic forms in a vector of monomials
//! (mc::SQuad, options.SQUAD): one equality per polynomial and per
//! auxiliary monomial, quadratic in the monomials, with the products of two
//! monomials as auxiliary variables, parts of the forms decomposed into
//! squares (options.DCCUTS) and positive semi-definite conditions
//! (options.PSDCUTS). In the Chebyshev basis the basis
//! functions are Chebyshev operations where the operands at a power above
//! one range over [-1,1], which their cuts are made for, and are expanded
//! by their recurrence otherwise. The relaxation SCM takes the polynomials
//! as they are, not a polynomial model of them: their coefficients in the
//! Bernstein basis over
//! the ranges of the operands give the bounds of the results and the corner
//! cuts (mc::SPolyBnd::bernstein_cuts), without a remainder. The Bernstein
//! degree in each operand is the higher of options.SCMODORD and
//! options.SCBERNORD, as for the other operations of mc::FFEXTERN, or the
//! degree of the polynomial in the operand if higher: a polynomial of a
//! degree above options.SCMODORD is not truncated. An operand whose range is
//! a point is a constant there. The number of coefficients and of cuts is
//! exponential in the number of operands of a polynomial. The backward
//! propagation of interval bounds goes through the termwise expansion
//! (options.REVAL).
//!
//! <b>Differentiation.</b> The differentiation of the DAG inserts the
//! derivative polynomials that are not zero as another mc::FFSPoly
//! operation on the same operands, with the options of the first: it has
//! the same bounders and relaxations, and can be differentiated again.
//!
//! <b>Decomposition.</b> In the lifting arithmetic (mc::SLiftVar) the
//! polynomial is expanded, unless the environment keeps the factors or lifts
//! the integer powers, where the operation is lifted as a whole.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class FFSPoly
    ////////////////////////////////////////////////////////////////////////
    : public FFEXTERN<T, SPolyMap<T>>
{
  typedef FFEXTERN<T, SPolyMap<T>> t_Base;

 public:
  //! @brief How the DAG holds the map of an operation
  enum POLICY_TYPE
  {
    SHALLOW  = 0,  //!< The DAG refers to the map given, which it does not own
    COPY     = 1,  //!< The DAG holds a copy of the map: one per DAG
    TRANSFER = -1  //!< The DAG refers to the map given, and deletes it in the
                   //!< end
  };

  //! @brief Sparse polynomial keyed by the positions of the operands
  typedef SPoly<unsigned> t_spoly;
  //! @brief Sparse polynomial keyed by DAG variables
  typedef SPoly<FFVar const*, lt_FFVar> t_ffpoly;
  //! @brief Options of the operation: those of its relaxations
  //! (mc::FFEXTERN_OPTIONS) and of the polynomials (mc::SPolyMap::Options)
  typedef typename t_Base::Options Options;

  //! @brief Default constructor
  FFSPoly() : t_Base() {}

  //! @brief Copy constructor
  FFSPoly(FFSPoly<T> const& other) : t_Base(other) {}

  //! @brief Destructor
  virtual ~FFSPoly() {}

  //! @brief Map of the operation: after an insertion, the copy that the DAG
  //! holds (policy COPY), or the map given
  SPolyMap<T>&
  map() const
  {
    return this->object();
  }

 private:
  typedef typename t_Base::Home Home;
  typedef typename SPolyMap<T>::t_mon t_mon;
  typedef typename SPolyMap<T>::lt_mon lt_mon;

  //! @brief Relaxation AUX: polyhedral variables, in the image of the
  //! operation, of the expressions whose cuts are generated, and of all the
  //! monomials of the polynomials in each basis
  mutable std::vector<PolVar<T>> _AUXDep;
  mutable std::map<t_mon, PolVar<T>, lt_mon> _AUXMon[2];
  mutable std::vector<PolVar<T>> _AUXWk[2];
  //! @brief Relaxation AUX: monomials with the envelopes of a multilinear
  //! term, and their basis functions
  mutable std::vector<std::pair<PolVar<T>, std::vector<PolVar<T>>>> _AUXProd;
  //! @brief Relaxation AUX, quadratic forms: polyhedral variables of the
  //! monomials of the forms in each basis, and of the products of two
  //! monomials
  typedef typename SPolyMap<T>::t_quad t_quad;
  mutable std::map<t_mon, PolVar<T>, lt_mon> _AUXQMon[2];
  mutable std::map<typename t_quad::key_SQuad, PolVar<T>,
                   typename t_quad::map_SQuad::key_compare>
      _AUXQProd[2];

  //! @brief Insert this operation for the map <a>pMap</a> on the operands
  //! <a>vVar</a>
  std::vector<FFVar>
  _insert(std::vector<FFVar> const& vVar, SPolyMap<T>* pMap, int const policy)
  {
    if (!pMap || vVar.size() != pMap->nvar())
      throw std::runtime_error("mc::FFSPoly ** " + std::to_string(vVar.size()) +
                               " operands where the polynomials take " +
                               std::to_string(pMap ? pMap->nvar() : 0) + "\n");
    // home of the map in the DAG of the operands: made on its first
    // insertion there, with a copy of the map (policy > 0), found again
    // afterwards -- see mc::FFEXTERN::_attach
    this->owndata = false;
    this->_attach(this->_dag_of(vVar.size(), vVar.data()), pMap, policy);
    FFVar** ppRes = this->insert_external_operation(
        *this, this->_ptrObj->nout(), vVar.size(), vVar.data());
    std::vector<FFVar> vRes(this->_ptrObj->nout());
    for (size_t k = 0; k < vRes.size(); ++k) vRes[k] = *ppRes[k];
    return vRes;
  }

  //! @brief Derivative polynomials of the map of a home that are not zero,
  //! and their home
  struct Jacobian
  {
    //! @brief Stamp of the map that they were made from
    size_t stamp;
    //! @brief Polynomial and operand of each derivative
    std::vector<unsigned> row, col;
    //! @brief Home of the map of the derivatives
    std::weak_ptr<Home> home;
  };

  //! @brief Attach this handle to the home of the derivative polynomials of
  //! the map of <a>parent</a>: made on the first call for that map, in a home
  //! that has the options of its parent, and found again afterwards
  std::shared_ptr<Jacobian>
  _attach_jacobian(FFSPoly<T> const& parent)
  {
#ifdef MC__FFSPOLY_TRACE
    std::cerr << "FFSPoly::_attach_jacobian, home "
              << (parent._home ? "set" : "missing") << std::endl;
#endif
    if (!parent._home)
      throw std::runtime_error(
          "FFSPoly::_attach_jacobian ** Operation without a home\n");
    std::lock_guard<std::recursive_mutex> lock(this->_mutex());
    Home& home = *parent._home;
    std::shared_ptr<Jacobian> jac =
        std::static_pointer_cast<Jacobian>(home.aux);
    std::shared_ptr<Home> jachome;
    if (jac) jachome = jac->home.lock();
    if (!jachome || jac->stamp != home.obj->uid())
    {
      jac        = std::make_shared<Jacobian>();
      jac->stamp = home.obj->uid();
      std::vector<t_spoly> vDer;
      auto const& vPol = home.obj->polynomials();
      for (unsigned k = 0; k < vPol.size(); ++k)
        for (auto const& var : vPol[k].setvar())
        {
          t_spoly der = vPol[k].diff(var);
          if (!der.nmon()) continue;
          jac->row.push_back(k);
          jac->col.push_back(var);
          vDer.push_back(std::move(der));
        }
      this->_attach_derived(parent, new SPolyMap<T>(vDer, home.obj->nvar()));
      jac->home = this->_home;
      home.aux  = jac;
    }
    else
      this->_set_home(jachome);
    return jac;
  }

 protected:
  //! @brief Relaxation AUX, forward: the auxiliary variables of the forms in
  //! options.AUXFORM. MONOM: one for each monomial of the polynomials, as
  //! the product of the basis functions of its operands (options.PRODUCT).
  //! QUAD: one for each monomial of the quadratic forms (mc::SQuad), the
  //! same as for MONOM where both have it. And one for each polynomial, with
  //! the termwise bound from the ranges of its monomials intersected with
  //! the interval bound of the map
  virtual void
  _propagate_AUX() const
  {
    SPolyMap<T> const& map = *this->_ptrObj;
    auto const& vPol       = map.polynomials();
    size_t const nin       = map.nvar();
    bool const quad        = this->options.AUXFORM.count(Options::QUAD);
    bool const monom = !quad || this->options.AUXFORM.count(Options::MONOM);
    bool const hull        = (this->options.PRODUCT == Options::MULTILINEAR);

    // Chebyshev operations are relaxed for operands that range over [-1,1]
    bool expand = false;
    for (auto const& var : map.chebvar())
      if (Op<T>::l(this->_POLVar[var].range()) != -1. ||
          Op<T>::u(this->_POLVar[var].range()) != 1.)
      {
        expand = true;
        break;
      }

    _AUXDep.clear();
    _AUXProd.clear();
    for (int basis :
         {(int)t_spoly::Options::MONOM, (int)t_spoly::Options::CHEB})
    {
      auto& mapmon = _AUXMon[basis];
      mapmon.clear();
      if (!monom) continue;
      auto const& dict = map.monomials(basis, expand);
      if (dict.mapmon.empty()) continue;

      // Every monomial as its chain of products in the tree of the map
      std::vector<PolVar<T>> vDep(dict.vdep.size());
      if (!vDep.empty())
        map.dag()->eval(const_cast<FFSubgraph&>(dict.codelist), _AUXWk[basis],
                        dict.vdep.size(), dict.vdep.data(), vDep.data(), nin,
                        map.varin().data(), this->_POLVar.data());
      for (auto const& [mon, expr] : dict.mapmon)
        if (mon.tord == 1)
          mapmon.emplace(mon, this->_POLVar[mon.expr.begin()->first]);
      for (size_t k = 0; k < vDep.size(); ++k)
        mapmon.emplace(dict.vmon[k], vDep[k]);

      // The monomials with the envelopes of a multilinear term: three basis
      // functions or more that are not at a point, with ranges centred at
      // zero. They are auxiliary variables, without their chain
      for (size_t k = 0; k < vDep.size(); ++k)
      {
        t_mon const& mon = dict.vmon[k];
        bool centred     = (hull && mon.expr.size() > 2);
        std::vector<PolVar<T>> vFac;
        if (centred)
        {
          unsigned nfac = 0;
          for (auto const& [var, ord] : mon.expr)
          {
            vFac.push_back(mapmon.at(t_mon(var, ord)));
            T const& rng = vFac.back().range();
            if (isequal(Op<T>::diam(rng), 0.)) continue;
            ++nfac;
            if (!isequal(Op<T>::mid(rng), 0.)) centred = false;
          }
          if (nfac < 3) centred = false;
        }
        if (!centred)
        {
          _AUXDep.push_back(vDep[k]);
          continue;
        }
        PolVar<T>& POLMon = mapmon.at(mon);
        POLMon.set(this->_POLEnv, vDep[k].range(), true);
        _AUXDep.insert(_AUXDep.end(), vFac.begin(), vFac.end());
        _AUXProd.emplace_back(POLMon, std::move(vFac));
      }
    }

    // Range of a monomial from those of the operands: the Chebyshev
    // polynomials by their recurrence where an operand is not within [-1,1]
    std::map<unsigned, T> IVar;
    for (unsigned i = 0; i < nin; ++i)
      IVar.emplace(i, this->_POLVar[i].range());
    auto const range = [&IVar](t_mon const& mon, int const basis) -> T
    {
      bool recur = false;
      if (basis == t_spoly::Options::CHEB)
        for (auto const& [var, ord] : mon.expr)
          if (ord > 1 &&
              (Op<T>::l(IVar.at(var)) < -1. || Op<T>::u(IVar.at(var)) > 1.))
            recur = true;
      return SPolyBnd<T>::monomial(mon, basis, IVar, recur);
    };

    // The monomials of the quadratic forms: those above where they are among
    // them, auxiliary variables with their ranges otherwise
    for (int basis :
         {(int)t_spoly::Options::MONOM, (int)t_spoly::Options::CHEB})
    {
      auto& mapmon = _AUXQMon[basis];
      mapmon.clear();
      _AUXQProd[basis].clear();
      if (!quad) continue;
      auto const& forms = map.quadratic(basis);
      for (auto const& mon : forms.env.SetMon())
      {
        if (!mon.tord) continue;
        auto const it = _AUXMon[basis].find(mon);
        if (it != _AUXMon[basis].end())
          mapmon.emplace(mon, it->second);
        else if (mon.tord == 1)
          mapmon.emplace(mon, this->_POLVar[mon.expr.begin()->first]);
        else
          mapmon.emplace(mon,
                         PolVar<T>(this->_POLEnv, range(mon, basis), true));
      }
    }

    // Bounds of the polynomials: termwise from the ranges of the monomials,
    // and those of the map where it has some
    std::vector<T> IOpd(nin), IRes(vPol.size());
    bool bounded = true;
    try
    {
      for (size_t i = 0; i < nin; ++i) IOpd[i] = this->_POLVar[i].range();
      map.eval(IOpd.data(), IRes.data());
    }
    catch (...)
    {
      bounded = false;
    }
    for (size_t j = 0; j < vPol.size(); ++j)
    {
      int const basis    = vPol[j].basis();
      auto const& mapmon = _AUXMon[basis];
      T bnd(0.);
      for (auto const& [mon, coef] : vPol[j].mapmon())
      {
        if (!mon.tord)
          bnd += coef;
        else if (monom)
          bnd += coef * mapmon.at(mon).range();
        else
          bnd += coef * range(mon, basis);
      }
      if (bounded) Op<T>::inter(bnd, bnd, IRes[j]);
      this->_POLRes[j].set(this->_POLEnv, bnd, true);
    }
  }

  //! @brief Relaxation AUX, backward: the cuts of the forms in
  //! options.AUXFORM. MONOM: the cuts of the monomials -- of the basis
  //! functions and of their products, as chains or as multilinear terms --
  //! and one equality for each polynomial, linear in its monomials. QUAD:
  //! one equality for each polynomial and for each auxiliary monomial,
  //! quadratic in the monomials, with the products of two monomials
  //! separately, the parts of the forms decomposed into squares, or both
  //! (options.DCCUTS), and the positive semi-definite conditions
  //! (options.PSDCUTS)
  virtual void
  _cuts_AUX(FFOp* pOp) const
  {
    SPolyMap<T> const& map = *this->_ptrObj;
    auto const& vPol       = map.polynomials();
    bool const quad        = this->options.AUXFORM.count(Options::QUAD);
    bool const monom = !quad || this->options.AUXFORM.count(Options::MONOM);
    typedef SPolyBnd<T> t_bnd;
    try
    {
      if (monom)
      {
        if (!_AUXDep.empty())
          this->_POLEnv->generate_cuts(_AUXDep.size(), _AUXDep.data());
        for (auto const& [POLMon, vFac] : _AUXProd)
          this->_POLEnv->append_cuts_PROD(POLMon, vFac, pOp);
        for (size_t j = 0; j < vPol.size(); ++j)
          t_bnd::add_monomial_cuts(this->_POLEnv, pOp, this->_POLRes[j], T(0.),
                                   vPol[j].mapmon(), _AUXMon[vPol[j].basis()]);
      }
      if (!quad) return;

      // Products separately (DCCUTS 0 or 2) and parts decomposed into
      // squares (DCCUTS 1 or 2)
      std::vector<typename t_bnd::QuadOptions> vOpt;
      for (bool const dc : {false, true})
      {
        if (dc ? !this->options.DCCUTS : this->options.DCCUTS == 1) continue;
        typename t_bnd::QuadOptions opt;
        opt.DCCUTS     = dc;
        opt.DCTOL      = this->options.DCTOL;
        opt.DCMAXRATIO = this->options.DCMAXRATIO;
        vOpt.push_back(opt);
      }
      for (int basis :
           {(int)t_spoly::Options::MONOM, (int)t_spoly::Options::CHEB})
      {
        auto const& forms = map.quadratic(basis);
        if (forms.pol.empty()) continue;
        auto const& mapmon = _AUXQMon[basis];
        auto& mapprod      = _AUXQProd[basis];
        for (auto const& opt : vOpt)
        {
          for (size_t k = 0; k < forms.pol.size(); ++k)
            t_bnd::add_quadratic_cuts(
                this->_POLEnv, pOp, this->_POLRes[forms.pol[k]], T(0.),
                forms.env.MatFct()[k], mapmon, mapprod, opt);
          for (auto const& mat : forms.env.MatRed())
            t_bnd::add_quadratic_cuts(this->_POLEnv, pOp, PolCut<T>::EQ, mat,
                                      mapmon, mapprod, opt);
        }
        if (!this->options.PSDCUTS) continue;
        typename t_bnd::QuadOptions opt;
        opt.DCCUTS = false;
        for (auto const& mat : forms.env.MatPSD())
          t_bnd::add_quadratic_cuts(this->_POLEnv, pOp, PolCut<T>::GE, mat,
                                    mapmon, mapprod, opt);
      }
    }
    catch (typename SPolyBnd<T>::Exceptions const& e)
    {
      throw std::runtime_error("mc::FFSPoly ** " + e.what() + "\n");
    }
  }

  //! @brief Relaxation SCM, forward: the polynomials themselves in the
  //! Bernstein basis over the ranges of the operands <a>vVar</a> -- at the
  //! higher of options.SCMODORD and options.SCBERNORD in each operand, as
  //! the models of mc::FFEXTERN, or at the degree of the polynomial in the
  //! operand if higher -- and in <a>vBnd</a> the hulls of their coefficients
  //! intersected with the interval bounds of the polynomials. No polynomial
  //! model is evaluated
  virtual bool
  _propagate_SCM(PolVar<T> const* vVar, T* vBnd) const
  {
    size_t const nin  = this->varin.size();
    size_t const nout = this->varout.size();

    // Check against stored bounds for reevaluation
    bool needEval = (this->_SCRng.size() != nin);
    for (unsigned i = 0; !needEval && i < nin; ++i)
      needEval = !Op<T>::eq(this->_SCRng[i], vVar[i].range());
    if (!needEval) return false;

    typename SPolyBnd<T>::t_range range;
    for (unsigned i = 0; i < nin; ++i)
      range[i] =
          std::make_pair(Op<T>::l(vVar[i].range()), Op<T>::u(vVar[i].range()));
    unsigned const ORD = (this->options.SCBERNORD > this->options.SCMODORD
                              ? this->options.SCBERNORD
                              : this->options.SCMODORD);
    auto const& vPol   = this->_ptrObj->polynomials();
    for (unsigned j = 0; j < nout; ++j)
    {
      this->_SCBern[j] = SPolyBnd<T>::to_bernstein(vPol[j].mapmon(),
                                                   vPol[j].basis(), ORD, range);
      vBnd[j] = SPolyBnd<T>::template hull<double, T>(this->_SCBern[j].first);
    }

    // The interval bounds of the polynomials, where they have some: not in
    // the Chebyshev basis for an operand at a power above one whose range
    // is not within [-1,1]
    try
    {
      std::vector<T> IVar(nin), IRes(nout);
      for (unsigned i = 0; i < nin; ++i) IVar[i] = vVar[i].range();
      this->_ptrObj->eval(IVar.data(), IRes.data());
      for (unsigned j = 0; j < nout; ++j)
      {
        T bnd;
        if (Op<T>::inter(bnd, vBnd[j], IRes[j])) vBnd[j] = bnd;
      }
    }
    catch (...)
    {
    }

    // Update stored bounds
    this->_SCRng.resize(nin);
    for (unsigned i = 0; i < nin; ++i) this->_SCRng[i] = vVar[i].range();
    return true;
  }

  //! @brief Relaxation SCM, backward: polynomial <a>j</a> in the Bernstein
  //! basis as the forward step left it, without a remainder
  virtual typename t_Base::t_SCBern const&
  _bernstein_SCM(unsigned const j, T& rem) const
  {
    rem = 0.;
    return this->_SCBern[j];
  }

 private:
  //! @brief Operation on the derivative polynomials of this operation, on the
  //! operands <a>vVar</a>: its results are the derivatives listed in jac
  FFVar const* const*
  _jacobian(unsigned const nVar, FFVar const* vVar,
            std::shared_ptr<Jacobian>& jac) const
  {
    FFSPoly<T> ResDer;
    jac = ResDer._attach_jacobian(*this);
    if (jac->row.empty()) return nullptr;
    return ResDer.insert_external_operation(ResDer, jac->row.size(), nVar,
                                            vVar);
  }

 public:
  //! @brief Polynomials <a>vPol</a> with keys of any type, re-keyed by the
  //! positions of their variables in the order of the keys, and these
  //! variables as given by <a>getvar</a> in <a>vVar</a>
  template <typename KEY, typename COMP, typename GETVAR>
  static std::vector<t_spoly>
  rekey(std::vector<SPoly<KEY, COMP>> const& vPol, GETVAR const& getvar,
        std::vector<FFVar>& vVar)
  {
    std::set<KEY, COMP> setvar;
    for (auto const& pol : vPol)
      setvar.insert(pol.setvar().begin(), pol.setvar().end());
    if (setvar.empty())
      throw std::runtime_error(
          "mc::FFSPoly ** No variable in the polynomials: nothing to insert in "
          "a DAG\n");

    std::map<KEY, unsigned, COMP> match;
    vVar.clear();
    vVar.reserve(setvar.size());
    for (auto const& key : setvar)
    {
      match[key] = vVar.size();
      vVar.push_back(getvar(key));
    }

    std::vector<t_spoly> vRes;
    vRes.reserve(vPol.size());
    for (auto const& pol : vPol)
    {
      typename t_spoly::t_poly mapmon;
      for (auto const& [mon, coef] : pol.mapmon())
        mapmon.emplace(typename t_spoly::t_mon(mon.tord, mon.expr, match),
                       coef);
      vRes.emplace_back(mapmon, pol.basis());
    }
    return vRes;
  }

  //! @brief Insert the polynomial <a>pol</a> of DAG variables in their DAG
  FFVar
  operator()(t_ffpoly const& pol)
  {
    return operator()(std::vector<t_ffpoly>(1, pol))[0];
  }

  //! @brief Insert the polynomials <a>vPol</a> of DAG variables in their DAG,
  //! as one operation on the variables of all of them: one result per
  //! polynomial
  std::vector<FFVar>
  operator()(std::vector<t_ffpoly> const& vPol)
  {
    // The operands first: they size the map
    std::vector<FFVar> vVar;
    std::vector<t_spoly> const vKey =
        rekey(vPol, [](FFVar const* const& pvar) { return *pvar; }, vVar);
    SPolyMap<T> map(vKey, vVar.size());
    return _insert(vVar, &map, COPY);
  }

  //! @brief Insert the polynomial <a>pol</a>, whose keys are positions in the
  //! operands <a>vVar</a>
  FFVar
  operator()(t_spoly const& pol, std::vector<FFVar> const& vVar)
  {
    SPolyMap<T> map(pol, vVar.size());
    return _insert(vVar, &map, COPY)[0];
  }

  //! @brief Insert the polynomials <a>vPol</a>, whose keys are positions in
  //! the operands <a>vVar</a>, as one operation: one result per polynomial
  std::vector<FFVar>
  operator()(std::vector<t_spoly> const& vPol, std::vector<FFVar> const& vVar)
  {
    SPolyMap<T> map(vPol, vVar.size());
    return _insert(vVar, &map, COPY);
  }

  //! @brief Insert the polynomials of the map <a>pMap</a> on the operands
  //! <a>vVar</a>; the DAG holds a copy of the map, or the map itself with
  //! the policy SHALLOW
  std::vector<FFVar>
  operator()(std::vector<FFVar> const& vVar, SPolyMap<T>* pMap,
             int const policy = COPY)
  {
    return _insert(vVar, pMap, policy);
  }

  //! @brief Insert the polynomial <a>pol</a> on the DAG variables that
  //! <a>mVar</a> gives for its keys; the operands are the variables of the
  //! polynomial
  template <typename KEY, typename COMP>
  FFVar
  operator()(SPoly<KEY, COMP> const& pol,
             std::map<KEY, FFVar, COMP> const& mVar)
  {
    return operator()(std::vector<SPoly<KEY, COMP>>(1, pol), mVar)[0];
  }

  //! @brief Insert the polynomials <a>vPol</a> on the DAG variables that
  //! <a>mVar</a> gives for their keys, as one operation on the variables of
  //! all of them: one result per polynomial
  template <typename KEY, typename COMP>
  std::vector<FFVar>
  operator()(std::vector<SPoly<KEY, COMP>> const& vPol,
             std::map<KEY, FFVar, COMP> const& mVar)
  {
    // The operands first: they size the map
    std::vector<FFVar> vVar;
    std::vector<t_spoly> const vKey = rekey(
        vPol,
        [&mVar](KEY const& key) -> FFVar const&
        {
          auto it = mVar.find(key);
          if (it == mVar.end())
            throw std::runtime_error(
                "mc::FFSPoly ** No DAG variable for a variable of a "
                "polynomial\n");
          return it->second;
        },
        vVar);
    SPolyMap<T> map(vKey, vVar.size());
    return _insert(vVar, &map, COPY);
  }

  //! @brief Symbolic derivatives: the derivative polynomials as another
  //! such operation
  virtual void
  deriv(unsigned const nRes, FFVar const* vRes, unsigned const nVar,
        FFVar const* vVar, FFVar** vDer) const
  {
    std::shared_ptr<Jacobian> jac;
    FFVar const* const* vJac = _jacobian(nVar, vVar, jac);
    for (unsigned k = 0; k < nRes; ++k)
      for (unsigned i = 0; i < nVar; ++i) vDer[k][i] = 0.;
    for (unsigned e = 0; e < jac->row.size(); ++e)
      vDer[jac->row[e]][jac->col[e]] = *vJac[e];
  }

  //! @brief Forward symbolic differentiation: the values and the derivative
  //! polynomials as operations on the values of the operands
  void
  eval(unsigned const nRes, FADType<FFVar>* vRes, unsigned const nVar,
       FADType<FFVar> const* vVar) const
  {
    std::vector<FFVar> vVarVal(nVar);
    for (unsigned i = 0; i < nVar; ++i) vVarVal[i] = vVar[i].val();
    FFVar const* const* vResVal =
        this->_reinsert(*this, nRes, nVar, vVarVal.data());
    std::shared_ptr<Jacobian> jac;
    FFVar const* const* vJac = _jacobian(nVar, vVarVal.data(), jac);
    for (unsigned k = 0; k < nRes; ++k)
    {
      vRes[k] = *vResVal[k];
      for (unsigned i = 0; i < nVar; ++i) vRes[k].setDepend(vVar[i]);
      for (unsigned j = 0; j < vRes[k].size(); ++j) vRes[k][j] = 0.;
    }
    for (unsigned e = 0; e < jac->row.size(); ++e)
    {
      unsigned const k = jac->row[e], i = jac->col[e];
      for (unsigned j = 0; j < vRes[k].size(); ++j)
      {
        if (vVar[i][j].cst() && vVar[i][j].num().val() == 0.) continue;
        vRes[k][j] += *vJac[e] * vVar[i][j];
      }
    }
  }

 private:
  //! @brief Values of the polynomials in the arithmetic U, by the map
  template <typename U>
  void
  _eval(void* vRes, void const* vVar) const
  {
    this->_ptrObj->eval(static_cast<U const*>(vVar), static_cast<U*>(vRes));
  }

 public:
  //! @brief Forward evaluation in the arithmetics of MC++: the values of the
  //! polynomials by the map, except in a DAG (the same operation on other
  //! operands), in the forward symbolic differentiation (above), in the
  //! reverse mode of AD (one node per result, with the Jacobian of the map),
  //! in a polyhedral image (the relaxations of mc::FFEXTERN), for the
  //! dependence and invertibility types (nonlinear, not invertible), in the
  //! lifting arithmetic (the polynomials are expanded unless the factors
  //! are kept or the integer powers lifted) and for the expressions
  virtual void
  feval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void const* vVar, unsigned const* mVar) const
  {
#ifdef MC__FFSPOLY_TRACE
    std::cerr << "FFSPoly::feval " << idU.name() << std::endl;
#endif
    if (mc::same_type(idU, typeid(FFVar)))
      return eval(nRes, static_cast<FFVar*>(vRes), nVar,
                  static_cast<FFVar const*>(vVar));
    else if (mc::same_type(idU, typeid(FADType<FFVar>)))
      return eval(nRes, static_cast<FADType<FFVar>*>(vRes), nVar,
                  static_cast<FADType<FFVar> const*>(vVar));
    else if (mc::same_type(idU, typeid(FFDep)))
      return eval(nRes, static_cast<FFDep*>(vRes), nVar,
                  static_cast<FFDep const*>(vVar));
    else if (mc::same_type(idU, typeid(FFInv)))
      return eval(nRes, static_cast<FFInv*>(vRes), nVar,
                  static_cast<FFInv const*>(vVar));
    else if (mc::same_type(idU, typeid(double)))
      return _eval<double>(vRes, vVar);
    else if (mc::same_type(idU, typeid(FADType<double>)))
      return _eval<FADType<double>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(BADType<double>)))
      return eval(nRes, static_cast<BADType<double>*>(vRes), nVar,
                  static_cast<BADType<double> const*>(vVar));
    else if (mc::same_type(idU, typeid(T)))
      return _eval<T>(vRes, vVar);
    else if (mc::same_type(idU, typeid(Specbnd<T>)))
      return _eval<Specbnd<T>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(SCVar<T>)))
      return _eval<SCVar<T>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(McCormick<T>)))
      return _eval<McCormick<T>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(SupVar<PWCU>)))
      return _eval<SupVar<PWCU>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(SupVar<PWLU>)))
      return _eval<SupVar<PWLU>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(PolVar<T>)))
      return eval(nRes, static_cast<PolVar<T>*>(vRes), nVar,
                  static_cast<PolVar<T> const*>(vVar));
    else if (mc::same_type(idU, typeid(OCVar<double>)))
      return _eval<OCVar<double>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(OCVar<FADType<double>>)))
      return _eval<OCVar<FADType<double>>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(OCVar<FFDep>)))
      return _eval<OCVar<FFDep>>(vRes, vVar);
    else if (mc::same_type(idU, typeid(SLiftVar)))
      return eval(nRes, static_cast<SLiftVar*>(vRes), nVar,
                  static_cast<SLiftVar const*>(vVar));
    else if (mc::same_type(idU, typeid(FFExpr)))
      return eval(nRes, static_cast<FFExpr*>(vRes), nVar,
                  static_cast<FFExpr const*>(vVar));

    throw std::runtime_error(
        "FFSPoly::feval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  //! @brief Evaluation in a DAG: the same operation on the operands
  //! <a>vVar</a>
  void
  eval(unsigned const nRes, FFVar* vRes, unsigned const nVar,
       FFVar const* vVar) const
  {
    FFVar** ppRes = this->_reinsert(*this, nRes, nVar, vVar);
    for (unsigned k = 0; k < nRes; ++k) vRes[k] = *(ppRes[k]);
  }

  //! @brief Dependence types: every result depends nonlinearly on every
  //! operand
  void
  eval(unsigned const nRes, FFDep* vRes, unsigned const nVar,
       FFDep const* vVar) const
  {
    vRes[0] = 0;
    for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
    vRes[0].update(FFDep::TYPE::N);
    for (unsigned k = 1; k < nRes; ++k) vRes[k] = vRes[0];
  }

  //! @brief Invertibility types: no result is a candidate for inversion
  void
  eval(unsigned const nRes, FFInv* vRes, unsigned const nVar,
       FFInv const* vVar) const
  {
    vRes[0] = 0;
    for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
    vRes[0].update(FFInv::TYPE::U);
    for (unsigned k = 1; k < nRes; ++k) vRes[k] = vRes[0];
  }

  //! @brief Evaluation in the reverse mode of AD: each result is a single
  //! node whose partial derivatives are those of the derivative polynomials
  //! at the values of the operands
  void
  eval(unsigned const nRes, BADType<double>* vRes, unsigned const nVar,
       BADType<double> const* vVar) const
  {
    std::vector<double> x(nVar), y(nRes), J(nRes * nVar);
    for (unsigned i = 0; i < nVar; ++i) x[i] = vVar[i].val();
    this->_ptrObj->grad(x.data(), J.data(), y.data());
    for (unsigned k = 0; k < nRes; ++k)
      vRes[k] = bad_node(y[k], nVar, vVar, J.data() + k * nVar);
  }

  //! @brief Evaluation in the lifting arithmetic: the polynomials are
  //! expanded, unless the environment keeps the factors or lifts the integer
  //! powers, where the operation is lifted as a whole
  void
  eval(unsigned const nRes, SLiftVar* vRes, unsigned const nVar,
       SLiftVar const* vVar) const
  {
    if (nVar && !vVar->env()->options.KEEPFACT &&
        !vVar->env()->options.LIFTIPOW)
      return this->_ptrObj->eval(vVar, vRes);
    vVar->env()->lift(nRes, vRes, nVar, vVar);
  }

  //! @brief Evaluation as expressions: the name of the operation applied to
  //! those of the operands
  void
  eval(unsigned const nRes, FFExpr* vRes, unsigned const nVar,
       FFExpr const* vVar) const
  {
    switch (FFExpr::options.LANG)
    {
      case FFExpr::Options::DAG:
        for (unsigned k = 0; k < nRes; ++k)
        {
          std::ostringstream os;
          os << name() << "[" << k << "]";
          vRes[k] = FFExpr::compose(os.str(), nVar, vVar);
        }
        break;
      case FFExpr::Options::GAMS:
      default:
        throw typename FFExpr::Exceptions(FFExpr::Exceptions::UNDEF);
    }
  }

  //! @brief Evaluation in a polyhedral image: the relaxations of
  //! mc::FFEXTERN selected in options.RELAX
  void
  eval(unsigned const nRes, PolVar<T>* vRes, unsigned const nVar,
       PolVar<T> const* vVar) const
  {
    // The image and the DAG from an operand that is not a constant
    unsigned i = 0;
    while (i < nVar && !vVar[i].image()) ++i;
    if (i == nVar)
      throw std::runtime_error(
          "FFSPoly::eval ** No operand in a polyhedral image\n");
    PolImg<T>* img = vVar[i].image();
    FFBase* dag    = vVar[i].var().dag();
    FFVar** ppRes  = dag->curOp()->varout.data();

    // at each relaxation: the options may have changed
    this->_resize_relax(img);
    this->_propagate_relax(img, ppRes, vRes, vVar);
  }

  //! @brief Backward evaluation: propagation of interval bounds through the
  //! map, and the cuts of the relaxations in a polyhedral image
  virtual bool
  reval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void* vVar) const
  {
    if (mc::same_type(idU, typeid(T)))
      return this->_ptrObj->reval(static_cast<T*>(vVar), static_cast<T*>(vRes));
    else if (mc::same_type(idU, typeid(PolVar<T>)))
    {
      // The image and the operation from the result: an operand may be a
      // constant
      PolVar<T>* pRes = static_cast<PolVar<T>*>(vRes);
      this->_backpropagate_relax(pRes[0].image(), pRes[0].var().opdef().first,
                                 pRes, static_cast<PolVar<T>*>(vVar));
      return true;
    }

    throw std::runtime_error(
        "FFSPoly::reval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  //! @brief Name of the operation
  std::string
  name() const
  {
    std::ostringstream oss;
    oss << this->data;
    return SPolyMap<T>::tag() + "[" + oss.str() + "]";
  }

  //! @brief Whether the operation is commutative
  bool
  commutative() const
  {
    return false;
  }

  //! @brief Expansion of the polynomial <a>pol</a> of DAG variables into
  //! ordinary operations of their DAG, without an external operation
  static FFVar
  insert(t_ffpoly const& pol, FFGraph* dag = nullptr)
  {
    std::map<FFVar const*, FFVar, lt_FFVar> x;
    for (auto const& var : pol.setvar()) x[var] = *var;
    return pol.eval(x);
  }

  //! @brief Polynomial part of a sparse polynomial model in its scaled
  //! variables, in the basis of the model; the remainder of the model is
  //! left to the caller (mc::SCVar::R)
  template <typename KEY, typename COMP>
  static SPoly<KEY, COMP>
  polynomial(SCVar<T, KEY, COMP> const& CV)
  {
    return SPoly<KEY, COMP>(CV.coefmon(),
                            CV.env() ? (int)CV.env()->options.BASIS
                                     : SPoly<KEY, COMP>::options.BASIS);
  }

  //! @brief Midpoint polynomial of a sparse polynomial model with interval
  //! coefficients in its scaled variables, in the basis of the model, and in
  //! <a>rem</a> the bound of the rest of the coefficients over the scaled
  //! variables in [-1,1]
  template <typename KEY, typename COMP>
  static SPoly<KEY, COMP>
  polynomial(SICVar<T, KEY, COMP> const& CV, T& rem)
  {
    int const basis = CV.env() ? (int)CV.env()->options.BASIS
                               : SPoly<KEY, COMP>::options.BASIS;
    typename SPoly<KEY, COMP>::t_poly mid;
    std::map<SMon<KEY, COMP>, T, lt_SMon<COMP>> rad;
    for (auto const& [mon, coef] : CV.coefmon())
    {
      double const m = Op<T>::mid(coef);
      mid.emplace(mon, m);
      rad.emplace(mon, coef - m);
    }
    rem = SPolyBnd<T, KEY, COMP>::naive(rad, basis,
                                        std::map<KEY, std::vector<T>, COMP>());
    return SPoly<KEY, COMP>(mid, basis);
  }

  //! @brief Polynomial part of a dense Chebyshev model (mc::CVar, cmodel.hpp)
  //! in its scaled variables, in the Chebyshev basis, keyed by the positions
  //! of the variables in the model; the remainder of the model is left to
  //! the caller (mc::CVar::R)
  template <typename U>
  static t_spoly
  polynomial(CVar<U> const& CV)
  {
    return _dense(CV, t_spoly::Options::CHEB);
  }

  //! @brief Polynomial part of a dense Taylor model (mc::TVar, tmodel.hpp) in
  //! its scaled variables, in the monomial basis, keyed by the positions of
  //! the variables in the model; the remainder of the model is left to the
  //! caller (mc::TVar::R)
  template <typename U>
  static t_spoly
  polynomial(TVar<U> const& TV)
  {
    return _dense(TV, t_spoly::Options::MONOM);
  }

  //! @brief Scaled variables of the dense polynomial model <a>mod</a>
  //! (mc::CModel, mc::TModel) as DAG expressions of the DAG variables
  //! <a>vVar</a> of its variables, in their order: the operands of the
  //! polynomial part of its variables (see polynomial)
  template <typename MOD>
  static std::vector<FFVar>
  scaled(MOD const& mod, std::vector<FFVar> const& vVar)
  {
    if (vVar.size() != mod.nvar())
      throw std::runtime_error(
          "mc::FFSPoly::scaled ** " + std::to_string(vVar.size()) +
          " DAG variables for a model in " + std::to_string(mod.nvar()) + "\n");
    std::vector<FFVar> vScal;
    vScal.reserve(vVar.size());
    for (unsigned i = 0; i < vVar.size(); ++i)
    {
      // A variable without a range is its reference point: scaled to zero
      double const scal = mod.scalvar(i);
      vScal.push_back(scal == 0. ? FFVar(0.)
                                 : (vVar[i] - mod.refvar(i)) / scal);
    }
    return vScal;
  }

  //! @brief Scaled variables of the polynomial model <a>mod</a> as DAG
  //! expressions of the DAG variables <a>mVar</a> of its variables: the
  //! operands of the polynomial part of its variables (see polynomial)
  template <typename MOD, typename KEY, typename COMP>
  static std::map<KEY, FFVar, COMP>
  scaled(MOD const& mod, std::map<KEY, FFVar, COMP> const& mVar)
  {
    std::map<KEY, FFVar, COMP> mScal;
    for (auto const& [key, var] : mVar)
    {
      auto itr = mod.refvar().find(key);
      auto its = mod.scalvar().find(key);
      if (itr == mod.refvar().end() || its == mod.scalvar().end())
        throw std::runtime_error(
            "mc::FFSPoly::scaled ** A variable is not one of the model\n");
      // A variable without a range is its reference point: scaled to zero
      mScal.emplace(key, its->second == 0. ? FFVar(0.)
                                           : (var - itr->second) / its->second);
    }
    return mScal;
  }

 private:
  //! @brief Terms of the variable <a>var</a> of a dense polynomial model that
  //! are not zero, as a sparse polynomial in the basis <a>basis</a>
  template <typename VAR>
  static t_spoly
  _dense(VAR const& var, int const basis)
  {
    typename t_spoly::t_poly mapmon;
    auto const [nmon, coef] = var.coefmon();
    // A variable without a model is a constant
    if (!var.env())
    {
      if (coef[0] != 0.) mapmon.emplace(typename t_spoly::t_mon(), coef[0]);
      return t_spoly(mapmon, basis);
    }
    unsigned const nvar = var.nvar();
    auto term           = [&](unsigned const imon)
    {
      if (coef[imon] == 0.) return;
      unsigned const* iexp = var.expmon(imon);
      std::map<unsigned, unsigned> expr;
      unsigned tord = 0;
      for (unsigned k = 0; k < nvar; ++k)
        if (iexp[k])
        {
          expr[k] = iexp[k];
          tord += iexp[k];
        }
      mapmon.emplace(typename t_spoly::t_mon(tord, expr), coef[imon]);
    };
    // All the terms, or those listed where the storage is sparse
    if (var.ndxmon().empty())
      for (unsigned imon = 0; imon < nmon; ++imon) term(imon);
    else
      for (unsigned const imon : var.ndxmon()) term(imon);
    return t_spoly(mapmon, basis);
  }
};

}  // namespace mc

#endif
