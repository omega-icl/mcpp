// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

/*!
\page page_DET Determinant of a matrix as an external operation
\author Benoit Chachuat

The class mc::FFDet is the determinant \f$\det(A)\f$ of an \f$n\times n\f$ matrix \f$A\f$ as an external
operation of a DAG, whose operands are the \f$n^2\f$ entries taken row by row (\f$a_{ij}\f$ is operand
\f$i\,n+j\f$):

\code
  #include "ffdet.hpp"
  typedef mc::Interval I;

  mc::FFGraph DAG;
  std::vector<mc::FFVar> A = DAG.add_vars( 9 );   // 3x3 matrix, row by row
  mc::FFDet<I> Op;
  mc::FFVar D = Op( A );
  Op.options.MEANVALUE = false;                    // options of the determinant ...
  Op.options.RELAX = { Op.options.AUX };           // ... and of its relaxations
\endcode

The determinant itself is the map mc::Det, of which mc::FFDet is the operation -- mc::FFMAP on an
mc::Det, as mc::FFKAN is mc::FFMAP on an mc::KAN -- with a difference: the map is not given, and its
options (mc::Det::Options) are those of the operation, alongside its relaxation options
(mc::FFEXTERN_OPTIONS). Like the latter, they are shared by every operation on a determinant of that
size and with the same zero entries in a DAG, the derivative operations included, and they can be
changed after the insertion; a copy of the DAG has options of its own. mc::Det can also be used on
its own, with options of its own.

<b>Zero entries.</b> An entry that is the constant zero is not an operand: the operands of the
operation are the other entries, row by row, and the Laplace expansion below, its derivatives, the
relaxations and the backward propagation leave out the terms and the minors that such zeros cancel.
A matrix with few nonzero entries -- the Jacobian of a dynamic model, a banded matrix -- then costs
what its pattern costs: \f$3n-4\f$ products for a tridiagonal matrix of size \f$n\f$, where a dense
one takes \f$n\,2^{n-1}\f$. The rows are expanded in the order given, which suits banded matrices.
The determinant of a matrix that is structurally singular -- whose zero entries leave no permutation
with a nonzero product, as with a row or a column of zeros -- is the constant zero, and no operation is
inserted. The other constant entries are operands like any other. The map of a matrix with
structural zeros is mc::Det constructed with their positions; its operands are the other entries.

<b>Evaluation.</b> In double precision, the determinant is that of an LU factorization with partial
pivoting: Armadillo's (<tt>arma::det</tt>) under MC__USE_ARMADILLO, one of its own otherwise. In the
other arithmetics of MC++ -- intervals, McCormick relaxations, spectral bounds, Chebyshev and
superposition models -- it is the Laplace expansion along the rows, with the
minors of the last rows computed once and reused: the minor of the last \f$k\f$ rows on a set
\f$S\f$ of \f$k\f$ columns is
\f[ M(S) = \sum_{p=1}^{k} (-1)^{p-1}\, a_{n-k+1,\,s_p}\, M(S\setminus\{s_p\}), \qquad S=\{s_1<\cdots<s_k\}, \f]
for the \f$2^n-1\f$ sets of columns, in \f$n\,2^{n-1}\f$ products and no division. It is the exact
polynomial, of degree \f$n\f$, and every product it takes is of an entry by a minor that does not
hold it: the determinant is affine in each entry, and stays so in each term. With zero entries, the
minors and the terms that they cancel are left out. The other division-free
algorithms -- Faddeev-LeVerrier, Berkowitz, Bird -- go through the powers of \f$A\f$, whose squares
of entries cancel only in exact arithmetic, and their bounds are much wider: on random \f$4\times 4\f$
interval matrices, LeVerrier's are 13 times as wide as the range and Bird's 5 times, against 1.8
for the Laplace expansion; 5,000, 1,600 and 22 times for \f$8\times 8\f$ matrices. The cost in
\f$2^n\f$ limits the expansion of a dense matrix to small sizes: where the expansion has more minors
than a dense matrix of the size in the option MAXSIZE has, \f$2^{\rm MAXSIZE}-1\f$ -- a dense matrix
beyond that size, or a matrix with zero entries whose pattern leaves as many, whatever its size up to
64 --, only the evaluations in double precision and with forward derivatives (mc::FADType) are
available.

In interval arithmetic, the bounds of the Laplace expansion are intersected with the mean-value form
from Jacobi's formula (option MEANVALUE),
\f[ \det(A) \in \det(\hat A) + \sum_{i,j} C_{ij}([A])\,(a_{ij}-\hat a_{ij}), \f]
with \f$\hat A\f$ the midpoint matrix and \f$C_{ij}([A])\f$ bounds on the cofactors over the box, by
the backward differentiation of the Laplace expansion. The mean-value form is tighter on narrow boxes
-- its overestimation vanishes with the width -- and the Laplace expansion on wide ones.

<b>Derivatives.</b> The gradient is the matrix of cofactors (Jacobi's formula), \f$\partial\det(A)/
\partial a_{ij} = C_{ij}\f$, the transposed adjugate. In double precision it is computed from the
singular value decomposition \f$A = U\,\mathrm{diag}(\sigma)\,V^{\sf T}\f$,
\f[ C = \det(U)\det(V)\; U\,\mathrm{diag}\Big(\prod_{k\neq i}\sigma_k\Big)\,V^{\sf T}, \f]
which holds for a singular matrix too, under MC__USE_ARMADILLO; otherwise by the backward
differentiation of the Laplace expansion in double precision up to MAXSIZE, and
from the inverse of the LU factors beyond it (a nonsingular matrix only). With forward derivatives
(mc::FADType), from the same cofactors; in the other arithmetics, by the backward differentiation
of the Laplace expansion, in \f$O(n\,2^n)\f$ products. The differentiation of the DAG inserts the
Jacobian operation (GradDET), or the directional derivative and the adjoint with the options TANGENT
and ADJOINT.

<b>Relaxations and propagation.</b> The relaxations of the operation are those of mc::FFEXTERN,
selected by mc::FFEXTERN::Options::RELAX: McCormick relaxations by default, through the evaluation
above. With AUX, the polyhedral relaxation goes through the expression tree of the Laplace expansion
(mc::Det::dag): an auxiliary variable for each minor and the McCormick envelopes of the products of
an entry by a minor -- \f$n\,2^{n-1}\f$ of them for a dense matrix. The backward propagation of interval bounds
(mc::Det::reval, option REVAL) uses that the determinant is affine in each entry, \f$\det(A) = a_{ij}\,C_{ij} +
R_{ij}\f$ with \f$R_{ij}\f$ the determinant where \f$a_{ij}=0\f$: \f$a_{ij}\in(y-R_{ij})/C_{ij}\f$
wherever the bounds on the cofactor exclude zero.
*/

#ifndef MC__FFDET_HPP
#define MC__FFDET_HPP

#if defined(MC__USE_ARMADILLO)
#include <armadillo>
#endif
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "ffhome.hpp"
#include "ffmap.hpp"
#include "interval.hpp"

namespace mc
{

//! @brief C++ class for the determinant of a square matrix as a map of its
//! entries, for the external operation mc::FFDet
////////////////////////////////////////////////////////////////////////
//! mc::Det is the determinant of an n-by-n matrix as a function of its n^2
//! entries, row by row -- or of those that are not structural zeros, where
//! it is constructed with their positions --, with the members that
//! mc::FFMAP asks of a map: evaluation in the arithmetics of MC++, Jacobian,
//! directional derivative and adjoint, expression tree, backward
//! propagation. See \ref page_DET.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class Det
////////////////////////////////////////////////////////////////////////
{
 public:
  //! @brief Options of mc::Det
  struct Options
  {
    //! @brief Constructor
    Options() { reset(); }
    //! @brief Reset the options to their default values
    void
    reset()
    {
      TANGENT   = false;
      ADJOINT   = false;
      MAXSIZE   = 12;
      MEANVALUE = true;
      REVAL     = true;
    }
    //! @brief Whether the forward symbolic differentiation of an mc::FFDet
    //! operation inserts its directional derivative, in place of its Jacobian
    bool TANGENT;
    //! @brief Whether the backward symbolic differentiation of an mc::FFDet
    //! operation inserts its adjoint, in place of its Jacobian
    bool ADJOINT;
    //! @brief Largest size n of a dense matrix for the Laplace expansion,
    //! whose cost is in 2^n: beyond it, only the evaluations in double precision
    //! and with forward derivatives are available, and the others throw (at
    //! most 30). A matrix with structural zeros, of any size up to 64, is
    //! expanded as long as its expansion has no more minors than a dense
    //! matrix of that size, 2^MAXSIZE - 1
    size_t MAXSIZE;
    //! @brief Whether the interval bounds of the Laplace expansion are
    //! intersected with the mean-value form from Jacobi's formula
    bool MEANVALUE;
    //! @brief Whether the backward propagation of interval bounds contracts
    //! the entries (otherwise it leaves them unchanged)
    bool REVAL;
  };

 private:
  //! @brief Storage of the options: of the map's own, or those of the home of
  //! the operation in a DAG (see mc::ffhome_traits<Det<T>>)
  std::shared_ptr<Options> _popt;

 public:
  //! @brief Options of the map: its own, or, for the copy that a DAG holds,
  //! those of the operations on it (mc::FFDet::options)
  Options& options;

 private:
  //! @brief Size of the matrix
  size_t _n;
  //! @brief Stamp of the content (mc::ffhome_uid)
  size_t _uid;
  //! @brief Entries of the matrix that are operands, row by row (entry (i,j)
  //! as i*n+j): all of them, or those that are not structurally zero
  std::vector<size_t> _ent;
  //! @brief Operand of each entry (row-major), -1 for a structural zero
  std::vector<long> _op;

  //! @brief Term of the expansion of a minor along its first row: the operand
  //! of the entry, the minor of the rows below without its column (NOMINOR
  //! for an entry of the last row), and whether the term is subtracted
  struct Term
  {
    size_t op;
    size_t sub;
    bool neg;
  };
  static constexpr size_t NOMINOR = ~size_t(0);
  //! @brief Laplace expansion of the pattern: the minors that are not
  //! structurally zero, each after those it is expanded on -- the determinant
  //! last --, as the range [first,second) of its terms in _terms. Empty for a
  //! matrix that is structurally singular
  mutable std::vector<std::pair<size_t, size_t>> _minors;
  mutable std::vector<Term> _terms;
  //! @brief Whether the expansion is built (1), was refused as larger than
  //! _planmax minors (-1), or neither yet (0)
  mutable int _plan;
  mutable size_t _planmax;
  //! @brief Expression tree of the Laplace expansion, for the polyhedral
  //! relaxation with auxiliary variables
  FFGraph* _dag;
  std::vector<FFVar> _varin, _varout;
  FFSubgraph _codelist;
  std::vector<PolVar<T>> _wkPOL;

  //! @brief Number of columns in a set
  static unsigned
  _card(uint64_t S)
  {
    unsigned k = 0;
    for (; S; S &= S - 1) ++k;
    return k;
  }

  //! @brief Set the entries that are operands from the structural zeros
  void
  _set_pattern(std::vector<bool> const& zero)
  {
    _ent.clear();
    _op.assign(_n * _n, -1);
    for (size_t k = 0; k < _n * _n; ++k)
    {
      if (k < zero.size() && zero[k]) continue;
      _op[k] = static_cast<long>(_ent.size());
      _ent.push_back(k);
    }
  }

  //! @brief Build the Laplace expansion of the pattern, unless it has more
  //! minors than a dense matrix of size MAXSIZE: whether it is available
  bool _set_plan() const;

  //! @brief Throw where the Laplace expansion is asked beyond MAXSIZE
  void
  _check_size(char const* what) const
  {
    if (!_set_plan())
      throw std::runtime_error(
          std::string("mc::Det::") + what + " ** Matrix of size " +
          std::to_string(_n) +
          (dense() ? ""
                   : ", whose Laplace expansion has more minors than a dense "
                     "matrix of size MAXSIZE,") +
          " beyond Options::MAXSIZE = " + std::to_string(options.MAXSIZE) +
          " (at most 30): only the evaluations in double precision and with "
          "forward "
          "derivatives are available\n");
  }

  //! @brief Laplace expansion along the rows: M[S] is the minor of the last
  //! card(S) rows on the columns in S, the determinant M[2^n-1]
  template <typename U>
  U _laplace(U const* x, std::vector<U>& M) const;

  //! @brief Cofactors G (row-major) by the backward differentiation of the
  //! Laplace expansion, and the determinant in y if given
  template <typename U>
  void _laplace_grad(U const* x, U* G, U* y) const;

  //! @brief Cofactors and determinant in double precision: from the singular
  //! value decomposition under MC__USE_ARMADILLO (Laplace expansion if it
  //! fails); otherwise by the Laplace expansion up to MAXSIZE, and from the
  //! inverse of the LU factors beyond
  void _cofactors(double const* x, double* C, double& d) const;

  //! @brief LU factorization with partial pivoting of the n-by-n matrix A
  //! (row-major, overwritten by the factors, the unit lower factor below the
  //! diagonal), the row of each pivot in piv; returns the determinant
  static double _lu(size_t const n, std::vector<double>& A,
                    std::vector<size_t>& piv);

  //! @brief Mean-value form of the determinant in interval arithmetic
  T _meanvalue(T const* x) const;

  //! @brief Build the expression tree of the Laplace expansion
  void _set_dag();

 public:
  //! @brief Constructor for an n-by-n matrix
  explicit Det(size_t const n = 0)
      : _popt(std::make_shared<Options>()),
        options(*_popt),
        _n(n),
        _uid(ffhome_uid()),
        _plan(0),
        _planmax(0),
        _dag(nullptr)
  {
    _set_pattern(std::vector<bool>());
  }

  //! @brief Constructor for an n-by-n matrix with structural zeros: the
  //! entries (i,j) with <a>zero</a>[i*n+j] set. The operands of the map are
  //! the other entries, row by row
  Det(size_t const n, std::vector<bool> const& zero)
      : _popt(std::make_shared<Options>()),
        options(*_popt),
        _n(n),
        _uid(ffhome_uid()),
        _plan(0),
        _planmax(0),
        _dag(nullptr)
  {
    _set_pattern(zero);
  }

  //! @brief Copy constructor: the copy keeps the stamp, has a copy of the
  //! options, and builds an expression tree of its own
  Det(Det const& other)
      : _popt(std::make_shared<Options>(other.options)),
        options(*_popt),
        _n(other._n),
        _uid(other._uid),
        _ent(other._ent),
        _op(other._op),
        _plan(0),
        _planmax(0),
        _dag(nullptr)
  {
  }

  //! @brief Copy that reads its options from <a>popt</a>: the options of the
  //! operations on it, for the copy that a DAG holds
  Det(Det const& other, std::shared_ptr<Options> const& popt)
      : _popt(popt ? popt : std::make_shared<Options>(other.options)),
        options(*_popt),
        _n(other._n),
        _uid(other._uid),
        _ent(other._ent),
        _op(other._op),
        _plan(0),
        _planmax(0),
        _dag(nullptr)
  {
  }

  //! @brief Assignment operator
  Det&
  operator=(Det const& other)
  {
    if (this == &other) return *this;
    options = other.options;
    _n      = other._n;
    _uid    = other._uid;
    _ent    = other._ent;
    _op     = other._op;
    _minors.clear();
    _terms.clear();
    _plan = 0;
    delete _dag;
    _dag = nullptr;
    _varin.clear();
    _varout.clear();
    _codelist.clear();
    _wkPOL.clear();
    return *this;
  }

  virtual ~Det() { delete _dag; }

  //! @brief Size n of the matrix
  size_t
  size() const
  {
    return _n;
  }
  //! @brief Number of operands of the map (mc::FFMAP): the entries that are
  //! not structurally zero, row by row -- the n^2 entries of a dense matrix
  size_t
  nvar() const
  {
    return _ent.size();
  }
  //! @brief Entries (i,j) of the matrix that are the operands, as i*n+j
  std::vector<size_t> const&
  entries() const
  {
    return _ent;
  }
  //! @brief Whether the matrix has no structural zero
  bool
  dense() const
  {
    return _ent.size() == _n * _n;
  }
  //! @brief Whether the matrix is structurally singular: no permutation
  //! avoids its structural zeros, and the determinant is zero
  bool structurally_singular() const;
  //! @brief Number of minors and of products in the Laplace expansion of the
  //! pattern (0 and 0 where it is not available, see Options::MAXSIZE)
  std::pair<size_t, size_t>
  expansion_size() const
  {
    if (!_set_plan()) return std::make_pair(size_t(0), size_t(0));
    size_t nprod = 0;
    for (auto const& t : _terms)
      if (t.sub != NOMINOR) ++nprod;
    return std::make_pair(_minors.size(), nprod);
  }
  //! @brief Number of results of the map (mc::FFMAP): the determinant
  size_t
  nout() const
  {
    return 1;
  }
  //! @brief Stamp of the content (mc::ffhome_uid), kept by the copies
  size_t
  uid() const
  {
    return _uid;
  }
  //! @brief Name of the external operations on the map (mc::FFMAP)
  static std::string
  tag()
  {
    return "DET";
  }

  //! @brief Determinant at the entries x (row-major), in the arithmetic of x:
  //! Laplace expansion
  template <typename U>
  void
  eval(U const* x, U* y) const
  {
    _check_size("eval");
    std::vector<U> M;
    y[0] = _laplace(x, M);
  }

  //! @brief Determinant in double precision: LU factorization with partial
  //! pivoting (arma::det under MC__USE_ARMADILLO)
  void
  eval(double const* x, double* y) const
  {
    if (!_n)
    {
      y[0] = 1.;
      return;
    }
#if defined(MC__USE_ARMADILLO)
    arma::mat A(_n, _n, arma::fill::zeros);
    for (size_t k = 0; k < _ent.size(); ++k)
      A(_ent[k] / _n, _ent[k] % _n) = x[k];
    y[0] = arma::det(A);
#else
    std::vector<double> A(_n * _n, 0.);
    for (size_t k = 0; k < _ent.size(); ++k) A[_ent[k]] = x[k];
    std::vector<size_t> piv;
    y[0] = _lu(_n, A, piv);
#endif
  }

  //! @brief Determinant with forward derivatives: the value and the cofactors
  //! in double precision, combined with the derivatives of the entries
  void
  eval(FADType<double> const* x, FADType<double>* y) const
  {
    size_t const nn = _ent.size();
    if (!nn)
    {
      y[0] = (_n ? 0. : 1.);
      return;
    }
    std::vector<double> xv(nn), C(nn);
    for (size_t k = 0; k < nn; ++k) xv[k] = x[k].x();
    double d;
    _cofactors(xv.data(), C.data(), d);
    FADType<double> r = (x[0] - xv[0]) * C[0];
    for (size_t k = 1; k < nn; ++k) r = r + (x[k] - xv[k]) * C[k];
    y[0] = r + d;
  }

  //! @brief Interval bounds: Laplace expansion, intersected with the
  //! mean-value form where Options::MEANVALUE is set
  void
  eval(T const* x, T* y) const
  {
    _check_size("eval");
    std::vector<T> M;
    T d = _laplace(x, M);
    if (options.MEANVALUE && _n > 1 && !_minors.empty())
    {
      T z;
      if (Op<T>::inter(z, d, _meanvalue(x))) d = z;
    }
    y[0] = d;
  }

  //! @brief Polyhedral image through the expression tree of the Laplace
  //! expansion: an auxiliary variable for each minor
  void
  eval(PolVar<T> const* x, PolVar<T>* y)
  {
    _check_size("eval");
    _set_dag();
    _dag->eval(_codelist, _wkPOL, _varout.size(), _varout.data(), y,
               _varin.size(), _varin.data(), x);
  }

  //! @brief Contract the bounds x on the entries and y on the determinant:
  //! false if no matrix in x has its determinant in y
  bool reval(T* x, T* y) const;

  //! @brief Jacobian (the cofactors, row-major) at x in the arithmetic of x,
  //! and the determinant in y if given: backward differentiation of the
  //! Laplace expansion
  template <typename U>
  void
  grad(U const* x, U* J, U* y = nullptr) const
  {
    _check_size("grad");
    _laplace_grad(x, J, y);
  }

  //! @brief Jacobian in double precision, from the singular value
  //! decomposition, and the determinant in y if given
  void
  grad(double const* x, double* J, double* y = nullptr) const
  {
    double d;
    _cofactors(x, J, d);
    if (y) y[0] = d;
  }

  //! @brief Directional derivative along dx, and the determinant in y if given
  template <typename U>
  void
  tang(U const* x, U const* dx, U* dy, U* y = nullptr) const
  {
    size_t const nn = _ent.size();
    std::vector<U> G(nn);
    grad(x, G.data(), y);
    if (!nn)
    {
      dy[0] = U(0.);
      return;
    }
    U s = G[0] * dx[0];
    for (size_t k = 1; k < nn; ++k) s = s + G[k] * dx[k];
    dy[0] = s;
  }

  //! @brief Product of the transposed Jacobian with the weight ay of the
  //! determinant, and the determinant in y if given
  template <typename U>
  void
  adj(U const* x, U const* ay, U* ax, U* y = nullptr) const
  {
    size_t const nn = _ent.size();
    std::vector<U> G(nn);
    grad(x, G.data(), y);
    for (size_t k = 0; k < nn; ++k) ax[k] = ay[0] * G[k];
  }

  //! @brief Variables of the expression tree: the entries, row by row
  std::vector<FFVar> const&
  varin()
  {
    _set_dag();
    return _varin;
  }
  //! @brief Dependent of the expression tree: the determinant
  std::vector<FFVar> const&
  varout()
  {
    _set_dag();
    return _varout;
  }
  //! @brief Expression tree of the Laplace expansion
  FFGraph*
  dag()
  {
    _set_dag();
    return _dag;
  }
};

////////////////////////////////////////////////////////////////////////

template <typename T>
inline bool
Det<T>::structurally_singular() const
{
  // maximum matching of the rows with the columns, by augmenting paths
  size_t const n = _n;
  std::vector<long> rowof(n, -1);
  std::vector<char> seen;
  std::function<bool(size_t)> augment = [&](size_t const i)
  {
    for (size_t j = 0; j < n; ++j)
    {
      if (_op[i * n + j] < 0 || seen[j]) continue;
      seen[j] = 1;
      if (rowof[j] < 0 || augment(static_cast<size_t>(rowof[j])))
      {
        rowof[j] = static_cast<long>(i);
        return true;
      }
    }
    return false;
  };
  for (size_t i = 0; i < n; ++i)
  {
    seen.assign(n, 0);
    if (!augment(i)) return true;
  }
  return false;
}

template <typename T>
inline bool
Det<T>::_set_plan() const
{
  // as many minors as a dense matrix of size MAXSIZE has, at most: 2^MAXSIZE - 1
  size_t const lim    = (options.MAXSIZE < 30 ? options.MAXSIZE : 30);
  size_t const maxmin = size_t(1) << lim;
  if (_plan > 0) return _minors.size() < maxmin;
  if (_plan < 0 && _planmax >= maxmin) return false;
  size_t const n = _n;
  _minors.clear();
  _terms.clear();
  _plan    = -1;
  _planmax = maxmin;
  if (n > 64 || (dense() && n > lim)) return false;
  if (!n)
  {
    _plan = 1;
    return true;
  }

  // minor of the rows r.. on the columns in S: its index, or NOMINOR where it is structurally zero
  std::unordered_map<uint64_t, size_t> memo;
  bool over = false;
  std::vector<std::vector<Term>> stack(n);
  std::function<size_t(size_t, uint64_t)> minor =
      [&](size_t const r, uint64_t const S) -> size_t
  {
    auto const it = memo.find(S);
    if (it != memo.end()) return it->second;
    if (over || memo.size() + 1 >= maxmin)
    {
      over = true;
      return NOMINOR;
    }
    std::vector<Term>& terms = stack[r];
    terms.clear();
    unsigned p = 0;
    for (size_t j = 0; j < n; ++j)
    {
      if (!(S >> j & 1)) continue;
      bool const neg = p % 2;
      ++p;
      long const op = _op[r * n + j];
      if (op < 0) continue;
      if (r + 1 == n)
      {
        terms.push_back(Term{static_cast<size_t>(op), NOMINOR, false});
        continue;
      }
      size_t const sub = minor(
          r + 1, S & ~(uint64_t(1) << j));  // uses the stacks of the rows below
      if (over) return NOMINOR;
      if (sub == NOMINOR) continue;
      terms.push_back(Term{static_cast<size_t>(op), sub, neg});
    }
    size_t idx = NOMINOR;
    if (!terms.empty())
    {
      idx = _minors.size();
      _minors.push_back(
          std::make_pair(_terms.size(), _terms.size() + terms.size()));
      _terms.insert(_terms.end(), terms.begin(), terms.end());
    }
    memo[S] = idx;
    return idx;
  };
  size_t const top = minor(0, n == 64 ? ~uint64_t(0) : (uint64_t(1) << n) - 1);
  if (over)
  {
    _minors.clear();
    _terms.clear();
    return false;
  }
  if (top == NOMINOR)
  {
    _minors.clear();
    _terms.clear();
  }
  _plan = 1;
  return _minors.size() < maxmin;
}

template <typename T>
template <typename U>
inline U
Det<T>::_laplace(U const* x, std::vector<U>& M) const
{
  if (!_n) return U(1.);
  if (_minors.empty()) return U(0.);  // structurally singular
  M.resize(_minors.size());
  for (size_t m = 0; m < _minors.size(); ++m)
  {
    bool first = true;
    for (size_t t = _minors[m].first; t < _minors[m].second; ++t)
    {
      Term const& tm = _terms[t];
      if (tm.sub == NOMINOR)  // entry of the last row
      {
        M[m]  = x[tm.op];
        first = false;
        continue;
      }
      U const v = x[tm.op] * M[tm.sub];
      if (first)
        M[m] = (tm.neg ? -v : v);
      else if (tm.neg)
        M[m] = M[m] - v;
      else
        M[m] = M[m] + v;
      first = false;
    }
  }
  return M.back();
}

template <typename T>
template <typename U>
inline void
Det<T>::_laplace_grad(U const* x, U* G, U* y) const
{
  size_t const nn = _ent.size();
  if (_minors.empty())
  {
    for (size_t k = 0; k < nn; ++k) G[k] = U(0.);
    if (y) y[0] = (_n ? U(0.) : U(1.));
    return;
  }
  std::vector<U> M;
  U const d = _laplace(x, M);
  if (y) y[0] = d;

  size_t const top = _minors.size() - 1;
  std::vector<U> A(_minors.size());  // adjoints of the minors
  std::vector<char> hasA(_minors.size(), 0), hasG(nn, 0);
  auto acc = [](U& a, char& has, U const& t, bool const neg)
  {
    if (!has)
      a = neg ? -t : t;
    else
      a = neg ? a - t : a + t;
    has = 1;
  };

  for (size_t m = top + 1; m-- > 0;)
  {
    bool const full = (m == top);  // adjoint 1, not stored
    if (!full && !hasA[m]) continue;
    for (size_t t = _minors[m].first; t < _minors[m].second; ++t)
    {
      Term const& tm = _terms[t];
      if (tm.sub == NOMINOR)
      {
        if (full)
          acc(G[tm.op], hasG[tm.op], U(1.), false);
        else
          acc(G[tm.op], hasG[tm.op], A[m], false);
      }
      else if (full)
      {
        acc(G[tm.op], hasG[tm.op], M[tm.sub], tm.neg);
        acc(A[tm.sub], hasA[tm.sub], x[tm.op], tm.neg);
      }
      else
      {
        acc(G[tm.op], hasG[tm.op], A[m] * M[tm.sub], tm.neg);
        acc(A[tm.sub], hasA[tm.sub], A[m] * x[tm.op], tm.neg);
      }
    }
  }
  // an entry in no term of the expansion has a cofactor that is structurally zero
  for (size_t k = 0; k < nn; ++k)
    if (!hasG[k]) G[k] = U(0.);
}

template <typename T>
inline double
Det<T>::_lu(size_t const n, std::vector<double>& A, std::vector<size_t>& piv)
{
  piv.resize(n);
  double d = 1.;
  for (size_t k = 0; k < n; ++k)
  {
    size_t p = k;
    for (size_t i = k + 1; i < n; ++i)
      if (std::fabs(A[i * n + k]) > std::fabs(A[p * n + k])) p = i;
    piv[k] = p;
    if (p != k)
    {
      for (size_t j = 0; j < n; ++j) std::swap(A[k * n + j], A[p * n + j]);
      d = -d;
    }
    double const akk = A[k * n + k];
    d *= akk;
    if (akk == 0.) continue;  // singular: the determinant is zero
    for (size_t i = k + 1; i < n; ++i)
    {
      double const f = A[i * n + k] /= akk;
      for (size_t j = k + 1; j < n; ++j) A[i * n + j] -= f * A[k * n + j];
    }
  }
  return d;
}

template <typename T>
inline void
Det<T>::_cofactors(double const* x, double* C, double& d) const
{
  size_t const n = _n, nn = _ent.size();
  if (!nn)
  {
    d = (n ? 0. : 1.);
    return;
  }
  if (n == 1)
  {
    d    = x[0];
    C[0] = 1.;
    return;
  }
#if defined(MC__USE_ARMADILLO)
  arma::mat A(n, n, arma::fill::zeros);
  for (size_t k = 0; k < nn; ++k) A(_ent[k] / n, _ent[k] % n) = x[k];
  d = arma::det(A);
  // C = det(U) det(V) U diag(prod_{k!=i} s_k) V^T, from A = U diag(s) V^T: the
  // transposed adjugate, defined for a singular matrix too
  arma::mat U, V;
  arma::vec s;
  if (arma::svd(U, s, V, A))
  {
    arma::vec pre(n), suf(n), p(n);
    pre(0) = 1.;
    for (size_t i = 1; i < n; ++i) pre(i) = pre(i - 1) * s(i - 1);
    suf(n - 1) = 1.;
    for (size_t i = n - 1; i-- > 0;) suf(i) = suf(i + 1) * s(i + 1);
    for (size_t i = 0; i < n; ++i) p(i) = pre(i) * suf(i);
    double const sg =
        (arma::det(U) < 0. ? -1. : 1.) * (arma::det(V) < 0. ? -1. : 1.);
    arma::mat const Cm = sg * U * arma::diagmat(p) * V.t();
    for (size_t k = 0; k < nn; ++k) C[k] = Cm(_ent[k] / n, _ent[k] % n);
    return;
  }
  // the decomposition failed (non-finite entries): Laplace expansion
  _check_size("grad");
  _laplace_grad(x, C, static_cast<double*>(nullptr));
#else
  std::vector<double> LU(n * n, 0.);
  for (size_t k = 0; k < nn; ++k) LU[_ent[k]] = x[k];
  std::vector<size_t> piv;
  d = _lu(n, LU, piv);
  // the exact polynomial up to MAXSIZE, for a singular matrix too
  if (_set_plan())
  {
    _laplace_grad(x, C, static_cast<double*>(nullptr));
    return;
  }
  // beyond: C = det(A) inv(A)^T, from the LU factors (P A = L U)
  for (size_t k = 0; k < n; ++k)
    if (LU[k * n + k] == 0.)
      throw std::runtime_error(
          "mc::Det::grad ** Singular matrix of size " + std::to_string(n) +
          " beyond Options::MAXSIZE: cofactors need MC__USE_ARMADILLO\n");
  for (size_t j = 0; j < n; ++j)
  {
    // column j of inv(A): solve A z = e_j, i.e. L U z = P e_j
    std::vector<double> z(n, 0.);
    z[j] = 1.;
    for (size_t k = 0; k < n; ++k) std::swap(z[k], z[piv[k]]);
    for (size_t i = 1; i < n; ++i)
      for (size_t k = 0; k < i; ++k) z[i] -= LU[i * n + k] * z[k];
    for (size_t i = n; i-- > 0;)
    {
      for (size_t k = i + 1; k < n; ++k) z[i] -= LU[i * n + k] * z[k];
      z[i] /= LU[i * n + i];
    }
    for (size_t i = 0; i < n; ++i)
      if (_op[j * n + i] >= 0)
        C[_op[j * n + i]] = d * z[i];  // C(j,i) = det(A) inv(A)(i,j)
  }
#endif
}

template <typename T>
inline T
Det<T>::_meanvalue(T const* x) const
{
  size_t const nn = _ent.size();
  std::vector<T> c(nn), G(nn), M;
  for (size_t k = 0; k < nn; ++k) c[k] = Op<T>::point(Op<T>::mid(x[k]));
  T r = _laplace(c.data(),
                 M);  // determinant at the midpoint, in interval arithmetic
  _laplace_grad(x, G.data(), static_cast<T*>(nullptr));
  for (size_t k = 0; k < nn; ++k) r = r + G[k] * (x[k] - c[k]);
  return r;
}

template <typename T>
inline bool
Det<T>::reval(T* x, T* y) const
{
  if (!options.REVAL || !_n || !_set_plan()) return true;
  // forward: bounds on the determinant
  T f;
  eval(x, &f);
  if (!Op<T>::inter(y[0], y[0], f)) return false;
  if (_minors.empty()) return true;
  if (_n == 1) return Op<T>::inter(x[0], x[0], y[0]);
  // backward: det(A) = a_ij C_ij + R_ij, with R_ij the determinant where a_ij = 0
  size_t const nn = _ent.size();
  std::vector<T> G(nn), xk(x, x + nn), M;
  _laplace_grad(x, G.data(), static_cast<T*>(nullptr));
  for (size_t k = 0; k < nn; ++k)
  {
    if (Op<T>::l(G[k]) <= 0. && Op<T>::u(G[k]) >= 0.) continue;
    xk[k]     = Op<T>::point(0.);
    T const R = _laplace(xk.data(), M);
    if (!Op<T>::inter(x[k], x[k], (y[0] - R) / G[k])) return false;
    xk[k] = x[k];
  }
  return true;
}

template <typename T>
inline void
Det<T>::_set_dag()
{
  if (_dag) return;
  _check_size("dag");
  _dag   = new FFGraph;
  _varin = _dag->add_vars(_ent.size(), "A");
  std::vector<FFVar> M;
  _varout.assign(1, _laplace(_varin.data(), M));
  _codelist.clear();
}

//! @brief Options of the operations on a determinant (mc::FFDet): those of
//! its relaxations (mc::FFEXTERN_OPTIONS) and those of the map (mc::Det::Options)
template <typename T>
struct FFEXTERN_OPTIONS<T, Det<T>> : public FFEXTERN_OPTIONS<T, void>,
                                     public Det<T>::Options
{
  //! @brief Default constructor
  FFEXTERN_OPTIONS() { reset(); }
  //! @brief Reset options
  void
  reset()
  {
    FFEXTERN_OPTIONS<T, void>::reset();
    Det<T>::Options::reset();
  }
};

//! @brief Copies of an mc::Det for a DAG: the copy that a home holds reads the
//! options of that home (see mc::ffhome_traits)
template <typename T>
struct ffhome_traits<Det<T>>
{
  static std::shared_ptr<Det<T>>
  copy(Det<T> const& obj)
  {
    return std::make_shared<Det<T>>(obj);
  }
  template <typename OPT>
  static auto
  copy(Det<T> const& obj, std::shared_ptr<OPT> const& popt)
      -> decltype(std::shared_ptr<typename Det<T>::Options>(popt),
                  std::shared_ptr<Det<T>>())
  {
    return std::make_shared<Det<T>>(
        obj, std::shared_ptr<typename Det<T>::Options>(popt));
  }
};

//! @brief C++ class for the determinant of a square matrix as an external DAG
//! operation
////////////////////////////////////////////////////////////////////////
//! mc::FFDet is the determinant of an n-by-n matrix of DAG variables, given
//! row by row, as an external operation: mc::FFMAP on an mc::Det, which it
//! keeps to itself -- one map per size and per pattern of zero entries,
//! shared by every handle, so that the determinant of the same entries is one
//! operation of a DAG. The entries that are the constant zero are not
//! operands of the operation, and the determinant of a matrix that is
//! structurally singular is the constant zero. The options of the map are
//! those of the operation, mc::FFDet::options, alongside those of its
//! relaxations. See \ref page_DET.
////////////////////////////////////////////////////////////////////////
template <typename T>
class FFDet
    ////////////////////////////////////////////////////////////////////////
    : public FFMAP<T, Det<T>>
{
  typedef FFMAP<T, Det<T>> t_Base;

  //! @brief The map of the determinants of the size and the structural zeros
  //! of the nA = n*n entries pA -- those that are the constant zero --, and
  //! its operands: the other entries
  static Det<T>*
  _map(size_t const nA, FFVar const* pA, std::vector<FFVar>& vOp)
  {
    size_t n =
        static_cast<size_t>(std::llround(std::sqrt(static_cast<double>(nA))));
    if (!n || n * n != nA)
      throw std::runtime_error("mc::FFDet ** " + std::to_string(nA) +
                               " operands: the determinant takes the n*n "
                               "entries of a square matrix, row by row\n");
    std::vector<bool> zero(nA, false);
    vOp.clear();
    for (size_t k = 0; k < nA; ++k)
    {
      zero[k] = ((pA[k].id().first == FFVar::CINT ||
                  pA[k].id().first == FFVar::CREAL) &&
                 pA[k].num().val() == 0.);
      if (!zero[k]) vOp.push_back(pA[k]);
    }
    static std::mutex mtx;
    static std::map<std::vector<bool>, std::unique_ptr<Det<T>>> maps;
    std::lock_guard<std::mutex> lock(mtx);
    auto& pMap = maps[zero];
    if (!pMap) pMap.reset(new Det<T>(n, zero));
    return pMap.get();
  }

 public:
  //! @brief Options of the operation: those of its relaxations
  //! (mc::FFEXTERN_OPTIONS) and of the determinant (mc::Det::Options)
  typedef typename t_Base::Options Options;

  //! @brief Default constructor
  FFDet() : t_Base() {}

  //! @brief Copy constructor
  FFDet(FFDet<T> const& other) : t_Base(other) {}

  //! @brief Insert the determinant of the matrix with entries vA, row by row,
  //! in their DAG: an operation on the entries that are not the constant zero,
  //! or the constant zero for a matrix that is structurally singular
  FFVar&
  operator()(std::vector<FFVar> const& vA)
  {
    return operator()(vA.size(), vA.data());
  }

  //! @brief Insert the determinant of the matrix with the nA entries pA, row
  //! by row
  FFVar&
  operator()(size_t const nA, FFVar const* pA)
  {
    std::vector<FFVar> vOp;
    Det<T>* const pMap = _map(nA, pA, vOp);
    // a matrix that is structurally singular: the constant zero of the DAG of its entries, no operation -- entries
    // of two DAGs are refused below, as they are for the other matrices
    if (pMap->structurally_singular())
    {
      FFBase* dag = nullptr;
      bool one    = true;
      for (size_t k = 0; k < nA; ++k)
      {
        if (!pA[k].dag()) continue;
        if (!dag)
          dag = pA[k].dag();
        else if (dag != pA[k].dag())
          one = false;
      }
      if (dag && one) return const_cast<FFVar&>(*dag->add_constant(0.));
    }
    return *t_Base::operator()(vOp.size(), vOp.data(), pMap, t_Base::COPY)[0];
  }
};

}  // namespace mc

#endif
