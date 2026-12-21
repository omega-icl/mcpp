// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef MC__KANFIT_HPP
#define MC__KANFIT_HPP

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "ffmap.hpp"
#include "interval.hpp"
#include "kan.hpp"
#include "netio.hpp"

namespace mc
{

//! @brief C++ class for Kolmogorov-Arnold networks whose edge parameters
//! are variables
////////////////////////////////////////////////////////////////////////
//! mc::KANFit is a C++ class for the evaluation, differentiation and
//! relaxation of Kolmogorov-Arnold networks (KAN) with piecewise-linear
//! edges as functions of their inputs and of the parameters of their
//! edges -- for training, or for the estimation of the parameters -- that
//! leverages expression trees and arithmetics available through MC++. It
//! is to mc::KAN, whose edges are data, what mc::ANNFit is to mc::ANN.
//!
//! The edge from input \f$i\f$ to node \f$j\f$ of a layer is the
//! piecewise-linear function \f$c + v u + \sum_{r<R} a_r \max(w_r u + b_r,
//! 0)\f$ of the input \f$u\f$, with \f$R\f$ terms for every edge of the
//! layer, and the node sums the edges that enter it. A KANFit has the
//! structure of a network -- its number of inputs, and the number of nodes
//! and of terms \f$R\f$ of each layer -- and is evaluated on a vector of
//! operands made of its inputs followed by its parameters (nvar() = nin()
//! + nwei()). The parameters are ordered layer after layer and, in each
//! layer, as mc::NETIO::Dict::KANLayer and mc::KAN::relu_layer have them:
//! all the \f$c\f$, then all the \f$v\f$, indexed [j*nin+i], then all the
//! \f$a\f$, the \f$w\f$ and the \f$b\f$, indexed [(j*nin+i)*R+r].
//!
//! The structure is set (set_structure, append_layer), taken with the
//! parameters from the layers of an mc::KAN (set_data: one term per
//! breakpoint of an edge) or read with them from a dictionary saved by
//! torch.save (read_data, as mc::KAN::read_data). The parameters read are
//! kept (weights()), and data() gives the layers of mc::KAN::set_data for
//! any parameters: a trained KANFit becomes a KAN.
//!
//! Any operand may be a constant in a DAG: with the \f$w\f$ and \f$b\f$
//! of the edges given as constants, the breakpoints \f$-b_r/w_r\f$ are
//! fixed and only the \f$c\f$, \f$v\f$ and \f$a\f$ are fitted.
//!
//! Starting parameters for a fit are given by initial, for the ranges of
//! the inputs and a seed: by default, the breakpoints of each edge on a
//! uniform grid over the range of its input (Options::INIT, INITA,
//! INITSAM).
//!
//! The above is the form RELU of a structure, the default. Two other forms
//! are chosen with the structure (set_structure), as they have other
//! parameters:
//! - RELU1 has \f$w_r = 1\f$ for every term, and the parameters \f$c\f$,
//!   \f$v\f$, \f$a_r\f$ and \f$b_r\f$ only. Nothing is lost: a term with
//!   \f$w_r\f$ of either sign is one with \f$w_r = 1\f$ and other \f$a_r\f$,
//!   \f$b_r\f$, \f$v\f$ and \f$c\f$, and a network taken or read is
//!   converted exactly.
//! - KNOT has for parameters the values of each edge at \f$R+2\f$ uniform
//!   knots, the ends of the range of its input and \f$R\f$ breakpoints
//!   between them, indexed [(j*nin+i)*(R+2)+k]; the edge interpolates them
//!   and continues its end pieces outside the range. The network is
//!   normalised within the map: the range of an input of the network is the
//!   one given (set_range), a node of a hidden layer is the average of the
//!   edges that enter it, and the values of these edges are the parameters
//!   through a function into [-1,1] (Options::SQUASH: tanh by default). The
//!   nodes of the hidden layers are then within [-1,1], the range of the
//!   edges that leave them, whatever the parameters, which are free: a fit
//!   needs no bound or constraint on them, and no breakpoint leaves the
//!   range of its input. The output layer sums its edges, with their values
//!   as parameters. A network cannot be taken or read in this form; data()
//!   gives the mc::KAN of any parameters.
//! - KNOTFREE is the form KNOT with knots that are parameters too: after
//!   the values of the edges of a layer come, for each edge, \f$R\f$
//!   parameters \f$\gamma_r\f$, indexed [(j*nin+i)*R+r], that set the
//!   \f$R+1\f$ gaps between its knots, in proportion to \f$e^{\gamma_0},
//!   \ldots, e^{\gamma_{R-1}}, 1\f$. The breakpoints are thereby in order
//!   and within the range of the input whatever the parameters, which
//!   remain free; at zero, the knots are uniform.
////////////////////////////////////////////////////////////////////////
template <typename T = mc::Interval>
class KANFit
////////////////////////////////////////////////////////////////////////
{
 public:
  //! @brief Layers of a structure: number of nodes and number of terms R of
  //! the edges of each layer, the last one being the output layer
  typedef std::vector<std::pair<size_t, size_t>> t_Layers;

  //! @brief Forms of a structure: the parameters of an edge with R terms
  enum FORM_TYPE
  {
    RELU = 0,  //!< c, v, and a_r, w_r, b_r of each term (2+3R): the form of the
               //!< dictionaries
    RELU1,     //!< c, v, and a_r, b_r of each term (2+2R), with w_r = 1
    KNOT,      //!< Values at R+2 uniform knots, normalised within the map
    KNOTFREE   //!< Values at R+2 knots and the R parameters of their gaps
               //!< (2R+2), normalised likewise
  };

  //! @brief KANFit options
  struct Options
  {
    //! @brief Default constructor
    Options() { reset(); }

    //! @brief Reset options
    void
    reset()
    {
      RELU2ABS = false;
      AUTODIFF = B;
      TANGENT  = false;
      ADJOINT  = false;
      CPMAX    = 1;
      CPTHRES  = 1e4 * DBL_EPSILON;
      CPINF    = 1e30;
      INIT     = GRID;
      INITA    = 1.;
      INITSAM  = 1000;
      SQUASH   = TANH;
    }

    //! @brief Enumeration type for AD strategy
    enum AD_TYPE
    {
      F = 0,  //!< Forward differentiation
      B       //!< Backward differentiation
    };

    //! @brief Enumeration type for the starting parameters (initial)
    enum INIT_TYPE
    {
      GRID =
          0,   //!< Breakpoints on a uniform grid over the range of the input of
               //!< each edge (forms KNOT, KNOTFREE: values on a line across it)
      RANDOM,  //!< Every parameter uniform in +/-0.5
      ZERO     //!< Every parameter at zero
    };

    //! @brief Enumeration type for the function from a parameter to the
    //! value of an edge of a hidden layer at a knot, in the forms KNOT and
    //! KNOTFREE
    enum SQUASH_TYPE
    {
      TANH = 0,  //!< tanh: values within [-1,1] for any parameter
      CLIP,      //!< The parameter, brought back to [-1,1] where it is outside
      NONE       //!< The parameter itself: values within [-1,1] for parameters
                 //!< within bounds()
    };

    //! @brief Whether to write max(z,0) as (z+|z|)/2 (true) or as the max
    //! function (false). It may be changed at any time, also on the object
    //! of an operation in a DAG: the expression tree of the network is built
    //! again
    bool RELU2ABS;
    //! @brief Mode of the Jacobian (grad): one backward pass through the
    //! layers per output (B, default), or the forward mode of FADType with
    //! one direction per operand (F)
    int AUTODIFF;
    //! @brief Whether the forward symbolic differentiation of a KANFit
    //! operation in a DAG (FAD, SFAD, DFAD) inserts its directional derivative
    //! along the tangents of its operands, mc::FFTanKANFit -- one forward
    //! pass per sweep -- in place of its whole Jacobian, mc::FFGradKANFit
    //! (false)
    bool TANGENT;
    //! @brief Whether the backward symbolic differentiation of a KANFit
    //! operation in a DAG (BAD, SBAD, DBAD) inserts the product of its
    //! transposed Jacobian with the adjoints of its results, mc::FFAdjKANFit
    //! -- one backward pass per sweep -- in place of its whole Jacobian,
    //! mc::FFGradKANFit (false)
    bool ADJOINT;
    //! @brief Maximum rounds of constraint propagation
    size_t CPMAX;
    //! @brief Threshold for repeating constraint propagation (minimum relative
    //! reduction in any variable)
    double CPTHRES;
    //! @brief Infinite value for unbounded variables in constraint propagation
    double CPINF;
    //! @brief Starting parameters given by initial: see INIT_TYPE
    int INIT;
    //! @brief Size of the starting \f$a_r\f$ with INIT at GRID: normal with
    //! deviation INITA/sqrt(n R) for an input of half-width one, in a layer
    //! with n inputs and R terms an edge. At zero, the network starts linear.
    //! In the forms KNOT and KNOTFREE, the starting values of an edge are off
    //! a line by normal deviations of size INITA/4
    double INITA;
    //! @brief Number of points of the inputs, drawn uniformly within their
    //! ranges, over which the ranges of the nodes are taken with INIT at GRID
    //! (2 at least)
    size_t INITSAM;
    //! @brief Function from a parameter to the value of an edge of a hidden
    //! layer at a knot, in the forms KNOT and KNOTFREE: see SQUASH_TYPE. It may be changed
    //! at any time, as RELU2ABS; the parameters then stand for other values
    int SQUASH;
  } options;

 private:
  //! @brief Number of inputs
  size_t _nin;
  //! @brief Number of outputs
  size_t _nout;
  //! @brief Number of parameters
  size_t _nwei;
  //! @brief Layers
  t_Layers _layers;
  //! @brief Position of the first parameter of each layer among the parameters
  std::vector<size_t> _off;
  //! @brief Form of the structure
  int _form;
  //! @brief Number of parameters of the structure in the form RELU, and
  //! position of the first one of each layer among them
  size_t _nrelu;
  std::vector<size_t> _roff;
  //! @brief Ranges of the inputs: see set_range
  std::vector<double> _xlo, _xup;
  //! @brief Parameters taken or read with the structure (empty if none)
  std::vector<double> _wei;
  //! @brief Stamp of the structure: see uid()
  size_t _uid;

  //! @brief Expression tree
  FFGraph* _dag;
  //! @brief Expression tree needs updating
  bool _update;
  //! @brief Options RELU2ABS and SQUASH with which the expression tree was built
  bool _dagopt = false;
  int _dagsq   = 0;
  //! @brief Variables of the expression tree: inputs, then parameters
  std::vector<FFVar> _varin;
  //! @brief Dependents of the expression tree
  std::vector<FFVar> _varout;
  //! @brief Codelist
  FFSubgraph _codelist;
  //! @brief Work arrays of the evaluations through the expression tree
  std::vector<PolVar<T>> _wkPOL;
  std::vector<T> _wkCPI;

  //! @brief Number of inputs of layer l
  size_t
  _nprv(size_t const l) const
  {
    return l ? _layers[l - 1].first : _nin;
  }

  //! @brief max(x,0)
  template <typename U>
  U
  _relu(U const& x) const
  {
    return options.RELU2ABS ? (x + Op<U>::fabs(x)) * 0.5 : Op<U>::max(x, 0.);
  }

  template <typename U>
  FADType<U>
  _relu(FADType<U> const& x) const
  {
    FADType<U> z = _relu(x.val());
    z.setDepend(x);
    for (unsigned j = 0; j < z.size(); ++j) z[j] = Op<U>::fstep(x.val()) * x[j];
    return z;
  }

  //! @brief Value of an edge of a hidden layer at a knot for the parameter x
  //! (form KNOT)
  template <typename U>
  U
  _squash(U const& x) const
  {
    switch (options.SQUASH)
    {
      case Options::NONE:
        return x;
      case Options::CLIP:
        return Op<U>::min(Op<U>::max(x, -1.), 1.);
      default:
        return Op<U>::tanh(x);
    }
  }

  //! @brief Derivative of _squash at x, where its value is y
  template <typename U>
  U
  _dsquash(U const& x, U const& y) const
  {
    switch (options.SQUASH)
    {
      case Options::NONE:
        return U(1.);
      case Options::CLIP:
        return Op<U>::fstep(x + 1.) * Op<U>::fstep(x * (-1.) + 1.);
      default:
        return Op<U>::sqr(y) * (-1.) + 1.;
    }
  }

  template <typename U>
  FADType<U>
  _squash(FADType<U> const& x) const
  {
    U const y = _squash(x.val()), d = _dsquash(x.val(), y);
    FADType<U> z = y;
    z.setDepend(x);
    for (unsigned j = 0; j < z.size(); ++j) z[j] = d * x[j];
    return z;
  }

  //! @brief Number of parameters of an edge with R terms
  size_t
  _nedge(size_t const R) const
  {
    return _form == KNOT       ? R + 2
           : _form == KNOTFREE ? 2 * R + 2
           : _form == RELU1    ? 2 + 2 * R
                               : 2 + 3 * R;
  }

  //! @brief Whether the form has values at knots for parameters
  bool
  _knotted() const
  {
    return _form == KNOT || _form == KNOTFREE;
  }

  //! @brief Lower end and step of the knots of the edges from input i of
  //! layer l with R breakpoints (form KNOT)
  void
  _knots(size_t const l, size_t const i, size_t const R, double& lo,
         double& h) const
  {
    lo = l ? -1. : _xlo[i];
    h  = ((l ? 1. : _xup[i]) - lo) / double(R + 1);
  }

  //! @brief Gaps d (size R+1) between the knots of an edge over a range of
  //! width wid, for the parameters gam (size R) of the form KNOTFREE: in
  //! proportion to exp(gam_0), ..., exp(gam_{R-1}), 1
  template <typename U>
  static void
  _gaps(U const* gam, size_t const R, double const wid, U* d)
  {
    U sum(1.);
    for (size_t r = 0; r < R; ++r)
    {
      d[r] = Op<U>::exp(gam[r]);
      sum += d[r];
    }
    for (size_t r = 0; r < R; ++r) d[r] = d[r] / sum * wid;
    d[R] = U(wid) / sum;
  }

  //! @brief c, v, and a_r, b_r of each term of the edge that interpolates
  //! the values y at R+2 knots from lo with the gaps d, times the gain g
  template <typename U>
  static void
  _coef_free(U const* y, U const* d, size_t const R, double const lo,
             double const g, U& c, U& v, U* a, U* b)
  {
    U slope = (y[1] - y[0]) / d[0], t(lo);
    v       = slope * g;
    c       = (y[0] - slope * lo) * g;
    for (size_t r = 1; r <= R; ++r)
    {
      U const next = (y[r + 1] - y[r]) / d[r];
      t += d[r - 1];
      a[r - 1] = (next - slope) * g;
      b[r - 1] = t * (-1.);
      slope    = next;
    }
  }

  //! @brief Set the sizes and positions of the parameters after a change of
  //! the layers
  void _resize();

  //! @brief Parameters par of the network in the form RELU, c v a w b of each
  //! layer, for the parameters wei of its own form
  template <typename U>
  void _param(U const* wei, std::vector<U>& par) const;

  //! @brief As _param, with the derivative dpar of the parameters in the form
  //! RELU along the direction dwei
  template <typename U>
  void _param_tang(U const* wei, U const* dwei, std::vector<U>& par,
                   std::vector<U>& dpar) const;

  //! @brief Adjoints adjwei of the parameters from those adjpar of the
  //! parameters in the form RELU: the transpose of _param_tang
  template <typename U>
  void _param_adj(U const* wei, U const* adjpar, U* adjwei) const;

  //! @brief c, v and a_r of an edge that interpolates the values y at R+2
  //! knots from lo by steps h, times the gain g: linear in y, and applied
  //! to tangents as well
  template <typename U>
  static void
  _coef(U const* y, size_t const R, double const lo, double const h,
        double const g, U& c, U& v, U* a)
  {
    v = (y[1] - y[0]) * (g / h);
    c = y[0] * (g * (1. + lo / h)) - y[1] * (g * lo / h);
    for (size_t r = 1; r <= R; ++r)
      a[r - 1] = (y[r + 1] - y[r] * 2. + y[r - 1]) * (g / h);
  }

  //! @brief Parameters in the form RELU1 from those in the form RELU: the
  //! same network
  std::vector<double> _to_relu1(std::vector<double> const& wei) const;

  //! @brief Starting parameters in the form RELU, breakpoints on grids
  std::vector<double> _initial_grid(std::vector<double> const& xlower,
                                    std::vector<double> const& xupper,
                                    unsigned long long const seed) const;

  //! @brief Starting parameters in the forms KNOT and KNOTFREE
  std::vector<double> _initial_knot(unsigned long long const seed) const;

  //! @brief Set expression tree
  void _set_dag();

  //! @brief Set the structure and the parameters from a dictionary
  bool _set_dict(NETIO::Dict const& dict, std::string* msg, int const form);

  //! @brief Take a structure in the form RELU with its parameters, in the
  //! form asked for; the options are kept
  void _take(KANFit<T> const& fit, std::vector<double> const& wei,
             int const form);

  //! @brief Evaluate KANFit at the operands valin, in the form of the
  //! structure
  template <typename U>
  void
  _evalall(U const* valin, U* valout) const
  {
    if (_form == RELU) return _eval(valin, valin + _nin, valout);
    std::vector<U> par;
    _param(valin + _nin, par);
    _eval(valin, par.data(), valout);
  }

  //! @brief Evaluate KANFit at the inputs x for the parameters par in the
  //! form RELU (w = 1 in the other forms)
  template <typename U>
  void _eval(U const* x, U const* par, U* valout) const;

  //! @brief Evaluate KANFit directional derivative: forward pass with the
  //! values and the tangents of the nodes, for the parameters par in the
  //! form RELU and their tangents dpar
  template <typename U>
  void _tang(U const* x, U const* par, U const* dx, U const* dpar, U* tanout,
             U* valout) const;

  //! @brief Evaluate KANFit adjoint: forward pass keeping the values of the
  //! nodes, then backward pass through the layers, for the parameters par in
  //! the form RELU; adjx and adjpar are the adjoints of the inputs and of
  //! these parameters (those of w not set in the other forms)
  template <typename U>
  void _adj(U const* x, U const* par, U const* wout, U* adjx, U* adjpar,
            U* valout) const;

  //! @brief Evaluate KANFit Jacobian in forward mode, with the FADType of U
  template <typename U>
  void _jacfad(U const* valin, U* gradout, U* valout) const;

 public:
  //! @brief Default constructor
  KANFit()
      : _nin(0),
        _nout(0),
        _nwei(0),
        _form(RELU),
        _nrelu(0),
        _uid(ffhome_uid()),
        _dag(nullptr),
        _update(false)
  {
  }

  //! @brief Constructor of a structure: see set_structure
  KANFit(size_t const nin, t_Layers const& layers, int const form = RELU)
      : KANFit()
  {
    set_structure(nin, layers, form);
  }

  //! @brief Copy constructor
  KANFit(KANFit const& other)
      : options(other.options),
        _nin(other._nin),
        _nout(other._nout),
        _nwei(other._nwei),
        _layers(other._layers),
        _off(other._off),
        _form(other._form),
        _nrelu(other._nrelu),
        _roff(other._roff),
        _xlo(other._xlo),
        _xup(other._xup),
        _wei(other._wei),
        _uid(other._uid),
        _dag(nullptr),
        _update(false)
  {
  }

  //! @brief Assignment operator: takes the structure, the parameters and the
  //! options of another KANFit; the expression tree is built again when it
  //! is needed
  KANFit&
  operator=(KANFit const& other)
  {
    if (this == &other) return *this;
    options = other.options;
    _nin    = other._nin;
    _nout   = other._nout;
    _nwei   = other._nwei;
    _layers = other._layers;
    _off    = other._off;
    _form   = other._form;
    _nrelu  = other._nrelu;
    _roff   = other._roff;
    _xlo    = other._xlo;
    _xup    = other._xup;
    _wei    = other._wei;
    _uid    = other._uid;
    delete _dag;
    _dag    = nullptr;
    _update = false;
    _varin.clear();
    _varout.clear();
    _codelist.clear();
    _wkPOL.clear();
    _wkCPI.clear();
    return *this;
  }

  virtual ~KANFit() { delete _dag; }

  //! @brief Reset the structure
  void
  reset_structure()
  {
    _nin  = 0;
    _form = RELU;
    _layers.clear();
    _wei.clear();
    _xlo.clear();
    _xup.clear();
    _resize();
  }

  //! @brief Set the structure: the number of inputs nin, the number of nodes
  //! and of terms R of the edges of each layer -- {{number of nodes of the
  //! first hidden layer, R}, ..., {number of outputs, R}} -- and the form,
  //! that is the parameters of an edge (FORM_TYPE: RELU by default; in the
  //! forms KNOT and KNOTFREE, R is the number of breakpoints of an edge
  //! between the ends of the range of its input). The ranges of the inputs are set to [-1,1]:
  //! see set_range. False, with the structure unchanged, for a layer without
  //! node, without input, or for an unknown form. No layer leaves a
  //! structure with inputs only, for append_layer
  bool
  set_structure(size_t const nin, t_Layers const& layers, int const form = RELU)
  {
    if (!nin || form < RELU || form > KNOTFREE) return false;
    for (auto const& lay : layers)
      if (!lay.first) return false;
    _nin    = nin;
    _form   = form;
    _layers = layers;
    _wei.clear();
    _xlo.assign(nin, -1.);
    _xup.assign(nin, 1.);
    _resize();
    return true;
  }

  //! @brief Append a layer of nnod nodes whose edges have R terms, after
  //! set_structure has given the number of inputs and the form
  bool
  append_layer(size_t const nnod, size_t const R)
  {
    if (!_nin || !nnod) return false;
    _layers.push_back({nnod, R});
    _wei.clear();
    _resize();
    return true;
  }

  //! @brief Set the ranges of the inputs, xlower and xupper (size nin each):
  //! in the forms KNOT and KNOTFREE, the ranges over which the knots of the
  //! edges of the first layer are spread -- they are part of the network, and the inputs
  //! are meant to be within them; in every form, the ranges that
  //! initial(seed) works with. False, with the ranges unchanged, where they
  //! do not have the size nin, are not finite, or have a lower bound that is
  //! not below the upper one
  bool
  set_range(std::vector<double> const& xlower,
            std::vector<double> const& xupper)
  {
    if (!_nin || xlower.size() != _nin || xupper.size() != _nin) return false;
    for (size_t i = 0; i < _nin; ++i)
      if (!std::isfinite(xlower[i]) || !std::isfinite(xupper[i]) ||
          !(xlower[i] < xupper[i]))
        return false;
    _xlo = xlower;
    _xup = xupper;
    if (_knotted())
    {
      _update = true;
      _uid    = ffhome_uid();
    }
    return true;
  }

  //! @brief Lower ends of the ranges of the inputs: see set_range
  std::vector<double> const&
  xlower() const
  {
    return _xlo;
  }

  //! @brief Upper ends of the ranges of the inputs: see set_range
  std::vector<double> const&
  xupper() const
  {
    return _xup;
  }

  //! @brief Form of the structure: see FORM_TYPE
  int
  form() const
  {
    return _form;
  }

  //! @brief Set the structure and the parameters from the layers of an
  //! mc::KAN (mc::KAN::data), in the form RELU or RELU1: each edge has one
  //! term per breakpoint, with \f$w_r = 1\f$ and \f$-b_r\f$ at the
  //! breakpoint, and the edges of a layer with fewer breakpoints than the
  //! others have terms with \f$a_r = 0\f$ besides. The parameters are in
  //! weights(), and data(weights()) gives the same network; the options are
  //! kept. False, with the KANFit unchanged, where the layers do not fit one
  //! another or have other than piecewise-linear edges, and for the forms
  //! KNOT and KNOTFREE
  bool set_data(std::vector<typename KAN<T>::Layer> const& kan,
                int const form = RELU);

  //! @brief Set the structure and the parameters from a dictionary read by
  //! mc::NETIO::read_dict, as mc::KAN::set_data does, in the form RELU or
  //! RELU1: the min-max scalings of the dictionary are folded into the
  //! parameters of the first and last layers, and the ranges of its inputs,
  //! if it has them, become those of set_range. False, with the KANFit
  //! unchanged and the reason in <a>msg</a>, where the dictionary does not
  //! hold a KANmodel, and for the forms KNOT and KNOTFREE (a template only so that
  //! set_data({}) remains a call with layers)
  template <typename DICT, typename = typename std::enable_if<
                               std::is_same<DICT, NETIO::Dict>::value>::type>
  bool
  set_data(DICT const& dict, std::string* msg = nullptr, int const form = RELU)
  {
    return _set_dict(dict, msg, form);
  }

  //! @brief Read the structure and the parameters of a network from a
  //! dictionary saved by torch.save, as mc::KAN::read_data does, in the form
  //! RELU or RELU1: the parameters read are in weights(). False, with the
  //! KANFit unchanged, where the file cannot be read or holds anything else
  //! (see mc::NETIO), and for the forms KNOT and KNOTFREE; the reason is displayed with
  //! disp
  bool read_data(std::string const& filename, bool const disp = false,
                 int const form = RELU);

  //! @brief Parameters taken or read with the structure (set_data,
  //! read_data), in the ordering of the operands; empty if none
  std::vector<double> const&
  weights() const
  {
    return _wei;
  }

  //! @brief Starting parameters for a fit, in the ordering of the operands
  //! (size nwei), for inputs between <a>xlower</a> and <a>xupper</a> (size
  //! nin each), drawn with the seed <a>seed</a> as Options::INIT has it. By
  //! default (GRID) and in the forms RELU and RELU1, the \f$R\f$
  //! breakpoints of an edge are the interior points of a uniform grid over
  //! the range of its input (\f$w_r = 1\f$, \f$-b_r\f$ at the breakpoint):
  //! the range given for an input of the network, and for an input of a
  //! later layer the range that the node it comes from takes, with the
  //! starting parameters of the layers before, over Options::INITSAM points
  //! drawn uniformly between <a>xlower</a> and <a>xupper</a>. The slope
  //! \f$v\f$ is uniform in +/-1/sqrt(n) and the \f$a_r\f$ are normal with
  //! deviation Options::INITA/sqrt(n R), in a layer with n inputs, both
  //! divided by the half-width of the range, and \f$c\f$ is such that the
  //! linear part of the edge vanishes at the middle of the range: the nodes
  //! have ranges of order one whatever the number of layers, so do the
  //! outputs, which suits outputs that are scaled. A seed gives the same
  //! parameters everywhere (see mc::NETIO::Random), and another seed other
  //! parameters for another start. The KANFit is left as it is: weights()
  //! are not changed. Empty where the ranges do not have the size nin, are
  //! not finite, or have a lower bound above the upper one -- and in the
  //! forms KNOT and KNOTFREE, whose ranges are part of the network, for other
  //! ranges than those of set_range: see initial(seed)
  std::vector<double>
  initial(std::vector<double> const& xlower, std::vector<double> const& xupper,
          unsigned long long const seed = 0) const
  {
    if (xlower.size() != _nin || xupper.size() != _nin) return {};
    for (size_t i = 0; i < _nin; ++i)
      if (!std::isfinite(xlower[i]) || !std::isfinite(xupper[i]) ||
          xlower[i] > xupper[i])
        return {};
    if (_knotted() && (xlower != _xlo || xupper != _xup)) return {};
    std::vector<double> wei(_nwei, 0.);
    if (options.INIT == Options::ZERO) return wei;
    if (options.INIT == Options::RANDOM)
    {
      NETIO::Random rnd(seed);
      for (auto& p : wei) p = rnd.uniform(-0.5, 0.5);
      return wei;
    }
    if (_knotted()) return _initial_knot(seed);
    wei = _initial_grid(xlower, xupper, seed);
    return _form == RELU1 ? _to_relu1(wei) : wei;
  }

  //! @brief Starting parameters for a fit over the ranges of the inputs of
  //! set_range ([-1,1] by default). In the forms RELU and RELU1, as
  //! initial(xlower, xupper, seed) for these ranges. In the forms KNOT and
  //! KNOTFREE with Options::INIT at GRID (default), the values of an edge at its
  //! knots are on a line across the range of its input, plus normal
  //! deviations of size Options::INITA/4: with a slope of either sign and of
  //! magnitude between a half and one in the hidden layers, whose values
  //! are kept within [-1,1], and between zero and one, over sqrt(n) for n
  //! inputs, in the output layer -- the nodes of the first hidden layer take
  //! most of [-1,1], and the outputs are of order one. The parameters
  //! returned are those that Options::SQUASH turns into these values; those
  //! of the gaps of the form KNOTFREE are at zero, for uniform knots
  std::vector<double>
  initial(unsigned long long const seed = 0) const
  {
    return initial(_xlo, _xup, seed);
  }

  //! @brief Bounds of the parameters, lower then upper, in the ordering of
  //! the operands (size nwei each): -1 and 1 for the values of the edges of
  //! the hidden layers in the forms KNOT and KNOTFREE with Options::SQUASH at
  //! NONE, within which the nodes are within [-1,1]; infinite otherwise, the
  //! parameters being free
  std::pair<std::vector<double>, std::vector<double>>
  bounds() const
  {
    double const inf = std::numeric_limits<double>::infinity();
    std::pair<std::vector<double>, std::vector<double>> bnd(
        std::vector<double>(_nwei, -inf), std::vector<double>(_nwei, inf));
    if (_knotted() && options.SQUASH == Options::NONE)
      for (size_t l = 0; l + 1 < _layers.size(); ++l)
        for (size_t k = _off[l]; k < _off[l] + _layers[l].first * _nprv(l) *
                                                   (_layers[l].second + 2);
             ++k)
        {
          bnd.first[k]  = -1.;
          bnd.second[k] = 1.;
        }
    return bnd;
  }

  //! @brief Layers of the network for the parameters wei, in the form of
  //! mc::KAN::set_data
  std::vector<typename KAN<T>::Layer>
  data(double const* wei) const
  {
    std::vector<double> par;
    if (_form != RELU)
    {
      _param(wei, par);
      wei = par.data();
    }
    std::vector<typename KAN<T>::Layer> kan(_layers.size());
    for (size_t l = 0; l < _layers.size(); ++l)
    {
      size_t const nnod = _layers[l].first, R = _layers[l].second,
                   E  = nnod * _nprv(l);
      double const* c = wei + _roff[l];
      kan[l].pwl = KAN<T>::relu_layer(nnod, _nprv(l), R, c, c + E, c + 2 * E,
                                      c + 2 * E + E * R, c + 2 * E + 2 * E * R);
    }
    return kan;
  }

  std::vector<typename KAN<T>::Layer>
  data(std::vector<double> const& wei) const
  {
    if (wei.size() != _nwei)
      throw std::runtime_error("KANFit::data: " + std::to_string(wei.size()) +
                               " parameters where the structure has " +
                               std::to_string(_nwei) + "\n");
    return data(wei.data());
  }

  //! @brief Name of the external operations on the network (mc::FFMAP)
  static std::string
  tag()
  {
    return "KANFit";
  }

  //! @brief Number of inputs
  size_t
  nin() const
  {
    return _nin;
  }

  //! @brief Number of outputs
  size_t
  nout() const
  {
    return _nout;
  }

  //! @brief Number of layers
  size_t
  nlay() const
  {
    return _layers.size();
  }

  //! @brief Number of parameters
  size_t
  nwei() const
  {
    return _nwei;
  }

  //! @brief Number of operands: the inputs, then the parameters
  size_t
  nvar() const
  {
    return _nin + _nwei;
  }

  //! @brief Whether directional-derivative passes of an operation on the
  //! network in a DAG are estimated to be cheaper than its Jacobian for nSweep
  //! sweeps: asked by mc::FFMAP with Options::TANGENT set (a pass costs about
  //! 1.1 evaluations: see mc::NETIO::passes_pay)
  bool
  tangent_pays(unsigned const nSweep) const
  {
    return NETIO::passes_pay(nwei(), nvar(), nout(), nSweep, 1.1);
  }

  //! @brief Whether adjoint passes of an operation on the network in a DAG are
  //! estimated to be cheaper than its Jacobian for nSweep sweeps: asked by
  //! mc::FFMAP with Options::ADJOINT set (a pass costs about 1.3 evaluations)
  bool
  adjoint_pays(unsigned const nSweep) const
  {
    return NETIO::passes_pay(nwei(), nvar(), nout(), nSweep, 1.3);
  }

  //! @brief Layers: number of nodes and number of terms of the edges of each
  t_Layers const&
  layers() const
  {
    return _layers;
  }

  //! @brief Position among the operands of the first parameter of each kind
  //! in layer l, followed by the position past the layer: {c, v, a, w, b,
  //! end} in the forms RELU and RELU1 -- where there is no w, and the
  //! positions of w and b are the same -- {values, end} in the form KNOT, and
  //! {values, parameters of the gaps, end} in the form KNOTFREE
  std::vector<size_t>
  offsets(size_t const l) const
  {
    if (l >= _layers.size())
      throw std::runtime_error("KANFit::offsets: no layer " +
                               std::to_string(l) + "\n");
    size_t const E = _layers[l].first * _nprv(l), ER = E * _layers[l].second,
                 o = _nin + _off[l];
    if (_form == KNOT) return {o, o + 2 * E + ER};
    if (_form == KNOTFREE) return {o, o + 2 * E + ER, o + 2 * E + 2 * ER};
    size_t const EW = (_form == RELU ? ER : 0);
    return {o,
            o + E,
            o + 2 * E,
            o + 2 * E + ER,
            o + 2 * E + ER + EW,
            o + 2 * E + 2 * ER + EW};
  }

  //! @brief Stamp of the structure -- its layers, its form, the ranges of its
  //! inputs in the forms KNOT and KNOTFREE and the parameters taken or read with them: a
  //! number that no other structure has had, drawn again whenever the
  //! structure is set, appended to, read or reset, and kept by
  //! the copies and by a KANFit it is assigned to. The options are not part
  //! of it. A KANFit operation that holds a copy of the structure is
  //! identified in a DAG by this stamp: see mc::FFHOME
  size_t
  uid() const
  {
    return _uid;
  }

  //! @brief Variables of the expression tree: the inputs, then the parameters
  std::vector<FFVar> const&
  varin()
  {
    _set_dag();
    return _varin;
  }

  //! @brief Dependents of the expression tree
  std::vector<FFVar> const&
  varout()
  {
    _set_dag();
    return _varout;
  }

  //! @brief Expression tree
  FFGraph*
  dag()
  {
    _set_dag();
    return _dag;
  }

  //! @brief KANFit evaluation: valout (size nout) at the operands valin (size
  //! nvar: the inputs, then the parameters)
  void
  eval(PolVar<T> const* valin, PolVar<T>* valout)
  {
    _set_dag();
    _dag->eval(_codelist, _wkPOL, _varout.size(), _varout.data(), valout,
               _varin.size(), _varin.data(), valin);
  }

  template <typename U>
  void
  eval(U const* valin, U* valout)
  {
    _evalall(valin, valout);
  }

  //! @brief KANFit Jacobian: gradout (size nout*nvar, row-major) at the
  //! operands valin (size nvar), and the outputs valout if not null
  template <typename U>
  void
  grad(U const* valin, U* gradout, U* const valout = nullptr)
  {
    if (options.AUTODIFF == Options::AD_TYPE::F)
      return _jacfad(valin, gradout, valout);
    // one backward pass per output
    size_t const nvar = _nin + _nwei;
    std::vector<U> wout(_nout);
    for (size_t k = 0; k < _nout; ++k)
    {
      for (size_t j = 0; j < _nout; ++j) wout[j] = U(j == k ? 1. : 0.);
      adj(valin, wout.data(), gradout + k * nvar, k ? nullptr : valout);
    }
  }

  //! @brief KANFit directional derivative: tanout (size nout) is the
  //! derivative of the outputs at valin along the direction dirin (size nvar)
  template <typename U>
  void
  tang(U const* valin, U const* dirin, U* tanout, U* const valout = nullptr)
  {
    if (_form == RELU)
      return _tang(valin, valin + _nin, dirin, dirin + _nin, tanout, valout);
    std::vector<U> par, dpar;
    _param_tang(valin + _nin, dirin + _nin, par, dpar);
    _tang(valin, par.data(), dirin, dpar.data(), tanout, valout);
  }

  //! @brief KANFit adjoint: adjin (size nvar) is the product of the
  //! transposed Jacobian of the outputs at valin with the weights wout (size
  //! nout), i.e. the gradient of the weighted sum of the outputs in the
  //! inputs and the parameters
  template <typename U>
  void
  adj(U const* valin, U const* wout, U* adjin, U* const valout = nullptr)
  {
    if (_form == RELU)
      return _adj(valin, valin + _nin, wout, adjin, adjin + _nin, valout);
    std::vector<U> par, adjpar(_nrelu, U(0.));
    _param(valin + _nin, par);
    _adj(valin, par.data(), wout, adjin, adjpar.data(), valout);
    _param_adj(valin + _nin, adjpar.data(), adjin + _nin);
  }

  //! @brief KANFit reverse evaluation (constraint propagation)
  bool
  reval(T* valin, T* valout)
  {
    _set_dag();
    int const flag =
        _dag->reval(_codelist, _wkCPI, _varout.size(), _varout.data(), valout,
                    _varin.size(), _varin.data(), valin,
                    options.CPINF * T(-1, 1), options.CPMAX, options.CPTHRES);
    return flag >= 0;
  }
};

template <typename T>
inline void
KANFit<T>::_resize()
{
  _off.resize(_layers.size());
  _roff.resize(_layers.size());
  _nwei = _nrelu = 0;
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    _off[l]  = _nwei;
    _roff[l] = _nrelu;
    _nwei += _layers[l].first * _nprv(l) * _nedge(_layers[l].second);
    _nrelu += _layers[l].first * _nprv(l) * (2 + 3 * _layers[l].second);
  }
  _nout   = (_layers.empty() ? 0 : _layers.back().first);
  _update = true;
  _uid    = ffhome_uid();
}

template <typename T>
inline bool
KANFit<T>::set_data(std::vector<typename KAN<T>::Layer> const& kan,
                    int const form)
{
  if (kan.empty() || !kan.front().nin() || (form != RELU && form != RELU1))
    return false;
  t_Layers layers(kan.size());
  for (size_t l = 0; l < kan.size(); ++l)
  {
    size_t const nin = kan[l].nin();
    if (kan[l].type != KAN<T>::PWL || !kan[l].nout() ||
        (l && nin != kan[l - 1].nout()))
      return false;
    size_t R = 0;
    for (auto const& row : kan[l].pwl)
    {
      if (row.size() != nin) return false;
      for (auto const& f : row) R = std::max(R, f.bkpts().size());
    }
    layers[l] = {kan[l].nout(), R};
  }

  KANFit<T> fit(kan.front().nin(), layers);
  std::vector<double> wei(fit._nwei, 0.);
  for (size_t l = 0; l < kan.size(); ++l)
  {
    size_t const nnod = layers[l].first, R = layers[l].second,
                 nin = kan[l].nin(), E = nnod * nin;
    double *c = wei.data() + fit._off[l], *v = c + E, *a = v + E,
           *w = a + E * R, *b = w + E * R;
    for (size_t j = 0; j < nnod; ++j)
      for (size_t i = 0; i < nin; ++i)
      {
        PWLU const& f                = kan[l].pwl[j][i];
        size_t const e               = j * nin + i;
        std::vector<double> const bk = f.bkpts();
        // slope before the first breakpoint, then one term per breakpoint
        // with the jump of the slope there
        double const x0 = (bk.empty() ? 0. : bk.front());
        double slope =
            f.slope(bk.empty() ? 0.
                               : 2. * bk.front() -
                                     (bk.size() > 1 ? bk[1] : bk.front() + 1.));
        v[e] = slope;
        c[e] = f.val(x0, true) - slope * x0;
        for (size_t r = 0; r < R; ++r)
        {
          w[e * R + r] = 1.;
          if (r >= bk.size()) continue;
          double const next = f.slope(bk[r]);
          a[e * R + r]      = next - slope;
          b[e * R + r]      = -bk[r];
          slope             = next;
        }
      }
  }

  _take(fit, wei, form);
  return true;
}

template <typename T>
inline void
KANFit<T>::_take(KANFit<T> const& fit, std::vector<double> const& wei,
                 int const form)
{
  Options const opt = options;
  *this             = fit;
  options           = opt;
  _wei              = wei;
  if (form == RELU1)
  {
    _wei  = _to_relu1(wei);
    _form = RELU1;
    _resize();
  }
  _update = true;
  _uid    = ffhome_uid();
}

template <typename T>
inline std::vector<double>
KANFit<T>::_to_relu1(std::vector<double> const& wei) const
{
  // a max(w u + b, 0) is a w max(u + b/w, 0) for w > 0; for w < 0 it is
  // -a w max(u + b/w, 0) + a w u + a b; and the constant a max(b, 0) for w = 0
  std::vector<double> out;
  out.reserve(wei.size());
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const R = _layers[l].second, E = _layers[l].first * _nprv(l);
    double const *c = wei.data() + _roff[l], *v = c + E, *a = v + E,
                 *w = a + E * R, *b = w + E * R;
    std::vector<double> lay(c, c + 2 * E + 2 * E * R);
    double *c1 = lay.data(), *v1 = c1 + E, *a1 = v1 + E, *b1 = a1 + E * R;
    for (size_t e = 0; e < E; ++e)
      for (size_t k = e * R; k < (e + 1) * R; ++k)
      {
        if (w[k] == 0.)
        {
          c1[e] += a[k] * std::max(b[k], 0.);
          a1[k] = b1[k] = 0.;
          continue;
        }
        a1[k] = a[k] * std::fabs(w[k]);
        b1[k] = b[k] / w[k];
        if (w[k] > 0.) continue;
        v1[e] += a[k] * w[k];
        c1[e] += a[k] * b[k];
      }
    out.insert(out.end(), lay.begin(), lay.end());
  }
  return out;
}

template <typename T>
inline bool
KANFit<T>::_set_dict(NETIO::Dict const& dict, std::string* msg, int const form)
{
  if (form != RELU && form != RELU1)
  {
    if (msg) *msg = "a network is taken in the forms RELU and RELU1 only";
    return false;
  }
  if (dict.type != "KANmodel" || dict.kan.empty())
  {
    if (msg)
      *msg = "model of type '" + dict.type + "' where KANmodel is expected";
    return false;
  }

  t_Layers layers(dict.kan.size());
  for (size_t l = 0; l < layers.size(); ++l)
  {
    auto const& K = dict.kan[l];
    if (!K.nin || !K.nout || (l && K.nin != dict.kan[l - 1].nout))
    {
      if (msg) *msg = "inconsistent layers";
      return false;
    }
    layers[l] = {K.nout, K.R};
  }
  KANFit<T> fit(dict.kan.front().nin, layers);
  std::vector<double> wei;
  wei.reserve(fit._nwei);
  for (auto const& K : dict.kan)
    for (auto const* p : {&K.c, &K.v, &K.a, &K.w, &K.b})
      wei.insert(wei.end(), p->begin(), p->end());
  if (wei.size() != fit._nwei)
  {
    if (msg) *msg = "inconsistent layers";
    return false;
  }

  // Scaling of the inputs, u = (x - lower) / (upper - lower), folded into
  // the edges of the first layer: c + v u + sum a max(w u + b, 0) at u = s x
  // + t has v s and w s for v and w, and c + v t and b + w t for c and b
  if (!dict.xlower.empty())
  {
    size_t const nnod = layers[0].first, R = layers[0].second, nin = fit._nin,
                 E = nnod * nin;
    double *c = wei.data(), *v = c + E, *w = v + E + E * R, *b = w + E * R;
    for (size_t j = 0; j < nnod; ++j)
      for (size_t i = 0; i < nin; ++i)
      {
        size_t const e = j * nin + i;
        double const s = 1. / (dict.xupper[i] - dict.xlower[i]),
                     t = -dict.xlower[i] * s;
        c[e] += v[e] * t;
        v[e] *= s;
        for (size_t r = 0; r < R; ++r)
        {
          b[e * R + r] += w[e * R + r] * t;
          w[e * R + r] *= s;
        }
      }
  }

  // Scaling of the outputs, z = lower + (upper - lower) y, folded into the
  // edges of the last layer, the constant in the first edge
  if (!dict.zlower.empty())
  {
    size_t const l = layers.size() - 1, nnod = layers[l].first,
                 R = layers[l].second, nin = fit._nprv(l), E = nnod * nin;
    double *c = wei.data() + fit._off[l], *v = c + E, *a = v + E;
    for (size_t j = 0; j < nnod; ++j)
    {
      double const s = dict.zupper[j] - dict.zlower[j];
      for (size_t i = 0; i < nin; ++i)
      {
        size_t const e = j * nin + i;
        c[e] *= s;
        v[e] *= s;
        for (size_t r = 0; r < R; ++r) a[e * R + r] *= s;
      }
      c[j * nin] += dict.zlower[j];
    }
  }

  _take(fit, wei, form);
  if (dict.xlower.size() == _nin && dict.xupper.size() == _nin)
    set_range(dict.xlower, dict.xupper);
  return true;
}

template <typename T>
inline bool
KANFit<T>::read_data(std::string const& filename, bool const disp,
                     int const form)
{
  NETIO::Dict dict;
  std::string msg;
  if (!NETIO::read_dict(filename, dict, msg) || !set_data(dict, &msg, form))
  {
    if (disp)
      std::cerr << "KANFit::read_data: " << filename << ": " << msg
                << std::endl;
    return false;
  }
  return true;
}

template <typename T>
inline void
KANFit<T>::_set_dag()
{
  // Nothing to be updated: the same network, the same form of max(z,0) and
  // the same function to the values at the knots
  if (_dag && !_update && _dagopt == options.RELU2ABS &&
      _dagsq == options.SQUASH)
    return;
  _dagopt = options.RELU2ABS;
  _dagsq  = options.SQUASH;

  delete _dag;
  _dag = nullptr;
  _varin.clear();
  _varout.clear();
  _codelist.clear();
  _update = false;
  if (!_nin || !_nout) return;

  _dag                       = new FFGraph;
  _varin                     = _dag->add_vars(_nin, "X");
  std::vector<FFVar> const W = _dag->add_vars(_nwei, "W");
  _varin.insert(_varin.end(), W.begin(), W.end());
  _varout.resize(_nout);
  _evalall(_varin.data(), _varout.data());
}

template <typename T>
template <typename U>
inline void
KANFit<T>::_eval(U const* valin, U const* par, U* valout) const
{
  // Values of the nodes of two consecutive layers
  std::vector<U> cur, prv;
  bool const unit = (_form != RELU);  // w = 1
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l),
                 E = nnod * nin;
    prv.swap(cur);
    cur.resize(nnod);
    U const* x = (l ? prv.data() : valin);
    U const *c = par + _roff[l], *v = c + E, *a = v + E, *w = a + E * R,
            *b = w + E * R;
    for (size_t j = 0; j < nnod; ++j)
    {
      U val = c[j * nin];
      for (size_t i = 0; i < nin; ++i)
      {
        size_t const e = j * nin + i;
        if (i) val += c[e];
        val += x[i] * v[e];
        for (size_t k = e * R; k < (e + 1) * R; ++k)
          val += _relu(unit ? x[i] + b[k] : x[i] * w[k] + b[k]) * a[k];
      }
      cur[j] = val;
    }
  }
  for (size_t k = 0; k < _nout; ++k) valout[k] = cur[k];
}

template <typename T>
template <typename U>
inline void
KANFit<T>::_tang(U const* valin, U const* par, U const* dirin, U const* dpar,
                 U* tanout, U* valout) const
{
  // Values and tangents of the nodes of two consecutive layers
  std::vector<U> cur, prv, dcur, dprv;
  bool const unit = (_form != RELU);  // w = 1, and no tangent of w
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l),
                 E = nnod * nin;
    prv.swap(cur);
    dprv.swap(dcur);
    cur.resize(nnod);
    dcur.resize(nnod);
    U const *x = (l ? prv.data() : valin), *dx = (l ? dprv.data() : dirin);
    U const *c = par + _roff[l], *v = c + E, *a = v + E, *w = a + E * R,
            *b  = w + E * R;
    U const *dc = dpar + _roff[l], *dv = dc + E, *da = dv + E, *dw = da + E * R,
            *db = dw + E * R;
    for (size_t j = 0; j < nnod; ++j)
    {
      U val = c[j * nin], tan = dc[j * nin];
      for (size_t i = 0; i < nin; ++i)
      {
        size_t const e = j * nin + i;
        if (i)
        {
          val += c[e];
          tan += dc[e];
        }
        val += x[i] * v[e];
        tan += dx[i] * v[e] + x[i] * dv[e];
        for (size_t k = e * R; k < (e + 1) * R; ++k)
        {
          U const z = (unit ? x[i] + b[k] : x[i] * w[k] + b[k]);
          U const h = _relu(z);
          val += h * a[k];
          tan += h * da[k] +
                 (unit ? dx[i] + db[k] : dx[i] * w[k] + x[i] * dw[k] + db[k]) *
                     Op<U>::fstep(z) * a[k];
        }
      }
      cur[j]  = val;
      dcur[j] = tan;
    }
  }
  for (size_t k = 0; k < _nout; ++k)
  {
    if (valout) valout[k] = cur[k];
    tanout[k] = dcur[k];
  }
}

template <typename T>
template <typename U>
inline void
KANFit<T>::_adj(U const* valin, U const* par, U const* wout, U* adjin,
                U* adjpar, U* valout) const
{
  size_t const nlay = _layers.size();
  bool const unit   = (_form != RELU);  // w = 1, and no adjoint of w

  // Forward pass, as in _eval, keeping the values of the nodes
  std::vector<std::vector<U>> val(nlay);
  for (size_t l = 0; l < nlay; ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l),
                 E = nnod * nin;
    val[l].resize(nnod);
    U const* x = (l ? val[l - 1].data() : valin);
    U const *c = par + _roff[l], *v = c + E, *a = v + E, *w = a + E * R,
            *b = w + E * R;
    for (size_t j = 0; j < nnod; ++j)
    {
      U y = c[j * nin];
      for (size_t i = 0; i < nin; ++i)
      {
        size_t const e = j * nin + i;
        if (i) y += c[e];
        y += x[i] * v[e];
        for (size_t k = e * R; k < (e + 1) * R; ++k)
          y += _relu(unit ? x[i] + b[k] : x[i] * w[k] + b[k]) * a[k];
      }
      val[l][j] = y;
    }
  }
  if (valout)
    for (size_t k = 0; k < _nout; ++k) valout[k] = val[nlay - 1][k];

  // Backward pass: the adjoints of the nodes of a layer give those of its
  // parameters and of its inputs
  std::vector<U> adj(wout, wout + _nout), adjprv;
  for (size_t l = nlay; l-- > 0;)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l),
                 E = nnod * nin;
    U const* x     = (l ? val[l - 1].data() : valin);
    U const *c = par + _roff[l], *v = c + E, *a = v + E, *w = a + E * R,
            *b = w + E * R;
    U *gc = adjpar + _roff[l], *gv = gc + E, *ga = gv + E, *gw = ga + E * R,
      *gb = gw + E * R;
    adjprv.assign(nin, U(0.));
    for (size_t j = 0; j < nnod; ++j)
      for (size_t i = 0; i < nin; ++i)
      {
        size_t const e = j * nin + i;
        gc[e]          = adj[j];
        gv[e]          = adj[j] * x[i];
        U der          = v[e];  // derivative of the edge in its input
        for (size_t k = e * R; k < (e + 1) * R; ++k)
        {
          U const z = (unit ? x[i] + b[k] : x[i] * w[k] + b[k]);
          U const s = Op<U>::fstep(z) * a[k];
          ga[k]     = adj[j] * _relu(z);
          gb[k]     = adj[j] * s;
          if (unit)
            der += s;
          else
          {
            gw[k] = gb[k] * x[i];
            der += s * w[k];
          }
        }
        adjprv[i] += adj[j] * der;
      }
    adj.swap(adjprv);
  }
  for (size_t i = 0; i < _nin; ++i) adjin[i] = adj[i];
}

template <typename T>
template <typename U>
inline void
KANFit<T>::_jacfad(U const* valin, U* gradout, U* valout) const
{
  size_t const nvar = _nin + _nwei;
  std::vector<FADType<U>> vFin(nvar), vFout(_nout);
  for (size_t i = 0; i < nvar; ++i)
  {
    vFin[i] = valin[i];
    vFin[i].diff(i, nvar);
  }
  _evalall(vFin.data(), vFout.data());
  for (size_t k = 0; k < _nout; ++k)
  {
    if (valout) valout[k] = vFout[k].x();
    for (size_t i = 0; i < nvar; ++i) gradout[k * nvar + i] = vFout[k].d(i);
  }
}

template <typename T>
template <typename U>
inline void
KANFit<T>::_param(U const* wei, std::vector<U>& par) const
{
  par.resize(_nrelu);
  std::vector<U> y, d;
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l),
                 E = nnod * nin;
    U const* p     = wei + _off[l];
    U *c = par.data() + _roff[l], *v = c + E, *a = v + E, *w = a + E * R,
      *b = w + E * R;
    if (_form == RELU1)
    {
      // c, v, a and b as they are, w at one
      for (size_t k = 0; k < 2 * E + E * R; ++k) c[k] = p[k];
      for (size_t k = 0; k < E * R; ++k)
      {
        w[k] = U(1.);
        b[k] = p[2 * E + E * R + k];
      }
      continue;
    }
    // The edge that interpolates its values at the knots, as c + v u + sum of
    // a max(u + b, 0); in a hidden layer, the values are within [-1,1] and
    // the node is the average of its edges
    bool const hid = (l + 1 < _layers.size());
    y.resize(R + 2);
    d.resize(R + 1);
    for (size_t e = 0; e < E; ++e)
    {
      double lo, h;
      _knots(l, e % nin, R, lo, h);
      for (size_t k = 0; k < R + 2; ++k)
        y[k] = (hid ? _squash(p[e * (R + 2) + k]) : p[e * (R + 2) + k]);
      for (size_t r = 0; r < R; ++r) w[e * R + r] = U(1.);
      if (_form == KNOTFREE)
      {
        // knots from the parameters of their gaps, after the values of the layer
        _gaps(p + E * (R + 2) + e * R, R, h * double(R + 1), d.data());
        _coef_free(y.data(), d.data(), R, lo, hid ? 1. / double(nin) : 1., c[e],
                   v[e], a + e * R, b + e * R);
        continue;
      }
      _coef(y.data(), R, lo, h, hid ? 1. / double(nin) : 1., c[e], v[e],
            a + e * R);
      for (size_t r = 0; r < R; ++r)
        b[e * R + r] = U(-(lo + double(r + 1) * h));
    }
  }
}

template <typename T>
template <typename U>
inline void
KANFit<T>::_param_tang(U const* wei, U const* dwei, std::vector<U>& par,
                       std::vector<U>& dpar) const
{
  _param(wei, par);
  dpar.assign(_nrelu, U(0.));
  std::vector<U> dy, y, d, dd, ds;
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l),
                 E = nnod * nin;
    U const *p = wei + _off[l], *dp = dwei + _off[l];
    U *dc = dpar.data() + _roff[l], *dv = dc + E, *da = dv + E,
      *db = da + 2 * E * R;
    if (_form == RELU1)
    {
      for (size_t k = 0; k < 2 * E + E * R; ++k) dc[k] = dp[k];
      for (size_t k = 0; k < E * R; ++k) db[k] = dp[2 * E + E * R + k];
      continue;
    }
    bool const hid = (l + 1 < _layers.size());
    dy.resize(R + 2);
    for (size_t e = 0; e < E; ++e)
    {
      double lo, h;
      _knots(l, e % nin, R, lo, h);
      for (size_t k = 0; k < R + 2; ++k)
      {
        size_t const m = e * (R + 2) + k;
        dy[k]          = (hid ? _dsquash(p[m], _squash(p[m])) * dp[m] : dp[m]);
      }
      double const gain = (hid ? 1. / double(nin) : 1.);
      if (_form == KNOT)
      {
        _coef(dy.data(), R, lo, h, gain, dc[e], dv[e], da + e * R);
        continue;
      }
      // Free knots: tangents dd of the gaps d, then ds of the slopes of the pieces
      double const wid = h * double(R + 1);
      U const *gam = p + E * (R + 2) + e * R, *dgam = dp + E * (R + 2) + e * R;
      y.resize(R + 2);
      d.resize(R + 1);
      dd.resize(R + 1);
      ds.resize(R + 1);
      for (size_t k = 0; k < R + 2; ++k)
        y[k] = (hid ? _squash(p[e * (R + 2) + k]) : p[e * (R + 2) + k]);
      _gaps(gam, R, wid, d.data());
      U sum(0.);
      for (size_t r = 0; r < R; ++r) sum += d[r] * dgam[r] * (1. / wid);
      for (size_t r = 0; r < R; ++r) dd[r] = d[r] * (dgam[r] - sum);
      dd[R] = d[R] * sum * (-1.);
      for (size_t k = 0; k <= R; ++k)
        ds[k] = ((dy[k + 1] - dy[k]) - (y[k + 1] - y[k]) / d[k] * dd[k]) / d[k];
      dv[e] = ds[0] * gain;
      dc[e] = (dy[0] - ds[0] * lo) * gain;
      U dt(0.);
      for (size_t r = 1; r <= R; ++r)
      {
        dt += dd[r - 1];
        da[e * R + r - 1] = (ds[r] - ds[r - 1]) * gain;
        db[e * R + r - 1] = dt * (-1.);
      }
    }
  }
}

template <typename T>
template <typename U>
inline void
KANFit<T>::_param_adj(U const* wei, U const* adjpar, U* adjwei) const
{
  std::vector<U> gy, y, d, gs, gd;
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l),
                 E = nnod * nin;
    U const *p = wei + _off[l], *gc = adjpar + _roff[l], *gv = gc + E,
            *ga = gv + E, *gb = ga + 2 * E * R;
    U* g = adjwei + _off[l];
    if (_form == RELU1)
    {
      for (size_t k = 0; k < 2 * E + E * R; ++k) g[k] = gc[k];
      for (size_t k = 0; k < E * R; ++k) g[2 * E + E * R + k] = gb[k];
      continue;
    }
    // Transpose of _coef, then the derivative of the values in the parameters
    bool const hid = (l + 1 < _layers.size());
    gy.resize(R + 2);
    for (size_t e = 0; e < E; ++e)
    {
      double lo, h;
      _knots(l, e % nin, R, lo, h);
      double const gain = (hid ? 1. / double(nin) : 1.);
      if (_form == KNOTFREE)
      {
        // Adjoints gs of the slopes of the pieces and gd of the gaps, from
        // those of c, v, a and b; then those of the values and of the
        // parameters of the gaps
        double const wid = h * double(R + 1);
        U const* gam     = p + E * (R + 2) + e * R;
        U* gg            = g + E * (R + 2) + e * R;
        y.resize(R + 2);
        d.resize(R + 1);
        for (size_t k = 0; k < R + 2; ++k)
          y[k] = (hid ? _squash(p[e * (R + 2) + k]) : p[e * (R + 2) + k]);
        _gaps(gam, R, wid, d.data());
        gs.assign(R + 1, U(0.));
        gd.assign(R + 1, U(0.));
        gy.assign(R + 2, U(0.));
        gs[0] = gv[e] * gain - gc[e] * (gain * lo);
        gy[0] = gc[e] * gain;
        U acc(0.);
        for (size_t r = R; r >= 1; --r)
        {
          gs[r] += ga[e * R + r - 1] * gain;
          gs[r - 1] -= ga[e * R + r - 1] * gain;
          acc -= gb[e * R + r - 1];
          gd[r - 1] += acc;
        }
        U sum(0.);
        for (size_t k = 0; k <= R; ++k)
        {
          U const t = gs[k] / d[k];
          gy[k + 1] += t;
          gy[k] -= t;
          gd[k] -= (y[k + 1] - y[k]) / d[k] * t;
          sum += d[k] * gd[k] * (1. / wid);
        }
        for (size_t r = 0; r < R; ++r) gg[r] = d[r] * (gd[r] - sum);
      }
      else
      {
        gy[0] = gc[e] * (gain * (1. + lo / h)) - gv[e] * (gain / h);
        gy[1] = gv[e] * (gain / h) - gc[e] * (gain * lo / h);
        for (size_t k = 2; k < R + 2; ++k) gy[k] = U(0.);
        for (size_t r = 1; r <= R; ++r)
        {
          U const t = ga[e * R + r - 1] * (gain / h);
          gy[r + 1] += t;
          gy[r] -= t * 2.;
          gy[r - 1] += t;
        }
      }
      for (size_t k = 0; k < R + 2; ++k)
      {
        size_t const m = e * (R + 2) + k;
        g[m]           = (hid ? _dsquash(p[m], _squash(p[m])) * gy[k] : gy[k]);
      }
    }
  }
}

template <typename T>
inline std::vector<double>
KANFit<T>::_initial_grid(std::vector<double> const& xlower,
                         std::vector<double> const& xupper,
                         unsigned long long const seed) const
{
  std::vector<double> wei(_nrelu, 0.);
  NETIO::Random rnd(seed);

  // Points of the inputs, from a sequence of their own, then of the nodes of
  // each layer: U[k*nprv+i] is input i of the layer at point k
  size_t const N = std::max<size_t>(options.INITSAM, 2);
  NETIO::Random pts(~seed);
  std::vector<double> U(N * _nin), Y, lo = xlower, up = xupper;
  for (size_t k = 0; k < N; ++k)
    for (size_t i = 0; i < _nin; ++i)
      U[k * _nin + i] = pts.uniform(xlower[i], xupper[i]);

  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second,
                 nprv = _nprv(l);
    size_t const E    = nnod * nprv;
    if (l)
    {
      lo.assign(nprv, DBL_MAX);
      up.assign(nprv, -DBL_MAX);
      for (size_t k = 0; k < N; ++k)
        for (size_t i = 0; i < nprv; ++i)
        {
          lo[i] = std::min(lo[i], U[k * nprv + i]);
          up[i] = std::max(up[i], U[k * nprv + i]);
        }
    }
    double* const c = wei.data() + _roff[l];
    double* const v = c + E;
    double* const a = v + E;
    double* const w = a + E * R;
    double* const b = w + E * R;
    double const sv = 1. / std::sqrt(double(nprv));
    double const sa = R ? options.INITA / std::sqrt(double(nprv * R)) : 0.;
    auto hw         = [&](size_t const i)
    { return up[i] > lo[i] ? 0.5 * (up[i] - lo[i]) : 1.; };
    for (size_t e = 0; e < E; ++e)
    {
      size_t const i = e % nprv;
      v[e]           = rnd.uniform(-sv, sv) / hw(i);
      c[e]           = -v[e] * 0.5 * (lo[i] + up[i]);
    }
    for (size_t e = 0; e < E; ++e)
    {
      size_t const i = e % nprv;
      for (size_t r = 0; r < R; ++r)
      {
        a[e * R + r] = sa ? sa * rnd.normal() / hw(i) : 0.;
        w[e * R + r] = 1.;
        b[e * R + r] =
            0. - (lo[i] + (up[i] - lo[i]) * double(r + 1) / double(R + 1));
      }
    }
    if (l + 1 == _layers.size()) break;

    // Nodes of the layer at the points
    Y.assign(N * nnod, 0.);
    for (size_t k = 0; k < N; ++k)
      for (size_t e = 0; e < E; ++e)
      {
        double const u = U[k * nprv + e % nprv];
        double f       = c[e] + v[e] * u;
        for (size_t r = 0; r < R; ++r)
          f += a[e * R + r] * std::max(u + b[e * R + r], 0.);
        Y[k * nnod + e / nprv] += f;
      }
    U.swap(Y);
  }
  return wei;
}

template <typename T>
inline std::vector<double>
KANFit<T>::_initial_knot(unsigned long long const seed) const
{
  std::vector<double> wei(_nwei, 0.);
  NETIO::Random rnd(seed);
  for (size_t l = 0; l < _layers.size(); ++l)
  {
    size_t const nnod = _layers[l].first, R = _layers[l].second, nin = _nprv(l);
    bool const hid = (l + 1 < _layers.size());
    double* p      = wei.data() + _off[l];
    for (size_t e = 0; e < nnod * nin; ++e)
    {
      // Values on a line across the range, plus deviations
      double s = rnd.uniform(-1., 1.);
      if (hid) s = (s < 0. ? -1. : 1.) * (0.5 + 0.5 * std::fabs(s));
      for (size_t k = 0; k < R + 2; ++k)
      {
        double y = s * (-1. + 2. * double(k) / double(R + 1));
        if (options.INITA != 0.) y += 0.25 * options.INITA * rnd.normal();
        if (!hid)
        {
          p[e * (R + 2) + k] = y / std::sqrt(double(nin));
          continue;
        }
        // The parameter that gives the value, kept within [-1,1]
        y = std::min(std::max(y, -1.), 1.);
        p[e * (R + 2) + k] =
            (options.SQUASH == Options::TANH
                 ? std::atanh(std::min(std::max(y, -0.999), 0.999))
                 : y);
      }
    }
  }
  return wei;
}

//! @brief External DAG operation on an mc::KANFit: mc::FFMAP, whose operands
//! are the inputs of the network followed by the parameters of its edges,
//! and whose results are the outputs of the network. Its differentiation
//! inserts the Jacobian (mc::FFGradKANFit), or with
//! mc::KANFit::Options::TANGENT and ADJOINT the directional derivative
//! (mc::FFTanKANFit) and the adjoint (mc::FFAdjKANFit)
template <typename T = mc::Interval>
using FFKANFit = FFMAP<T, KANFit<T>>;
//! @brief Jacobian of an mc::KANFit as an external DAG operation: the
//! derivative of output k in operand i at position k*nvar+i
template <typename T = mc::Interval>
using FFGradKANFit = FFGradMAP<T, KANFit<T>>;
//! @brief Directional derivative of an mc::KANFit as an external DAG
//! operation: its operands are those of mc::FFKANFit followed by a direction
template <typename T = mc::Interval>
using FFTanKANFit = FFTanMAP<T, KANFit<T>>;
//! @brief Adjoint of an mc::KANFit as an external DAG operation: its
//! operands are those of mc::FFKANFit followed by one weight per output
template <typename T = mc::Interval>
using FFAdjKANFit = FFAdjMAP<T, KANFit<T>>;

}  // end namespace mc

#endif
