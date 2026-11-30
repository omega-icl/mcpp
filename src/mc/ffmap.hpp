// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef MC__FFMAP_HPP
#define MC__FFMAP_HPP

#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "ffextern.hpp"

// #define MC__FFMAP_DEBUG
#define MC__FFMAP_CHECK

namespace mc
{

// For the accessors ANN() and pMLP() of the operations on an mc::ANN, and
// ANNFit() of the operations on an mc::ANNFit
template <typename T>
class ANN;
template <typename T>
class ANNFit;

//! @brief C++ class defining a function of its operands, held by an object,
//! as an external DAG operation in MC++
////////////////////////////////////////////////////////////////////////
//! mc::FFMAP is the external operation on a map: an object of class MAP
//! that is a function from n operands to m results. It is a complete
//! operation, generated from the members of the object alone -- its
//! evaluation in the arithmetics of MC++, its bounds and relaxations, its
//! backward propagation and its differentiation -- so that a new class of
//! object needs no operation class. mc::FFANN<T> is mc::FFMAP<T,
//! mc::ANN<T>>, for a multilayer perceptron; mc::FFKAN<T> is mc::FFMAP<T,
//! mc::KAN<T>>, for a Kolmogorov-Arnold network; and mc::FFANNFit<T> and
//! mc::FFKANFit<T> are mc::FFMAP on mc::ANNFit<T> and mc::KANFit<T>, the
//! same networks with their weights among the operands. Nothing in mc::FFMAP
//! is particular to networks: see test/DAG/DAG_doxygen_map.cpp for the
//! 2-norm as a map, and \ref sec_FFUNC_obj.
//!
//! <b>Layers.</b> mc::FFMAP derives from mc::FFEXTERN<T,MAP>, which gives
//! it the relaxations of the operation and their options (Options::RELAX),
//! itself derived from mc::FFHOME, which keeps these options and the map in
//! one home per DAG so that they remain within reach after the insertion:
//! options for those of the operation, and map() for the map -- the copy
//! that the DAG holds (policy COPY) or the object given -- and the options
//! that it holds, shared by every operation on that map in that DAG. The
//! derivative operations mc::FFGradMAP, mc::FFTanMAP and mc::FFAdjMAP are
//! three further classes on mc::FFEXTERN<T,MAP>, in the same home. Where
//! an operation is not a function evaluated by its object in this way --
//! an expression tree differentiated symbolically (mc::FFDAGEXT), the
//! solution of a problem (CANON's FFNLPSLV) -- it is a class of its own on
//! mc::FFEXTERN or mc::FFHOME.
//!
//! <b>What the map provides.</b> The class MAP has, as mc::ANN, mc::KAN,
//! mc::ANNFit and mc::KANFit do:
//! - nvar(), the number of operands -- the inputs of a network, or its
//!   inputs followed by its weights where these are variables -- nout(), the
//!   number of results, and nwei(), the number of parameters that the
//!   object holds (for the estimate of the cost of a pass);
//! - the static tag(), the name of the operation, and optionally uid(), a
//!   stamp of the content of the object by which a DAG finds it again (see
//!   mc::ffhome_uid; its address otherwise);
//! - eval(U const* x, U* y) as a member template, for the arithmetics U in
//!   which the operation is evaluated: double, mc::FADType<double>, T,
//!   mc::McCormick<T>, mc::Specbnd<T>, mc::SCVar<T>, mc::SupVar,
//!   mc::OCVar;
//! - varin() and eval(mc::PolVar<T> const* x, mc::PolVar<T>* y), an
//!   expression tree of the function and its evaluation, for the relaxation
//!   AUX of mc::FFEXTERN (without them, that relaxation is refused with an
//!   error; the others do not need them);
//! - reval(T* x, T* y), the backward propagation of interval bounds: true
//!   unless it finds the bounds inconsistent, and true without doing
//!   anything is valid;
//! - grad(x, J, y = nullptr), tang(x, dx, dy, y = nullptr) and adj(x, ay,
//!   ax, y = nullptr) as member templates in the same arithmetics, for the
//!   operations mc::FFGradMAP, mc::FFTanMAP and mc::FFAdjMAP that the
//!   differentiation of the DAG inserts: the Jacobian (row-major, the
//!   derivative of result k in operand i at k*nvar()+i), the derivative
//!   along the direction dx, and the product of the transposed Jacobian
//!   with the weights ay of the results; each returns the values in y if
//!   given;
//! - options.TANGENT and options.ADJOINT, whether the forward and backward
//!   differentiation insert mc::FFTanMAP and mc::FFAdjMAP -- one pass per
//!   sweep -- in place of the whole Jacobian mc::FFGradMAP;
//! - copy construction, for the policy COPY.
////////////////////////////////////////////////////////////////////////
template <typename T, typename MAP>
class FFMAP
    ////////////////////////////////////////////////////////////////////////
    : public FFEXTERN<T, MAP>
{
 protected:
  using FFEXTERN<T, MAP>::_ptrObj;
  using FFEXTERN<T, MAP>::_ownObj;

  // set the object and related operation in DAG
  FFVar**
  _set(size_t const nVar, FFVar const* pVar, MAP* pNet, int policy)
  {
    if (!pNet || nVar != pNet->nvar())
      throw std::runtime_error("FFMAP: " + std::to_string(nVar) +
                               " operands where the " + MAP::tag() +
                               " operation takes " +
                               std::to_string(pNet ? pNet->nvar() : 0) + "\n");
    // home of the network in the DAG of the operands: made on its first
    // insertion there, with a copy of the network (policy > 0), found again
    // afterwards -- see mc::FFEXTERN::_attach
    this->owndata = false;
    this->_attach(this->_dag_of(nVar, pVar), pNet, policy);
    FFVar** ppRes =
        this->insert_external_operation(*this, _ptrObj->nout(), nVar, pVar);
    return ppRes;
  }

  // set the operation in DAG on the network of another operation, whose home
  // it shares
  FFVar**
  _set(size_t const nVar, FFVar const* pVar,
       FFEXTERN<T, MAP> const& parent)
  {
    this->owndata = false;
    this->_join(parent);
    return this->insert_external_operation(*this, _ptrObj->nout(), nVar, pVar);
  }

 public:
  //! @brief Enumeration type for copy policy of the network object
  enum POLICY_TYPE
  {
    SHALLOW = 0,  //!< The DAG refers to the network object, which it does not own
    COPY    = 1,  //!< The DAG holds a copy of the network object: one per DAG
    TRANSFER =
        -1  //!< The DAG refers to the network object, and deletes it in the end
  };

  //! @brief Default constructor
  FFMAP() : FFEXTERN<T, MAP>() {}

  // Destructor
  virtual ~FFMAP() {}

  // Copy constructor
  FFMAP(FFMAP<T, MAP> const& Other) : FFEXTERN<T, MAP>(Other) {}

  // Define operation
  // FFVar** operator()
  std::vector<FFVar>
  operator()(std::vector<FFVar> const& vVar, MAP* pNet, int policy = COPY)
  {
    // return _set( vVar.size(), vVar.data(), pNet, policy );
    FFVar** ppDer = _set(vVar.size(), vVar.data(), pNet, policy);
    std::vector<FFVar> vDer(pNet->nout());
    for (size_t i = 0; i < vDer.size(); ++i) vDer[i] = *ppDer[i];
    return vDer;  // std::move( vDer );
  }

  FFVar&
  operator()(size_t const idep, std::vector<FFVar> const& vVar, MAP* pNet,
             int policy = COPY)
  {
    if (!pNet || idep >= pNet->nout())
      throw std::runtime_error("FFMAP: no output " + std::to_string(idep) +
                               "\n");
    return *(_set(vVar.size(), vVar.data(), pNet, policy)[idep]);
  }

  FFVar**
  operator()(size_t const nVar, FFVar const* pVar, MAP* pNet,
             int policy = COPY)
  {
    if (!pNet || nVar != pNet->nvar())
      throw std::runtime_error("FFMAP: " + std::to_string(nVar) +
                               " operands where the " + MAP::tag() +
                               " operation takes " +
                               std::to_string(pNet ? pNet->nvar() : 0) + "\n");
    return _set(nVar, pVar, pNet, policy);
  }

  FFVar&
  operator()(size_t const idep, size_t const nVar, FFVar const* pVar,
             MAP* pNet, int policy = COPY)
  {
    if (!pNet || idep >= pNet->nout())
      throw std::runtime_error("FFMAP: no output " + std::to_string(idep) +
                               "\n");
    return *(_set(nVar, pVar, pNet, policy)[idep]);
  }

  //! @brief Define the operation on operands given in two parts, one after
  //! the other -- the inputs then the weights of a network whose weights are
  //! variables (mc::ANNFit)
  std::vector<FFVar>
  operator()(std::vector<FFVar> const& vVar1, std::vector<FFVar> const& vVar2,
             MAP* pNet, int policy = COPY)
  {
    std::vector<FFVar> vOpd(vVar1);
    vOpd.insert(vOpd.end(), vVar2.begin(), vVar2.end());
    return (*this)(vOpd, pNet, policy);
  }

  FFVar&
  operator()(size_t const idep, std::vector<FFVar> const& vVar1,
             std::vector<FFVar> const& vVar2, MAP* pNet, int policy = COPY)
  {
    std::vector<FFVar> vOpd(vVar1);
    vOpd.insert(vOpd.end(), vVar2.begin(), vVar2.end());
    return (*this)(idep, vOpd, pNet, policy);
  }

  FFVar**
  operator()(size_t const nVar1, FFVar const* pVar1, size_t const nVar2,
             FFVar const* pVar2, MAP* pNet, int policy = COPY)
  {
    std::vector<FFVar> vOpd(pVar1, pVar1 + nVar1);
    vOpd.insert(vOpd.end(), pVar2, pVar2 + nVar2);
    return (*this)(vOpd.size(), vOpd.data(), pNet, policy);
  }

  FFVar&
  operator()(size_t const idep, size_t const nVar1, FFVar const* pVar1,
             size_t const nVar2, FFVar const* pVar2, MAP* pNet,
             int policy = COPY)
  {
    std::vector<FFVar> vOpd(pVar1, pVar1 + nVar1);
    vOpd.insert(vOpd.end(), pVar2, pVar2 + nVar2);
    return (*this)(idep, vOpd.size(), vOpd.data(), pNet, policy);
  }

  //! @brief Network (map) object of the DAG: after an insertion, the copy that the
  //! DAG holds (policy COPY) or the object given, shared by every operation
  //! on that network in that DAG -- see mc::FFEXTERN::object. Throws before
  //! any insertion
  MAP&
  map() const
  {
    return this->object();
  }

  //! @brief The same under its name for an mc::ANNFit (mc::FFANNFit):
  //! ANNFit()
  template <typename N = MAP, typename = typename std::enable_if<
                                  std::is_same<N, mc::ANNFit<T>>::value>::type>
  N&
  ANNFit() const
  {
    return this->object();
  }

  //! @brief The same under its name for an mc::ANN (mc::FFANN): ANN()
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  N&
  ANN() const
  {
    return this->object();
  }

  //! @brief Pointer to the ANN object of the DAG, null before any insertion
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  [[deprecated("use map(), which returns a reference")]] N*
  pMLP() const
  {
    return _ptrObj;
  }

  // Forward evaluation overloads
  virtual void
  feval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void const* vVar, unsigned const* mVar) const
  {
    if (mc::same_type( idU, typeid(FFVar) ))
      return eval(nRes, static_cast<FFVar*>(vRes), nVar,
                  static_cast<FFVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FADType<FFVar>) ))
      return eval(nRes, static_cast<FADType<FFVar>*>(vRes), nVar,
                  static_cast<FADType<FFVar> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFDep) ))
      return eval(nRes, static_cast<FFDep*>(vRes), nVar,
                  static_cast<FFDep const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFInv) ))
      return eval(nRes, static_cast<FFInv*>(vRes), nVar,
                  static_cast<FFInv const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(double) ))
      return eval(nRes, static_cast<double*>(vRes), nVar,
                  static_cast<double const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FADType<double>) ))
      return eval(nRes, static_cast<FADType<double>*>(vRes), nVar,
                  static_cast<FADType<double> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(BADType<double>) ))
      return evalbad(nRes, static_cast<BADType<double>*>(vRes), nVar,
                     static_cast<BADType<double> const*>(vVar));
    else if (mc::same_type( idU, typeid(T) ))
      return eval(nRes, static_cast<T*>(vRes), nVar,
                  static_cast<T const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(Specbnd<T>) ))
      return eval(nRes, static_cast<Specbnd<T>*>(vRes), nVar,
                  static_cast<Specbnd<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SCVar<T>) ))
      return eval(nRes, static_cast<SCVar<T>*>(vRes), nVar,
                  static_cast<SCVar<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(McCormick<T>) ))
      return eval(nRes, static_cast<McCormick<T>*>(vRes), nVar,
                  static_cast<McCormick<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWCU>) ))
      return eval(nRes, static_cast<SupVar<PWCU>*>(vRes), nVar,
                  static_cast<SupVar<PWCU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWLU>) ))
      return eval(nRes, static_cast<SupVar<PWLU>*>(vRes), nVar,
                  static_cast<SupVar<PWLU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(PolVar<T>) ))
      return eval(nRes, static_cast<PolVar<T>*>(vRes), nVar,
                  static_cast<PolVar<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<double>) ))
      return eval(nRes, static_cast<OCVar<double>*>(vRes), nVar,
                  static_cast<OCVar<double> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FADType<double>>) ))
      return eval(nRes, static_cast<OCVar<FADType<double>>*>(vRes), nVar,
                  static_cast<OCVar<FADType<double>> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FFDep>) ))
      return eval(nRes, static_cast<OCVar<FFDep>*>(vRes), nVar,
                  static_cast<OCVar<FFDep> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SLiftVar) ))
      return eval(nRes, static_cast<SLiftVar*>(vRes), nVar,
                  static_cast<SLiftVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFExpr) ))
      return eval(nRes, static_cast<FFExpr*>(vRes), nVar,
                  static_cast<FFExpr const*>(vVar), mVar);

    throw std::runtime_error(
        "FFMAP::feval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  //! @brief Evaluation in the reverse mode of AD: each output is a single
  //! node whose partial derivatives are the Jacobian of the network, computed
  //! in double precision by passes through the layers (see the member grad of the network), in
  //! place of a tape of every neuron
  void evalbad(size_t const nRes, BADType<double>* vRes, size_t const nVar,
               BADType<double> const* vVar) const
  {
#ifdef MC__FFMAP_CHECK
    assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif
    std::vector<double> x(nVar), y(nRes), J(nRes * nVar);
    for (size_t i = 0; i < nVar; ++i) x[i] = vVar[i].val();
    _ptrObj->grad(x.data(), J.data(), y.data());
    for (size_t k = 0; k < nRes; ++k)
      vRes[k] = bad_node(y[k], nVar, vVar, J.data() + k * nVar);
  }

  template <typename U>
  void eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
            unsigned const* mVar) const;

  void eval(size_t const nRes, FFDep* vRes, size_t const nVar,
            FFDep const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFInv* vRes, size_t const nVar,
            FFInv const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
            FFExpr const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFVar* vRes, size_t const nVar,
            FFVar const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FADType<FFVar>* vRes, size_t const nVar,
            FADType<FFVar> const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
            SLiftVar const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, PolVar<T>* vRes, size_t const nVar,
            PolVar<T> const* vVar, unsigned const* mVar) const;

  // Backward evaluation overloads
  virtual bool
  reval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void* vVar) const
  {
    if (mc::same_type( idU, typeid(T) ))
      return reval(nRes, static_cast<T*>(vRes), nVar, static_cast<T*>(vVar));
    else if (mc::same_type( idU, typeid(PolVar<T>) ))
      return reval(nRes, static_cast<PolVar<T>*>(vRes), nVar,
                   static_cast<PolVar<T>*>(vVar));

    throw std::runtime_error(
        "FFMAP::reval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  bool reval(size_t const nRes, T* vRes, size_t const nVar, T* vVar) const;

  bool reval(size_t const nRes, PolVar<T>* vRes, size_t const nVar,
             PolVar<T>* vVar) const;

  // Derivatives
  void deriv(unsigned const nRes, FFVar const* vRes, unsigned const nVar,
             FFVar const* vVar, FFVar** vDer) const;

  // Whether nSweep passes through the network, each costing npass
  // evaluations, are estimated to be cheaper in a DAG than the Jacobian
  // operation and the products that the differentiation forms with its
  // entries in each sweep. In units of one weight in an evaluation of the
  // network, with W weights, nin inputs and nout outputs, timings of the
  // derivative DAG in double arithmetic give about
  //  - a pass:       npass W + 100, the latter for the operation itself
  //  - the Jacobian: W (1/2 + min(nin,nout)/4)
  //  - the products: 35 nin nout, when the Jacobian is evaluated and again
  //                  in each sweep
  // The passes are always the cheaper where the Jacobian has many entries
  // for the size of the network, and never, even for a single sweep, where
  // it has few -- a network with a single output above all. Over networks
  // of 2 to 200 inputs and 1 to 50 outputs and 1 to 32 sweeps, the choice
  // came within 4% of the better of the two in total; where it was the
  // wrong one it lost tens of microseconds, and 0.2 to 0.7 ms (16 to 34%)
  // at worst, with 200 inputs for 5 outputs and 12 to 16 sweeps
  bool
  passes_pay(unsigned const nSweep, double const npass) const
  {
    double const W = _ptrObj->nwei(), E = _ptrObj->nvar() * _ptrObj->nout(),
                 R = std::min(_ptrObj->nvar(), _ptrObj->nout());
    return nSweep * (npass * W + 100. - 35. * E) <=
           W * (0.5 + 0.25 * R) + 35. * E;
  }

  // Tangents: with MAP::Options::TANGENT, the forward symbolic
  // differentiation inserts the directional derivative operation FFTanMAP
  // along the tangents of the operands, in place of the Jacobian FFGradMAP
  // -- where that is estimated to be the cheaper for nSweep sweeps, a
  // tangent pass costing about 1.1 evaluations of the network
  bool
  has_tangent(unsigned const nSweep) const
  {
    return _ptrObj && _ptrObj->options.TANGENT && passes_pay(nSweep, 1.1);
  }
  void tangent(unsigned const nRes, FFVar const* vRes, unsigned const nVar,
               FFVar const* vVar, FFVar const* const* vTan,
               FFVar* vResTan) const;

  // Adjoints: with MAP::Options::ADJOINT, the backward symbolic
  // differentiation inserts the adjoint operation FFAdjMAP for the adjoints
  // of the results, in place of the Jacobian FFGradMAP -- where that is
  // estimated to be the cheaper for nSweep sweeps, an adjoint pass costing
  // about 1.3 evaluations of the network
  bool
  has_adjoint(unsigned const nSweep) const
  {
    return _ptrObj && _ptrObj->options.ADJOINT && passes_pay(nSweep, 1.3);
  }
  void adjoint(unsigned const nRes, FFVar const* vRes, unsigned const nVar,
               FFVar const* vVar, FFVar const* const* vResAdj,
               FFVar* vVarAdj) const;

  // Properties
  std::string
  name() const
  {
    std::ostringstream oss;
    oss << this->data;
    return MAP::tag() + "[" + oss.str() + "]";
  }

  //! @brief Return whether or not operation is commutative
  bool
  commutative() const
  {
    return false;
  }
};

//! @brief C++ class defining the Jacobian of a map as an external DAG
//! operation in MC++
////////////////////////////////////////////////////////////////////////
//! mc::FFGradMAP is the Jacobian of an mc::FFMAP as an external DAG
//! operation: its operands are those of the map, and its results are the
//! derivatives of result k in operand i at position k*nvar()+i, evaluated
//! by the member grad of the map in the arithmetics of MC++. It is inserted
//! by the symbolic differentiation of mc::FFMAP (mc::FFOp::deriv) and can
//! also be defined directly. Like mc::FFMAP, it derives from
//! mc::FFEXTERN<T,MAP>, for its bounds and relaxations, and shares the home
//! of the map in the DAG. It has no derivative of its own.
////////////////////////////////////////////////////////////////////////
template <typename T, typename MAP>
class FFGradMAP
    ////////////////////////////////////////////////////////////////////////
    : public FFEXTERN<T, MAP>
{
  friend class FFMAP<T, MAP>;

 protected:
  using FFEXTERN<T, MAP>::_ptrObj;
  using FFEXTERN<T, MAP>::_ownObj;

  // set the object and related operation in DAG
  FFVar**
  _set(size_t const nVar, FFVar const* pVar, MAP* pNet, int policy)
  {
    if (!pNet || nVar != pNet->nvar())
      throw std::runtime_error("FFMAP: " + std::to_string(nVar) +
                               " operands where the " + MAP::tag() +
                               " operation takes " +
                               std::to_string(pNet ? pNet->nvar() : 0) + "\n");
    // home of the network in the DAG of the operands: made on its first
    // insertion there, with a copy of the network (policy > 0), found again
    // afterwards -- see mc::FFEXTERN::_attach
    this->owndata = false;
    this->_attach(this->_dag_of(nVar, pVar), pNet, policy);
    FFVar** ppRes =
        this->insert_external_operation(*this, nVar * _ptrObj->nout(), nVar, pVar);
    return ppRes;
  }

  // set the operation in DAG on the network of another operation, whose home
  // it shares
  FFVar**
  _set(size_t const nVar, FFVar const* pVar,
       FFEXTERN<T, MAP> const& parent)
  {
    this->owndata = false;
    this->_join(parent);
    return this->insert_external_operation(*this, nVar * _ptrObj->nout(), nVar, pVar);
  }

 public:
  //! @brief Enumeration type for copy policy of the network object
  enum POLICY_TYPE
  {
    SHALLOW = 0,  //!< The DAG refers to the network object, which it does not own
    COPY    = 1,  //!< The DAG holds a copy of the network object: one per DAG
    TRANSFER =
        -1  //!< The DAG refers to the network object, and deletes it in the end
  };

  //! @brief Default constructor
  FFGradMAP() : FFEXTERN<T, MAP>() {}

  // Destructor
  virtual ~FFGradMAP() {}

  // Copy constructor
  FFGradMAP(FFGradMAP<T, MAP> const& Other) : FFEXTERN<T, MAP>(Other) {}

  // Define operation
  FFVar**
  operator()(std::vector<FFVar> const& vVar, MAP* pNet, int policy = COPY)
  {
    return _set(vVar.size(), vVar.data(), pNet, policy);
  }

  FFVar&
  operator()(size_t const idep, std::vector<FFVar> const& vVar, MAP* pNet,
             int policy = COPY)
  {
    if (!pNet || idep >= pNet->nout() * pNet->nvar())
      throw std::runtime_error("FFMAP: no derivative " + std::to_string(idep) +
                               "\n");
    return *(_set(vVar.size(), vVar.data(), pNet, policy)[idep]);
  }

  FFVar**
  operator()(size_t const nVar, FFVar const* pVar, MAP* pNet,
             int policy = COPY)
  {
    if (!pNet || nVar != pNet->nvar())
      throw std::runtime_error("FFMAP: " + std::to_string(nVar) +
                               " operands where the " + MAP::tag() +
                               " operation takes " +
                               std::to_string(pNet ? pNet->nvar() : 0) + "\n");
    return _set(nVar, pVar, pNet, policy);
  }

  FFVar&
  operator()(size_t const idep, size_t const nVar, FFVar const* pVar,
             MAP* pNet, int policy = COPY)
  {
    if (!pNet || idep >= pNet->nout() * pNet->nvar())
      throw std::runtime_error("FFMAP: no derivative " + std::to_string(idep) +
                               "\n");
    return *(_set(nVar, pVar, pNet, policy)[idep]);
  }

  //! @brief Network (map) object of the DAG: after an insertion, the copy that the
  //! DAG holds (policy COPY) or the object given, shared by every operation
  //! on that network in that DAG -- see mc::FFEXTERN::object. Throws before
  //! any insertion
  MAP&
  map() const
  {
    return this->object();
  }

  //! @brief The same under its name for an mc::ANN (mc::FFANN): ANN()
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  N&
  ANN() const
  {
    return this->object();
  }

  //! @brief Pointer to the ANN object of the DAG, null before any insertion
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  [[deprecated("use map(), which returns a reference")]] N*
  pMLP() const
  {
    return _ptrObj;
  }

  // Forward evaluation overloads
  virtual void
  feval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void const* vVar, unsigned const* mVar) const
  {
    if (mc::same_type( idU, typeid(FFVar) ))
      return eval(nRes, static_cast<FFVar*>(vRes), nVar,
                  static_cast<FFVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFDep) ))
      return eval(nRes, static_cast<FFDep*>(vRes), nVar,
                  static_cast<FFDep const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFInv) ))
      return eval(nRes, static_cast<FFInv*>(vRes), nVar,
                  static_cast<FFInv const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(double) ))
      return eval(nRes, static_cast<double*>(vRes), nVar,
                  static_cast<double const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(T) ))
      return eval(nRes, static_cast<T*>(vRes), nVar,
                  static_cast<T const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(Specbnd<T>) ))
      return eval(nRes, static_cast<Specbnd<T>*>(vRes), nVar,
                  static_cast<Specbnd<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SCVar<T>) ))
      return eval(nRes, static_cast<SCVar<T>*>(vRes), nVar,
                  static_cast<SCVar<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(McCormick<T>) ))
      return eval(nRes, static_cast<McCormick<T>*>(vRes), nVar,
                  static_cast<McCormick<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWCU>) ))
      return eval(nRes, static_cast<SupVar<PWCU>*>(vRes), nVar,
                  static_cast<SupVar<PWCU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWLU>) ))
      return eval(nRes, static_cast<SupVar<PWLU>*>(vRes), nVar,
                  static_cast<SupVar<PWLU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<double>) ))
      return eval(nRes, static_cast<OCVar<double>*>(vRes), nVar,
                  static_cast<OCVar<double> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FADType<double>>) ))
      return eval(nRes, static_cast<OCVar<FADType<double>>*>(vRes), nVar,
                  static_cast<OCVar<FADType<double>> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FFDep>) ))
      return eval(nRes, static_cast<OCVar<FFDep>*>(vRes), nVar,
                  static_cast<OCVar<FFDep> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SLiftVar) ))
      return eval(nRes, static_cast<SLiftVar*>(vRes), nVar,
                  static_cast<SLiftVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFExpr) ))
      return eval(nRes, static_cast<FFExpr*>(vRes), nVar,
                  static_cast<FFExpr const*>(vVar), mVar);

    throw std::runtime_error(
        "FFGradMAP::feval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  template <typename U>
  void eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
            unsigned const* mVar) const;

  void eval(size_t const nRes, FFDep* vRes, size_t const nVar,
            FFDep const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFInv* vRes, size_t const nVar,
            FFInv const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
            FFExpr const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFVar* vRes, size_t const nVar,
            FFVar const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
            SLiftVar const* vVar, unsigned const* mVar) const;

  // Backward evaluation overloads
  virtual bool
  reval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void* vVar) const
  {
    throw std::runtime_error(
        "FFGradMAP::reval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  // Properties
  std::string
  name() const
  {
    std::ostringstream oss;
    oss << this->data;
    return std::string("Grad") + MAP::tag() + "[" + oss.str() + "]";
  }

  //! @brief Return whether or not operation is commutative
  bool
  commutative() const
  {
    return false;
  }
};

//! @brief C++ class defining the directional derivative of a map as an
//! external DAG operation in MC++
////////////////////////////////////////////////////////////////////////
//! mc::FFTanMAP is the directional derivative of an mc::FFMAP as an
//! external DAG operation: its operands are those of the map followed by a
//! direction of the same size, and its results are the derivatives of the
//! results of the map along that direction, evaluated in a single forward
//! pass by the member tang of the map. It is inserted by the forward
//! symbolic differentiation of mc::FFMAP when the option TANGENT of the
//! map is set (mc::FFOp::tangent), and can also be defined directly. Like
//! mc::FFMAP, it derives from mc::FFEXTERN<T,MAP> and shares the home of
//! the map in the DAG. It has no derivative of its own.
////////////////////////////////////////////////////////////////////////
template <typename T, typename MAP>
class FFTanMAP
    ////////////////////////////////////////////////////////////////////////
    : public FFEXTERN<T, MAP>
{
  friend class FFMAP<T, MAP>;

 protected:
  using FFEXTERN<T, MAP>::_ptrObj;
  using FFEXTERN<T, MAP>::_ownObj;

  // set the object and related operation in DAG; the operands are the inputs
  // followed by the direction
  FFVar**
  _set(size_t const nVar, FFVar const* pVar, MAP* pNet, int policy)
  {
    if (!pNet || nVar != 2 * pNet->nvar())
      throw std::runtime_error(
          "FFMAP: " + std::to_string(nVar) + " operands where the " +
          MAP::tag() + " operation takes " +
          std::to_string(pNet ? 2 * pNet->nvar() : 0) + "\n");
    // home of the network in the DAG of the operands: made on its first
    // insertion there, with a copy of the network (policy > 0), found again
    // afterwards -- see mc::FFEXTERN::_attach
    this->owndata = false;
    this->_attach(this->_dag_of(nVar, pVar), pNet, policy);
    FFVar** ppRes =
        this->insert_external_operation(*this, _ptrObj->nout(), nVar, pVar);
    return ppRes;
  }

  // set the operation in DAG on the network of another operation, whose home
  // it shares
  FFVar**
  _set(size_t const nVar, FFVar const* pVar,
       FFEXTERN<T, MAP> const& parent)
  {
    this->owndata = false;
    this->_join(parent);
    return this->insert_external_operation(*this, _ptrObj->nout(), nVar, pVar);
  }

 public:
  //! @brief Enumeration type for copy policy of the network object
  enum POLICY_TYPE
  {
    SHALLOW = 0,  //!< The DAG refers to the network object, which it does not own
    COPY    = 1,  //!< The DAG holds a copy of the network object: one per DAG
    TRANSFER =
        -1  //!< The DAG refers to the network object, and deletes it in the end
  };

  //! @brief Default constructor
  FFTanMAP() : FFEXTERN<T, MAP>() {}

  // Destructor
  virtual ~FFTanMAP() {}

  // Copy constructor
  FFTanMAP(FFTanMAP<T, MAP> const& Other) : FFEXTERN<T, MAP>(Other) {}

  // Define operation: derivatives of the outputs at vVar along vDir
  std::vector<FFVar>
  operator()(std::vector<FFVar> const& vVar, std::vector<FFVar> const& vDir,
             MAP* pNet, int policy = COPY)
  {
    std::vector<FFVar> vOpd(vVar);
    vOpd.insert(vOpd.end(), vDir.begin(), vDir.end());
    FFVar** ppTan = _set(vOpd.size(), vOpd.data(), pNet, policy);
    std::vector<FFVar> vTan(pNet->nout());
    for (size_t k = 0; k < vTan.size(); ++k) vTan[k] = *ppTan[k];
    return vTan;
  }

  //! @brief Network (map) object of the DAG: after an insertion, the copy that the
  //! DAG holds (policy COPY) or the object given, shared by every operation
  //! on that network in that DAG -- see mc::FFEXTERN::object. Throws before
  //! any insertion
  MAP&
  map() const
  {
    return this->object();
  }

  //! @brief The same under its name for an mc::ANN (mc::FFANN): ANN()
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  N&
  ANN() const
  {
    return this->object();
  }

  //! @brief Pointer to the ANN object of the DAG, null before any insertion
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  [[deprecated("use map(), which returns a reference")]] N*
  pMLP() const
  {
    return _ptrObj;
  }

  // Forward evaluation overloads
  virtual void
  feval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void const* vVar, unsigned const* mVar) const
  {
    if (mc::same_type( idU, typeid(FFVar) ))
      return eval(nRes, static_cast<FFVar*>(vRes), nVar,
                  static_cast<FFVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFDep) ))
      return eval(nRes, static_cast<FFDep*>(vRes), nVar,
                  static_cast<FFDep const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFInv) ))
      return eval(nRes, static_cast<FFInv*>(vRes), nVar,
                  static_cast<FFInv const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(double) ))
      return eval(nRes, static_cast<double*>(vRes), nVar,
                  static_cast<double const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(T) ))
      return eval(nRes, static_cast<T*>(vRes), nVar,
                  static_cast<T const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(Specbnd<T>) ))
      return eval(nRes, static_cast<Specbnd<T>*>(vRes), nVar,
                  static_cast<Specbnd<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SCVar<T>) ))
      return eval(nRes, static_cast<SCVar<T>*>(vRes), nVar,
                  static_cast<SCVar<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(McCormick<T>) ))
      return eval(nRes, static_cast<McCormick<T>*>(vRes), nVar,
                  static_cast<McCormick<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWCU>) ))
      return eval(nRes, static_cast<SupVar<PWCU>*>(vRes), nVar,
                  static_cast<SupVar<PWCU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWLU>) ))
      return eval(nRes, static_cast<SupVar<PWLU>*>(vRes), nVar,
                  static_cast<SupVar<PWLU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<double>) ))
      return eval(nRes, static_cast<OCVar<double>*>(vRes), nVar,
                  static_cast<OCVar<double> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FADType<double>>) ))
      return eval(nRes, static_cast<OCVar<FADType<double>>*>(vRes), nVar,
                  static_cast<OCVar<FADType<double>> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FFDep>) ))
      return eval(nRes, static_cast<OCVar<FFDep>*>(vRes), nVar,
                  static_cast<OCVar<FFDep> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SLiftVar) ))
      return eval(nRes, static_cast<SLiftVar*>(vRes), nVar,
                  static_cast<SLiftVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFExpr) ))
      return eval(nRes, static_cast<FFExpr*>(vRes), nVar,
                  static_cast<FFExpr const*>(vVar), mVar);

    throw std::runtime_error(
        "FFTanMAP::feval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  template <typename U>
  void eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
            unsigned const* mVar) const;

  void eval(size_t const nRes, FFDep* vRes, size_t const nVar,
            FFDep const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFInv* vRes, size_t const nVar,
            FFInv const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
            FFExpr const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFVar* vRes, size_t const nVar,
            FFVar const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
            SLiftVar const* vVar, unsigned const* mVar) const;

  // Backward evaluation overloads
  virtual bool
  reval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void* vVar) const
  {
    throw std::runtime_error(
        "FFTanMAP::reval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  // Properties
  std::string
  name() const
  {
    std::ostringstream oss;
    oss << this->data;
    return std::string("Tan") + MAP::tag() + "[" + oss.str() + "]";
  }

  //! @brief Return whether or not operation is commutative
  bool
  commutative() const
  {
    return false;
  }
};

template <typename T, typename MAP>
template <typename U>
inline void
FFTanMAP<T, MAP>::eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
                  unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFTanMAP::eval: " << typeid(vRes[0]).name() << " (generic)\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == 2 * _ptrObj->nvar());
#endif

  _ptrObj->tang(vVar, vVar + _ptrObj->nvar(), vRes);
}

template <typename T, typename MAP>
inline void
FFTanMAP<T, MAP>::eval(size_t const nRes, FFDep* vRes, size_t const nVar,
                  FFDep const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == 2 * _ptrObj->nvar());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFDep::TYPE::N);
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFTanMAP<T, MAP>::eval(size_t const nRes, FFInv* vRes, size_t const nVar,
                  FFInv const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == 2 * _ptrObj->nvar());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFInv::TYPE::U);  // Not a candidate for inversion
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFTanMAP<T, MAP>::eval(size_t const nRes, FFVar* vRes, size_t const nVar,
                  FFVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == 2 * _ptrObj->nvar());
#endif

  FFVar** ppRes = this->_reinsert(*this, nRes, nVar, vVar);
  for (unsigned j = 0; j < nRes; ++j) vRes[j] = *(ppRes[j]);
}

template <typename T, typename MAP>
inline void
FFTanMAP<T, MAP>::eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
                  SLiftVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == 2 * _ptrObj->nvar());
#endif

  vVar->env()->lift(nRes, vRes, nVar, vVar);
}

template <typename T, typename MAP>
inline void
FFTanMAP<T, MAP>::eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
                  FFExpr const* vVar, unsigned const* mVar) const
{
  switch (FFExpr::options.LANG)
  {
    case FFExpr::Options::DAG:
      for (unsigned j = 0; j < nRes; ++j)
      {
        std::ostringstream os;
        os << name() << "[" << j << "]";
        vRes[j] = FFExpr::compose(os.str(), nVar, vVar);
      }
      break;
    case FFExpr::Options::GAMS:
    default:
      throw typename FFExpr::Exceptions(FFExpr::Exceptions::UNDEF);
  }
}

//! @brief C++ class defining the adjoint of a map as an external DAG
//! operation in MC++
////////////////////////////////////////////////////////////////////////
//! mc::FFAdjMAP is the adjoint of an mc::FFMAP as an external DAG
//! operation: its operands are those of the map followed by one weight per
//! result, and its results are the derivatives of the weighted sum of the
//! results of the map with respect to its operands -- the product of the
//! transposed Jacobian with the weights -- evaluated in a single backward
//! pass by the member adj of the map. It is inserted by the backward
//! symbolic differentiation of mc::FFMAP when the option ADJOINT of the map
//! is set (mc::FFOp::adjoint), and can also be defined directly. Like
//! mc::FFMAP, it derives from mc::FFEXTERN<T,MAP> and shares the home of
//! the map in the DAG. It has no derivative of its own.
////////////////////////////////////////////////////////////////////////
template <typename T, typename MAP>
class FFAdjMAP
    ////////////////////////////////////////////////////////////////////////
    : public FFEXTERN<T, MAP>
{
  friend class FFMAP<T, MAP>;

 protected:
  using FFEXTERN<T, MAP>::_ptrObj;
  using FFEXTERN<T, MAP>::_ownObj;

  // set the object and related operation in DAG; the operands are the inputs
  // followed by the weights of the outputs
  FFVar**
  _set(size_t const nVar, FFVar const* pVar, MAP* pNet, int policy)
  {
    if (!pNet || nVar != pNet->nvar() + pNet->nout())
      throw std::runtime_error(
          "FFMAP: " + std::to_string(nVar) + " operands where the " +
          MAP::tag() + " operation takes " +
          std::to_string(pNet ? pNet->nvar() + pNet->nout() : 0) + "\n");
    // home of the network in the DAG of the operands: made on its first
    // insertion there, with a copy of the network (policy > 0), found again
    // afterwards -- see mc::FFEXTERN::_attach
    this->owndata = false;
    this->_attach(this->_dag_of(nVar, pVar), pNet, policy);
    FFVar** ppRes =
        this->insert_external_operation(*this, _ptrObj->nvar(), nVar, pVar);
    return ppRes;
  }

  // set the operation in DAG on the network of another operation, whose home
  // it shares
  FFVar**
  _set(size_t const nVar, FFVar const* pVar,
       FFEXTERN<T, MAP> const& parent)
  {
    this->owndata = false;
    this->_join(parent);
    return this->insert_external_operation(*this, _ptrObj->nvar(), nVar, pVar);
  }

 public:
  //! @brief Enumeration type for copy policy of the network object
  enum POLICY_TYPE
  {
    SHALLOW = 0,  //!< The DAG refers to the network object, which it does not own
    COPY    = 1,  //!< The DAG holds a copy of the network object: one per DAG
    TRANSFER =
        -1  //!< The DAG refers to the network object, and deletes it in the end
  };

  //! @brief Default constructor
  FFAdjMAP() : FFEXTERN<T, MAP>() {}

  // Destructor
  virtual ~FFAdjMAP() {}

  // Copy constructor
  FFAdjMAP(FFAdjMAP<T, MAP> const& Other) : FFEXTERN<T, MAP>(Other) {}

  // Define operation: derivatives in vVar of the sum of the outputs weighted
  // by vWei
  std::vector<FFVar>
  operator()(std::vector<FFVar> const& vVar, std::vector<FFVar> const& vWei,
             MAP* pNet, int policy = COPY)
  {
    std::vector<FFVar> vOpd(vVar);
    vOpd.insert(vOpd.end(), vWei.begin(), vWei.end());
    FFVar** ppAdj = _set(vOpd.size(), vOpd.data(), pNet, policy);
    std::vector<FFVar> vAdj(pNet->nvar());
    for (size_t i = 0; i < vAdj.size(); ++i) vAdj[i] = *ppAdj[i];
    return vAdj;
  }

  //! @brief Network (map) object of the DAG: after an insertion, the copy that the
  //! DAG holds (policy COPY) or the object given, shared by every operation
  //! on that network in that DAG -- see mc::FFEXTERN::object. Throws before
  //! any insertion
  MAP&
  map() const
  {
    return this->object();
  }

  //! @brief The same under its name for an mc::ANN (mc::FFANN): ANN()
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  N&
  ANN() const
  {
    return this->object();
  }

  //! @brief Pointer to the ANN object of the DAG, null before any insertion
  template <typename N = MAP, typename = typename std::enable_if<std::is_same<N, mc::ANN<T>>::value>::type>
  [[deprecated("use map(), which returns a reference")]] N*
  pMLP() const
  {
    return _ptrObj;
  }

  // Forward evaluation overloads
  virtual void
  feval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void const* vVar, unsigned const* mVar) const
  {
    if (mc::same_type( idU, typeid(FFVar) ))
      return eval(nRes, static_cast<FFVar*>(vRes), nVar,
                  static_cast<FFVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFDep) ))
      return eval(nRes, static_cast<FFDep*>(vRes), nVar,
                  static_cast<FFDep const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFInv) ))
      return eval(nRes, static_cast<FFInv*>(vRes), nVar,
                  static_cast<FFInv const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(double) ))
      return eval(nRes, static_cast<double*>(vRes), nVar,
                  static_cast<double const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(T) ))
      return eval(nRes, static_cast<T*>(vRes), nVar,
                  static_cast<T const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(Specbnd<T>) ))
      return eval(nRes, static_cast<Specbnd<T>*>(vRes), nVar,
                  static_cast<Specbnd<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SCVar<T>) ))
      return eval(nRes, static_cast<SCVar<T>*>(vRes), nVar,
                  static_cast<SCVar<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(McCormick<T>) ))
      return eval(nRes, static_cast<McCormick<T>*>(vRes), nVar,
                  static_cast<McCormick<T> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWCU>) ))
      return eval(nRes, static_cast<SupVar<PWCU>*>(vRes), nVar,
                  static_cast<SupVar<PWCU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SupVar<PWLU>) ))
      return eval(nRes, static_cast<SupVar<PWLU>*>(vRes), nVar,
                  static_cast<SupVar<PWLU> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<double>) ))
      return eval(nRes, static_cast<OCVar<double>*>(vRes), nVar,
                  static_cast<OCVar<double> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FADType<double>>) ))
      return eval(nRes, static_cast<OCVar<FADType<double>>*>(vRes), nVar,
                  static_cast<OCVar<FADType<double>> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(OCVar<FFDep>) ))
      return eval(nRes, static_cast<OCVar<FFDep>*>(vRes), nVar,
                  static_cast<OCVar<FFDep> const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(SLiftVar) ))
      return eval(nRes, static_cast<SLiftVar*>(vRes), nVar,
                  static_cast<SLiftVar const*>(vVar), mVar);
    else if (mc::same_type( idU, typeid(FFExpr) ))
      return eval(nRes, static_cast<FFExpr*>(vRes), nVar,
                  static_cast<FFExpr const*>(vVar), mVar);

    throw std::runtime_error(
        "FFAdjMAP::feval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  template <typename U>
  void eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
            unsigned const* mVar) const;

  void eval(size_t const nRes, FFDep* vRes, size_t const nVar,
            FFDep const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFInv* vRes, size_t const nVar,
            FFInv const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
            FFExpr const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, FFVar* vRes, size_t const nVar,
            FFVar const* vVar, unsigned const* mVar) const;

  void eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
            SLiftVar const* vVar, unsigned const* mVar) const;

  // Backward evaluation overloads
  virtual bool
  reval(std::type_info const& idU, unsigned const nRes, void* vRes,
        unsigned const nVar, void* vVar) const
  {
    throw std::runtime_error(
        "FFAdjMAP::reval: **ERROR** No evaluation method with type" +
        std::string(idU.name()) + "\n");
  }

  // Properties
  std::string
  name() const
  {
    std::ostringstream oss;
    oss << this->data;
    return std::string("Adj") + MAP::tag() + "[" + oss.str() + "]";
  }

  //! @brief Return whether or not operation is commutative
  bool
  commutative() const
  {
    return false;
  }
};

template <typename T, typename MAP>
template <typename U>
inline void
FFAdjMAP<T, MAP>::eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
                  unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFAdjMAP::eval: " << typeid(vRes[0]).name() << " (generic)\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nvar() &&
         nVar == _ptrObj->nvar() + _ptrObj->nout());
#endif

  _ptrObj->adj(vVar, vVar + _ptrObj->nvar(), vRes);
}

template <typename T, typename MAP>
inline void
FFAdjMAP<T, MAP>::eval(size_t const nRes, FFDep* vRes, size_t const nVar,
                  FFDep const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nvar() &&
         nVar == _ptrObj->nvar() + _ptrObj->nout());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFDep::TYPE::N);
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFAdjMAP<T, MAP>::eval(size_t const nRes, FFInv* vRes, size_t const nVar,
                  FFInv const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nvar() &&
         nVar == _ptrObj->nvar() + _ptrObj->nout());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFInv::TYPE::U);  // Not a candidate for inversion
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFAdjMAP<T, MAP>::eval(size_t const nRes, FFVar* vRes, size_t const nVar,
                  FFVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nvar() &&
         nVar == _ptrObj->nvar() + _ptrObj->nout());
#endif

  FFVar** ppRes = this->_reinsert(*this, nRes, nVar, vVar);
  for (unsigned j = 0; j < nRes; ++j) vRes[j] = *(ppRes[j]);
}

template <typename T, typename MAP>
inline void
FFAdjMAP<T, MAP>::eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
                  SLiftVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nvar() &&
         nVar == _ptrObj->nvar() + _ptrObj->nout());
#endif

  vVar->env()->lift(nRes, vRes, nVar, vVar);
}

template <typename T, typename MAP>
inline void
FFAdjMAP<T, MAP>::eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
                  FFExpr const* vVar, unsigned const* mVar) const
{
  switch (FFExpr::options.LANG)
  {
    case FFExpr::Options::DAG:
      for (unsigned j = 0; j < nRes; ++j)
      {
        std::ostringstream os;
        os << name() << "[" << j << "]";
        vRes[j] = FFExpr::compose(os.str(), nVar, vVar);
      }
      break;
    case FFExpr::Options::GAMS:
    default:
      throw typename FFExpr::Exceptions(FFExpr::Exceptions::UNDEF);
  }
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::tangent(unsigned const nRes, FFVar const* vRes, unsigned const nVar,
                  FFVar const* vVar, FFVar const* const* vTan,
                  FFVar* vResTan) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::tangent\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  // Operands of the directional derivative: the inputs, then their tangents
  // -- zero where the tangent of an input is a structural zero
  std::vector<FFVar> vOpd(vVar, vVar + nVar);
  vOpd.reserve(2 * nVar);
  for (unsigned i = 0; i < nVar; ++i)
    vOpd.push_back(vTan[i] ? *vTan[i] : FFVar(0.));

  FFTanMAP<T, MAP> ResTan;
  FFVar const* const* vResDer = ResTan._set(vOpd.size(), vOpd.data(), *this);
  for (unsigned k = 0; k < nRes; ++k) vResTan[k] = *vResDer[k];
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::adjoint(unsigned const nRes, FFVar const* vRes, unsigned const nVar,
                  FFVar const* vVar, FFVar const* const* vResAdj,
                  FFVar* vVarAdj) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::adjoint\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  // Operands of the adjoint operation: the inputs, then the adjoints of the
  // outputs -- zero where the adjoint of an output is a structural zero
  std::vector<FFVar> vOpd(vVar, vVar + nVar);
  vOpd.reserve(nVar + nRes);
  for (unsigned k = 0; k < nRes; ++k)
    vOpd.push_back(vResAdj[k] ? *vResAdj[k] : FFVar(0.));

  FFAdjMAP<T, MAP> ResAdj;
  FFVar const* const* vResDer = ResAdj._set(vOpd.size(), vOpd.data(), *this);
  for (unsigned i = 0; i < nVar; ++i) vVarAdj[i] = *vResDer[i];
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, FFDep* vRes, size_t const nVar,
               FFDep const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: FFDep\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFDep::TYPE::N);
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, FFInv* vRes, size_t const nVar,
               FFInv const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: FFInv\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFInv::TYPE::U);  // Not a candidate for inversion
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFGradMAP<T, MAP>::eval(size_t const nRes, FFDep* vRes, size_t const nVar,
                   FFDep const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFGradMAP::eval: FFDep\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() * _ptrObj->nvar() &&
         nVar == _ptrObj->nvar());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFDep::TYPE::N);
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFGradMAP<T, MAP>::eval(size_t const nRes, FFInv* vRes, size_t const nVar,
                   FFInv const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFGradMAP::eval: FFInv\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() * _ptrObj->nvar() &&
         nVar == _ptrObj->nvar());
#endif

  vRes[0] = 0;
  for (unsigned i = 0; i < nVar; ++i) vRes[0] += vVar[i];
  vRes[0].update(FFInv::TYPE::U);  // Not a candidate for inversion
  for (unsigned j = 1; j < nRes; ++j) vRes[j] = vRes[0];
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, FFVar* vRes, size_t const nVar,
               FFVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: FFVar\n";
  std::cerr << "FFMAP operation address: " << this << std::endl;
  std::cerr << "Network address in DAG: " << _ptrObj << std::endl;
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  FFVar** ppRes = this->_reinsert(*this, nRes, nVar, vVar);
  for (unsigned j = 0; j < nRes; ++j) vRes[j] = *(ppRes[j]);
}

template <typename T, typename MAP>
inline void
FFGradMAP<T, MAP>::eval(size_t const nRes, FFVar* vRes, size_t const nVar,
                   FFVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFGradMAP::eval: FFVar\n";
  std::cerr << "FFGradMAP operation address: " << this << std::endl;
  std::cerr << "Network address in DAG: " << _ptrObj << std::endl;
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() * _ptrObj->nvar() &&
         nVar == _ptrObj->nvar());
#endif

  FFVar** ppRes = this->_reinsert(*this, nRes, nVar, vVar);
  for (unsigned j = 0; j < nRes; ++j) vRes[j] = *(ppRes[j]);
}

template <typename T, typename MAP>
template <typename U>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
               unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: " << typeid(vRes[0]).name() << " (generic)\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  _ptrObj->eval(vVar, vRes);
}

template <typename T, typename MAP>
template <typename U>
inline void
FFGradMAP<T, MAP>::eval(size_t const nRes, U* vRes, size_t const nVar, U const* vVar,
                   unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFGradMAP::eval: " << typeid(vRes[0]).name() << " (generic)\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() * _ptrObj->nvar() &&
         nVar == _ptrObj->nvar());
#endif

  _ptrObj->grad(vVar, vRes);
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, FADType<FFVar>* vRes, size_t const nVar,
               FADType<FFVar> const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: FADType<FFVar>\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  std::vector<FFVar> vVarVal(nVar);
  for (unsigned i = 0; i < nVar; ++i) vVarVal[i] = vVar[i].val();
  FFVar const* const* vResVal =
      this->_reinsert(*this, nRes, nVar, vVarVal.data());

  FFGradMAP<T, MAP> ResDer;
  FFVar const* const* vResDer =
      ResDer._set(nVar, vVarVal.data(), *this);

  for (unsigned k = 0; k < nRes; ++k)
  {
    vRes[k] = *vResVal[k];
    for (unsigned i = 0; i < nVar; ++i) vRes[k].setDepend(vVar[i]);
    for (unsigned j = 0; j < vRes[k].size(); ++j)
    {
      vRes[k][j] = 0.;
      for (unsigned i = 0; i < nVar; ++i)
      {
        if (vVar[i][j].cst() && vVar[i][j].num().val() == 0.) continue;
        // vRes[k][j] += *vResDer[k+nRes*i] * vVar[i][j];
        vRes[k][j] += *vResDer[k * nVar + i] * vVar[i][j];
      }
    }
  }
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::deriv(unsigned const nRes, FFVar const* vRes, unsigned const nVar,
                FFVar const* vVar, FFVar** vDer) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::deriv\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  FFGradMAP<T, MAP> ResDer;
  FFVar const* const* vResDer = ResDer._set(nVar, vVar, *this);
  for (unsigned k = 0; k < nRes; ++k)
    for (unsigned i = 0; i < nVar; ++i)
      // vDer[k][i] = *vResDer[k+nRes*i];
      vDer[k][i] = *vResDer[k * nVar + i];
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
               SLiftVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: SLiftVar\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  vVar->env()->lift(nRes, vRes, nVar, vVar);
}

template <typename T, typename MAP>
inline void
FFGradMAP<T, MAP>::eval(size_t const nRes, SLiftVar* vRes, size_t const nVar,
                   SLiftVar const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFGradMAP::eval: SLiftVar\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() * _ptrObj->nvar() &&
         nVar == _ptrObj->nvar());
#endif

  vVar->env()->lift(nRes, vRes, nVar, vVar);
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
               FFExpr const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: FFExpr\n";
#endif

  switch (FFExpr::options.LANG)
  {
    case FFExpr::Options::DAG:
      for (unsigned j = 0; j < nRes; ++j)
      {
        std::ostringstream os;
        os << name() << "[" << j << "]";
        vRes[j] = FFExpr::compose(os.str(), nVar, vVar);
      }
      break;
    case FFExpr::Options::GAMS:
    default:
      throw typename FFExpr::Exceptions(FFExpr::Exceptions::UNDEF);
  }
}

template <typename T, typename MAP>
inline void
FFGradMAP<T, MAP>::eval(size_t const nRes, FFExpr* vRes, size_t const nVar,
                   FFExpr const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFGradMAP::eval: FFExpr\n";
#endif

  switch (FFExpr::options.LANG)
  {
    case FFExpr::Options::DAG:
      for (unsigned j = 0; j < nRes; ++j)
      {
        std::ostringstream os;
        os << name() << "[" << j << "]";
        vRes[j] = FFExpr::compose(os.str(), nVar, vVar);
      }
      break;
    case FFExpr::Options::GAMS:
    default:
      throw typename FFExpr::Exceptions(FFExpr::Exceptions::UNDEF);
  }
}

template <typename T, typename MAP>
inline void
FFMAP<T, MAP>::eval(size_t const nRes, PolVar<T>* vRes, size_t const nVar,
               PolVar<T> const* vVar, unsigned const* mVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::eval: PolVar\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  PolImg<T>* img = vVar[0].image();
  FFBase* dag    = vVar[0].var().dag();
#ifdef MC__FFMAP_CHECK
  assert(img && dag);
#endif
  FFVar** ppRes = dag->curOp()->varout.data();
#ifdef MC__FFMAP_CHECK
  assert(nRes == dag->curOp()->varout.size());
#endif

  this->_resize_relax(img);
  this->_propagate_relax(img, ppRes, vRes, vVar);
}

template <typename T, typename MAP>
inline bool
FFMAP<T, MAP>::reval(size_t const nRes, PolVar<T>* vRes, size_t const nVar,
                PolVar<T>* vVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::reval: PolVar\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  PolImg<T>* img = vVar[0].image();
  FFOp* pop      = vVar[0].var().opdef().first;
#ifdef MC__FFMAP_CHECK
  assert(img && pop);
#endif

  this->_backpropagate_relax(img, pop, vRes, vVar);
  return true;
}

template <typename T, typename MAP>
inline bool
FFMAP<T, MAP>::reval(size_t const nRes, T* vRes, size_t const nVar, T* vVar) const
{
#ifdef MC__FFMAP_TRACE
  std::cout << "FFMAP::reval: T\n";
#endif
#ifdef MC__FFMAP_CHECK
  assert(_ptrObj && nRes == _ptrObj->nout() && nVar == _ptrObj->nvar());
#endif

  return _ptrObj->reval(vVar, vRes);
}

}  // end namespace mc

#endif
