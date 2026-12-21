// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>

#include <cmath>

#ifdef MC__USE_PROFIL
#include "mcprofil.hpp"
typedef INTERVAL I;
#else
#ifdef MC__USE_FILIB
#include "mcfilib.hpp"
typedef filib::interval<double, filib::native_switched, filib::i_mode_extended>
    I;
#else
#ifdef MC__USE_BOOST
#include "mcboost.hpp"
typedef boost::numeric::interval_lib::save_state<
    boost::numeric::interval_lib::rounded_transc_opp<double>>
    T_boost_round;
typedef boost::numeric::interval_lib::checking_base<double> T_boost_check;
typedef boost::numeric::interval_lib::policies<T_boost_round, T_boost_check>
    T_boost_policy;
typedef boost::numeric::interval<double, T_boost_policy> I;
#else
#include "interval.hpp"
typedef mc::Interval I;
#endif
#endif
#endif

#include "ffsymmat.hpp"

namespace py = pybind11;

// The relaxation strategies of FFLogDet and FFTrInv are those of FFDet (mc::FFEXTERN_OPTIONS<I,void>): the
// set and its enumeration are registered with FFDet (ffdet.cpp), and reused here
PYBIND11_MAKE_OPAQUE(std::set<mc::FFLogDet<I>::Options::RELAX_TYPE>);

namespace
{
// The packed upper triangle of a symmetric matrix given as a list of n lists of n entries (symmetric), or
// as a flat list of n(n+1)/2 entries of a triangle, row by row: FFVar or numbers (constants)
std::vector<mc::FFVar>
symmat_entries(py::sequence const& A, bool const lower, std::string const& who)
{
  auto entry = [](py::handle const& h)
  {
    return py::isinstance<mc::FFVar>(h) ? h.cast<mc::FFVar>()
                                        : mc::FFVar(h.cast<double>());
  };
  bool const nested = py::len(A) && py::isinstance<py::sequence>(A[0]) &&
                      !py::isinstance<py::str>(A[0]) &&
                      !py::isinstance<mc::FFVar>(A[0]);
  std::vector<mc::FFVar> v;
  if (nested)
  {
    size_t const n = py::len(A);
    std::vector<py::sequence> rows;
    for (auto const& row : A)
    {
      rows.push_back(row.cast<py::sequence>());
      if (py::len(rows.back()) != n)
        throw std::invalid_argument(
            who +
            ".__call__: the matrix must be square (n lists of n entries)");
    }
    v.resize(n * (n + 1) / 2);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i; j < n; ++j)
      {
        py::object const aij = rows[i][j], aji = rows[j][i];
        bool sym;
        if (py::isinstance<mc::FFVar>(aij) && py::isinstance<mc::FFVar>(aji))
          sym = aij.cast<mc::FFVar>() == aji.cast<mc::FFVar>();
        else if (!py::isinstance<mc::FFVar>(aij) &&
                 !py::isinstance<mc::FFVar>(aji))
          sym = aij.cast<double>() == aji.cast<double>();
        else
          sym = false;
        if (!sym)
          throw std::invalid_argument(
              who + ".__call__: the matrix must be symmetric: entries (" +
              std::to_string(i) + "," + std::to_string(j) + ") and (" +
              std::to_string(j) + "," + std::to_string(i) + ") differ");
        v[mc::SymMat::pos(n, i, j)] = entry(aij);
      }
    if (!n) throw std::invalid_argument(who + ".__call__: empty matrix");
    return v;
  }
  size_t const m = py::len(A);
  size_t const n = mc::SymMat::size(m);
  if (!n)
    throw std::invalid_argument(who +
                                ".__call__: a flat list must have the n(n+1)/2 "
                                "entries of a triangle, row by row");
  std::vector<mc::FFVar> t;
  for (auto const& e : A) t.push_back(entry(e));
  if (!lower) return t;
  v.resize(m);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i; j < n; ++j)
      v[mc::SymMat::pos(n, i, j)] = t[mc::SymMat::pos_lower(j, i)];
  return v;
}

// The operation OP on a function of a symmetric matrix (mc::FFSYMMAP), named `name` in the module, and its
// options
template <typename OP>
void
bind_symmat(py::module_& m, char const* name, char const* doc,
            char const* optdoc)
{
  typedef typename OP::Options OPT;
  typedef typename OPT::RELAX_TYPE RELAX;

  py::class_<OP, mc::FFOp> pyOp(m, name, doc);

  py::class_<OPT, std::shared_ptr<OPT>> pyOpt(pyOp, "Options", optdoc);

  pyOp.def(py::init<>(), R"doc(
Construct an unattached operation.

Call the resulting object with a symmetric matrix of DAG variables to insert
the operation into a DAG.
)doc")
      .def(py::init<OP const&>(), R"doc(
Copy constructor.
)doc")
      .def(
          "__call__",
          // a copy of the dependent: a reference into the DAG would outlive the DAG in Python, and a later
          // object at its address would be taken for it (pybind11 looks up the registered instances first)
          [name](OP& self, py::sequence const& A, bool const lower) -> mc::FFVar
          { return self(symmat_entries(A, lower, name)); }, py::arg("A"),
          py::arg("lower") = false, R"doc(
Insert the function of the symmetric matrix `A` into the DAG of its
entries.

The function of the same entries is one operation of the DAG,
whichever object of this class inserts it, and whichever triangle gives them.

Parameters
----------
A : list of n lists of n entries, or list of n(n+1)/2 entries
    The entries: FFVar of one DAG, or numbers for constant entries. A
    nested list must be symmetric; a flat list holds a triangle, row by row.
lower : bool, optional
    Whether a flat list holds the lower triangle, a_00, a_10, a_11, a_20, ...,
    rather than the upper one, a_00, a_01, ..., a_0(n-1), a_11, .... Default
    is False.

Returns
-------
FFVar
    Dependent DAG variable of the function.

Raises
------
ValueError
    If the matrix is not square or not symmetric, or a flat list does not
    have n(n+1)/2 entries.
)doc")
      .def_property_readonly(
          "name", [](OP const& self) { return self.name(); }, R"doc(
str: Name of this operation as displayed in the DAG.
)doc")
      .def("__str__",
           [](OP const& self)
           {
             std::ostringstream Oss;
             Oss << self;
             return Oss.str();
           })
      .def("__repr__",
           [](OP const& self)
           {
             std::ostringstream Oss;
             Oss << self;
             return Oss.str();
           })
      .def_property(
          "options", [](OP& self) { return self.share_options(); },
          [](OP& self, OPT const& opt) { self.home_options() = opt; }, R"doc(
Options: Options of the function and of its relaxations.

Before the first call, the options that the operations inserted through
this object will have. After a call, the options of the function
inserted last, in its DAG: they are shared by every operation on a
function of that size in that DAG, the derivative operations
included, and a change takes effect at the next evaluation, differentiation
or relaxation.
)doc")
      .def_property_readonly(
          "attached", [](OP const& self) { return self.attached(); }, R"doc(
bool: Whether the object has inserted an operation in a DAG.
)doc");

  // the enumeration of the relaxation strategies, registered with FFDet.Options
  py::object const relax_type =
      m.attr("FFDet").attr("Options").attr("RELAX_TYPE");
  pyOpt.attr("RELAX_TYPE") = relax_type;
  for (char const* e : {"INT", "AUX", "MC", "SB", "SCM", "PWCS", "PWLS"})
    pyOpt.attr(e) = relax_type.attr(e);

  pyOpt
      .def(py::init<>(), R"doc(
Construct an option set initialized with the default values.
)doc")
      .def(py::init<OPT const&>(), R"doc(
Copy constructor.
)doc")
      .def(
          "reset", [](OPT& self) { self.reset(); }, R"doc(
Reset all options to their default values.
)doc")
      .def_property(
          "RELAX", [](OPT& self) -> std::set<RELAX>& { return self.RELAX; },
          [](OPT& self, py::object const& val)
          {
            if (py::isinstance<std::set<RELAX>>(val))
            {
              self.RELAX = val.cast<std::set<RELAX> const&>();
              return;
            }
            else if (py::isinstance<py::iterable>(val))
            {
              self.RELAX.clear();
              for (auto item : val) self.RELAX.insert(item.cast<RELAX>());
              return;
            }
            throw py::type_error(
                "Cannot assign to RELAX: Expected RELAX_FFDET or iterable of "
                "RELAX_TYPE enums");
          },
          R"doc(
RELAX_FFDET: Relaxation strategies applied when building polyhedral cuts for
the node; any iterable of Options.RELAX_TYPE values may be
assigned. Default is {MC, SB}.
)doc")
      .def_readwrite("CENTRED", &OPT::CENTRED,
                     "bool: Whether the interval bounds are intersected with "
                     "the centred forms at the midpoint: the tangent, and the "
                     "second-order Taylor bound. Default is True.")
      .def_readwrite("CHOLESKY", &OPT::CHOLESKY,
                     "bool: Whether the interval bounds are intersected with "
                     "those of the interval LDL^T factorization (FFLogDet, "
                     "FFTrInv; unused by FFEigMax, FFEigMin). Default is True.")
      .def_readwrite("MAXHERTZ", &OPT::MAXHERTZ,
                     "int: Largest size n of the matrix for Hertz's bounds on "
                     "the eigenvalues of the interval matrix, from 2^(n-1) "
                     "eigendecompositions: Gershgorin's and Rohn's beyond. "
                     "Default is 8.")
      .def_readwrite("REVAL", &OPT::REVAL,
                     "bool: Whether the backward propagation of interval "
                     "bounds contracts the diagonal entries. Default is "
                     "True.")
      .def_readwrite("TANGENT", &OPT::TANGENT,
                     "bool: Whether the forward symbolic differentiation "
                     "inserts the directional derivative of the "
                     "function, in place of its Jacobian. Default is "
                     "False.")
      .def_readwrite("ADJOINT", &OPT::ADJOINT,
                     "bool: Whether the backward symbolic differentiation "
                     "inserts the adjoint of the function, in place of "
                     "its Jacobian. Default is False.")
      .def_readwrite("POLDEF", &OPT::POLDEF,
                     "bool: Whether the polyhedral relaxation options default "
                     "to those of the parent polyhedral relaxation "
                     "environment instead of the POLIMG field. Default is "
                     "True.")
      .def_readwrite("POLIMG", &OPT::POLIMG,
                     "PolImg.Options: Options for the internal polyhedral "
                     "relaxation environment (used when POLDEF is False).")
      .def_readwrite("SBLIN", &OPT::SBLIN,
                     "int: Number of linearization points of the spectral "
                     "bound relaxation. Default is 0, meaning 2*NIN+1 "
                     "points.")
      .def_readwrite("SBSEED", &OPT::SBSEED,
                     "int: Random number generator seed for the Latin "
                     "hypercube sampler placing the linearization points of "
                     "the spectral bound relaxation. Default is 42.")
      .def_readwrite("SCMODORD", &OPT::SCMODORD,
                     "int: Maximal degree of the sparse Chebyshev model "
                     "relaxation. Default is 3.")
      .def_readwrite("SCBERNORD", &OPT::SCBERNORD,
                     "int: Degree of the Bernstein basis conversion in the "
                     "sparse Chebyshev model relaxation. Default is 0, "
                     "meaning same as SCMODORD.")
      .def_readwrite("SCMODEL", &OPT::SCMODEL,
                     "SCModel.Options: Options for the sparse Chebyshev model "
                     "environment.")
      .def_readwrite("PWCDIV", &OPT::PWCDIV,
                     "int: Equipartition size in the piecewise-constant "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWCREL", &OPT::PWCREL,
                     "int: Representation of piecewise-constant univariates - "
                     "0: continuous relaxation; 1: binary encoding. Default "
                     "is 0.")
      .def_readwrite("PWCSLOPE", &OPT::PWCSLOPE,
                     "bool: Whether to append cuts from slopes in the "
                     "piecewise-constant superposition model relaxation. "
                     "Default is True.")
      .def_readwrite("PWCSHADOW", &OPT::PWCSHADOW,
                     "bool: Whether to append cuts from shadow estimators in "
                     "the piecewise-constant superposition model relaxation. "
                     "Default is True.")
      .def_readwrite("PWCSUP", &OPT::PWCSUP,
                     "PWCSModel.Options: Options for the superposition model "
                     "with piecewise-constant univariate estimators.")
      .def_readwrite("PWLINI", &OPT::PWLINI,
                     "int: Initial partition size in the piecewise-linear "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWLMAX", &OPT::PWLMAX,
                     "int: Maximal partition size in the piecewise-linear "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWLREL", &OPT::PWLREL,
                     "int: Representation of piecewise-linear univariates - "
                     "0: continuous relaxation; 1: binary encoding; 2: SOS2 "
                     "encoding. Default is 0.")
      .def_readwrite("PWLSHADOW", &OPT::PWLSHADOW,
                     "bool: Whether to append cuts from shadow estimators in "
                     "the piecewise-linear superposition model relaxation. "
                     "Default is True.")
      .def_readwrite("PWLSUP", &OPT::PWLSUP,
                     "PWLSModel.Options: Options for the superposition model "
                     "with adaptive piecewise-linear univariate estimators.");
}
}  // namespace

void
mc_ffsymmat(py::module_& m)
{
  bind_symmat<mc::FFLogDet<I>>(m, "FFLogDet", R"doc(
Logarithm of the determinant of a symmetric positive-definite matrix embedded
as a single external DAG operation -- the criterion of D-optimal design.

FFLogDet inserts log det(A) of a symmetric matrix of DAG variables into their
:class:`FFGraph` as one node, which supports the full DAG workflow:
evaluation in float and validated arithmetics (Interval, McCormick, Specbnd,
sparse Chebyshev models, superposition models), symbolic differentiation
(fdiff/bdiff, which insert the Jacobian operation GradLOGDET, or the tangent
and adjoint operations), polyhedral relaxation and reverse interval
constraint propagation. Its operands are the n(n+1)/2 entries of a triangle
of the matrix.

In double precision, log det(A) is that of a Cholesky factorization, NaN
where the matrix is not positive definite; its gradient is the inverse of the
matrix, with the off-diagonal entries doubled. In the other arithmetics of
MC++, it is the LDL^T factorization. In interval arithmetic, the bounds are
the intersection of the interval factorization, Hadamard's inequality, the
centred forms at the midpoint and a bound on the smallest eigenvalue; every
matrix of the box must be shown to be positive definite, otherwise the
evaluation raises RuntimeError.

Concave on the positive-definite cone, log det lies below its tangents:
the McCormick (MC) and spectral (SB) relaxations, the default, are exact
from above; from below, they take alphaBB tangents or the interval bound.

The options of the log-determinant (``CENTRED``, ``CHOLESKY``, ``MAXHERTZ``,
``REVAL``, ``TANGENT``, ``ADJOINT``) and of its relaxations (``RELAX``, ...)
are :attr:`options`: shared by every log-determinant of that size in a DAG,
the derivative operations included, and changeable after the insertion.

Examples
--------
>>> import pymcpp
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(2)
>>> L = pymcpp.FFLogDet()([[X[0], 1.], [1., X[1]]])
>>> round(DAG.eval([L], X, [2.0, 3.0])[0], 12)     # log 5
1.609437912434
>>> G = DAG.bdiff([L], X)[2]
>>> [round(g, 12) for g in DAG.eval(G, X, [2.0, 3.0])]
[0.6, 0.4]
)doc",
                               R"doc(
Options of an FFLogDet operation: those of the log-determinant (``CENTRED``,
``CHOLESKY``, ``MAXHERTZ``, ``REVAL``, ``TANGENT``, ``ADJOINT``) and those of
its relaxations. The field ``RELAX`` selects one or more relaxation
strategies used when building polyhedral cuts for the node; the remaining
fields tune the individual strategies. Set the fields on the
:attr:`FFLogDet.options` attribute, e.g. ``Op.options.CENTRED = False`` or
``Op.options.RELAX = {Op.Options.AUX}``, before or after the operation is
inserted in a DAG.
)doc");
  bind_symmat<mc::FFTrInv<I>>(m, "FFTrInv", R"doc(
Trace of the inverse of a symmetric positive-definite matrix embedded as a
single external DAG operation -- the criterion of A-optimal design.

FFTrInv inserts tr(inv(A)) of a symmetric matrix of DAG variables into their
:class:`FFGraph` as one node, which supports the full DAG workflow:
evaluation in float and validated arithmetics (Interval, McCormick, Specbnd,
sparse Chebyshev models, superposition models), symbolic differentiation
(fdiff/bdiff, which insert the Jacobian operation GradTRINV, or the tangent
and adjoint operations), polyhedral relaxation and reverse interval
constraint propagation. Its operands are the n(n+1)/2 entries of a triangle
of the matrix.

In double precision, tr(inv(A)) is that of a Cholesky factorization, NaN
where the matrix is not positive definite; its gradient is minus the square
of the inverse, with the off-diagonal entries doubled. In the other
arithmetics of MC++, it is the LDL^T factorization. In interval arithmetic,
the bounds are the intersection of the interval factorization, the sum of
the inverses of the diagonal entries (below), the centred forms at the
midpoint and a bound on the smallest eigenvalue (above); every matrix of
the box must be shown to be positive definite, otherwise the evaluation
raises RuntimeError.

Convex on the positive-definite cone, tr(inv(A)) lies above its tangents:
the McCormick (MC) and spectral (SB) relaxations, the default, are exact
from below; from above, they take alphaBB tangents or the interval bound.

The options of the operation (``CENTRED``, ``CHOLESKY``, ``MAXHERTZ``,
``REVAL``, ``TANGENT``, ``ADJOINT``) and of its relaxations (``RELAX``, ...)
are :attr:`options`: shared by every trace of an inverse of that size in a
DAG, the derivative operations included, and changeable after the insertion.

Examples
--------
>>> import pymcpp
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(2)
>>> T = pymcpp.FFTrInv()([[X[0], 1.], [1., X[1]]])
>>> round(DAG.eval([T], X, [2.0, 3.0])[0], 12)     # (3 + 2) / 5
1.0
>>> G = DAG.bdiff([T], X)[2]
>>> [round(g, 12) for g in DAG.eval(G, X, [2.0, 3.0])]
[-0.4, -0.2]
)doc",
                              R"doc(
Options of an FFTrInv operation: those of the trace of the inverse (``CENTRED``,
``CHOLESKY``, ``MAXHERTZ``, ``REVAL``, ``TANGENT``, ``ADJOINT``) and those of
its relaxations. The field ``RELAX`` selects one or more relaxation
strategies used when building polyhedral cuts for the node; the remaining
fields tune the individual strategies. Set the fields on the
:attr:`FFTrInv.options` attribute, e.g. ``Op.options.CENTRED = False`` or
``Op.options.RELAX = {Op.Options.AUX}``, before or after the operation is
inserted in a DAG.
)doc");
  bind_symmat<mc::FFEigMax<I>>(m, "FFEigMax", R"doc(
Largest eigenvalue of a symmetric matrix embedded as a single external DAG
operation.

FFEigMax inserts the largest eigenvalue of a symmetric matrix of DAG variables into
their :class:`FFGraph` as one node: evaluation in float, forward
derivatives, Interval, McCormick and Specbnd arithmetics, symbolic
differentiation (fdiff/bdiff, which insert the Jacobian operation GradEIGMAX,
or the tangent and adjoint operations), polyhedral relaxation (MC, SB) and
reverse interval constraint propagation. Its operands are the n(n+1)/2
entries of a triangle of the matrix, which need not be positive definite.

In double precision, the eigenvalue is that of a symmetric eigendecomposition;
its gradient is v v^T, with v the unit eigenvector and the off-diagonal
entries doubled -- a subgradient where the eigenvalue is multiple. In interval
arithmetic, the far end of the bounds is that of the eigenvalues of the
interval matrix, exact up to MAXHERTZ; the near end, the best of Weyl's
inequality, the diagonal entries and the tangent at the midpoint. Eigenvalues
have no expression in the other arithmetics of MC++ (Chebyshev and
superposition models), nor an expression tree for the relaxation AUX: these
raise RuntimeError.

Convex, the largest eigenvalue lies above the linear functions v^T A v
of the unit vectors v: the McCormick (MC) and spectral (SB) relaxations, the
default, are exact on that side; on the other, they take alphaBB tangents
where the eigenvalue stays simple on the box, the interval bound otherwise.

Examples
--------
>>> import pymcpp
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(2)
>>> E = pymcpp.FFEigMax()([[X[0], 1.], [1., X[1]]])
>>> round(DAG.eval([E], X, [2.0, 2.0])[0], 12)
3.0
)doc",
                               R"doc(
Options of an FFEigMax operation: those of the eigenvalue (``CENTRED``,
``MAXHERTZ``, ``REVAL``, ``TANGENT``, ``ADJOINT``) and those of its
relaxations. The field ``RELAX`` selects one or more relaxation strategies
used when building polyhedral cuts for the node; the remaining fields tune
the individual strategies. Set the fields on the :attr:`FFEigMax.options`
attribute, e.g. ``Op.options.CENTRED = False``, before or after the
operation is inserted in a DAG.
)doc");
  bind_symmat<mc::FFEigMin<I>>(m, "FFEigMin", R"doc(
Smallest eigenvalue of a symmetric matrix embedded as a single external DAG
operation -- the criterion of E-optimal design.

FFEigMin inserts the smallest eigenvalue of a symmetric matrix of DAG variables into
their :class:`FFGraph` as one node: evaluation in float, forward
derivatives, Interval, McCormick and Specbnd arithmetics, symbolic
differentiation (fdiff/bdiff, which insert the Jacobian operation GradEIGMIN,
or the tangent and adjoint operations), polyhedral relaxation (MC, SB) and
reverse interval constraint propagation. Its operands are the n(n+1)/2
entries of a triangle of the matrix, which need not be positive definite.

In double precision, the eigenvalue is that of a symmetric eigendecomposition;
its gradient is v v^T, with v the unit eigenvector and the off-diagonal
entries doubled -- a subgradient where the eigenvalue is multiple. In interval
arithmetic, the far end of the bounds is that of the eigenvalues of the
interval matrix, exact up to MAXHERTZ; the near end, the best of Weyl's
inequality, the diagonal entries and the tangent at the midpoint. Eigenvalues
have no expression in the other arithmetics of MC++ (Chebyshev and
superposition models), nor an expression tree for the relaxation AUX: these
raise RuntimeError.

Concave, the smallest eigenvalue lies below the linear functions v^T A v
of the unit vectors v: the McCormick (MC) and spectral (SB) relaxations, the
default, are exact on that side; on the other, they take alphaBB tangents
where the eigenvalue stays simple on the box, the interval bound otherwise.

Examples
--------
>>> import pymcpp
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(2)
>>> E = pymcpp.FFEigMin()([[X[0], 1.], [1., X[1]]])
>>> round(DAG.eval([E], X, [2.0, 2.0])[0], 12)
1.0
)doc",
                               R"doc(
Options of an FFEigMin operation: those of the eigenvalue (``CENTRED``,
``MAXHERTZ``, ``REVAL``, ``TANGENT``, ``ADJOINT``) and those of its
relaxations. The field ``RELAX`` selects one or more relaxation strategies
used when building polyhedral cuts for the node; the remaining fields tune
the individual strategies. Set the fields on the :attr:`FFEigMin.options`
attribute, e.g. ``Op.options.CENTRED = False``, before or after the
operation is inserted in a DAG.
)doc");
}
