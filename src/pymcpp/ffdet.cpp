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

#include "ffdet.hpp"

namespace py = pybind11;

// Tells pybind11 to not copy this std::set, but wrap it directly
PYBIND11_MAKE_OPAQUE(std::set<mc::FFDet<I>::Options::RELAX_TYPE>);

namespace
{
// The entries of a matrix given as a list of n lists of n entries, or as a
// flat list of n*n entries (row by row): FFVar or numbers (constants)
std::vector<mc::FFVar>
ffdet_entries(py::sequence const& A, size_t& n)
{
  std::vector<mc::FFVar> v;
  auto entry = [&v](py::handle const& h)
  {
    if (py::isinstance<mc::FFVar>(h))
      v.push_back(h.cast<mc::FFVar>());
    else
      v.push_back(mc::FFVar(h.cast<double>()));
  };
  bool const nested = py::len(A) && py::isinstance<py::sequence>(A[0]) &&
                      !py::isinstance<py::str>(A[0]) &&
                      !py::isinstance<mc::FFVar>(A[0]);
  if (nested)
  {
    n = py::len(A);
    for (auto const& row : A)
    {
      py::sequence const r = row.cast<py::sequence>();
      if (py::len(r) != n)
        throw std::invalid_argument(
            "FFDet.__call__: the matrix must be square (n lists of n entries)");
      for (auto const& e : r) entry(e);
    }
  }
  else
  {
    size_t const nn = py::len(A);
    n = static_cast<size_t>(std::llround(std::sqrt(static_cast<double>(nn))));
    if (n * n != nn)
      throw std::invalid_argument(
          "FFDet.__call__: a flat list must have n*n entries, row by row");
    for (auto const& e : A) entry(e);
  }
  if (!n) throw std::invalid_argument("FFDet.__call__: empty matrix");
  return v;
}
}  // namespace

void
mc_ffdet(py::module_& m)
{
  typedef mc::FFDet<I> FFDET;
  typedef FFDET::Options::RELAX_TYPE RELAX;

  py::class_<FFDET, mc::FFOp> pyFFDet(m, "FFDet", R"doc(
Determinant of a square matrix embedded as a single external DAG operation.

FFDet inserts the determinant of a matrix of DAG variables into their
:class:`FFGraph` as one node, which supports the full DAG workflow:
evaluation in float and validated arithmetics (Interval, McCormick, Specbnd,
sparse Chebyshev models, superposition models), symbolic differentiation
(fdiff/bdiff, which insert the Jacobian operation GradDET, or the tangent and
adjoint operations), polyhedral relaxation and reverse interval constraint
propagation.

The determinant is evaluated by an LU factorization in double precision, and
in the other arithmetics of MC++ by the Laplace expansion along the rows with
the minors reused -- the exact polynomial, in n*2^(n-1) products and no
division; in interval arithmetic, these bounds are intersected with the
mean-value form from Jacobi's formula. Its gradient is the matrix of
cofactors (Jacobi's formula), valid for a singular matrix too. The cost of
the Laplace expansion of a dense matrix grows as 2^n: beyond
``options.MAXSIZE`` (12 by default), only the evaluations in double precision
are available.

An entry that is the constant zero -- the number 0, or an FFVar constant --
is not an operand of the operation, and the expansion leaves out the terms
and the minors that such zeros cancel: a matrix with few nonzero entries,
such as the Jacobian of a dynamic model or a banded matrix, costs what its
pattern costs (3n-4 products for a tridiagonal matrix), and is expanded
whatever its size up to 64 as long as its expansion has no more minors than
a dense matrix of size ``MAXSIZE``. The determinant of a matrix that is
structurally singular, e.g. with a row or a column of zeros, is the constant
zero, and no operation is inserted. The other constant entries are operands
like any other.

The options of the determinant (``MEANVALUE``, ``MAXSIZE``, ``REVAL``,
``TANGENT``, ``ADJOINT``) and of its relaxations (``RELAX``, ...) are
:attr:`options`: shared by every determinant of that size and with the same
zero entries in a DAG, the derivative operations included, and changeable
after the insertion. The
relaxation is McCormick's by default, or with AUX a polyhedral relaxation
through the expression tree of the Laplace expansion, with an auxiliary
variable for each minor.

Examples
--------
>>> import pymcpp
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(2)
>>> D = pymcpp.FFDet()([[X[0], 1.], [1., X[1]]])
>>> DAG.eval([D], X, [2.0, 3.0])
[5.0]
>>> DAG.eval([D], X, [pymcpp.Interval(1, 2)] * 2)
[[ -0.0000000000000000e+00 :  3.0000000000000000e+00 ]]
>>> G = DAG.bdiff([D], X)[2]            # the cofactors: [X[1], X[0]]
>>> [round(g, 12) for g in DAG.eval(G, X, [2.0, 3.0])]
[3.0, 2.0]
)doc");

  py::class_<FFDET::Options, std::shared_ptr<FFDET::Options>> pyFFDetOptions(
      pyFFDet, "Options", R"doc(
Options of an FFDet operation: those of the determinant (``MEANVALUE``,
``MAXSIZE``, ``REVAL``, ``TANGENT``, ``ADJOINT``) and those of its
relaxations. The field ``RELAX`` selects one or more relaxation strategies
used when building polyhedral cuts for the node; the remaining fields tune
the individual strategies. Set the fields on the :attr:`FFDet.options`
attribute, e.g. ``Op.options.MEANVALUE = False`` or
``Op.options.RELAX = {Op.Options.AUX}``, before or after the operation is
inserted in a DAG.
)doc");

  pyFFDet
      .def(py::init<>(), R"doc(
Construct an unattached determinant operation.

Call the resulting object with a square matrix of DAG variables to insert
the operation into a DAG.
)doc")
      .def(py::init<FFDET const&>(), R"doc(
Copy constructor.
)doc")
      .def(
          "__call__",
          // a copy of the dependent: a reference into the DAG would outlive the DAG in Python, and a later
          // object at its address would be taken for it (pybind11 looks up the registered instances first)
          [](FFDET& self, py::sequence const& A) -> mc::FFVar
          {
            size_t n                       = 0;
            std::vector<mc::FFVar> const v = ffdet_entries(A, n);
            return self(v);
          },
          py::arg("A"), R"doc(
Insert the determinant of the matrix `A` into the DAG of its entries.

The determinant of the same entries is one operation of the DAG, whichever
FFDet object inserts it. Its operands are the entries that are not the
constant zero, row by row.

Parameters
----------
A : list of n lists of n entries, or list of n*n entries row by row
    The entries: FFVar of one DAG, or numbers for constant entries.

Returns
-------
FFVar
    Dependent DAG variable of the determinant; the constant zero, with no
    operation inserted, for a matrix that is structurally singular.

Raises
------
ValueError
    If the matrix is not square.
)doc")
      .def_property_readonly(
          "name", [](FFDET const& self) { return self.name(); }, R"doc(
str: Name of this operation as displayed in the DAG.
)doc")
      .def("__str__",
           [](FFDET const& self)
           {
             std::ostringstream Oss;
             Oss << self;
             return Oss.str();
           })
      .def("__repr__",
           [](FFDET const& self)
           {
             std::ostringstream Oss;
             Oss << self;
             return Oss.str();
           })
      .def_property(
          "options", [](FFDET& self) { return self.share_options(); },
          [](FFDET& self, FFDET::Options const& opt)
          { self.home_options() = opt; }, R"doc(
FFDet.Options: Options of the determinant and of its relaxations.

Before the first call, the options that the operations inserted through
this object will have. After a call, the options of the determinant
inserted last, in its DAG: they are shared by every operation on a
determinant of that size and with the same zero entries in that DAG, the
derivative operations included, and a change takes effect at the next
evaluation, differentiation or relaxation. (A determinant that another FFDet object inserted first in the
DAG keeps the options of that object; they are the ones returned here.)
)doc")
      .def_property_readonly(
          "attached", [](FFDET const& self) { return self.attached(); }, R"doc(
bool: Whether the object has inserted an operation in a DAG.
)doc");

  py::enum_<RELAX>(pyFFDetOptions, "RELAX_TYPE")
      .value("INT", RELAX::INT, "Interval bounds")
      .value("AUX", RELAX::AUX,
             "Auxiliary variable polyhedral relaxation, through the expression "
             "tree of the operation: the Laplace "
             "expansion for FFDet, the LDL^T factorization for FFLogDet")
      .value("MC", RELAX::MC, "McCormick relaxation with interval bounds")
      .value("SB", RELAX::SB, "Spectral bounds")
      .value("SCM", RELAX::SCM, "Sparse Chebyshev model relaxation")
      .value("PWCS", RELAX::PWCS, "Piecewise-constant superposition bounds")
      .value("PWLS", RELAX::PWLS, "Piecewise-linear superposition bounds")
      .export_values();

  py::class_<std::set<RELAX>>(m, "RELAX_FFDET", py::module_local(), R"doc(
Set of relaxation strategies for FFDet and FFLogDet operations.

A mutable, set-like container of :class:`FFDet.Options.RELAX_TYPE` values
backing the ``RELAX`` field of :class:`FFDet.Options`. Supports ``add``,
``remove``, ``discard``, membership tests, iteration and ``len``. The
``RELAX`` field can also be assigned directly from a Python set, list or
tuple of RELAX_TYPE values.
)doc")
      .def(py::init<>(), R"doc(
Construct an empty set of relaxation strategies.
)doc")
      .def(
          "add", [](std::set<RELAX>& s, RELAX const& k) { s.insert(k); },
          py::arg("value"), R"doc(
Add a relaxation strategy to the set; no effect if already present.
)doc")
      .def(
          "remove",
          [](std::set<RELAX>& s, RELAX const& k)
          {
            if (s.find(k) == s.end()) throw py::key_error();
            s.erase(k);
          },
          py::arg("value"), R"doc(
Remove a relaxation strategy from the set; raises KeyError if absent.
)doc")
      .def(
          "discard", [](std::set<RELAX>& s, RELAX const& k) { s.erase(k); },
          py::arg("value"), R"doc(
Remove a relaxation strategy from the set if present.
)doc")
      .def("__contains__", [](std::set<RELAX>& s, RELAX const& k)
           { return s.find(k) != s.end(); })
      .def("__len__", [](std::set<RELAX>& s) { return s.size(); })
      .def(
          "__iter__", [](std::set<RELAX>& s)
          { return py::make_iterator(s.begin(), s.end()); },
          py::keep_alive<0, 1>())
      .def("__repr__",
           [](std::set<RELAX>& s)
           {
             static char const* const names[] = {"INT", "AUX",  "MC",  "SB",
                                                 "SCM", "PWCS", "PWLS"};
             std::ostringstream oss;
             oss << "{";
             bool first = true;
             for (auto const& v : s)
             {
               if (!first) oss << ", ";
               oss << names[static_cast<int>(v)];
               first = false;
             }
             oss << "}";
             return oss.str();
           });

  pyFFDetOptions
      .def(py::init<>(), R"doc(
Construct an option set initialized with the default values.
)doc")
      .def(py::init<FFDET::Options const&>(), R"doc(
Copy constructor.
)doc")
      .def(
          "reset", [](FFDET::Options& self) { self.reset(); }, R"doc(
Reset all options to their default values.
)doc")
      .def_property(
          "RELAX",
          [](FFDET::Options& self) -> std::set<RELAX>& { return self.RELAX; },
          [](FFDET::Options& self, py::object const& val)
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
the node; any iterable of FFDet.Options.RELAX_TYPE values may be assigned.
Default is {MC}.
)doc")
      .def_readwrite("MEANVALUE", &FFDET::Options::MEANVALUE,
                     "bool: Whether the interval bounds of the Laplace "
                     "expansion are intersected with the mean-value form from "
                     "Jacobi's formula. Default is True.")
      .def_readwrite("MAXSIZE", &FFDET::Options::MAXSIZE,
                     "int: Largest size n of a dense matrix for the Laplace "
                     "expansion, whose cost grows as 2^n: beyond it, only the "
                     "evaluations in double precision are available (at most "
                     "30). A matrix with zero entries, of any size up to 64, "
                     "is expanded as long as its expansion has no more minors "
                     "than a dense matrix of that size. Default is 12.")
      .def_readwrite("REVAL", &FFDET::Options::REVAL,
                     "bool: Whether the backward propagation of interval "
                     "bounds contracts the entries. Default is True.")
      .def_readwrite("TANGENT", &FFDET::Options::TANGENT,
                     "bool: Whether the forward symbolic differentiation "
                     "inserts the directional derivative of the determinant, "
                     "in place of its Jacobian. Default is False.")
      .def_readwrite("ADJOINT", &FFDET::Options::ADJOINT,
                     "bool: Whether the backward symbolic differentiation "
                     "inserts the adjoint of the determinant, in place of its "
                     "Jacobian. Default is False.")
      .def_readwrite("POLDEF", &FFDET::Options::POLDEF,
                     "bool: Whether the polyhedral relaxation options default "
                     "to those of the parent polyhedral relaxation "
                     "environment instead of the POLIMG field. Default is "
                     "True.")
      .def_readwrite("POLIMG", &FFDET::Options::POLIMG,
                     "PolImg.Options: Options for the internal polyhedral "
                     "relaxation environment (used when POLDEF is False).")
      .def_readwrite("SBLIN", &FFDET::Options::SBLIN,
                     "int: Number of linearization points of the spectral "
                     "bound relaxation. Default is 0, meaning 2*NIN+1 "
                     "points.")
      .def_readwrite("SBSEED", &FFDET::Options::SBSEED,
                     "int: Random number generator seed for the Latin "
                     "hypercube sampler placing the linearization points of "
                     "the spectral bound relaxation. Default is 42.")
      .def_readwrite("SCMODORD", &FFDET::Options::SCMODORD,
                     "int: Maximal degree of the sparse Chebyshev model "
                     "relaxation. Default is 3.")
      .def_readwrite("SCBERNORD", &FFDET::Options::SCBERNORD,
                     "int: Degree of the Bernstein basis conversion in the "
                     "sparse Chebyshev model relaxation. Default is 0, "
                     "meaning same as SCMODORD.")
      .def_readwrite("SCMODEL", &FFDET::Options::SCMODEL,
                     "SCModel.Options: Options for the sparse Chebyshev model "
                     "environment.")
      .def_readwrite("PWCDIV", &FFDET::Options::PWCDIV,
                     "int: Equipartition size in the piecewise-constant "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWCREL", &FFDET::Options::PWCREL,
                     "int: Representation of piecewise-constant univariates - "
                     "0: continuous relaxation; 1: binary encoding. Default "
                     "is 0.")
      .def_readwrite("PWCSLOPE", &FFDET::Options::PWCSLOPE,
                     "bool: Whether to append cuts from slopes in the "
                     "piecewise-constant superposition model relaxation. "
                     "Default is True.")
      .def_readwrite("PWCSHADOW", &FFDET::Options::PWCSHADOW,
                     "bool: Whether to append cuts from shadow estimators in "
                     "the piecewise-constant superposition model relaxation. "
                     "Default is True.")
      .def_readwrite("PWCSUP", &FFDET::Options::PWCSUP,
                     "PWCSModel.Options: Options for the superposition model "
                     "with piecewise-constant univariate estimators.")
      .def_readwrite("PWLINI", &FFDET::Options::PWLINI,
                     "int: Initial partition size in the piecewise-linear "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWLMAX", &FFDET::Options::PWLMAX,
                     "int: Maximal partition size in the piecewise-linear "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWLREL", &FFDET::Options::PWLREL,
                     "int: Representation of piecewise-linear univariates - "
                     "0: continuous relaxation; 1: binary encoding; 2: SOS2 "
                     "encoding. Default is 0.")
      .def_readwrite("PWLSHADOW", &FFDET::Options::PWLSHADOW,
                     "bool: Whether to append cuts from shadow estimators in "
                     "the piecewise-linear superposition model relaxation. "
                     "Default is True.")
      .def_readwrite("PWLSUP", &FFDET::Options::PWLSUP,
                     "PWLSModel.Options: Options for the superposition model "
                     "with adaptive piecewise-linear univariate estimators.");
}
