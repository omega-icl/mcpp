// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>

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

#include "cmodel.hpp"
#include "ffspoly.hpp"
#include "tmodel.hpp"

namespace py = pybind11;

// Tells pybind11 to not copy these std::set, but wrap them directly: the
// relaxation strategies as in ffdet.cpp, the range bounders as in spolybnd.cpp
PYBIND11_MAKE_OPAQUE(std::set<mc::FFSPoly<I>::Options::RELAX_TYPE>);
PYBIND11_MAKE_OPAQUE(std::set<mc::SPolyBnd<I>::Options::BOUNDER_TYPE>);
// and the forms of the polynomials in the relaxation AUX
PYBIND11_MAKE_OPAQUE(std::set<mc::FFSPoly<I>::Options::AUXFORM_TYPE>);

namespace
{
// The variables of a DAG are told apart by their type and index: an operand
// of another DAG would be taken for the variable of this one with the same
// index. Refuse operands of different DAGs
std::vector<mc::FFVar> const&
samedag(std::vector<mc::FFVar> const& var)
{
  mc::FFBase const* dag = nullptr;
  for (auto const& v : var)
  {
    if (!v.dag()) continue;
    if (dag && dag != v.dag())
      throw py::value_error("FFSPoly: operands of different DAGs");
    dag = v.dag();
  }
  return var;
}

std::map<unsigned, mc::FFVar> const&
samedag(std::map<unsigned, mc::FFVar> const& var)
{
  mc::FFBase const* dag = nullptr;
  for (auto const& [key, v] : var)
  {
    if (!v.dag()) continue;
    if (dag && dag != v.dag())
      throw py::value_error("FFSPoly: operands of different DAGs");
    dag = v.dag();
  }
  return var;
}

// Polynomials of DAG variables: those of one DAG
std::vector<mc::FFSPoly<I>::t_ffpoly> const&
samedag(std::vector<mc::FFSPoly<I>::t_ffpoly> const& pol)
{
  mc::FFBase const* dag = nullptr;
  for (auto const& p : pol)
    for (auto const& pvar : p.setvar())
    {
      if (dag && dag != pvar->dag())
        throw py::value_error(
            "FFSPoly: polynomials in the variables of different DAGs");
      dag = pvar->dag();
    }
  return pol;
}
}  // namespace

void
mc_ffspoly(py::module_& m)
{
  typedef mc::FFSPoly<I> OP;
  typedef OP::Options OPT;
  typedef OPT::RELAX_TYPE RELAX;
  typedef mc::SPolyBnd<I>::Options::BOUNDER_TYPE BOUNDER;
  typedef OPT::AUXFORM_TYPE AUXFORM;
  typedef OP::t_spoly SP;
  typedef OP::t_ffpoly FFP;

  py::class_<OP, mc::FFOp> pyFFSPoly(m, "FFSPoly", R"doc(
Sparse polynomials embedded as a single external DAG operation.

FFSPoly inserts one or several sparse polynomials (SPoly, FFPoly) into an
:class:`FFGraph` as one node -- one dependent per polynomial -- in place of
the many products and sums of their terms. The node supports the full DAG
workflow: evaluation in float and validated arithmetics (Interval,
McCormick, Specbnd, sparse Chebyshev models, superposition models),
symbolic differentiation (fdiff/bdiff insert the derivative polynomials as
another such operation, so higher derivatives are available too), polyhedral
relaxation and reverse interval constraint propagation.

A polynomial is given in one of three forms: an FFPoly, whose variables are
those of the DAG; an SPoly with a list of DAG variables, its integer keys
being positions in the list; or an SPoly with a dictionary from its keys to
DAG variables. A list of polynomials in place of one inserts them as one
operation on the variables of all of them. Each polynomial is in the basis
it was built in, monomial or Chebyshev. The polynomial part of a variable of
a polynomial model (CVar, TVar, SCVar, SICVar) is such a polynomial:
polynomial() gives it, and scaled() the operands to insert it on.

The interval bounds of the node are the termwise ones intersected with
those of the range bounders in ``options.BOUNDER`` (see SPolyBnd). Its
polyhedral relaxations are those in ``options.RELAX``: McCormick's by
default; AUX through the expression of the terms, with an auxiliary
variable for each of them; SCM from the polynomials themselves in the
Bernstein basis over the ranges of the operands, as cuts at the vertices of
that box. With AUX, ``options.AUXFORM`` selects the forms of the polynomials
that are relaxed: linear in their monomials (MONOM, the default), or
quadratic in a vector of monomials (QUAD, see SQuad), with cuts from the
decomposition of the forms into squares (``DCCUTS``) and from positive
semi-definite conditions (``PSDCUTS``).

Examples
--------
>>> import pymcpp
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(2, "x")
>>> x, y = pymcpp.FFPoly(X[0]), pymcpp.FFPoly(X[1])
>>> F = pymcpp.FFSPoly()((x - y)**2)
>>> DAG.eval([F], X, [3.0, 1.0])
[4.0]
>>> p = pymcpp.SPoly(0) * pymcpp.SPoly(1) - 2.
>>> F = pymcpp.FFSPoly()(p, X)                  # keys: positions in X
>>> DAG.eval([F], X, [3.0, 1.0])
[1.0]
>>> G = DAG.bdiff([F], X)[2]                    # the derivative polynomials
>>> DAG.eval(G, X, [3.0, 1.0])
[1.0, 3.0]
)doc");

  py::class_<OPT, std::shared_ptr<OPT>> pyOpt(pyFFSPoly, "Options", R"doc(
Options of an FFSPoly operation: those of the polynomials (``BOUNDER``,
``BERNSTEIN_ORDER``, ``REVAL``, and for the relaxation AUX ``AUXFORM``,
``PRODUCT``, ``SQUAD``, ``DCCUTS``, ``DCTOL``, ``DCMAXRATIO``, ``PSDCUTS``)
and those of its relaxations. The field ``RELAX`` selects one or more
relaxation strategies used when building polyhedral cuts for the node; the
remaining fields tune the individual strategies. Set the fields on the :attr:`FFSPoly.options` attribute, e.g.
``Op.options.BOUNDER = [Op.Options.BERNSTEIN]`` or
``Op.options.RELAX = {Op.Options.SCM}``, before or after the operation is
inserted in a DAG.
)doc");

  pyFFSPoly
      .def(py::init<>(), R"doc(
Construct an unattached polynomial operation.

Call the resulting object with one or several polynomials to insert the
operation into a DAG.
)doc")
      .def(py::init<OP const&>(), R"doc(
Copy constructor.
)doc")
      // copies of the dependents: a reference into the DAG would outlive the
      // DAG in Python, and a later object at its address would be taken for it
      // (pybind11 looks up the registered instances first)
      .def(
          "__call__", [](OP& self, FFP const& pol) -> mc::FFVar
          { return self(pol); }, py::arg("pol"), R"doc(
Insert a polynomial of DAG variables into their DAG.

Parameters
----------
pol : FFPoly
    The polynomial; its variables are the operands of the operation.

Returns
-------
FFVar
    Dependent DAG variable of the polynomial.

Raises
------
RuntimeError
    If the polynomial has no variable.
)doc")
      .def(
          "__call__",
          [](OP& self, std::vector<FFP> const& pol) -> std::vector<mc::FFVar>
          { return self(samedag(pol)); }, py::arg("pol"), R"doc(
Insert several polynomials of DAG variables into their DAG as one
operation on the variables of all of them.

Parameters
----------
pol : list of FFPoly
    The polynomials.

Returns
-------
list of FFVar
    Dependent DAG variables, one per polynomial.

Raises
------
ValueError
    If the polynomials are in the variables of different DAGs.
)doc")
      .def(
          "__call__",
          [](OP& self, SP const& pol,
             std::vector<mc::FFVar> const& var) -> mc::FFVar
          { return self(pol, samedag(var)); },
          py::arg("pol"), py::arg("var"), R"doc(
Insert a polynomial on a list of DAG variables.

Parameters
----------
pol : SPoly
    The polynomial; its integer keys are positions in `var`.
var : list of FFVar
    The operands of the operation: variables or expressions of one DAG.

Returns
-------
FFVar
    Dependent DAG variable of the polynomial.

Raises
------
RuntimeError
    If a key of the polynomial is not a position in `var`.
ValueError
    If the operands belong to different DAGs.
)doc")
      .def(
          "__call__",
          [](OP& self, std::vector<SP> const& pol,
             std::vector<mc::FFVar> const& var) -> std::vector<mc::FFVar>
          { return self(pol, samedag(var)); },
          py::arg("pol"), py::arg("var"), R"doc(
Insert several polynomials on a list of DAG variables as one operation.

Parameters
----------
pol : list of SPoly
    The polynomials; their integer keys are positions in `var`.
var : list of FFVar
    The operands of the operation: variables or expressions of one DAG.

Returns
-------
list of FFVar
    Dependent DAG variables, one per polynomial.
)doc")
      .def(
          "__call__",
          [](OP& self, SP const& pol,
             std::map<unsigned, mc::FFVar> const& var) -> mc::FFVar
          { return self(pol, samedag(var)); },
          py::arg("pol"), py::arg("var"), R"doc(
Insert a polynomial on the DAG variables that a dictionary gives for its
keys; the operands of the operation are the variables of the polynomial.

Parameters
----------
pol : SPoly
    The polynomial.
var : dict of int to FFVar
    DAG variable or expression for each key of the polynomial.

Returns
-------
FFVar
    Dependent DAG variable of the polynomial.

Raises
------
RuntimeError
    If a key of the polynomial is not in `var`, or if the polynomial has no
    variable.
)doc")
      .def(
          "__call__",
          [](OP& self, std::vector<SP> const& pol,
             std::map<unsigned, mc::FFVar> const& var) -> std::vector<mc::FFVar>
          { return self(pol, samedag(var)); },
          py::arg("pol"), py::arg("var"), R"doc(
Insert several polynomials on the DAG variables that a dictionary gives for
their keys, as one operation on the variables of all of them.

Parameters
----------
pol : list of SPoly
    The polynomials.
var : dict of int to FFVar
    DAG variable or expression for each key of the polynomials.

Returns
-------
list of FFVar
    Dependent DAG variables, one per polynomial.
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
FFSPoly.Options: Options of the polynomials and of their relaxations.

Before the first call, the options that the operations inserted through
this object will have. After a call, the options of the polynomials
inserted last, in their DAG: they are shared by the operations that
differentiation makes from them, and a change takes effect at the next
evaluation, differentiation or relaxation.
)doc")
      .def_property_readonly(
          "attached", [](OP const& self) { return self.attached(); }, R"doc(
bool: Whether the object has inserted an operation in a DAG.
)doc")
      // Polynomial parts of the polynomial models, and their scaled variables
      .def_static(
          "polynomial", [](mc::SCVar<I> const& var)
          { return OP::polynomial(var); }, py::arg("var"), R"doc(
Polynomial part of a variable of a polynomial model, as a sparse polynomial
in the scaled variables of the model: those of scaled(). The remainder of
the model is not part of it (``var.R``).

For a sparse Chebyshev model (SCVar), the polynomial is in the basis of the
model and has the keys of its variables.

Parameters
----------
var : SCVar
    Variable of a sparse Chebyshev model.

Returns
-------
SPoly
    The polynomial part.

Examples
--------
>>> import pymcpp
>>> mod = pymcpp.CModel(1, 3)
>>> x = pymcpp.CVar(mod, 0, pymcpp.Interval(0., 2.))
>>> f = pymcpp.exp(x)
>>> p = pymcpp.FFSPoly.polynomial(f)           # in the scaled variable
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(1)
>>> F = pymcpp.FFSPoly()(p, pymcpp.FFSPoly.scaled(mod, X))
>>> abs(DAG.eval([F], X, [0.5])[0] - f.P([0.5])) < 1e-12
True
)doc")
      .def_static(
          "polynomial",
          [](mc::SICVar<I> const& var)
          {
            I rem;
            SP pol = OP::polynomial(var, rem);
            return std::make_pair(pol, rem);
          },
          py::arg("var"), R"doc(
For a sparse Chebyshev model with interval coefficients (SICVar): the
polynomial of the midpoints of the coefficients, with the bound of the rest
of the coefficients over the scaled variables.

Parameters
----------
var : SICVar
    Variable of a sparse Chebyshev model with interval coefficients.

Returns
-------
tuple of (SPoly, Interval)
    The midpoint polynomial and the bound of the rest.
)doc")
      .def_static(
          "polynomial", [](mc::CVar<I> const& var)
          { return OP::polynomial(var); }, py::arg("var"), R"doc(
For a dense Chebyshev model (CVar): the terms that are not zero, in the
Chebyshev basis, keyed by the positions of the variables in the model.

Parameters
----------
var : CVar
    Variable of a dense Chebyshev model.

Returns
-------
SPoly
    The polynomial part.
)doc")
      .def_static(
          "polynomial", [](mc::TVar<I> const& var)
          { return OP::polynomial(var); }, py::arg("var"), R"doc(
For a dense Taylor model (TVar): the terms that are not zero, in the
monomial basis, keyed by the positions of the variables in the model.

Parameters
----------
var : TVar
    Variable of a dense Taylor model.

Returns
-------
SPoly
    The polynomial part.
)doc")
      .def_static(
          "scaled",
          [](mc::SCModel<I> const& mod,
             std::map<unsigned, mc::FFVar> const& var)
          { return OP::scaled(mod, var); },
          py::arg("model"), py::arg("var"),
          R"doc(
Scaled variables of a polynomial model as DAG expressions: the operands of
the polynomial parts of its variables (see polynomial()), ``(x - ref) /
scal`` for each variable ``x`` of the model.

Parameters
----------
model : SCModel or SICModel, CModel or TModel
    The model.
var : dict of int to FFVar, or list of FFVar
    DAG variable of each variable of the model: a dictionary on the keys of
    the variables for the sparse models, the list of all the variables in
    their order for the dense ones.

Returns
-------
dict of int to FFVar, or list of FFVar
    The scaled variables, as `var` was given.

Raises
------
RuntimeError
    If a variable is not one of the model, or if the list does not have one
    entry per variable of a dense model.
)doc")
      .def_static(
          "scaled",
          [](mc::SICModel<I> const& mod,
             std::map<unsigned, mc::FFVar> const& var)
          { return OP::scaled(mod, var); },
          py::arg("model"), py::arg("var"),
          R"doc(
For a sparse Chebyshev model with interval coefficients: see the first
overload.
)doc")
      .def_static(
          "scaled",
          [](mc::CModel<I> const& mod, std::vector<mc::FFVar> const& var)
          { return OP::scaled(mod, var); }, py::arg("model"), py::arg("var"),
          R"doc(
For a dense Chebyshev model: see the first overload.
)doc")
      .def_static(
          "scaled",
          [](mc::TModel<I> const& mod, std::vector<mc::FFVar> const& var)
          { return OP::scaled(mod, var); }, py::arg("model"), py::arg("var"),
          R"doc(
For a dense Taylor model: see the first overload.
)doc");

  // the enumeration of the relaxation strategies, registered with
  // FFDet.Options, whose set of strategies (RELAX_FFDET) is that of the
  // external operations
  py::object const relax_type =
      m.attr("FFDet").attr("Options").attr("RELAX_TYPE");
  pyOpt.attr("RELAX_TYPE") = relax_type;
  for (char const* e : {"INT", "AUX", "MC", "SB", "SCM", "PWCS", "PWLS"})
    pyOpt.attr(e) = relax_type.attr(e);

  // the enumeration of the range bounders, registered with SPolyBnd.Options
  py::object const bounder_type =
      m.attr("SPolyBnd").attr("Options").attr("BOUNDER_TYPE");
  pyOpt.attr("BOUNDER_TYPE") = bounder_type;
  for (char const* e : {"NAIVE", "LSB", "BERNSTEIN", "EIGEN"})
    pyOpt.attr(e) = bounder_type.attr(e);

  // the enumeration of the products of basis functions, registered with
  // SPolyBnd
  py::object const product_type = m.attr("SPolyBnd").attr("PRODUCT_TYPE");
  pyOpt.attr("PRODUCT_TYPE")    = product_type;
  for (char const* e : {"BILINEAR", "MULTILINEAR"})
    pyOpt.attr(e) = product_type.attr(e);

  // the forms of the polynomials in the relaxation AUX, and their set
  py::enum_<AUXFORM>(pyOpt, "AUXFORM_TYPE",
                     "Forms of the polynomials in the relaxation AUX")
      .value("MONOM", OPT::MONOM,
             "Each polynomial linear in its monomials, relaxed as products "
             "of the basis functions of the operands")
      .value("QUAD", OPT::QUAD,
             "Each polynomial a quadratic form in a vector of monomials "
             "(SQuad)")
      .export_values();

  py::class_<std::set<AUXFORM>>(m, "AUXFORM_FFSPOLY", py::module_local(),
                                R"doc(
Set of forms of the polynomials in the relaxation AUX of FFSPoly.

A mutable, set-like container of :class:`FFSPoly.Options.AUXFORM_TYPE`
values backing the ``AUXFORM`` field of :class:`FFSPoly.Options`. Supports
``add``, ``remove``, ``discard``, ``clear``, membership tests, iteration and
``len``. The ``AUXFORM`` field can also be assigned directly from a Python
set, list or tuple of AUXFORM_TYPE values.
)doc")
      .def(py::init<>(), R"doc(
Construct an empty set of forms.
)doc")
      .def(
          "add", [](std::set<AUXFORM>& s, AUXFORM const& k) { s.insert(k); },
          py::arg("value"), R"doc(
Add a form to the set; no effect if already present.
)doc")
      .def(
          "remove",
          [](std::set<AUXFORM>& s, AUXFORM const& k)
          {
            if (s.find(k) == s.end()) throw py::key_error();
            s.erase(k);
          },
          py::arg("value"), R"doc(
Remove a form from the set; raises KeyError if absent.
)doc")
      .def(
          "discard", [](std::set<AUXFORM>& s, AUXFORM const& k) { s.erase(k); },
          py::arg("value"), R"doc(
Remove a form from the set if present.
)doc")
      .def(
          "clear", [](std::set<AUXFORM>& s) { s.clear(); }, R"doc(
Remove all the forms from the set.
)doc")
      .def("__contains__", [](std::set<AUXFORM>& s, AUXFORM const& k)
           { return s.find(k) != s.end(); })
      .def("__len__", [](std::set<AUXFORM>& s) { return s.size(); })
      .def(
          "__iter__", [](std::set<AUXFORM>& s)
          { return py::make_iterator(s.begin(), s.end()); },
          py::keep_alive<0, 1>())
      .def("__repr__",
           [](std::set<AUXFORM>& s)
           {
             static char const* const names[] = {"MONOM", "QUAD"};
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
              std::set<RELAX> relax;
              for (auto item : val) relax.insert(item.cast<RELAX>());
              self.RELAX = relax;
              return;
            }
            throw py::type_error(
                "Cannot assign to RELAX: Expected RELAX_FFDET "
                "or iterable of RELAX_TYPE enums");
          },
          R"doc(
RELAX_FFDET: Relaxation strategies applied when building polyhedral cuts
for the node; any iterable of FFSPoly.Options.RELAX_TYPE values may be
assigned. Default is {MC}. With AUX, the cuts go through the expression of
the terms of the polynomials, with an auxiliary variable for each of them;
with SCM, they are cuts at the vertices of the box of the operands, from
the polynomials in the Bernstein basis.
)doc")
      .def_property(
          "BOUNDER",
          [](OPT& self) -> std::set<BOUNDER>& { return self.BOUNDER; },
          [](OPT& self, py::object const& val)
          {
            if (py::isinstance<std::set<BOUNDER>>(val))
            {
              self.BOUNDER = val.cast<std::set<BOUNDER> const&>();
              return;
            }
            else if (py::isinstance<py::iterable>(val))
            {
              std::set<BOUNDER> bounders;
              for (auto item : val) bounders.insert(item.cast<BOUNDER>());
              self.BOUNDER = bounders;
              return;
            }
            throw py::type_error(
                "Cannot assign to BOUNDER: Expected "
                "BOUNDER_SPOLYBND or iterable of BOUNDER_TYPE "
                "enums");
          },
          R"doc(
BOUNDER_SPOLYBND: Range bounders whose interval bounds are intersected with
the termwise bound of a polynomial; none if empty. Any iterable of
FFSPoly.Options.BOUNDER_TYPE values may be assigned. Default is {LSB,
EIGEN}. The Bernstein bounder forms a number of coefficients that is
exponential in the number of variables of the polynomial.
)doc")
      .def_readwrite("BERNSTEIN_ORDER", &OPT::BERNSTEIN_ORDER,
                     "int: Degree of the Bernstein basis in each variable for "
                     "the bounder BERNSTEIN; the degree of the polynomial in "
                     "the variable if lower. Default is 0.")
      .def_readwrite("REVAL", &OPT::REVAL,
                     "bool: Whether the backward propagation of interval "
                     "bounds contracts the operands through the expression of "
                     "the terms (otherwise it only intersects the bounds of "
                     "the results). Default is True.")
      .def_readwrite("PRODUCT", &OPT::PRODUCT, R"doc(
FFSPoly.Options.PRODUCT_TYPE: Relaxation AUX, how a monomial with three basis
functions or more is relaxed. BILINEAR: a chain of binary products, each with
its bilinear envelopes and an auxiliary variable; the monomials share the
partial products that they have in common. MULTILINEAR: the envelopes of the
multilinear term, without auxiliary variables for partial products and with a
number of cuts that doubles with each basis function; they are used where the
ranges of the basis functions are all centred at zero, as the Chebyshev
polynomials of operands that range over [-1,1] are, and the chain otherwise.
Over such a box the chain encloses a monomial as tightly as its envelopes do.
Default is BILINEAR.
)doc")
      .def_property(
          "AUXFORM",
          [](OPT& self) -> std::set<AUXFORM>& { return self.AUXFORM; },
          [](OPT& self, py::object const& val)
          {
            if (py::isinstance<std::set<AUXFORM>>(val))
            {
              self.AUXFORM = val.cast<std::set<AUXFORM> const&>();
              return;
            }
            else if (py::isinstance<py::iterable>(val))
            {
              std::set<AUXFORM> forms;
              for (auto item : val) forms.insert(item.cast<AUXFORM>());
              self.AUXFORM = forms;
              return;
            }
            throw py::type_error(
                "Cannot assign to AUXFORM: Expected AUXFORM_FFSPOLY or "
                "iterable of AUXFORM_TYPE enums");
          },
          R"doc(
AUXFORM_FFSPOLY: Relaxation AUX, forms of the polynomials whose cuts are
appended, on the same variables for the monomials that the forms have in
common; any iterable of FFSPoly.Options.AUXFORM_TYPE values may be assigned.
MONOM: one equality per polynomial, linear in its monomials, each monomial
with the cuts of the product of the basis functions of its operands (see
PRODUCT). QUAD: one equality per polynomial, quadratic in a vector of
monomials that SQuad builds for all the polynomials of the operation in a
basis, together with the quadratic equalities that define its auxiliary
monomials; every product of two monomials is an auxiliary variable with the
cuts of a bilinear term or of a square, or stays a quadratic term of the
cuts where the image keeps such terms (both ALLOW_QUAD and AGGREG_LQ of its
options). MONOM if empty. Default is {MONOM}.
)doc")
      .def_readwrite("SQUAD", &OPT::SQUAD, R"doc(
SQuad.Options: Relaxation AUX, form QUAD: options of the decomposition into
quadratic forms (ORDER, PREPROC, REDUC, ...). The basis is that of the
polynomials, whatever SQUAD.BASIS.
)doc")
      .def_readwrite("DCCUTS", &OPT::DCCUTS, R"doc(
int: Relaxation AUX, form QUAD: cuts of the quadratic forms. 0: the products
of two monomials separately; 1: each separable part of a form with several
terms decomposed, by the eigenvalues of its matrix, into a combination of
squares of linear terms in the monomials (difference of convex terms), in
place of its separate products; 2: both. Default is 0.
)doc")
      .def_readwrite("DCTOL", &OPT::DCTOL,
                     "float: Eigenvalue below which, relative to the largest "
                     "one in magnitude, a square of the DC cuts gets no "
                     "variable. Default is 1e-12.")
      .def_readwrite("DCMAXRATIO", &OPT::DCMAXRATIO,
                     "float: Width of a square of the DC cuts above which, "
                     "relative to the width of the part, the part is not "
                     "decomposed. Default is 10.")
      .def_readwrite("PSDCUTS", &OPT::PSDCUTS, R"doc(
int: Relaxation AUX, form QUAD: positive semi-definite conditions on the
vector of monomials, as cuts. 0: none; 1: on pairs of monomials; 2: on
triplets too (SQuad.tighten). Default is 0.
)doc")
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
                     "int: With SCBERNORD, degree of the Bernstein basis in "
                     "each operand for the relaxation SCM: the higher of the "
                     "two, or the degree of the polynomial in the operand if "
                     "higher. Default is 3.")
      .def_readwrite("SCBERNORD", &OPT::SCBERNORD,
                     "int: Degree of the Bernstein basis for the relaxation "
                     "SCM, if higher than SCMODORD. Default is 0.")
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
