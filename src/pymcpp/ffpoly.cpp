// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "ffunc.hpp"
#include "spoly.hpp"

namespace py = pybind11;

namespace
{
// The node of the DAG that a Python FFVar refers to.  The monomials and polynomials in DAG variables are keyed
// on pointers: these must be to the nodes of the DAG, which live as long as the DAG does -- not to the Python
// object that was passed, which may be collected while the polynomial still holds its address
mc::FFVar const*
dagvar(mc::FFVar const* var)
{
  mc::FFBase* dag = var ? var->dag() : nullptr;
  mc::FFVar const* node = dag ? dag->find_var(*var) : nullptr;
  if (!node) throw py::value_error("FFPoly: the variable does not belong to a DAG");
  return node;
}
}  // namespace

void
mc_ffpoly(py::module_& m)
{
  typedef mc::FFVar const* KEY;
  typedef mc::lt_FFVar COMP;
  typedef mc::SPoly<KEY, COMP> SP;
  typedef mc::SMon<KEY, COMP> SM;

  py::class_<SP> pyFFPoly(m, "FFPoly", R"doc(
Sparse multivariate polynomial over DAG variables (FFVar).

FFPoly is the same sparse polynomial representation as SPoly, except that
the participating variables are FFVar nodes of a DAG (FFGraph) instead of
plain integer indices. The polynomial is stored as a sparse coefficient
map from monomials (FFMon objects) to float coefficients, ordered in
graded lexicographic order; it is exposed through the ``coefmon``
property, and the set of participating FFVar variables through ``setvar``.

The monomial keys are interpreted either in the monomial (power) basis or
in the Chebyshev basis. The basis belongs to the polynomial (``basis``):
it is the default ``FFPoly.options.BASIS`` at its construction, unless one is
given, it is carried by the results of the operations, and it changes with
convert() only -- not when the default does. An operation between two
polynomials in different bases raises RuntimeError, except that a
polynomial with no variable at a power above one (a constant or a
variable, say; see ``basisfree``), which is the same in both bases, takes
the basis of the other one; where both operands are such, a constant gives
way, and otherwise the result is in the basis of the left operand.

Polynomials are built from constants, DAG variables, monomials or
coefficient dictionaries via the constructors, and combined with the
overloaded arithmetic operators +, -, *, / (division only by a scalar or by a
constant polynomial, otherwise RuntimeError is raised) and ** with a
nonnegative integer exponent. FFPoly objects also
arise from the sparse lifting interface, e.g. as the numerator and
denominator polynomials of SLiftVar.

A polynomial refers to the nodes of the DAG that its variables stand for:
it stays valid for as long as the DAG does, whatever becomes of the Python
variables it was built from, and a variable that does not belong to a DAG
raises ValueError.

Examples
--------
>>> import pymcpp
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(2, "x")
>>> p = pymcpp.FFPoly(X[0]) * pymcpp.FFPoly(X[1]) + pymcpp.FFPoly(X[0], 2.)
>>> print(p)
2.00000e+00 [x0] + 1.00000e+00 [x0]·[x1]
>>> p.eval({X[0]: 1.0, X[1]: 3.0})
5.0
)doc");

  // Translate the exceptions of the sparse polynomials into RuntimeError, instead of pybind11's generic "unknown
  // exception" fallback
  py::register_exception_translator(
      [](std::exception_ptr p)
      {
        try
        {
          if (p) std::rethrow_exception(p);
        }
        catch (SP::Exceptions& e)
        {
          PyErr_SetString(PyExc_RuntimeError, e.what().c_str());
        }
      });

  // --- Exceptions Nested Class ---
  py::class_<SP::Exceptions> pySPExceptions(pyFFPoly, "Exceptions", R"doc(
Error codes and descriptions of the errors of FFPoly arithmetic.

Instances carry an error code (ierr) and a human-readable description
(what). In Python, an error is raised as RuntimeError with that
description.
)doc");
  py::enum_<SP::Exceptions::TYPE>(pySPExceptions, "TYPE",
                                  "Error codes for FFPoly exceptions")
      .value("DIVZERO", SP::Exceptions::DIVZERO, "Scalar division by zero")
      .value("DIVPOLY", SP::Exceptions::DIVPOLY,
             "Division by a polynomial that is not a constant")
      .value("WRONGBASIS", SP::Exceptions::WRONGBASIS,
             "Operation between two polynomials in different bases")
      .value("INTERNAL", SP::Exceptions::INTERNAL, "Internal error")
      .export_values();

  pySPExceptions
      .def("ierr", &SP::Exceptions::ierr, R"doc(
Return the error code as an integer (see FFPoly.Exceptions.TYPE).
)doc")
      .def("what", &SP::Exceptions::what, R"doc(
Return a string describing the error.
)doc");

  // --- Options Nested Struct ---
  py::class_<SP::Options> pySPOptions(pyFFPoly, "Options", R"doc(
Options controlling sparse polynomial arithmetic and display.

Options take effect through the static member ``FFPoly.options``, shared by
all FFPoly objects. ``BASIS`` is the default basis of the polynomials
constructed from then on: the existing ones keep theirs.
)doc");

  py::enum_<SP::Options::BASIS_TYPE>(pySPOptions, "BASIS_TYPE",
                                     "Available polynomial bases")
      .value("MONOM", SP::Options::MONOM,
             "Monomial (power) basis: monomial keys stand for products "
             "x_i**k_i")
      .value("CHEB", SP::Options::CHEB,
             "Chebyshev basis: monomial keys stand for products T_{k_i}(x_i) "
             "of Chebyshev polynomials")
      .export_values();

  pySPOptions
      .def(py::init<>(), R"doc(
Construct an option set with default values.
)doc")
      .def_readwrite("BASIS", &SP::Options::BASIS, R"doc(
Default basis of the polynomials constructed without one: 0 for the
monomial (power) basis, 1 for the Chebyshev basis (see
FFPoly.Options.BASIS_TYPE). A polynomial keeps the basis it was constructed in
(``FFPoly.basis``), whatever becomes of this option. Default is 0.
)doc")
      .def_readwrite("REMZERO", &SP::Options::REMZERO, R"doc(
Whether to remove zero coefficient entries from the coefficient map during
arithmetic operations (bool). Default is True.
)doc")
      .def_readwrite("DISPLEN", &SP::Options::DISPLEN, R"doc(
Number of significant digits used for coefficients in string
representations (int). Default is 5.
)doc")
      .def_readwrite("DISPLINE", &SP::Options::DISPLINE, R"doc(
Whether string representations put the whole polynomial on a single line
(True) or one monomial term per line (False). Default is True.
)doc");

  // --- FFPoly Main Class ---
  pyFFPoly
      // Static Options
      .def_readwrite_static("options", &SP::options, R"doc(
Static options shared by all FFPoly objects (see FFPoly.Options).
)doc")
      // Constructors
      .def(py::init<>(), R"doc(
Construct the zero polynomial (empty coefficient map).
)doc")
      .def(py::init<double const>(), py::arg("coef"), R"doc(
Construct a constant polynomial.

Parameters
----------
coef : float
    Value of the constant.
)doc")
      .def(py::init([](KEY const& var, double const& coef)
                    { return new SP(dagvar(var), coef); }),
           py::arg("var"), py::arg("coef") = 1., R"doc(
Construct the linear polynomial coef * var.

Parameters
----------
var : FFVar
    Participating DAG variable.
coef : float, optional
    Coefficient multiplying the variable. Default is 1.0.
)doc")
      .def(
          // py::init<std::pair<SM, double> const&>(),
          py::init([](SM const& mon, double const& coef, py::object const& basis)
                   {
                     return new SP({mon, coef},
                                   basis.is_none() ? SP::options.BASIS : basis.cast<int>());
                   }),
          py::arg("mon"), py::arg("coef") = 1., py::arg("basis") = py::none(), R"doc(
Construct the single-term polynomial coef * mon.

Parameters
----------
mon : FFMon
    Monomial making up the single term.
coef : float, optional
    Coefficient multiplying the monomial. Default is 1.0.
basis : int, optional
    Basis of the polynomial: 0 for the monomial (power) basis, 1 for the
    Chebyshev basis. Default is the current ``FFPoly.options.BASIS``.
)doc")
      .def(py::init([](SP::t_poly const& coefmon, py::object const& basis)
                    {
                      return new SP(coefmon, basis.is_none() ? SP::options.BASIS : basis.cast<int>());
                    }),
           py::arg("coefmon"), py::arg("basis") = py::none(), R"doc(
Construct a polynomial from a coefficient dictionary.

Parameters
----------
coefmon : dict of FFMon to float
    Dictionary mapping each monomial to its coefficient, e.g.
    ``{mon1: coef1, mon2: coef2}``.
basis : int, optional
    Basis in which the monomials are read: 0 for the monomial (power)
    basis, 1 for the Chebyshev basis. Default is the current
    ``FFPoly.options.BASIS``.
)doc")
      .def(py::init<SP const&>(), R"doc(
Construct a copy of another sparse polynomial.
)doc")
      // Accessors
      .def("maxord", &SP::maxord, R"doc(
Return the maximal total order among all monomial terms (0 for the zero or
constant polynomial).
)doc")
      .def("minord", py::overload_cast<>(&SP::minord, py::const_), R"doc(
Return the minimal total order among all monomial terms (0 if a constant
term is present or the polynomial is zero).
)doc")
      .def("minord", py::overload_cast<KEY const&>(&SP::minord, py::const_),
           py::arg("x"), R"doc(
Return the minimal exponent of variable `x` over all monomial terms.

Parameters
----------
x : FFVar
    Queried DAG variable.

Returns
-------
ord : int
    Smallest exponent of `x` among the monomial terms; 0 if any term is
    free of `x` or the polynomial has a constant term.
)doc")
      .def_property_readonly("nmon", &SP::nmon, R"doc(
Number of monomial terms in the polynomial (int).
)doc")
      .def("coef", &SP::coef, py::arg("mon") = SM(), R"doc(
Return the coefficient of a given monomial.

Parameters
----------
mon : FFMon, optional
    Queried monomial. Default is the constant monomial, so ``coef()``
    returns the constant term.

Returns
-------
coef : float
    Coefficient of `mon` in the polynomial; 0.0 if the monomial is not
    present.
)doc")
      .def("nvar", &SP::nvar, R"doc(
Return the number of participating variables (int).
)doc")
      // Properties
      .def_property_readonly(
          "coefmon", py::overload_cast<>(&SP::mapmon, py::const_), R"doc(
Coefficient map of the polynomial, as a dictionary.

Returns a dict mapping each monomial (FFMon) to its float coefficient. The
monomial keys are interpreted in the basis of the polynomial (``basis``).
)doc")
      .def_property_readonly(
          "basis", [](SP const& self) { return self.basis(); }, R"doc(
Basis of the polynomial (int): 0 for the monomial (power) basis, 1 for the
Chebyshev basis (see FFPoly.Options.BASIS_TYPE). It is set at the construction
and changes with convert() only.
)doc")
      .def_property_readonly("basisfree", &SP::basisfree, R"doc(
Whether the polynomial is the same in the monomial and Chebyshev bases
(bool): no variable at a power above one. Such a polynomial takes the basis
of the other operand in an operation.
)doc")
      .def_property_readonly("setvar",
                             py::overload_cast<>(&SP::setvar, py::const_),
                             R"doc(
Set of all participating DAG variables (FFVar).
)doc")
      // Methods
      .def("swap", &SP::swap, py::arg("spoly"), R"doc(
Exchange the contents of this polynomial with those of `spoly`, in place.

Parameters
----------
spoly : FFPoly
    Polynomial to swap contents with; it is modified as well.
)doc")
      .def("clean", &SP::clean, py::arg("tol") = 0., R"doc(
Remove all monomial terms whose coefficient magnitude is at most `tol`,
in place.

Parameters
----------
tol : float, optional
    Threshold below which (in absolute value) coefficients are discarded.
    Default is 0.0, removing exact zeros only.
)doc")
      .def("convert", &SP::convert, py::arg("basis"), R"doc(
Convert the polynomial to another basis, in place.

The coefficients are converted from the basis of the polynomial to
`basis`, which becomes its basis; nothing is done if the two coincide. The
default ``FFPoly.options.BASIS`` is not modified.

Parameters
----------
basis : int
    Target basis: 0 for the monomial (power) basis, 1 for the Chebyshev
    basis.

Returns
-------
spoly : FFPoly
    The converted polynomial.
)doc")
      .def("ismultiple", &SP::ismultiple, py::arg("spoly"), R"doc(
Test whether this polynomial is a scalar multiple of `spoly`.

Parameters
----------
spoly : FFPoly
    Polynomial to compare against.

Returns
-------
res : bool
    True if the two polynomials have identical monomials and
    proportional coefficients.
mult : float
    Proportionality factor such that ``self == mult * spoly``; 0.0 when
    `res` is False.
)doc")
      .def("factor", &SP::factor, py::arg("x"), R"doc(
Collect the polynomial by powers of variable `x`.

Returns the decomposition ``p = sum_k b_k(x) * q_k`` where ``b_k`` is the
k-th basis function in `x` (``x**k`` in the monomial basis, ``T_k(x)`` in
the Chebyshev basis) and the coefficient polynomials ``q_k`` do not
involve `x`.

Parameters
----------
x : FFVar
    DAG variable to factor with respect to.

Returns
-------
factors : dict of int to FFPoly
    Dictionary mapping each participating order k of `x` to the
    corresponding coefficient polynomial ``q_k``. Empty if `x` does not
    participate in the polynomial.
)doc")
      .def("diff", &SP::diff, py::arg("x"), R"doc(
Differentiate the polynomial with respect to variable `x`.

The differentiation rules are those of the basis of the polynomial, which
is that of the derivative too.

Parameters
----------
x : FFVar
    DAG variable to differentiate with respect to.

Returns
-------
der : FFPoly
    New polynomial holding the partial derivative; the zero polynomial if
    `x` does not participate.
)doc")
      .def(
          "var", [](SP& self, KEY const& x) -> SP& { return self.var(dagvar(x)); },
          py::arg("x"), R"doc(
Reset the polynomial to equal the variable `x`, in place.

Parameters
----------
x : FFVar
    DAG variable.

Returns
-------
spoly : FFPoly
    The polynomial itself after being set to `x`.
)doc")
      .def_static(
          "display",
          [](std::vector<std::pair<SM, double>> const& coefmon, int basis,
             int len, bool line)
          {
            SP::t_poly internal_map;
            for (auto const& [k, v] : coefmon) internal_map.insert({k, v});
            return SP::display(internal_map, basis, len, line);
          },
          py::arg("coefmon"), py::arg("BASIS") = SP::options.BASIS,
          py::arg("DISPLEN") = SP::options.DISPLEN,
          py::arg("ONELINE") = SP::options.DISPLINE, R"doc(
Format a coefficient map as a polynomial expression string.

Parameters
----------
coefmon : list of tuple of (FFMon, float)
    Coefficient map given as (monomial, coefficient) pairs, e.g. the items
    of the ``coefmon`` property of a polynomial.
BASIS : int, optional
    Basis used to render the monomials: 0 monomial, 1 Chebyshev. Default
    is the current ``FFPoly.options.BASIS``.
DISPLEN : int, optional
    Number of significant digits for the coefficients. Default is the
    current ``FFPoly.options.DISPLEN``.
ONELINE : bool, optional
    Whether to place all terms on a single line rather than one term per
    line. Default is the current ``FFPoly.options.DISPLINE``.

Returns
-------
s : str
    Formatted polynomial expression.
)doc")
      .def(
          "eval", [](SP const& self, std::map<KEY, double, COMP> const& val)
          { return self.eval(val); }, py::arg("x"), R"doc(
Evaluate the polynomial at a point using float arithmetic.

The monomials are interpreted in the basis of the polynomial.

Parameters
----------
x : dict of FFVar to float
    Value of each variable, keyed by DAG variable. Every participating
    variable must be present, otherwise IndexError is raised.

Returns
-------
val : float
    Value of the polynomial at the given point.
)doc")
      // Operators
      .def(py::self += py::self)
      .def(py::self += double())
      .def(py::self += std::pair<SM, double>())
      //.def( "add_mon", []( SP& self, SM const& m, double c ){ self +=
      // std::make_pair(m, c); return self; } )

      .def(py::self -= py::self)
      .def(py::self -= double())

      .def(py::self *= py::self)
      .def(py::self *= double())

      .def(py::self /= py::self)
      .def(py::self /= double())

      .def(py::self + py::self)
      .def(py::self + double())
      .def(double() + py::self)

      .def(py::self - py::self)
      .def(py::self - double())
      .def(double() - py::self)

      .def(py::self * py::self)
      .def(py::self * double())
      .def(double() * py::self)

      .def(py::self / py::self)
      .def(py::self / double())
      .def(double() / py::self)

      .def(
          "__eq__", [](SP const& x, SP const& y) { return x == y; },
          py::is_operator())
      .def(
          "__ne__", [](SP const& x, SP const& y) { return !(x == y); },
          py::is_operator())
      .def(
          "__pow__", [](SP const& s, unsigned n) { return mc::pow(s, n); },
          py::is_operator())

      // String Representation
      .def("__str__",
           [](SP const& self)
           {
             std::ostringstream oss;
             oss << self;
             return oss.str();
           })
      .def("__repr__",
           [](SP const& self)
           {
             std::ostringstream oss;
             oss << self;
             return oss.str();
           });

  m.def(
      "sqr", [](SP const& s) { return mc::sqr(s); }, R"doc(
FFPoly overload: square of a sparse polynomial over DAG variables, in the basis of the
polynomial.
)doc");
  m.def(
      "pow", [](SP const& s, unsigned n) { return mc::pow(s, n); }, R"doc(
FFPoly overload: n-th power of a sparse polynomial over DAG variables for a
nonnegative integer n, in the basis of the polynomial.
)doc");
  m.def(
      "cheb", [](SP const& s, unsigned n) { return mc::cheb(s, n); }, R"doc(
FFPoly overload: Chebyshev polynomial of the first kind T_n applied to a
sparse polynomial over DAG variables, using the recurrence
T_n = 2*s*T_{n-1} - T_{n-2}.
)doc");
  m.def(
      "prod",
      [](unsigned n, std::vector<SP> const& v)
      { return mc::prod(n, v.data()); },
      R"doc(
FFPoly overload: product v[0]*...*v[n-1] of sparse polynomials over DAG
variables.
)doc");
}
