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

#include "ffunc.hpp"
#include "spolybnd.hpp"

namespace py = pybind11;

// Tells pybind11 to not copy this std::set, but wrap it directly
PYBIND11_MAKE_OPAQUE(std::set<mc::SPolyBnd<I>::Options::BOUNDER_TYPE>);

namespace
{
// The ranges of the variables given from Python: intervals, or numbers for
// the variables at a point
template <typename KEY, typename COMP>
std::map<KEY, I, COMP>
ranges(py::dict const& bndvar)
{
  std::map<KEY, I, COMP> rng;
  for (auto const& [key, val] : bndvar)
    rng[key.template cast<KEY>()] = py::isinstance<I>(val)
                                        ? val.template cast<I>()
                                        : I(val.template cast<double>());
  return rng;
}

// Bound of a polynomial with keys of either type from the bounders and the
// Bernstein degree in the options of the Python object
template <typename KEY, typename COMP>
I
bound(mc::SPolyBnd<I>::Options const& options, mc::SPoly<KEY, COMP> const& pol,
      py::object const& bndvar)
{
  mc::SPolyBnd<I, KEY, COMP> bnd;
  bnd.options = options;
  if (bndvar.is_none()) return bnd.bound(pol);
  return bnd.bound(pol, ranges<KEY, COMP>(bndvar.template cast<py::dict>()));
}
}  // namespace

void
mc_spolybnd(py::module_& m)
{
  typedef mc::SPolyBnd<I> BND;
  typedef mc::SPolyBnd<I, mc::FFVar const*, mc::lt_FFVar> FFBND;
  typedef BND::Options OPT;
  typedef OPT::BOUNDER_TYPE BOUNDER;
  typedef mc::SPoly<unsigned> SP;
  typedef mc::SPoly<mc::FFVar const*, mc::lt_FFVar> FFP;

  py::class_<BND> pySPolyBnd(m, "SPolyBnd", R"doc(
Range bounders for sparse multivariate polynomials (SPoly, FFPoly).

SPolyBnd encloses the range of a polynomial over a box of its variables,
in the basis of the polynomial. Several bounders are available
(``SPolyBnd.Options.BOUNDER_TYPE``): the naive one sums the interval bounds
of the terms; LSB (Lin & Stadtherr) bounds the first- and second-order terms
in each variable together; BERNSTEIN takes the hull of the coefficients in
the Bernstein basis, whose number is exponential in the number of variables;
EIGEN bounds the quadratic part from the eigenvalues of its matrix. The
bounds of the bounders in ``options.BOUNDER`` are intersected.

In the Chebyshev basis, a variable at a power above one needs its range
within [-1,1]: RuntimeError otherwise, as for a variable of the polynomial
without a range.

Examples
--------
>>> import pymcpp
>>> x, y = pymcpp.SPoly(0), pymcpp.SPoly(1)
>>> p = (x - y)**2
>>> B = pymcpp.SPolyBnd()
>>> box = {0: pymcpp.Interval(0, 1), 1: pymcpp.Interval(0, 1)}
>>> def bound(B, p, box):
...     b = B.bound(p, box)
...     return round(b.l, 4), round(b.u, 4)
>>> B.options.BOUNDER = []                    # the naive bounder
>>> bound(B, p, box)
(-2.0, 2.0)
>>> B.options.BOUNDER = [B.Options.BERNSTEIN]
>>> bound(B, p, box)
(-0.5, 1.0)
>>> B.options.BERNSTEIN_ORDER = 8             # a finer Bernstein basis
>>> bound(B, p, box)
(-0.0714, 1.0)
>>> B.options.BOUNDER = [B.Options.EIGEN]     # exact for this one
>>> bound(B, p, box)
(-0.0, 1.0)
)doc");

  // Translate the exceptions of the bounders into RuntimeError, instead of
  // pybind11's generic "unknown exception" fallback
  py::register_exception_translator(
      [](std::exception_ptr p)
      {
        try
        {
          if (p) std::rethrow_exception(p);
        }
        catch (BND::Exceptions const& e)
        {
          PyErr_SetString(PyExc_RuntimeError, e.what().c_str());
        }
        catch (FFBND::Exceptions const& e)
        {
          PyErr_SetString(PyExc_RuntimeError, e.what().c_str());
        }
      });

  py::enum_<BND::PRODUCT_TYPE>(
      pySPolyBnd, "PRODUCT_TYPE",
      "Products of the basis functions of a monomial in a relaxation")
      .value("BILINEAR", BND::BILINEAR,
             "Chain of binary products: bilinear envelopes, one after the "
             "other, each with an auxiliary variable")
      .value("MULTILINEAR", BND::MULTILINEAR,
             "One product of all the basis functions: the envelopes of the "
             "multilinear term, for ranges centred at zero")
      .export_values();

  py::class_<OPT> pySPolyBndOptions(pySPolyBnd, "Options", R"doc(
Options of the range bounders: the bounders whose bounds are intersected
(``BOUNDER``) and the degree of the Bernstein basis (``BERNSTEIN_ORDER``).
Set the fields on the ``options`` attribute of an SPolyBnd object.
)doc");

  py::enum_<BOUNDER>(pySPolyBndOptions, "BOUNDER_TYPE",
                     "Range bounders of sparse polynomials")
      .value("NAIVE", OPT::NAIVE,
             "Naive bounder: sum of the interval bounds of the terms")
      .value("LSB", OPT::LSB, "Lin & Stadtherr bounder")
      .value("BERNSTEIN", OPT::BERNSTEIN,
             "Bernstein bounder: hull of the coefficients in the Bernstein "
             "basis, in number exponential in the number of variables")
      .value("EIGEN", OPT::EIGEN,
             "Eigenvalue decomposition-based bounder of the quadratic part")
      .export_values();

  py::class_<std::set<BOUNDER>>(m, "BOUNDER_SPOLYBND", py::module_local(),
                                R"doc(
Set of range bounders for sparse polynomials.

A mutable, set-like container of :class:`SPolyBnd.Options.BOUNDER_TYPE`
values backing the ``BOUNDER`` field of :class:`SPolyBnd.Options` and of
:class:`FFSPoly.Options`. Supports ``add``, ``remove``, ``discard``,
``clear``, membership tests, iteration and ``len``. The ``BOUNDER`` field
can also be assigned directly from a Python set, list or tuple of
BOUNDER_TYPE values.
)doc")
      .def(py::init<>(), R"doc(
Construct an empty set of bounders.
)doc")
      .def(
          "add", [](std::set<BOUNDER>& s, BOUNDER const& k) { s.insert(k); },
          py::arg("value"), R"doc(
Add a bounder to the set; no effect if already present.
)doc")
      .def(
          "remove",
          [](std::set<BOUNDER>& s, BOUNDER const& k)
          {
            if (s.find(k) == s.end()) throw py::key_error();
            s.erase(k);
          },
          py::arg("value"), R"doc(
Remove a bounder from the set; raises KeyError if absent.
)doc")
      .def(
          "discard", [](std::set<BOUNDER>& s, BOUNDER const& k) { s.erase(k); },
          py::arg("value"), R"doc(
Remove a bounder from the set if present.
)doc")
      .def(
          "clear", [](std::set<BOUNDER>& s) { s.clear(); }, R"doc(
Remove all the bounders from the set.
)doc")
      .def("__contains__", [](std::set<BOUNDER>& s, BOUNDER const& k)
           { return s.find(k) != s.end(); })
      .def("__len__", [](std::set<BOUNDER>& s) { return s.size(); })
      .def(
          "__iter__", [](std::set<BOUNDER>& s)
          { return py::make_iterator(s.begin(), s.end()); },
          py::keep_alive<0, 1>())
      .def("__repr__",
           [](std::set<BOUNDER>& s)
           {
             static char const* const names[] = {"NAIVE", "LSB", "BERNSTEIN",
                                                 "EIGEN"};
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

  pySPolyBndOptions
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
BOUNDER_SPOLYBND: Bounders whose bounds are intersected; the naive bounder
if empty. Any iterable of SPolyBnd.Options.BOUNDER_TYPE values may be
assigned. Default is {LSB}.
)doc")
      .def_readwrite("BERNSTEIN_ORDER", &OPT::BERNSTEIN_ORDER,
                     "int: Degree of the Bernstein basis in each variable for "
                     "the bounder BERNSTEIN; the degree of the polynomial in "
                     "the variable if lower. A higher degree gives tighter "
                     "bounds from more coefficients. Default is 0.");

  pySPolyBnd
      .def(py::init<>(), R"doc(
Construct a range bounder with the default options.
)doc")
      .def_readwrite("options", &BND::options, R"doc(
SPolyBnd.Options: Options of the bounder.
)doc")
      .def(
          "bound", [](BND const& self, SP const& pol, py::object const& bndvar)
          { return bound(self.options, pol, bndvar); }, py::arg("pol"),
          py::arg("bndvar") = py::none(), R"doc(
Enclose the range of a sparse polynomial over a box of its variables.

The bounds of the bounders in ``options.BOUNDER`` are intersected; the
polynomial is read in its own basis.

Parameters
----------
pol : SPoly
    Polynomial to bound.
bndvar : dict of int to Interval, optional
    Range of each variable, keyed by variable index; a number stands for a
    variable at a point. Every variable of the polynomial must be present.
    Default is the range [-1,1] for all the variables.

Returns
-------
bnd : Interval
    Interval enclosing the range of the polynomial.

Raises
------
RuntimeError
    If a variable of the polynomial has no range, or if the range of a
    variable at a power above one in the Chebyshev basis is not within
    [-1,1].
)doc")
      .def(
          "bound", [](BND const& self, FFP const& pol, py::object const& bndvar)
          { return bound(self.options, pol, bndvar); }, py::arg("pol"),
          py::arg("bndvar") = py::none(), R"doc(
Enclose the range of a sparse polynomial in DAG variables over a box of
these variables.

Parameters
----------
pol : FFPoly
    Polynomial to bound.
bndvar : dict of FFVar to Interval, optional
    Range of each variable, keyed by DAG variable; a number stands for a
    variable at a point. Every variable of the polynomial must be present.
    Default is the range [-1,1] for all the variables.

Returns
-------
bnd : Interval
    Interval enclosing the range of the polynomial.
)doc");
}
