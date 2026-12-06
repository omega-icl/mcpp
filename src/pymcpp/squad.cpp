// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// mc::SQuad reformulates sparse polynomials as quadratic forms in a basis of
// monomials. It is bound for the two kinds of sparse polynomials:
//  - SQuad, on polynomials in indexed variables (SPoly, with monomials SMon)
//  - FFQuad, on polynomials in DAG variables (FFPoly, with monomials FFMon)
// A quadratic form is a dictionary { (monomial, monomial): coefficient }.
// The classes are registered for all the modules, so that a module built on
// pymcpp can derive from them (CANON's SQuadOpt and FFQuadOpt, which add the
// optimization of the quadratic forms)
#include "ffunc.hpp"
#include "interval.hpp"
#include "spoly.hpp"
#include "squad.hpp"

namespace py = pybind11;

namespace
{

template <typename KEY, typename COMP>
void
bind_squad(py::module_& m, char const* name, char const* poly, char const* doc)
{
  typedef mc::SQuad<KEY, COMP> SQ;
  typedef mc::SPoly<KEY, COMP> POL;
  typedef mc::SMon<KEY, COMP> MON;
  typedef typename SQ::Options OPT;
  typedef typename SQ::map_SQuad FORM;

  // Exceptions raise RuntimeError
  py::register_exception_translator(
      [](std::exception_ptr p)
      {
        try
        {
          if (p) std::rethrow_exception(p);
        }
        catch (typename SQ::Exceptions& e)
        {
          PyErr_SetString(PyExc_RuntimeError, e.what().c_str());
        }
      });

  // Basis of the polynomials: as given, or their own (negative: see
  // SQuad::process)
  auto const basis = [](SQ const& self, py::object const& b)
  { return b.is_none() ? -1 : (int)b.cast<typename OPT::BASIS_TYPE>(); };

  // Quadratic forms as dictionaries, and back
  auto const form = [](FORM const& mat)
  {
    py::dict d;
    for (auto const& [ij, coef] : mat)
      d[py::make_tuple(py::cast(*ij.first), py::cast(*ij.second))] = coef;
    return d;
  };
  auto const forms = [form](std::vector<FORM> const& vmat)
  {
    py::list l;
    for (auto const& mat : vmat) l.append(form(mat));
    return l;
  };

  py::class_<SQ> pySQ(m, name, doc);

  py::class_<OPT> pyOPT(
      pySQ, "Options",
      "Options of the reformulation: basis of the quadratic forms (``BASIS``), "
      "processing order of the monomials (``ORDER``), preprocessing "
      "(``PREPROC``), reduction constraints (``REDUC``), tolerance of "
      "``check`` (``CHKTOL``) and digits displayed (``DISPLEN``). Set the "
      "fields on the ``options`` attribute of an object.");

  py::enum_<typename OPT::BASIS_TYPE>(pyOPT, "BASIS_TYPE")
      .value("MONOM", OPT::MONOM, "Monomial basis")
      .value("CHEB", OPT::CHEB, "Chebyshev basis")
      .export_values();

  py::enum_<typename OPT::ORDER_TYPE>(pyOPT, "ORDER_TYPE")
      .value("INC", OPT::INC, "By increasing order")
      .value("DEC", OPT::DEC, "By decreasing order")
      .export_values();

  pyOPT.def(py::init<>())
      .def(py::init<OPT const&>())
      .def(
          "reset", [](OPT& self) { self.reset(); }, "Reset options to default")
      .def_property(
          "BASIS",
          [](OPT const& self) { return (typename OPT::BASIS_TYPE)self.BASIS; },
          [](OPT& self, typename OPT::BASIS_TYPE const b) { self.BASIS = b; },
          "Basis representation of the quadratic forms [Default: MONOM; Other: "
          "CHEB]")
      .def_property(
          "ORDER",
          [](OPT const& self) { return (typename OPT::ORDER_TYPE)self.ORDER; },
          [](OPT& self, typename OPT::ORDER_TYPE const o) { self.ORDER = o; },
          "Processing order of the monomial terms [Default: DEC; Other: INC]")
      .def_readwrite("PREPROC", &OPT::PREPROC,
                     "Whether to preprocess the search by identifying "
                     "bottleneck monomials [Default: True]")
      .def_readwrite("REDUC", &OPT::REDUC,
                     "Whether to search for and append extra reduction "
                     "constraints [Default: False]")
      .def_readwrite("CHKTOL", &OPT::CHKTOL,
                     "Tolerance for checking exactness of the quadratic forms "
                     "[Default: 1e-10]")
      .def_readwrite(
          "DISPLEN", &OPT::DISPLEN,
          "Number of digits displayed for the coefficients [Default: 5]");

  pySQ.def(py::init<>())
      .def(py::init<SQ const&>(), py::arg("other"),
           "copy of the quadratic forms and options")
      .def("__str__",
           [](SQ const& self)
           {
             std::ostringstream os;
             os << self;
             return os.str();
           })
      .def_property(
          "options", [](SQ& self) -> OPT& { return self.options; },
          [](SQ& self, OPT const& opt) { self.options = opt; },
          py::return_value_policy::reference_internal,
          "options (Options), of this object")
      .def(
          "set_parameter",
          [](SQ& self, py::iterable const& par)
          {
            typename SQ::set_SVar Par;
            for (auto const& var : par) Par.insert(var.template cast<KEY>());
            self.set_parameter(Par);
          },
          py::arg("par") = py::tuple(),
          "declare the variables par as parameters, in place of any declared "
          "before (none without argument): they are treated like coefficients "
          "in the polynomials processed afterwards, and are not part of the "
          "monomials of the quadratic forms. A polynomial then has one "
          "quadratic form for each distinct parameter monomial in its terms "
          "(see ParFct). To be called before process; kept by reset. DAG "
          "variables must be kept alive, like those of the polynomials")
      .def_property_readonly(
          "SetPar", [](SQ const& self) { return self.SetPar(); },
          "parameters declared with set_parameter")
      .def(
          "process",
          [basis](SQ& self, std::vector<POL> const& pol, py::object const& b,
                  bool const chk)
          {
            return self.process(pol.size(), pol.data(), &POL::mapmon,
                                basis(self, b), chk);
          },
          py::arg("pol"), py::arg("BASIS") = py::none(),
          py::arg("CHECK") = false,
          (std::string(
               "append quadratic forms of the polynomials pol (list of ") +
           poly +
           "), which are in the basis BASIS (their own basis if None); with "
           "CHECK, returns the largest discrepancy between the polynomials and "
           "their quadratic forms, else 0")
              .c_str())
      .def(
          "process",
          [basis](SQ& self, POL const& pol, py::object const& b, bool const chk)
          { return self.process(pol, &POL::mapmon, basis(self, b), chk); },
          py::arg("pol"), py::arg("BASIS") = py::none(),
          py::arg("CHECK") = false,
          "append a quadratic form of the polynomial pol")
      .def(
          "check",
          [basis](SQ& self, std::vector<POL> const& pol, py::object const& b) {
            return self.check(pol.size(), pol.data(), &POL::mapmon,
                              basis(self, b));
          },
          py::arg("pol"), py::arg("BASIS") = py::none(),
          "largest discrepancy between the quadratic forms of the last "
          "len(pol) polynomials processed and the polynomials pol, and of the "
          "auxiliary quadratic forms from zero")
      .def(
          "tighten", [](SQ& self, bool const threevar)
          { self.tighten(threevar); }, py::arg("threevar") = false,
          "generate positive semi-definite cuts (MatPSD), on pairs of "
          "monomials, or triplets if threevar; in the monomial basis, "
          "without the square of a sum of monomials whose exponents are all "
          "even, which their signs imply")
      .def(
          "reset", [](SQ& self) { self.reset(); },
          "erase the quadratic forms and monomials")
      .def(
          "erase_fct",
          [](SQ& self, unsigned const pos)
          {
            if (pos >= self.nFct())
              throw std::out_of_range("no polynomial at position " +
                                      std::to_string(pos));
            self.erase_fct(pos);
          },
          py::arg("pos"),
          "erase the quadratic forms of the polynomial at position pos among "
          "those processed (its position in MatFct without parameters); the "
          "polynomials after it move up one position")
      .def_property_readonly(
          "SetMon",
          [](SQ const& self) {
            return std::vector<MON>(self.SetMon().begin(), self.SetMon().end());
          },
          "monomials of the quadratic forms, in increasing order")
      .def_property_readonly(
          "MatFct", [forms](SQ const& self) { return forms(self.MatFct()); },
          "quadratic forms of the processed polynomials, each as a dictionary "
          "{ (monomial, monomial): coefficient }; one for each polynomial "
          "without parameters, see ParFct otherwise")
      .def_property_readonly(
          "ParFct",
          [](SQ const& self)
          {
            py::list l;
            for (auto const& [ipol, parmon] : self.ParFct())
              l.append(py::make_tuple(ipol, py::cast(parmon)));
            return l;
          },
          "for each quadratic form in MatFct, in the same order: ( position of "
          "its polynomial among those processed, parameter monomial that "
          "multiplies it ). Without parameters the monomial is constant and "
          "the position is the one in MatFct; with parameters, a polynomial is "
          "the sum of its quadratic forms multiplied by their parameter "
          "monomials")
      .def_property_readonly(
          "nFct", [](SQ const& self) { return self.nFct(); },
          "number of polynomials with quadratic forms in MatFct")
      .def_property_readonly(
          "MatRed", [forms](SQ const& self) { return forms(self.MatRed()); },
          "auxiliary quadratic forms, which are equal to zero: definitions of "
          "the monomials of degree two or more, and reduction constraints")
      .def_property_readonly(
          "MatPSD", [forms](SQ const& self) { return forms(self.MatPSD()); },
          "quadratic forms that are non-negative, after tighten")
      .def(
          "poly",
          [](SQ const& self, py::dict const& quad)
          {
            FORM mat;
            for (auto const& [key, coef] : quad)
            {
              auto const ij  = key.template cast<std::pair<MON, MON>>();
              auto const it1 = self.SetMon().find(ij.first),
                         it2 = self.SetMon().find(ij.second);
              if (it1 == self.SetMon().end() || it2 == self.SetMon().end())
                throw std::invalid_argument("monomial not in SetMon");
              mat[std::make_pair(&*it1, &*it2)] += coef.template cast<double>();
            }
            return self.poly(mat);
          },
          py::arg("quad"),
          (std::string("polynomial (") + poly +
           ") that the quadratic form quad stands for, in the basis "
           "options.BASIS")
              .c_str());
}

}  // end anonymous namespace

void
mc_squad(py::module_& m)
{
  bind_squad<unsigned, std::less<unsigned>>(m, "SQuad", "SPoly", R"doc(
Reformulation of sparse polynomials (SPoly) as quadratic forms in a vector of
monomials.

Every multivariate polynomial is a quadratic form in a vector of its
monomials: SQuad builds such a vector for a set of polynomials, by a
heuristic decomposition that adds auxiliary monomials as needed, and gives
each polynomial as a quadratic form in it (``MatFct``), together with the
quadratic equalities that define the auxiliary monomials and optional
reduction constraints (``MatRed``), and positive semi-definite conditions on
request (``tighten``, ``MatPSD``). A quadratic form is a dictionary
``{(monomial, monomial): coefficient}``, the constant monomial standing for
the linear and constant terms. Polynomials processed one after the other
share the monomials.

Examples
--------
>>> import pymcpp
>>> x = [pymcpp.SPoly(i) for i in range(3)]
>>> p = (x[0] + x[1] * x[1] - 2. * x[2])**3
>>> Q = pymcpp.SQuad()
>>> Q.process(p, CHECK=True) < 1e-12        # largest discrepancy
True
>>> len(Q.MatFct), len(Q.MatRed)            # the form, the auxiliary forms
(1, 8)
>>> len(Q.SetMon)                           # monomials of the forms
12
>>> Q.poly(Q.MatFct[0]) == p
True
)doc");
  bind_squad<mc::FFVar const*, mc::lt_FFVar>(m, "FFQuad", "FFPoly", R"doc(
Reformulation of sparse polynomials in DAG variables (FFPoly) as quadratic
forms in a vector of monomials: as SQuad, with monomials FFMon. The DAG and
its variables must outlive the object.
)doc");
}
