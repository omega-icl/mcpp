// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#include <pybind11/eval.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace pybind11
{
namespace detail
{

// Partial specialization for std::multiset
template <typename Type, typename Alloc>
struct type_caster<std::multiset<Type, std::less<Type>, Alloc>>
{
  using value_type = std::multiset<Type, std::less<Type>, Alloc>;

  // Python -> C++ (Convert list to multiset)
  bool
  load(handle src, bool convert)
  {
    if (!isinstance<pybind11::list>(src)) return false;
    auto l = reinterpret_borrow<pybind11::list>(src);
    for (auto item : l)
    {
      value.insert(item.cast<Type>());
    }
    return true;
  }

  // C++ -> Python (Convert multiset to list)
  static handle
  cast(const value_type& src, return_value_policy policy, handle parent)
  {
    pybind11::list l;
    for (const auto& item : src)
    {
      // convert each C++ element to a Python object and append
      l.append(pybind11::cast(item, policy, parent));
    }
    return l.release();
  }

  PYBIND11_TYPE_CASTER(value_type,
                       _("List[") + make_caster<Type>::name + _("]"));
};

}  // namespace detail
}  // namespace pybind11

namespace py = pybind11;

void mc_mcfunc(py::module_&);
void mc_interval(py::module_&);
void mc_mccormick(py::module_&);
void mc_specbnd(py::module_&);
void mc_tmodel(py::module_&);
void mc_cmodel(py::module_&);
void mc_scmodel(py::module_&);
void mc_sicmodel(py::module_&);
void mc_supmodel(py::module_&);
void mc_polimage(py::module_&);
void mc_ellimage(py::module_&);
void mc_ffdep(py::module_&);
void mc_ffinv(py::module_&);
void mc_ffunc_declare(py::module_&);
void mc_ffunc(py::module_&);
void mc_ocbase(py::module_&);
void mc_ffmon(py::module_&);
void mc_ffpoly(py::module_&);
void mc_smon(py::module_&);
void mc_spoly(py::module_&);
void mc_spolybnd(py::module_&);
void mc_squad(py::module_&);
void mc_ffspoly(py::module_&);
void mc_slift(py::module_&);
void mc_fflin(py::module_&);
void mc_netio(py::module_&);
void mc_ann(py::module_&);
void mc_kan(py::module_&);
void mc_annfit(py::module_&);
void mc_kanfit(py::module_&);
void mc_ffdagext(py::module_&);
void mc_ffcustom(py::module_&);
void mc_ffvect(py::module_&);
void mc_ffdet(py::module_&);
void mc_ffsymmat(py::module_&);

PYBIND11_MODULE(pymcpp, m)
{
  m.doc() = R"doc(
Python bindings of MC++: guaranteed bounds and convex/concave
relaxations of factorable functions, for global and robust
optimization.

A factorable function can be represented as a directed acyclic graph
(``FFGraph``/``FFVar``) and evaluated in different arithmetics, or the
arithmetics can be used directly via operator overloading. The main
types are:

- ``Interval``: interval bounds on the range of a function;
- ``McCormick``: McCormick convex/concave relaxations with subgradient
  propagation;
- ``TModel``/``CModel``/``SCModel``/``SICModel``: Taylor and Chebyshev
  models; ``Specbnd``: spectral bounds; ``SupModel``: superposition
  relaxations; ``PolImg``: polyhedral relaxations; ``EllImg``:
  ellipsoidal calculus;
- ``FFGraph``/``FFVar``: expression DAGs supporting evaluation in all
  of the above, symbolic differentiation and Taylor expansion.

Example: bound f(x,y) = x*(exp(x)-y)**2 on [-2,1] x [-1,2]:

>>> import pymcpp
>>> x, y = pymcpp.Interval(-2, 1), pymcpp.Interval(-1, 2)
>>> f = x * (pymcpp.exp(x) - y)**2
>>> print(f)
[ -2.76512e+01 :  1.38256e+01 ]

See the Jupyter notebooks in the ``notebook/`` directory of the MC++
distribution (interval.ipynb, mccormick.ipynb, ffunc.ipynb, ...) for
worked examples of each arithmetic.
)doc";

  mc_ffunc_declare(
      m);  // DAG classes first: signatures elsewhere name them (stubgen)
  mc_mcfunc(m);
  mc_interval(m);
  mc_mccormick(m);
  mc_specbnd(m);
  mc_tmodel(m);
  mc_cmodel(m);
  mc_smon(m);  // before scmodel/sicmodel, whose signatures use SMon
  mc_spoly(m);
  mc_scmodel(m);
  mc_sicmodel(m);
  mc_supmodel(m);
  mc_polimage(m);
  mc_ellimage(m);
  mc_ffdep(m);
  mc_ffinv(m);
  mc_ffunc(m);
  mc_ffmon(m);
  mc_ocbase(m);  // after mc_ffmon: dict -> FFMon conversion
  mc_ffpoly(m);
  mc_spolybnd(m);  // after mc_spoly and mc_ffpoly, whose polynomials it bounds
  mc_squad(m);     // after mc_spoly and mc_ffpoly, which it reformulates
  mc_slift(m);
  mc_fflin(m);
  mc_netio(m);
  mc_ann(m);
  mc_kan(m);
  mc_annfit(m);
  mc_kanfit(m);
  mc_ffdagext(m);
  mc_ffcustom(m);
  mc_ffvect(m);
  mc_ffdet(m);
  mc_ffsymmat(m);  // after mc_ffdet: shares its relaxation strategies
  mc_ffspoly(m);   // after mc_ffdet and mc_spolybnd: shares the relaxation
                   // strategies of the one, the range bounders of the other

  // Former names, kept for one version: pymcpp.MLP and pymcpp.FFMLP are
  // pymcpp.ANN and pymcpp.FFANN, with a DeprecationWarning. They are served by
  // the class of the module, not by a function __getattr__ of the module: the
  // latter would be listed in the type stub, where it makes any attribute of
  // the module pass a type checker (and pybind11-stubgen cannot resolve one
  // added as a plain object)
  py::dict scope;
  scope["__builtins__"] = py::module_::import("builtins");
  py::exec(R"(
import types, warnings

class _Module(types.ModuleType):
    _former = {"MLP": "ANN", "FFMLP": "FFANN"}

    def __getattr__(self, name):
        new = type(self)._former.get(name)
        if new is None:
            raise AttributeError("module '%s' has no attribute '%s'" % (self.__name__, name))
        warnings.warn("pymcpp.%s is now pymcpp.%s" % (name, new), DeprecationWarning, stacklevel=2)
        return getattr(self, new)
)",
           scope);
  m.attr("__class__") = scope["_Module"];

  m.attr("__version__") = "5.2.2";
}
