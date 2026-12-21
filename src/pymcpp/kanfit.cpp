// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#include <pybind11/functional.h>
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

#include "kanfit.hpp"

namespace py = pybind11;

typedef mc::KANFit<I> FIT;
typedef mc::FFKANFit<I> FFFIT;
typedef FFFIT::Options OPT;
typedef OPT::RELAX_TYPE RELAX;

PYBIND11_MAKE_OPAQUE(std::set<OPT::RELAX_TYPE>);

static void
check_size(std::vector<double> const& v, size_t const n, char const* what)
{
  if (v.size() != n)
    throw std::invalid_argument(std::string("KANFit.") + what + ": " +
                                std::to_string(v.size()) + " values where " +
                                std::to_string(n) + " are expected");
}

void
mc_kanfit(py::module_& m)
{
  py::class_<FIT, std::shared_ptr<FIT>> pyFIT(m, "KANFit", R"doc(
Kolmogorov-Arnold network whose edge parameters are variables, for training.

A ``KANFit`` holds the structure of a Kolmogorov-Arnold network with
piecewise-linear edges -- its number of inputs, and the number of nodes and
of terms ``R`` of the edges of each layer -- and is a function of its
*operands*: the network inputs followed by the parameters of its edges. The
edge from input ``i`` to node ``j`` of a layer is ``c + v*u + sum_r a_r *
max(w_r*u + b_r, 0)``, and a node sums the edges that enter it. The
parameters are ordered layer after layer and, in each layer, all the ``c``,
then all the ``v`` (position ``j*nin+i``), then all the ``a``, the ``w`` and
the ``b`` (position ``(j*nin+i)*R+r``); :meth:`offsets` gives where each
kind starts. It is to :class:`KAN`, whose edges are data, what
:class:`ANNFit` is to :class:`ANN`, and is embedded in a DAG by
:class:`FFKANFit`.

Any operand may be a constant in a DAG: with the ``w`` and ``b`` given as
constants, the breakpoints of the edges are fixed and only ``c``, ``v`` and
``a`` are fitted.

Starting parameters for a fit are given by :meth:`initial`, for the ranges
of the inputs and a seed.

The above is the form ``RELU`` of a structure, the default. The form is
chosen with the structure, as it sets what the parameters are:

- ``RELU1`` has ``w = 1`` in every term and the parameters ``c``, ``v``,
  ``a`` and ``b`` only. Nothing is lost, and a network taken or read is
  converted exactly.
- ``KNOT`` has for parameters the values of each edge at ``R+2`` uniform
  knots -- the ends of the range of its input and ``R`` breakpoints between
  them (position ``(j*nin+i)*(R+2)+k``). The network is normalised within
  the map: a node of a hidden layer is the average of its edges, whose
  values are the parameters through a function into [-1,1]
  (``options.SQUASH``, tanh by default), so that the hidden nodes are within
  [-1,1], the range of the edges that leave them, whatever the parameters.
  The parameters are free: a fit needs no bound or constraint. The ranges
  of the inputs are given by :meth:`set_range`; the output layer sums its
  edges, with their values as parameters. No network is taken or read in
  this form; :meth:`data` gives the :class:`KAN` of any parameters.
- ``KNOTFREE`` is the form ``KNOT`` with knots that are parameters too:
  after the values of the edges of a layer come, for each edge, ``R``
  parameters ``g`` (position ``(j*nin+i)*R+r``) that set the ``R+1`` gaps
  between its knots, in proportion to ``exp(g_0), ..., exp(g_{R-1}), 1``.
  The breakpoints are in order and within the range of the input whatever
  the parameters, which remain free; at zero, the knots are uniform.

Examples
--------
>>> import pymcpp
>>> R = pymcpp.KANFit(2, [(3, 4), (1, 4)])
>>> R.nwei
126
>>> K = pymcpp.KAN(); K.set_data(R.data([0.1] * R.nwei))
>>> N = pymcpp.KANFit(2, [(3, 4), (1, 4)], pymcpp.KANFit.KNOT)
>>> N.set_range([0., 0.], [1., 5.])
>>> p0 = N.initial(seed=0)      # free parameters: nothing to give a solver but p0
)doc");

  py::enum_<FIT::FORM_TYPE>(pyFIT, "FORM_TYPE")
      .value("RELU", FIT::RELU,
             "c, v, and a, w, b of each term: the form of the dictionaries")
      .value("RELU1", FIT::RELU1, "c, v, and a, b of each term, with w = 1")
      .value("KNOT", FIT::KNOT,
             "Values at R+2 uniform knots, normalised within the map")
      .value("KNOTFREE", FIT::KNOTFREE,
             "Values at R+2 knots and the R parameters of their gaps, "
             "normalised likewise")
      .export_values();

  py::class_<FIT::Options> pyFITOptions(pyFIT, "Options", R"doc(
Options of a :class:`KANFit`: the form of ``max(z, 0)`` in its expression
tree, how its derivatives are computed, its starting parameters, and the
function to the values of the edges in the form ``KNOT``.
)doc");

  pyFIT
      .def(py::init<>(), R"doc(
Construct an empty structure; see :meth:`set_structure`.
)doc")
      .def(py::init(
               [](size_t const nin, FIT::t_Layers const& layers, int const form)
               {
                 auto fit = std::make_shared<FIT>();
                 if (!fit->set_structure(nin, layers, form))
                   throw std::invalid_argument(
                       "KANFit: a structure needs at least one input, at "
                       "least one node in each layer, and a form of FORM_TYPE");
                 return fit;
               }),
           py::arg("nin"), py::arg("layers"),
           py::arg_v("form", FIT::RELU, "KANFit.FORM_TYPE.RELU"), R"doc(
Construct a structure with ``nin`` inputs and the given layers: a list of
pairs (number of nodes, number of terms ``R`` of its edges), the last one
being the output layer; and its form (``KANFit.RELU``, ``RELU1``, ``KNOT``
or ``KNOTFREE``).
)doc")
      .def(py::init<FIT const&>(), "Copy constructor.")
      .def(
          "set_structure",
          [](FIT& self, size_t const nin, FIT::t_Layers const& layers,
             int const form)
          {
            if (!self.set_structure(nin, layers, form))
              throw std::invalid_argument(
                  "KANFit.set_structure: a structure needs at least one "
                  "input, at least one node in each layer, and a form of "
                  "FORM_TYPE");
          },
          py::arg("nin"), py::arg("layers"),
          py::arg_v("form", FIT::RELU, "KANFit.FORM_TYPE.RELU"), R"doc(
Set the structure: ``nin`` inputs, a list of pairs (number of nodes, number
of terms ``R`` of its edges), and the form (``KANFit.RELU`` by default,
``RELU1``, or ``KNOT`` and ``KNOTFREE``, where ``R`` is the number of
breakpoints of an edge between the ends of the range of its input). The ranges of the inputs are
set to [-1,1]: see :meth:`set_range`. Raises ValueError, with the structure
unchanged, for a layer without node, without input, or for an unknown form.
)doc")
      .def(
          "set_range",
          [](FIT& self, std::vector<double> const& xlower,
             std::vector<double> const& xupper)
          {
            if (!self.set_range(xlower, xupper))
              throw py::value_error(
                  "KANFit.set_range: " + std::to_string(self.nin()) +
                  " finite lower bounds, each below its upper bound, expected");
          },
          py::arg("xlower"), py::arg("xupper"), R"doc(
Set the ranges of the inputs. In the forms ``KNOT`` and ``KNOTFREE`` they
are part of the network -- the knots of the edges of the first layer are spread over them,
and the inputs are meant to be within them; in every form they are the
ranges that ``initial(seed)`` works with. Raises ValueError, with the ranges
unchanged, for bounds that are not as many as the inputs, not finite, or not
in order.
)doc")
      .def(
          "append_layer",
          [](FIT& self, size_t const nnod, size_t const R)
          {
            if (!self.append_layer(nnod, R))
              throw std::invalid_argument(
                  "KANFit.append_layer: set the number of inputs first "
                  "(set_structure), and give at least one node");
          },
          py::arg("nnod"), py::arg("R"),
          "Append a layer of ``nnod`` nodes whose edges have ``R`` terms.")
      .def("reset_structure", &FIT::reset_structure, "Reset the structure.")
      .def(
          "set_data",
          [](FIT& self,
             std::vector<std::vector<std::vector<mc::PWLU>>> const& layers,
             int const form)
          {
            std::vector<mc::KAN<I>::Layer> data(layers.size());
            for (size_t l = 0; l < layers.size(); ++l) data[l].pwl = layers[l];
            if (!self.set_data(data, form))
              throw std::invalid_argument(
                  "KANFit.set_data: inconsistent layers, or a form other than "
                  "RELU and RELU1");
          },
          py::arg("layers"),
          py::arg_v("form", FIT::RELU, "KANFit.FORM_TYPE.RELU"), R"doc(
Take the structure and the parameters from the layers of a :class:`KAN`
(``KAN.data``), in the form ``RELU`` or ``RELU1``: each edge has one term
per breakpoint. The parameters are in :attr:`weights`, and ``data(weights)``
gives the same network; the options are kept. Raises ValueError, with the
KANFit unchanged, if the layers are inconsistent, and for the forms ``KNOT``
and ``KNOTFREE``.
)doc")
      .def(
          "set_data",
          [](FIT& self, mc::NETIO::Dict const& dict, int const form)
          {
            std::string msg;
            if (!self.set_data(dict, &msg, form))
              throw std::invalid_argument("KANFit.set_data: " + msg);
          },
          py::arg("dict"),
          py::arg_v("form", FIT::RELU, "KANFit.FORM_TYPE.RELU"), R"doc(
Take the structure and the parameters from a dictionary read by
:meth:`NETIO.read_dict`, in the form ``RELU`` or ``RELU1``: its scalings are
folded into the first and last layers, and the ranges of its inputs, if it
has them, become those of :meth:`set_range`. Raises ValueError, with the
KANFit unchanged, if the dictionary does not hold a Kolmogorov-Arnold
network, and for the forms ``KNOT`` and ``KNOTFREE``.
)doc")
      .def(
          "read_data",
          [](FIT& self, std::string const& filename, bool const disp,
             int const form) { return self.read_data(filename, disp, form); },
          py::arg("filename"), py::arg("disp") = false,
          py::arg_v("form", FIT::RELU, "KANFit.FORM_TYPE.RELU"), R"doc(
Read the structure and the parameters of a network from a dictionary saved
by ``torch.save``, as :meth:`KAN.read_data` does, in the form ``RELU`` or
``RELU1``; the parameters read are in :attr:`weights`. Returns False, with
the KANFit unchanged, if the file cannot be read or holds anything else,
and for the forms ``KNOT`` and ``KNOTFREE``; the reason is displayed with
``disp``.
)doc")
      .def(
          "data",
          [](FIT const& self, std::vector<double> const& wei)
          {
            check_size(wei, self.nwei(), "data");
            std::vector<std::vector<std::vector<mc::PWLU>>> layers;
            for (auto const& L : self.data(wei.data())) layers.push_back(L.pwl);
            return layers;
          },
          py::arg("wei"), R"doc(
Layers of the network for the parameters ``wei``, in the form of
:meth:`KAN.set_data`: a trained KANFit becomes a :class:`KAN`.
)doc")
      .def(
          "initial",
          [](FIT const& self, std::vector<double> const& xlower,
             std::vector<double> const& xupper, unsigned long long const seed)
          {
            if (xlower.size() != self.nin() || xupper.size() != self.nin())
              throw py::value_error(
                  "KANFit.initial: " + std::to_string(self.nin()) +
                  " lower and upper bounds of the inputs expected");
            std::vector<double> wei = self.initial(xlower, xupper, seed);
            if (wei.size() != self.nwei())
              throw py::value_error(
                  "KANFit.initial: the bounds of the inputs must be finite, "
                  "the lower ones no greater than the upper ones -- and in "
                  "the forms KNOT and KNOTFREE, those of set_range");
            return wei;
          },
          py::arg("xlower"), py::arg("xupper"), py::arg("seed") = 0, R"doc(
Starting parameters for a fit, in the ordering of the operands (length
:attr:`nwei`), for inputs between `xlower` and `xupper`, drawn with the seed
`seed` as ``options.INIT`` has it.

By default (``GRID``), the ``R`` breakpoints of an edge are the interior
points of a uniform grid over the range of its input (``w = 1``, ``b`` at
minus the breakpoint): the range given for an input of the network and, for
an input of a later layer, the range that the node it comes from takes, with
the starting parameters of the layers before, over ``options.INITSAM`` points
drawn uniformly between `xlower` and `xupper`. The slopes ``v`` are uniform in
``+/-1/sqrt(n)`` and the ``a`` normal with deviation
``options.INITA/sqrt(n*R)``, in a layer with ``n`` inputs, both divided by
the half-width of the range, and ``c`` centres the linear part of the edge:
nodes and outputs have ranges of order one whatever the number of layers,
which suits outputs that are scaled. ``RANDOM`` and ``ZERO`` are the alternatives.

A seed gives the same parameters with every compiler and platform, and
another seed other parameters for another start. The KANFit is left as it
is: :attr:`weights` does not change. Raises ``ValueError`` for bounds that
are not as many as the inputs, not finite, or crossed -- and in the forms
``KNOT`` and ``KNOTFREE``, whose ranges are part of the network, for other
ranges than those of :meth:`set_range`: see ``initial(seed)``.

Examples
--------
>>> R = pymcpp.KANFit(2, [(5, 7), (1, 7)])
>>> p0 = R.initial([0., 0.], [1., 1.])
>>> starts = [R.initial([0., 0.], [1., 1.], seed) for seed in range(10)]
)doc")
      .def(
          "initial", [](FIT const& self, unsigned long long const seed)
          { return self.initial(seed); }, py::arg("seed") = 0, R"doc(
Starting parameters for a fit over the ranges of the inputs of
:meth:`set_range` ([-1,1] by default).

In the forms ``RELU`` and ``RELU1``, as ``initial(xlower, xupper, seed)``
for these ranges. In the forms ``KNOT`` and ``KNOTFREE`` with
``options.INIT`` at ``GRID`` (default), the knots are uniform -- the
parameters of the gaps at zero -- and the values of an edge at its knots are
on a line across the range
of its input plus normal deviations of size ``options.INITA/4``: the slope
is of either sign and of magnitude between a half and one in the hidden
layers, whose values are kept within [-1,1], and between zero and one, over
``sqrt(n)`` for ``n`` inputs, in the output layer. The parameters returned
are those that ``options.SQUASH`` turns into these values.
)doc")
      .def("bounds", &FIT::bounds, R"doc(
Bounds of the parameters, ``(lower, upper)``, in the ordering of the
operands: -1 and 1 for the values of the edges of the hidden layers in the
forms ``KNOT`` and ``KNOTFREE`` with ``options.SQUASH`` at ``NONE``, within
which the nodes are within [-1,1]; infinite otherwise, the parameters being
free.
)doc")
      .def(
          "offsets", [](FIT const& self, size_t const l)
          { return self.offsets(l); }, py::arg("layer"), R"doc(
Positions among the operands of the first parameter of each kind in a
layer, followed by the position past the layer: ``[c, v, a, w, b, end]`` in
the forms ``RELU`` and ``RELU1`` -- where there is no ``w``, and the
positions of ``w`` and ``b`` are the same -- ``[values, end]`` in the form
``KNOT``, and ``[values, parameters of the gaps, end]`` in the form
``KNOTFREE``.
)doc")
      .def(
          "eval",
          [](FIT& self, std::vector<double> const& valin)
          {
            check_size(valin, self.nvar(), "eval");
            std::vector<double> valout(self.nout());
            self.eval(valin.data(), valout.data());
            return valout;
          },
          py::arg("valin"),
          "Outputs at the operands ``valin`` (inputs, then parameters).")
      .def(
          "grad",
          [](FIT& self, std::vector<double> const& valin)
          {
            check_size(valin, self.nvar(), "grad");
            std::vector<double> J(self.nout() * self.nvar());
            self.grad(valin.data(), J.data());
            std::vector<std::vector<double>> rows(self.nout());
            for (size_t k = 0; k < self.nout(); ++k)
              rows[k].assign(J.begin() + k * self.nvar(),
                             J.begin() + (k + 1) * self.nvar());
            return rows;
          },
          py::arg("valin"),
          "Jacobian of the outputs in the operands, one row per output.")
      .def(
          "tang",
          [](FIT& self, std::vector<double> const& valin,
             std::vector<double> const& dirin)
          {
            check_size(valin, self.nvar(), "tang");
            check_size(dirin, self.nvar(), "tang");
            std::vector<double> t(self.nout());
            self.tang(valin.data(), dirin.data(), t.data());
            return t;
          },
          py::arg("valin"), py::arg("dirin"),
          "Derivative of the outputs along the direction ``dirin``.")
      .def(
          "adj",
          [](FIT& self, std::vector<double> const& valin,
             std::vector<double> const& wout)
          {
            check_size(valin, self.nvar(), "adj");
            check_size(wout, self.nout(), "adj");
            std::vector<double> a(self.nvar());
            self.adj(valin.data(), wout.data(), a.data());
            return a;
          },
          py::arg("valin"), py::arg("wout"),
          "Gradient in the operands of the sum of the outputs weighted by "
          "``wout``.")
      .def_property_readonly("nin", &FIT::nin, "int: Number of network inputs.")
      .def_property_readonly("nout", &FIT::nout,
                             "int: Number of network outputs.")
      .def_property_readonly("nlay", &FIT::nlay, "int: Number of layers.")
      .def_property_readonly("nwei", &FIT::nwei,
                             "int: Number of edge parameters.")
      .def_property_readonly(
          "nvar", &FIT::nvar,
          "int: Number of operands: the inputs, then the parameters.")
      .def_property_readonly(
          "layers", [](FIT const& self) { return self.layers(); },
          "list of (int, int): Number of nodes and of terms of the edges of "
          "each layer.")
      .def_property_readonly(
          "form", [](FIT const& self) { return (FIT::FORM_TYPE)self.form(); },
          "KANFit.FORM_TYPE: Form of the structure.")
      .def_property_readonly(
          "xlower", [](FIT const& self) { return self.xlower(); },
          "list of float: Lower ends of the ranges of the inputs (set_range).")
      .def_property_readonly(
          "xupper", [](FIT const& self) { return self.xupper(); },
          "list of float: Upper ends of the ranges of the inputs (set_range).")
      .def_property_readonly("uid", &FIT::uid,
                             "int: Stamp of the structure, kept by its copies.")
      .def_property_readonly(
          "weights", [](FIT const& self) { return self.weights(); },
          "list of float: Parameters taken or read with the structure; empty "
          "if none.")
      .def_property_readonly(
          "dag", [](FIT& self) { return self.dag(); },
          py::return_value_policy::reference_internal,
          "FFGraph: Expression tree of the network in its inputs and "
          "parameters.")
      .def_property(
          "options", [](FIT& self) -> FIT::Options& { return self.options; },
          [](FIT& self, FIT::Options const& opt) { self.options = opt; },
          py::return_value_policy::reference_internal,
          "KANFit.Options: Options of the network.");

  pyFITOptions
      .def(py::init<>(),
           "Construct an option set initialized with the default values.")
      .def(py::init<FIT::Options const&>(), "Copy constructor.")
      .def(
          "reset", [](FIT::Options& self) { self.reset(); },
          "Reset to the default values.")
      .def_readwrite("RELU2ABS", &FIT::Options::RELU2ABS,
                     "bool: Write max(z,0) as (z+|z|)/2 in the expression "
                     "tree. Default: False.")
      .def_readwrite(
          "AUTODIFF", &FIT::Options::AUTODIFF,
          "int: Mode of the Jacobian: Options.B (default) or Options.F.")
      .def_readwrite("TANGENT", &FIT::Options::TANGENT,
                     "bool: Forward differentiation in a DAG inserts tangent "
                     "passes. Default: False.")
      .def_readwrite("ADJOINT", &FIT::Options::ADJOINT,
                     "bool: Backward differentiation in a DAG inserts adjoint "
                     "passes. Default: False.")
      .def_readwrite("CPMAX", &FIT::Options::CPMAX,
                     "int: Maximum rounds of constraint propagation.")
      .def_readwrite("CPTHRES", &FIT::Options::CPTHRES,
                     "float: Threshold for repeating constraint propagation.")
      .def_readwrite("CPINF", &FIT::Options::CPINF,
                     "float: Infinite value for unbounded variables in "
                     "constraint propagation.")
      .def_readwrite("INIT", &FIT::Options::INIT,
                     "int: Starting parameters given by KANFit.initial: "
                     "Options.GRID (default), "
                     "Options.RANDOM or Options.ZERO.")
      .def_readwrite("INITA", &FIT::Options::INITA,
                     "float: Size of the starting a with INIT at GRID: "
                     "deviation INITA/sqrt(n*R) for "
                     "an input of half-width one (form KNOT: the values start "
                     "off a line by "
                     "deviations of size INITA/4). At 0, the network starts "
                     "linear. Default: 1.")
      .def_readwrite("INITSAM", &FIT::Options::INITSAM,
                     "int: Number of points of the inputs, drawn uniformly "
                     "within their ranges, over "
                     "which the ranges of the nodes are taken with INIT at "
                     "GRID. Default: 1000.")
      .def_readwrite("SQUASH", &FIT::Options::SQUASH,
                     "int: Function from a parameter to the value of an edge "
                     "of a hidden layer at a "
                     "knot, in the forms KNOT and KNOTFREE: Options.TANH "
                     "(default), Options.CLIP or "
                     "Options.NONE.");

  py::enum_<FIT::Options::AD_TYPE>(pyFITOptions, "AD_TYPE")
      .value("F", FIT::Options::F, "Forward differentiation")
      .value("B", FIT::Options::B, "Backward differentiation")
      .export_values();

  py::enum_<FIT::Options::INIT_TYPE>(pyFITOptions, "INIT_TYPE")
      .value("GRID", FIT::Options::GRID,
             "Breakpoints on a uniform grid over the range of the input of "
             "each edge")
      .value("RANDOM", FIT::Options::RANDOM,
             "Every parameter uniform in +/-0.5")
      .value("ZERO", FIT::Options::ZERO, "Every parameter at zero")
      .export_values();

  py::enum_<FIT::Options::SQUASH_TYPE>(pyFITOptions, "SQUASH_TYPE")
      .value("TANH", FIT::Options::TANH,
             "tanh: values within [-1,1] for any parameter")
      .value("CLIP", FIT::Options::CLIP,
             "The parameter, brought back to [-1,1] where it is outside")
      .value("NONE", FIT::Options::NONE,
             "The parameter itself: values within [-1,1] for parameters within "
             "KANFit.bounds()")
      .export_values();

  py::class_<FFFIT, mc::FFOp> pyFFFIT(m, "FFKANFit", R"doc(
Kolmogorov-Arnold network whose edge parameters are variables, embedded as a
single external DAG operation.

FFKANFit inserts an :class:`KANFit` into a host :class:`FFGraph` DAG as one
node mapping the network inputs and parameters to its outputs. As
:class:`FFKAN`, it supports evaluation in float and validated arithmetics,
symbolic differentiation -- the Jacobian, or with ``KANFit.options.TANGENT``
and ``ADJOINT`` one forward or backward pass per sweep -- polyhedral
relaxation and reverse constraint propagation. The KANFit is copied into
the DAG, once per DAG, and returned by :attr:`KANFit`; options may be
changed after the insertion.

Examples
--------
>>> import pymcpp
>>> R = pymcpp.KANFit(1, [(2, 3), (1, 3)])
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(R.nin); W = DAG.add_vars(R.nwei)
>>> Y = pymcpp.FFKANFit()(X, W, R)
)doc");

  py::class_<OPT, std::shared_ptr<OPT>> pyOPT(pyFFFIT, "Options", R"doc(
Options controlling the relaxation of an FFKANFit operation; see
:class:`FFKAN.Options`.
)doc");

  pyFFFIT.def(py::init<>(), "Construct an unattached KANFit operation.")
      .def(
          "__call__",
          [](FFFIT& self, std::vector<mc::FFVar> const& vIn,
             std::vector<mc::FFVar> const& vWei, FIT* pFIT)
          {
            if (!pFIT || !pFIT->nout())
              throw std::runtime_error("FFKANFit.__call__: empty network");
            if (vIn.size() != pFIT->nin() || vWei.size() != pFIT->nwei())
              throw std::invalid_argument(
                  "FFKANFit.__call__: var and wei must have lengths kanfit.nin "
                  "and kanfit.nwei");
            return self(vIn, vWei, pFIT, FFFIT::COPY);
          },
          py::arg("var"), py::arg("wei"), py::arg("kanfit"), R"doc(
Insert the KANFit operation into the DAG and return all network outputs.

Parameters
----------
var : list of FFVar
    Network inputs (variables or constants); length ``kanfit.nin``.
wei : list of FFVar
    Edge parameters, in the ordering of the operands (variables, or
    constants for those that are not fitted); length ``kanfit.nwei``.
kanfit : KANFit
    Network structure; copied into the DAG.

Returns
-------
dep : list of FFVar
    The ``kanfit.nout`` network outputs.
)doc")
      .def(
          "__call__",
          [](FFFIT& self, unsigned const idep,
             std::vector<mc::FFVar> const& vIn,
             std::vector<mc::FFVar> const& vWei, FIT* pFIT)
          {
            if (!pFIT || !pFIT->nout())
              throw std::runtime_error("FFKANFit.__call__: empty network");
            if (vIn.size() != pFIT->nin() || vWei.size() != pFIT->nwei())
              throw std::invalid_argument(
                  "FFKANFit.__call__: var and wei must have lengths kanfit.nin "
                  "and kanfit.nwei");
            if (idep >= pFIT->nout())
              throw std::invalid_argument(
                  "FFKANFit.__call__: dep must be smaller than kanfit.nout");
            return self(idep, vIn, vWei, pFIT, FFFIT::COPY);
          },
          py::arg("dep"), py::arg("var"), py::arg("wei"), py::arg("kanfit"),
          "Insert the KANFit operation into the DAG and return output `dep` "
          "only.")
      .def_property_readonly(
          "name", [](FFFIT const& self) { return self.name(); },
          "str: Name of this operation as displayed in the DAG.")
      .def("__str__",
           [](FFFIT const& self)
           {
             std::ostringstream Oss;
             Oss << self;
             return Oss.str();
           })
      .def_property(
          "options", [](FFFIT& self) { return self.share_options(); },
          [](FFFIT& self, OPT const& opt) { self.home_options() = opt; },
          R"doc(
FFKANFit.Options: Options controlling the relaxation of the operation, as
for :attr:`FFKAN.options`.
)doc")
      .def_property_readonly(
          "KANFit", [](FFFIT& self) { return self.share_object(); },
          R"doc(
KANFit or None: The copy held by the DAG of the network inserted last,
None before the first call. Its options can be changed, e.g.
``Op.KANFit.options.ADJOINT = True``: the operations follow.
)doc")
      .def_property_readonly(
          "attached", [](FFFIT const& self) { return self.attached(); },
          "bool: Whether the object has inserted an operation in a DAG.");

  py::enum_<RELAX>(pyOPT, "RELAX_TYPE")
      .value("INT", RELAX::INT, "Interval bounds")
      .value("AUX", RELAX::AUX, "Auxiliary variable polyhedral relaxation")
      .value("MC", RELAX::MC, "McCormick relaxation with interval bounds")
      .value("SB", RELAX::SB, "Spectral bounds")
      .value("SCM", RELAX::SCM, "Sparse Chebyshev model relaxation")
      .value("PWCS", RELAX::PWCS, "Piecewise-constant superposition bounds")
      .value("PWLS", RELAX::PWLS, "Piecewise-linear superposition bounds")
      .export_values();

  py::class_<std::set<RELAX>>(m, "RELAX_FFKANFit", py::module_local(), R"doc(
Set of relaxation strategies for FFKANFit operations; see
:class:`RELAX_FFKAN`.
)doc")
      .def(py::init<>())
      .def("add", [](std::set<RELAX>& s, RELAX const& k) { s.insert(k); })
      .def("discard", [](std::set<RELAX>& s, RELAX const& k) { s.erase(k); })
      .def("__contains__",
           [](std::set<RELAX>& s, RELAX const& k) { return s.count(k) > 0; })
      .def("__len__", [](std::set<RELAX>& s) { return s.size(); })
      .def(
          "__iter__", [](std::set<RELAX>& s)
          { return py::make_iterator(s.begin(), s.end()); },
          py::keep_alive<0, 1>());

  pyOPT.def(py::init<>())
      .def(py::init<OPT const&>())
      .def("reset", [](OPT& self) { self.reset(); })
      .def_property(
          "RELAX", [](OPT& self) -> std::set<RELAX>& { return self.RELAX; },
          [](OPT& self, py::object const& val)
          {
            if (py::isinstance<std::set<RELAX>>(val))
            {
              self.RELAX = val.cast<std::set<RELAX> const&>();
              return;
            }
            if (py::isinstance<py::iterable>(val))
            {
              self.RELAX.clear();
              for (auto item : val) self.RELAX.insert(item.cast<RELAX>());
              return;
            }
            throw py::type_error(
                "RELAX: expected an iterable of RELAX_TYPE values");
          },
          "RELAX_FFKANFit: Relaxation strategies of the operation. Default is "
          "{MC}.")
      .def_readwrite("POLDEF", &OPT::POLDEF)
      .def_readwrite("POLIMG", &OPT::POLIMG)
      .def_readwrite("SBLIN", &OPT::SBLIN)
      .def_readwrite("SBSEED", &OPT::SBSEED)
      .def_readwrite("SCMODORD", &OPT::SCMODORD)
      .def_readwrite("SCBERNORD", &OPT::SCBERNORD)
      .def_readwrite("SCMODEL", &OPT::SCMODEL)
      .def_readwrite("PWCDIV", &OPT::PWCDIV)
      .def_readwrite("PWCREL", &OPT::PWCREL)
      .def_readwrite("PWCSLOPE", &OPT::PWCSLOPE)
      .def_readwrite("PWCSHADOW", &OPT::PWCSHADOW)
      .def_readwrite("PWCSUP", &OPT::PWCSUP)
      .def_readwrite("PWLINI", &OPT::PWLINI)
      .def_readwrite("PWLMAX", &OPT::PWLMAX)
      .def_readwrite("PWLREL", &OPT::PWLREL)
      .def_readwrite("PWLSHADOW", &OPT::PWLSHADOW)
      .def_readwrite("PWLSUP", &OPT::PWLSUP);
}
