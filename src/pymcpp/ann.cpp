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

#include "ann.hpp"

namespace py = pybind11;

// Tells pybind11 to not copy this std::set, but wrap it directly
PYBIND11_MAKE_OPAQUE(std::set<mc::FFANN<I>::Options::RELAX_TYPE>);

void
mc_ann(py::module_& m)
{
  py::class_<mc::ANN<I>, std::shared_ptr<mc::ANN<I>>> pyANN(m, "ANN", R"doc(
Trained multilayer perceptron (dense feed-forward network) for evaluation and relaxation.

An ``ANN`` object stores the weights, biases and activation functions of a
trained feedforward neural network and builds an internal :class:`FFGraph`
expression tree of the network, in which each neuron pre-activation is a
single :class:`FFLin` node. The network can then be evaluated in any MC++
arithmetic (float, Interval, McCormick, Specbnd, sparse Chebyshev models,
superposition models, polyhedral relaxation), differentiated, and
tightened by interval constraint propagation.

The network data can be populated in two ways:

- :meth:`read_data` imports a trained network from an ONNX file, as
  exported by PyTorch (``torch.onnx.export``), scikit-learn (skl2onnx),
  Keras (tf2onnx) and others, from a dictionary saved by ``torch.save``,
  or from a TorchScript file
  (``torch.jit.script(model).save("model.pt")``) where pymcpp was built
  with Torch;
- :meth:`set_data`/:meth:`append_data` supply the layers explicitly, one
  weight matrix per layer where each neuron row reads
  ``[bias, w_1, ..., w_n]`` with one weight per neuron of the previous
  layer.

By itself an ``ANN`` is not part of any user DAG; embed it into a host DAG
as a single node with :class:`FFANN`.

Examples
--------
>>> import pymcpp
>>> NN = pymcpp.ANN()
>>> NN.nin, NN.nout, NN.nhid   # empty network so far
(0, 0, 0)
>>> NN.set_data([([[0., 1., 1.], [0., 1., -1.]], pymcpp.ANN.RELU),
...              ([[0., 1., 1.]], pymcpp.ANN.LINEAR)])
>>> NN.nin, NN.nout, NN.nhid   # 2 inputs, 1 output, 1 hidden layer
(2, 1, 1)
)doc");

  py::enum_<mc::ANN<I>::ACTIV_TYPE>(pyANN, "ACTIV_TYPE")
      .value("LINEAR", mc::ANN<I>::ACTIV_TYPE::LINEAR,
             "Linear (identity) activation function")
      .value("RELU", mc::ANN<I>::ACTIV_TYPE::RELU,
             "ReLU activation function max(x, 0)")
      .value("TANH", mc::ANN<I>::ACTIV_TYPE::TANH, "Tanh activation function")
      .value("SIGMOID", mc::ANN<I>::ACTIV_TYPE::SIGMOID,
             "Sigmoid activation function 1/(1+exp(-x))")
      .export_values();

  py::class_<mc::ANN<I>::Options> pyANNOptions(pyANN, "Options", R"doc(
Options controlling how an ANN is expressed and evaluated.

Set the fields on the :attr:`ANN.options` attribute of an existing
network, e.g. ``NN.options.RELU2ABS = True``.
)doc");  //, py::module_local() );

  pyANN
      .def(py::init<>(), R"doc(
Construct an empty ANN; populate it with read_data, set_data or
append_data.
)doc")
      .def_readwrite("options", &mc::ANN<I>::options, R"doc(
ANN.Options: Options controlling how the network is expressed and
evaluated.
)doc")
      .def(
          "reset_data", [](mc::ANN<I>& self) { self.reset_data(); },
          R"doc(
Discard all stored layers, resetting the network to an empty state.
)doc")
      .def(
          "set_data",
          [](mc::ANN<I>& self,
             std::vector<
                 std::pair<std::vector<std::vector<double>>, int>> const& ann)
          { self.set_data(ann); },
          py::arg("ann"), R"doc(
Set the complete network data, replacing any previously stored layers.

Parameters
----------
ann : list of tuple of (list of list of float, int)
    One tuple per layer (hidden layers first, output layer last). The
    first tuple element is the layer's weight matrix with one row per
    neuron, each row reading ``[bias, w_1, ..., w_n]`` where ``n`` is the
    number of neurons in the previous layer (or network inputs for the
    first layer). The second element is the activation applied to every
    neuron of the layer (a value of :class:`ANN.ACTIV_TYPE`). Weights
    with magnitude below ``options.ZEROTOL`` are zeroed out.
)doc")
      .def(
          "set_data",
          [](mc::ANN<I>& self, mc::NETIO::Dict const& dict)
          {
            std::string msg;
            if (!self.set_data(dict, &msg))
              throw std::invalid_argument("ANN.set_data: " + msg);
          },
          py::arg("dict"), R"doc(
Set the network from a dictionary read by :meth:`NETIO.read_dict` (type
``"ANNmodel"``): the file is then read once, where its type, sizes or
scalings are also wanted. The min-max scalings of the dictionary are folded
into the first and last layers, as by :meth:`read_data`.

Parameters
----------
dict : NETIO.Dict
    The network read.

Raises
------
ValueError
    If the dictionary holds anything else than a dense network. The ANN is
    then left as it was.
)doc")
      .def(
          "append_data",
          [](mc::ANN<I>& self, std::vector<std::vector<double>> const& layer,
             int const activ, bool const reset)
          { self.append_data(layer, activ, reset); },
          py::arg("layer"),
          py::arg_v("activ", mc::ANN<I>::LINEAR, "ANN.ACTIV_TYPE.LINEAR"),
          py::arg("reset") = false, R"doc(
Append a multi-neuron layer to the network data.

Parameters
----------
layer : list of list of float
    Weight matrix of the layer, one row per neuron; each row reads
    ``[bias, w_1, ..., w_n]`` with one weight per neuron of the previous
    layer (or network input for the first layer).
activ : ANN.ACTIV_TYPE, optional
    Activation function applied to every neuron of the layer. Default is
    LINEAR.
reset : bool, optional
    Whether to discard all previously stored layers first. Default is
    False.
)doc")
      .def(
          "append_data",
          [](mc::ANN<I>& self, std::vector<double> const& layer,
             int const activ, bool const reset)
          { self.append_data(layer, activ, reset); },
          py::arg("layer"),
          py::arg_v("activ", mc::ANN<I>::LINEAR, "ANN.ACTIV_TYPE.LINEAR"),
          py::arg("reset") = false, R"doc(
Append a single-neuron layer to the network data.

Same as the multi-neuron overload for a layer with exactly one neuron.

Parameters
----------
layer : list of float
    Weight row ``[bias, w_1, ..., w_n]`` of the single neuron.
activ : ANN.ACTIV_TYPE, optional
    Activation function of the neuron. Default is LINEAR.
reset : bool, optional
    Whether to discard all previously stored layers first. Default is
    False.
)doc")
      .def(
          "read_data",
          [](mc::ANN<I>& self, std::string const& filename, bool const disp)
          {
            if (!self.read_data(filename, disp))
              throw std::runtime_error(
                  "ANN.read_data: failed to load network data from " +
                  filename +
                  " (call with disp=True for the reason; a TorchScript file "
                  "needs pymcpp compiled with Torch support)");
          },
          py::arg("filename"), py::arg("disp") = false, R"doc(
Load the network data from an ONNX file, a dictionary saved by torch.save,
or a TorchScript file.

Reads the weights, biases and activation functions of a feedforward
network: from an ONNX file (name ending with ``.onnx``) -- a chain of dense
layers (Gemm, or MatMul and Add, with BatchNormalization folded in) and
Relu, Tanh or Sigmoid activations -- with no other library; from a
dictionary saved with ``torch.save`` -- entries ``model_type``
(``"ANNmodel"`` or ``"ANN"``), ``config``, ``state_dict`` (tensors
``layers.l.weight`` and ``layers.l.bias``) and ``normalization``, whose
min-max scalings are folded into the first and last layers so that the
network maps the raw inputs to the raw outputs -- with no other library
either; or from a
network saved with PyTorch (``torch.jit.script(model).save(...)``), whose
attribute ``net`` is a Sequential of Linear layers and ReLU, Tanh or
Sigmoid activations, where pymcpp was built with Torch. The supported
activations are ReLU, Tanh, Sigmoid and Linear.

Parameters
----------
filename : str
    Path to the ONNX (.onnx), dictionary or TorchScript (.pt) file.
disp : bool, optional
    Whether to print information about the loaded modules and tensors.
    Default is False.

Raises
------
RuntimeError
    If the file cannot be read or holds anything else than such a
    network, or if a TorchScript file is read by pymcpp compiled without
    Torch support. The ANN is then left as it was.
)doc")
      .def_property_readonly(
          "dag", [](mc::ANN<I>& self) { return self.dag(); },
          py::return_value_policy::reference_internal, R"doc(
FFGraph: Internal DAG expressing the network, with inputs named "X" and
outputs named "Y". Built (or refreshed) on access.
)doc")
      .def_property_readonly(
          "data", [](mc::ANN<I> const& self) { return self.data(); },
          R"doc(
list of tuple of (list of list of float, int): Copy of the layers, in the
form of :meth:`set_data`; :meth:`ANNFit.set_data` takes them, with the
weights, as the starting point of a training.
)doc")
      .def_property_readonly(
          "nin", [](mc::ANN<I> const& self) { return self.nin(); },
          py::return_value_policy::reference_internal, R"doc(
int: Number of network inputs.
)doc")
      .def_property_readonly(
          "varin", [](mc::ANN<I>& self) { return self.varin(); },
          py::return_value_policy::reference_internal, R"doc(
list of FFVar: Input variables of the internal DAG.
)doc")
      .def_property_readonly(
          "nout", [](mc::ANN<I> const& self) { return self.nout(); },
          py::return_value_policy::reference_internal, R"doc(
int: Number of network outputs.
)doc")
      .def_property_readonly(
          "varout", [](mc::ANN<I>& self) { return self.varout(); },
          py::return_value_policy::reference_internal, R"doc(
list of FFVar: Output variables of the internal DAG.
)doc")
      .def_property_readonly(
          "nhid", [](mc::ANN<I> const& self) { return self.nhid(); },
          py::return_value_policy::reference_internal, R"doc(
int: Number of hidden layers.
)doc");

  pyANNOptions
      .def(py::init<>(), R"doc(
Construct an option set initialized with the default values.
)doc")
      .def(py::init<mc::ANN<I>::Options const&>(), R"doc(
Copy constructor.
)doc")
      .def(
          "reset", [](mc::ANN<I>::Options& self) { self.reset(); },
          R"doc(
Reset all options to their default values.
)doc")
      .def_readwrite("EVALTORCH", &mc::ANN<I>::Options::EVALTORCH,
                     "bool: Whether to evaluate the network in floating-point "
                     "arithmetic using Torch instead of the internal "
                     "expression tree (only effective when the data was "
                     "loaded from a TorchScript file). Default is False.")
      .def_readwrite("ZEROTOL", &mc::ANN<I>::Options::ZEROTOL,
                     "float: Threshold below which network weights are "
                     "treated as zero. Default is DBL_EPSILON.")
      .def_readwrite("RELU2ABS", &mc::ANN<I>::Options::RELU2ABS,
                     "bool: Whether to express ReLU activations via abs, i.e. "
                     "(x+|x|)/2 (True), or via max(x,0) (False). Default is "
                     "False.")
      .def_readwrite("SIG2EXP", &mc::ANN<I>::Options::SIG2EXP,
                     "bool: Whether to express sigmoid activations via exp, "
                     "i.e. 1/(1+exp(-x)) (True), or via tanh (False). Default "
                     "is False.")
      .def_readwrite("AUTODIFF", &mc::ANN<I>::Options::AUTODIFF,
                     "ANN.Options.AD_TYPE: Whether to apply forward (F) or "
                     "backward (B) automatic differentiation when computing "
                     "network gradients. Default is F.")
      .def_readwrite("TANGENT", &mc::ANN<I>::Options::TANGENT,
                     "bool: Whether the forward symbolic differentiation of "
                     "the network in a DAG inserts its directional derivative "
                     "along the tangents of its inputs, evaluated in one "
                     "forward pass (True), or its whole Jacobian (False). The "
                     "Jacobian is still used where it is estimated to be the "
                     "cheaper for the sizes of the network and the number of "
                     "sweeps through it. Default is False.")
      .def_readwrite("ADJOINT", &mc::ANN<I>::Options::ADJOINT,
                     "bool: Whether the backward symbolic differentiation of "
                     "the network in a DAG inserts the product of its "
                     "transposed Jacobian with the adjoints of its outputs, "
                     "evaluated in one backward pass (True), or its whole "
                     "Jacobian (False). The Jacobian is still used where it is "
                     "estimated to be the cheaper for the sizes of the network "
                     "and the number of sweeps through it. Default is False.")
      .def_readwrite("CPMAX", &mc::ANN<I>::Options::CPMAX,
                     "int: Maximum rounds of interval constraint propagation "
                     "in reverse evaluation. Default is 1.")
      .def_readwrite(
          "CPTHRES", &mc::ANN<I>::Options::CPTHRES,
          "float: Threshold for repeating constraint propagation (minimum "
          "relative reduction in any variable). Default is 1e4*DBL_EPSILON.")
      .def_readwrite("CPINF", &mc::ANN<I>::Options::CPINF,
                     "float: Value used as infinity for unbounded variables "
                     "in constraint propagation. Default is 1e30.");

  py::enum_<mc::ANN<I>::Options::AD_TYPE>(pyANNOptions, "AD_TYPE")
      .value("F", mc::ANN<I>::Options::AD_TYPE::F, "Forward differentiation")
      .value("B", mc::ANN<I>::Options::AD_TYPE::B, "Backward differentiation")
      .export_values();

  py::class_<mc::FFANN<I>, mc::FFOp> pyFFANN(m, "FFANN", R"doc(
Multilayer perceptron embedded as a single external DAG operation.

FFANN inserts a trained :class:`ANN` into a host :class:`FFGraph` DAG as
one vector-valued node mapping the network inputs to its outputs. The
resulting dependents can be combined with any other DAG expressions and
support the full DAG workflow: evaluation in float and validated
arithmetics (Interval, McCormick, Specbnd, sparse Chebyshev models,
superposition models), symbolic differentiation (fdiff/bdiff, which
inserts a companion gradient operation), polyhedral relaxation, and
reverse interval constraint propagation.

The relaxation strategy used when constructing polyhedral cuts for the
network node is selected through :attr:`options` (field ``RELAX``).

The ANN object passed to ``__call__`` is copied into the DAG, once per
DAG: every operation on that network in that DAG -- on whichever
variables, and the gradient operations that differentiation inserts --
shares the copy, which :attr:`ANN` returns. Later modifications of the
original network do not affect the DAG; a network modified with
``set_data`` or ``append_data`` and passed again is inserted as another
operation, with a copy of its own.

Options can be changed after the insertion, and the operations follow:
the relaxation options through :attr:`options`, the options of the
network in the DAG through ``ANN.options``.

Examples
--------
>>> import pymcpp
>>> NN = pymcpp.ANN()
>>> NN.set_data([([[0., 1., 1.], [0., 1., -1.]], pymcpp.ANN.RELU),
...              ([[0., 1., 1.]], pymcpp.ANN.LINEAR)])
>>> DAG = pymcpp.FFGraph()
>>> X = DAG.add_vars(NN.nin)
>>> OpNN = pymcpp.FFANN()
>>> F = OpNN(X, NN)           # list with the network outputs
>>> DAG.eval(F, X, [1.0, 0.5])
[2.0]
>>> DAG.eval(F, X, [pymcpp.Interval(-1, 1)] * 2)  # bound
[[  0.0000000000000000e+00 :  4.0000000000000000e+00 ]]
)doc");

  py::class_<mc::FFANN<I>::Options, std::shared_ptr<mc::FFANN<I>::Options>>
      pyFFANNOptions(pyFFANN, "Options", R"doc(
Options controlling the relaxation of an FFANN operation.

The field ``RELAX`` selects one or more relaxation strategies used when
building polyhedral cuts for the network node; the remaining fields tune
the individual strategies. Set the fields on the :attr:`FFANN.options`
attribute, e.g. ``OpNN.options.RELAX = {OpNN.Options.INT}``, before or
after the operation is inserted in a DAG.
)doc");

  pyFFANN
      .def(py::init<>(), R"doc(
Construct an unattached ANN operation.

Call the resulting object with DAG variables and an :class:`ANN` to
insert the operation into a DAG.
)doc")
      .def(py::init<mc::FFANN<I> const&>(), R"doc(
Copy constructor.
)doc")
      .def(
          "__call__",
          [](mc::FFANN<I>& self, std::vector<mc::FFVar> const& vVar,
             mc::ANN<I>* pMLP)
          {
            if (!pMLP || !pMLP->nin())
              throw std::runtime_error(
                  "FFANN.__call__: empty network (populate the ANN with "
                  "read_data, set_data or append_data first)");
            if (vVar.size() != pMLP->nin())
              throw std::invalid_argument(
                  "FFANN.__call__: var must have length ann.nin");
            return self(vVar, pMLP, mc::FFANN<I>::COPY);
          },
          py::return_value_policy::reference_internal, py::arg("var"),
          py::arg("ann"), R"doc(
Insert the ANN operation into the DAG and return all network outputs.

A single external operation node is added to the DAG that the variables
in `var` belong to; the network `ann` is deep-copied into the DAG.

Parameters
----------
var : list of FFVar
    Network input variables; the length must equal ``ann.nin``, and all
    variables must belong to the same DAG.
ann : ANN
    Trained network to embed; copied into the DAG.

Returns
-------
dep : list of FFVar
    Dependent DAG variables of the ``ann.nout`` network outputs.

Raises
------
RuntimeError
    If `ann` is empty (no layers loaded).
ValueError
    If the length of `var` differs from ``ann.nin``.
)doc")
      .def(
          "__call__",
          [](mc::FFANN<I>& self, unsigned const idep,
             std::vector<mc::FFVar> const& vVar, mc::ANN<I>* pMLP)
          {
            if (!pMLP || !pMLP->nin())
              throw std::runtime_error(
                  "FFANN.__call__: empty network (populate the ANN with "
                  "read_data, set_data or append_data first)");
            if (vVar.size() != pMLP->nin())
              throw std::invalid_argument(
                  "FFANN.__call__: var must have length ann.nin");
            if (idep >= pMLP->nout())
              throw std::invalid_argument(
                  "FFANN.__call__: dep must be smaller than ann.nout");
            return self(idep, vVar, pMLP, mc::FFANN<I>::COPY);
          },
          py::return_value_policy::reference_internal, py::arg("dep"),
          py::arg("var"), py::arg("ann"), R"doc(
Insert the ANN operation into the DAG and return output `dep` only.

Same as the first overload but returns the single network output with
index `dep` instead of the full list.

Parameters
----------
dep : int
    Index of the network output to return (0 <= dep < ``ann.nout``).
var : list of FFVar
    Network input variables; the length must equal ``ann.nin``.
ann : ANN
    Trained network to embed; copied into the DAG.

Returns
-------
dep : FFVar
    Dependent DAG variable of network output `dep`.

Raises
------
RuntimeError
    If `ann` is empty (no layers loaded).
ValueError
    If the length of `var` differs from ``ann.nin``, or if `dep` is
    not smaller than ``ann.nout``.
)doc")
      .def_property_readonly(
          "name", [](mc::FFANN<I> const& self) { return self.name(); },
          py::return_value_policy::reference_internal, R"doc(
str: Name of this operation as displayed in the DAG.
)doc")
      .def("__str__",
           [](mc::FFANN<I> const& self)
           {
             std::ostringstream Oss;
             Oss << self;
             return Oss.str();
           })
      .def("__repr__",
           [](mc::FFANN<I> const& self)
           {
             std::ostringstream Oss;
             Oss << self;
             return Oss.str();
           })
      .def_property(
          "options", [](mc::FFANN<I>& self) { return self.share_options(); },
          [](mc::FFANN<I>& self, mc::FFANN<I>::Options const& opt)
          { self.home_options() = opt; },
          R"doc(
FFANN.Options: Options controlling the relaxation of the network node.

Before the first call, the options that the operations inserted through
this object will have. After a call, the options of the network inserted
last, in its DAG: they are shared by every operation on that network in
that DAG, the gradient operations included, and a change takes effect at
the next relaxation. (A network that another FFANN object inserted first
in the DAG keeps the options of that object; they are the ones returned
here.)
)doc")
      .def_property_readonly(
          "map", [](mc::FFANN<I>& self) { return self.share_object(); },
          R"doc(
ANN or None: The network of the operation in the DAG, as :attr:`ANN` --
the name that every operation on a network has for it.
)doc")
      .def_property_readonly(
          "ANN", [](mc::FFANN<I>& self) { return self.share_object(); },
          R"doc(
ANN or None: The copy held by the DAG of the network inserted last, None
before the first call.

The copy is shared by every operation on that network in that DAG. Its
options can be changed, e.g. ``OpNN.ANN.options.TANGENT = True``: the
operations follow at their next evaluation or differentiation. Should its
weights be changed (``set_data``, ``append_data``), the operations on it
follow too, and the original network passed again is inserted as another
operation, with a copy of its own.
)doc")
      .def_property_readonly(
          "attached", [](mc::FFANN<I> const& self) { return self.attached(); },
          R"doc(
bool: Whether the object has inserted an operation in a DAG.
)doc");

  py::enum_<mc::FFANN<I>::Options::RELAX_TYPE>(pyFFANNOptions, "RELAX_TYPE")
      .value("INT", mc::FFANN<I>::Options::RELAX_TYPE::INT, "Interval bounds")
      .value("AUX", mc::FFANN<I>::Options::RELAX_TYPE::AUX,
             "Auxiliary variable polyhedral relaxation")
      .value("MC", mc::FFANN<I>::Options::RELAX_TYPE::MC,
             "McCormick relaxation with interval bounds")
      .value("SB", mc::FFANN<I>::Options::RELAX_TYPE::SB, "Spectral bounds")
      .value("SCM", mc::FFANN<I>::Options::RELAX_TYPE::SCM,
             "Sparse Chebyshev model relaxation")
      .value("PWCS", mc::FFANN<I>::Options::RELAX_TYPE::PWCS,
             "Piecewise-constant superposition bounds")
      .value("PWLS", mc::FFANN<I>::Options::RELAX_TYPE::PWLS,
             "Piecewise-linear superposition bounds")
      .export_values();

  py::class_<std::set<mc::FFANN<I>::Options::RELAX_TYPE>>(m, "RELAX_FFANN",
                                                          py::module_local(),
                                                          R"doc(
Set of relaxation strategies for FFANN operations.

A mutable, set-like container of :class:`FFANN.Options.RELAX_TYPE` values
backing the ``RELAX`` field of :class:`FFANN.Options`. Supports ``add``,
``remove``, ``discard``, membership tests, iteration and ``len``. The
``RELAX`` field can also be assigned directly from a Python set, list or
tuple of RELAX_TYPE values.
)doc")
      .def(py::init<>(), R"doc(
Construct an empty set of relaxation strategies.
)doc")
      .def(
          "add",
          [](std::set<mc::FFANN<I>::Options::RELAX_TYPE>& s,
             mc::FFANN<I>::Options::RELAX_TYPE const& k) { s.insert(k); },
          py::arg("value"), R"doc(
Add a relaxation strategy to the set; no effect if already present.
)doc")
      .def(
          "remove",
          [](std::set<mc::FFANN<I>::Options::RELAX_TYPE>& s,
             mc::FFANN<I>::Options::RELAX_TYPE const& k)
          {
            if (s.find(k) == s.end()) throw py::key_error();
            s.erase(k);
          },
          py::arg("value"), R"doc(
Remove a relaxation strategy from the set; raises KeyError if absent.
)doc")
      .def(
          "discard",
          [](std::set<mc::FFANN<I>::Options::RELAX_TYPE>& s,
             mc::FFANN<I>::Options::RELAX_TYPE const& k) { s.erase(k); },
          py::arg("value"), R"doc(
Remove a relaxation strategy from the set if present.
)doc")
      .def("__contains__", [](std::set<mc::FFANN<I>::Options::RELAX_TYPE>& s,
                              mc::FFANN<I>::Options::RELAX_TYPE const& k)
           { return s.find(k) != s.end(); })
      .def("__len__", [](std::set<mc::FFANN<I>::Options::RELAX_TYPE>& s)
           { return s.size(); })
      .def(
          "__iter__", [](std::set<mc::FFANN<I>::Options::RELAX_TYPE>& s)
          { return py::make_iterator(s.begin(), s.end()); },
          py::keep_alive<0, 1>())
      .def("__repr__",
           [](std::set<mc::FFANN<I>::Options::RELAX_TYPE>& s)
           {
             std::ostringstream oss;
             oss << "{";
             bool first = true;
             for (auto const& v : s)
             {
               if (!first) oss << ", ";
               switch (v)
               {
                 case mc::FFANN<I>::Options::RELAX_TYPE::INT:
                   oss << "INT";
                   break;
                 case mc::FFANN<I>::Options::RELAX_TYPE::AUX:
                   oss << "AUX";
                   break;
                 case mc::FFANN<I>::Options::RELAX_TYPE::MC:
                   oss << "MC";
                   break;
                 case mc::FFANN<I>::Options::RELAX_TYPE::SB:
                   oss << "SB";
                   break;
                 case mc::FFANN<I>::Options::RELAX_TYPE::SCM:
                   oss << "SCM";
                   break;
                 case mc::FFANN<I>::Options::RELAX_TYPE::PWCS:
                   oss << "PWCS";
                   break;
                 case mc::FFANN<I>::Options::RELAX_TYPE::PWLS:
                   oss << "PWLS";
                   break;
               }
               first = false;
             }
             oss << "}";
             return oss.str();
           });

  pyFFANNOptions
      .def(py::init<>(), R"doc(
Construct an option set initialized with the default values.
)doc")
      .def(py::init<mc::FFANN<I>::Options const&>(), R"doc(
Copy constructor.
)doc")
      .def(
          "reset", [](mc::FFANN<I>::Options& self) { self.reset(); },
          R"doc(
Reset all options to their default values.
)doc")
      .def_property(
          "RELAX",
          [](mc::FFANN<I>::Options& self)
              -> std::set<mc::FFANN<I>::Options::RELAX_TYPE>&
          { return self.RELAX; },
          [](mc::FFANN<I>::Options& self, py::object const& val)
          {
            // 1. Optimized path: Assignment from another RELAX_FFANN (C++ copy)
            if (py::isinstance<std::set<mc::FFANN<I>::Options::RELAX_TYPE>>(
                    val))
            {
              self.RELAX = val.cast<
                  std::set<mc::FFANN<I>::Options::RELAX_TYPE> const&>();
              return;
            }
            // 2. Flexible path: Assignment from Python set/list/tuple
            else if (py::isinstance<py::iterable>(val))
            {
              self.RELAX.clear();
              for (auto item : val)
                // Cast items to the Enum type and insert
                self.RELAX.insert(
                    item.cast<mc::FFANN<I>::Options::RELAX_TYPE>());
              return;
            }
            throw py::type_error(
                "Cannot assign to RELAX: Expected RELAX_FFANN or iterable of "
                "RELAX_TYPE enums");
          },
          R"doc(
RELAX_FFANN: Relaxation strategies applied when building polyhedral cuts
for the network node; any iterable of FFANN.Options.RELAX_TYPE values may
be assigned. Default is {MC}.
)doc")
      .def_readwrite("POLDEF", &mc::FFANN<I>::Options::POLDEF,
                     "bool: Whether the polyhedral relaxation options default "
                     "to those of the parent polyhedral relaxation "
                     "environment instead of the POLIMG field. Default is "
                     "True.")
      .def_readwrite("POLIMG", &mc::FFANN<I>::Options::POLIMG,
                     "PolImg.Options: Options for the internal polyhedral "
                     "relaxation environment (used when POLDEF is False).")
      .def_readwrite("SBLIN", &mc::FFANN<I>::Options::SBLIN,
                     "int: Number of linearization points of the spectral "
                     "bound relaxation. Default is 0, meaning 2*NIN+1 "
                     "points.")
      .def_readwrite(
          "SBSEED", &mc::FFANN<I>::Options::SBSEED,
          "int: Random number generator seed for the Latin hypercube sampler "
          "placing the linearization points of the spectral bound relaxation. "
          "Default is 42.")
      .def_readwrite("SCMODORD", &mc::FFANN<I>::Options::SCMODORD,
                     "int: Maximal degree of the sparse Chebyshev model "
                     "relaxation. Default is 3.")
      .def_readwrite(
          "SCBERNORD", &mc::FFANN<I>::Options::SCBERNORD,
          "int: Degree of the Bernstein basis conversion in the sparse "
          "Chebyshev model relaxation. Default is 0, meaning same as "
          "SCMODORD.")
      .def_readwrite("SCMODEL", &mc::FFANN<I>::Options::SCMODEL,
                     "SCModel.Options: Options for the sparse Chebyshev model "
                     "environment.")
      .def_readwrite("PWCDIV", &mc::FFANN<I>::Options::PWCDIV,
                     "int: Equipartition size in the piecewise-constant "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWCREL", &mc::FFANN<I>::Options::PWCREL,
                     "int: Representation of piecewise-constant univariates - "
                     "0: continuous relaxation; 1: binary encoding. Default "
                     "is 0.")
      .def_readwrite("PWCSLOPE", &mc::FFANN<I>::Options::PWCSLOPE,
                     "bool: Whether to append cuts from slopes in the "
                     "piecewise-constant superposition model relaxation. "
                     "Default is True.")
      .def_readwrite(
          "PWCSHADOW", &mc::FFANN<I>::Options::PWCSHADOW,
          "bool: Whether to append cuts from shadow estimators in the "
          "piecewise-constant superposition model relaxation. Default is "
          "True.")
      .def_readwrite("PWCSUP", &mc::FFANN<I>::Options::PWCSUP,
                     "PWCSModel.Options: Options for the superposition model "
                     "with piecewise-constant univariate estimators.")
      .def_readwrite("PWLINI", &mc::FFANN<I>::Options::PWLINI,
                     "int: Initial partition size in the piecewise-linear "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite("PWLMAX", &mc::FFANN<I>::Options::PWLMAX,
                     "int: Maximal partition size in the piecewise-linear "
                     "superposition model relaxation. Default is 16.")
      .def_readwrite(
          "PWLREL", &mc::FFANN<I>::Options::PWLREL,
          "int: Representation of piecewise-linear univariates - 0: "
          "continuous relaxation; 1: binary encoding; 2: SOS2 encoding. "
          "Default is 0.")
      .def_readwrite(
          "PWLSHADOW", &mc::FFANN<I>::Options::PWLSHADOW,
          "bool: Whether to append cuts from shadow estimators in the "
          "piecewise-linear superposition model relaxation. Default is True.")
      .def_readwrite("PWLSUP", &mc::FFANN<I>::Options::PWLSUP,
                     "PWLSModel.Options: Options for the superposition model "
                     "with adaptive piecewise-linear univariate estimators.");
}
