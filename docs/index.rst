PyMC++
======

PyMC++ (``pymcpp``) is the Python interface to `MC++
<https://github.com/omega-icl/mcpp>`_, a C++ library for constructing,
manipulating and bounding factorable functions. It provides:

- **Expression DAGs** (``FFGraph``, ``FFVar``): build computational graphs of
  factorable functions, evaluate them and differentiate them symbolically
  (forward and backward automatic differentiation).
- **Set arithmetics** for rigorous bounding: intervals (``Interval``),
  McCormick relaxations (``McCormick``), dense and sparse Taylor/Chebyshev
  models (``TModel``, ``CModel``, ``SCModel``), spectral bounds (``Specbnd``),
  interval superposition models and polyhedral relaxations (``PolImg``).
- **Machine-learning models in DAGs**: multilayer perceptrons (``ANN``,
  ``FFANN``), read from ONNX or PyTorch files, and Kolmogorov-Arnold networks
  with piecewise-linear edges (``KAN``, ``FFKAN``), for evaluation,
  differentiation and bounding; the same networks with their weights as
  variables (``ANNFit``, ``FFANNFit``, ``KANFit``, ``FFKANFit``), for training.

Why PyMC++
----------

Deterministic global optimization, reachability analysis of dynamic systems and
rigorous model validation all rest on the same primitive: given a factorable
function and a host set for its variables, produce a guaranteed enclosure of its
range, or a convex relaxation a solver can minimize. These are neither point
evaluations nor derivatives but set-valued computations, propagated operation by
operation through the expression, each step carrying a correctness guarantee.

Automatic-differentiation tools and modelling languages build expression graphs
and differentiate them efficiently, but none of them propagates set-valued
information. The libraries that do are specialized to one arithmetic apiece, and
the global optimization solvers that construct relaxations keep them inside
their own branch-and-bound loop, where a user cannot call them on an arbitrary
expression. PyMC++ exposes several such arithmetics over one shared expression
graph, composable and extensible, from Python.

It is intended for researchers and practitioners in global and robust
optimization, optimal control and estimation, reachability and verification, and
anyone who needs guaranteed bounds rather than sampled ones -- including on
models that embed trained neural networks. MC++ has underpinned this kind of
work for over a decade: `MAiNGO
<https://git.rwth-aachen.de/avt-svt/public/maingo>`_ is built on it and `Pyomo
<https://pyomo.readthedocs.io/en/latest/explanation/solvers/mcpp.html>`_ wraps
it.

Installation
------------

.. code-block:: bash

   pip install pymcpp

Prebuilt wheels cover Python 3.10 to 3.15 on Linux (x86-64, glibc 2.27 or
later), macOS 15 or later (Apple silicon) and Windows (x86-64), with no
further dependency.

The wheels are built without PyTorch, since libtorch is only ABI-compatible
with the exact torch version it was built against. They read networks from
ONNX files and from dictionaries saved by ``torch.save`` with no other
library. To read TorchScript modules, or to evaluate a network by PyTorch,
pymcpp must be compiled locally against your installed torch:

.. code-block:: bash

   pip install torch
   pip install "scikit-build-core>=0.10" "pybind11==3.0.4" "pybind11-stubgen>=2.5" ninja cmake
   pip install pymcpp --no-binary pymcpp --no-build-isolation -C cmake.define.ENABLE_TORCH=ON

Without build isolation, pip does not install the build requirements of
pymcpp, so they are installed first, with pybind11 at the release of the
wheels, 3.0.4: modules exchange objects only when built with the same
pybind11 internals, and ``cronos-mcpp`` and ``canon-mcpp`` are built with
3.0.4. The module is compiled against the installed torch and finds its
libraries there: rebuild it after upgrading torch.

A local build requires a C++20 compiler plus Boost, Armadillo and a
BLAS/LAPACK on the system.

Contents
--------

.. toctree::
   :maxdepth: 1

   quickstart
   tutorials
   api
