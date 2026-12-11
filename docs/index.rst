PyMC++
======

PyMC++ (``pymcpp``) is the Python library of `MC++ <https://github.com/omega-icl/mcpp>`_. It builds factorable
functions as expression graphs, differentiates them, and evaluates them in a range of arithmetics: real numbers,
but also intervals, convex relaxations, polynomial models and polyhedral relaxations, which enclose the range of
a function over a set instead of sampling it. The computations are compiled in C++. It provides:

- **Expression graphs** (``FFGraph``, ``FFVar``): factorable functions as directed acyclic graphs (DAGs), with
  common-subexpression elimination; differentiation in forward and reverse modes, built on the graph (``fdiff``,
  ``bdiff``); evaluation in any of the arithmetics below, at one point or vectorised over many (``eval``,
  ``veval``).
- **Interval bounds** (``Interval``) and **spectral bounds** of Hessians (``Specbnd``).
- **Convex and concave relaxations** with their subgradients (``McCormick``).
- **Polynomial models** with rigorous remainder bounds: Taylor and Chebyshev (``TModel``, ``CModel``), and their
  sparse variants (``SCModel``, ``SICModel``).
- **Superposition relaxations**, by sums of piecewise-constant or piecewise-linear functions of one variable
  (``PWCSModel``, ``PWLSModel``).
- **Ellipsoidal enclosures** (``Ellipsoid``, ``EllImg``).
- **Polyhedral relaxations** (``PolImg``): linear cuts, with auxiliary and binary variables where asked for, to
  hand to an LP or MILP solver.
- **Structure and reformulation**: dependence and sparsity (``FFDep``), sparse polynomials (``SPoly``) and their
  range bounders (``SPolyBnd``), their reformulation as quadratic forms in a vector of monomials (``SQuad``),
  lifting into polynomial and univariate subexpressions (``SLift``).
- **External operations**, with their own evaluation, differentiation and relaxation rules: affine expressions
  (``FFLin``), sparse polynomials (``FFSPoly``), the determinant of a square matrix (``FFDet``), the
  log-determinant of a positive-definite matrix, the trace of its inverse and the extreme eigenvalues of a
  symmetric matrix (``FFLogDet``, ``FFTrInv``, ``FFEigMax``, ``FFEigMin``, for D-, A- and E-optimal design), a
  graph nested in another (``FFDAGEXT``), operations written in Python (``FFCustom``).
- **Neural networks as operations of a graph**: multilayer perceptrons (``ANN``, ``FFANN``), read from ONNX or
  PyTorch files; Kolmogorov-Arnold networks with piecewise-linear edges (``KAN``, ``FFKAN``); and the same
  networks with their weights or edge parameters as variables, to train on the graph (``ANNFit``, ``FFANNFit``,
  ``KANFit``, ``FFKANFit``). Each is evaluated, differentiated, bounded and relaxed like any other operation.

Every class and option carries its documentation.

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

Related packages
----------------

`CRONOS <https://github.com/omega-icl/cronos>`_ builds on ``pymcpp`` graphs to simulate ODE, DAE and PDE models and
compute their sensitivities, and embeds the solvers as operations of a graph. `CANON
<https://github.com/omega-icl/canon>`_ uses the graphs and their relaxations for local and global optimisation.

Source, release notes and citation
----------------------------------

MC++ is also a header-only C++ library, whose reference, generated by Doxygen from the headers, is part of this
site: :doc:`cpp`. The source, the release notes (`CHANGES.md <https://github.com/omega-icl/mcpp/blob/version-5/CHANGES.md>`_)
and the issue tracker are on `GitHub <https://github.com/omega-icl/mcpp>`_. If MC++ or PyMC++ supports your
research, please cite it: `CITATION.cff <https://github.com/omega-icl/mcpp/blob/version-5/CITATION.cff>`_ carries
the reference of the software, and the methods it implements have papers of their own, listed under `References
<https://github.com/omega-icl/mcpp/blob/version-5/README.md#references>`_ in the README of the repository.

Contents
--------

.. toctree::
   :maxdepth: 1

   quickstart
   tutorials
   api
   cpp
