To launch Jupyter Lab with uv:
```bash
uv run --with jupyter jupyter lab
```

The notebooks import `pymcpp`: the module must be on the Python path, or linked in this folder. The other
packages that they import are the dependencies of `pyproject.toml`.

The tutorials on expression trees and their arithmetics introduce one module each:

| notebook | what it shows |
|---|---|
| `ffunc` | an expression tree recorded as a DAG with `FFGraph` and `FFVar`: its subgraphs displayed, differentiated in the forward and reverse modes (sparse and directional derivatives), and evaluated at a point, in interval arithmetic and at many points in parallel |
| `ffdep` | the sparsity pattern, the type of dependence (linear, quadratic, polynomial, rational, nonlinear) and the invertibility of expressions in their variables, with `FFDep` and `FFInv` |
| `dag_incidence` | the operations of a subgraph (`FFSubgraph`) walked through to assemble the incidence pattern of the operands and operations of a DAG |
| `interval` | interval arithmetic with `Interval`, by operator overloading and through a DAG |
| `mccormick` | McCormick relaxations and their subgradients with `McCormick` |
| `specbnd` | spectral bounds with `Specbnd` |
| `cmodel` | Taylor and Chebyshev models with `TModel` and `CModel` |
| `scmodel` | sparse Chebyshev models with `SCModel` |
| `supmodel` | superposition relaxations with `PWLSModel` |
| `polimage` | polyhedral relaxations with `PolImg`: the cuts of a factorable function, and linear programs over them solved with SciPy |
| `ellimage` | ellipsoidal enclosures of the image of a function with `EllImg` |
| `slift` | expressions decomposed into polynomial and transcendental subexpressions with `SLift`, and sparse polynomials in the variables of a DAG (`FFMon`, `FFPoly`) |

Those on the external operations of a DAG -- an operation with an evaluation, bounds, relaxations and derivatives
of its own -- introduce one operation or one family each:

| notebook | what it shows |
|---|---|
| `ffcustom` | an operation defined by Python functions with `FFCustom`, and its derivative |
| `fflin` | a linear combination as a single operation with `FFLin` |
| `ffdet` | the determinant of a matrix with `FFDet`: evaluation, derivatives, interval bounds, McCormick and polyhedral relaxations, backward propagation of bounds |
| `ffsymmat` | functions of a symmetric matrix -- `FFLogDet`, `FFTrInv`, `FFEigMax`, `FFEigMin` -- likewise, with an application to optimal experimental design |
| `ffspoly` | sparse polynomials: built with `SPoly`, their range bounded with `SPolyBnd`, inserted in a DAG as one operation with `FFSPoly` and relaxed through their monomials, as quadratic forms or from their Bernstein form |
| `ffann` | a multilayer perceptron with ReLU activations read from ONNX as an `ANNFit`, trained with Adam on the loss and gradient of the DAG (`FFANNFit`), then used as an `ANN` in a DAG (`FFANN`): values, derivatives, bounds and relaxations |
| `ffkan` | the same steps for a Kolmogorov-Arnold network with piecewise-linear edges: `KANFit`, `FFKANFit`, `KAN`, `FFKAN` |
| `ocbase` | partial derivatives and integrals as symbolic operations with `FFPartial` and `FFIntegral` |

`joss_paper` reproduces the listings, the numbers and the figure of the paper describing the library, and runs in
Colab with no installation; `MCpp_JOSS_3D_notebook_v2` is an earlier version of it for pymcpp 5.1.0.

`ffann` and `ffkan` need PyTorch, for its Adam optimizer; `ffann` also needs the `onnx` and `onnxscript`
packages, with which PyTorch exports the network, and writes the file `peaks_mlp.onnx` in this folder. Both, and
`ffspoly`, `ffdet`, `ffsymmat` and `dag_incidence`, need pymcpp 5.2.0 or later.

`ffunc` needs the `graphviz` package and the Graphviz executables to draw a DAG. `polimage` and `ffspoly` need
SciPy for the linear programs over the cuts of their relaxations; no notebook needs another solver.
