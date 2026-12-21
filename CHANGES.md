# Changes

## Unreleased

### Polyhedral images: a quotient or a negative power over a range that contains zero

`PolImg` gave `c/x`, `x/y` and `pow(x,-n)`, over a range of the denominator that contains zero, the cuts of a range
of one sign: the test read "convex if `c >= 0` and the range is positive, or `c <= 0` and it is negative, concave
otherwise", so that a range with zero inside or at an end was taken as concave -- the tangents at its two ends and
the secant through the two branches of the hyperbola.  **These cuts exclude the graph.**  For `1/x` over
`[-0.82,0.053]` the image held `R + 1.487 x <= -2.439`, `R + 356.0 x <= 37.74` and `0.873 R - 20.09 x >= 15.41`,
the last of which no point of the graph with `x < 0` satisfies; a quotient `x/y`, or a range that starts or ends at
zero, also gave cuts with a right-hand side that is infinite or not a number.  The range of the result was right:
unbounded, as the Boost intervals return it for a divisor that holds zero (`mc::Interval` throws there, so that an
image over `mc::Interval` did not reach these cuts).

The image now holds no cut for such an operation, whose result keeps its bounds alone: a quotient has two
branches over such a range, or one that is unbounded, and no linear cut besides these bounds holds on it.  Nothing
changes over a range of one sign, nor with `options.ALLOW_QUAD`, where the image holds the product in place of
the quotient, nor with `IPOW` in `options.ALLOW_NLIN`, where it holds the power as it is.

Found with CANON: the relaxation `AUX` of the reduced-space operation (`FFDAGEXT`) relaxes the inverses of its
expression tree over the interval ranges of intermediate terms, which may hold zero where the terms do not, and
the root node of `ex8_4_3` of MINLPLib was declared infeasible.  A model that divides by an expression whose range
holds zero in the box of its variables was relaxed with such cuts too.  Test: `src/pymcpp/check_polimage.py`, new
and part of the `check` target -- 70 checks, 22 of which fail with 5.2.2: the cuts hold on the graph and are
finite, over ranges of one sign and over ranges that contain zero; the two options; `FFDAGEXT` with `AUX`.

### Build: a warning for variable-length arrays; sources formatted

Both builds compile with `-Wvla` now (`WARN` in `src/makeoptions.mk`, the options of the target `mc` in
`CMakeLists.txt`, compilers other than MSVC).  MC++ has used no variable-length array since 5.1.1, and nothing in
`-Wall` says so when one comes back: GCC and Clang accept them, MSVC does not.  The library, the binding and the
test programs compile without this warning.

The C++ sources are formatted again with clang-format 18.1.8, as `.pre-commit-config.yaml` pins it: 111 files had
drifted since June.  No code token changes.  `.clang-format` now leaves the order of the `#include` lines and the
text of the comments as written (`SortIncludes: Never`, `ReflowComments: false`): the first is part of the code in
MC++, and re-wrapping the second joined the lines of the formulas, lists and code samples of the Doxygen pages.

## 5.2.2 (2026-12-16)

A patch release, by the rule INSTALL.md's "Releasing" states: no class shared with dependent modules changed
layout and pybind11 is still 3.0.4, so the 5.2 ABI fingerprint holds, and CRONOS's `cronos` and CANON's `canon`,
which require `pymcpp~=5.2.1`, take 5.2.2 without a rebuild.  The fixes below are in the headers: such a module
keeps the behaviour of the MC++ it was compiled with until it is rebuilt -- CANON's flattening of real powers and
its monomial form in the model variables among them.

### Sparse polynomials: the power of a real or negative exponent is refused

`mc::Op<mc::SPoly>::pow`, through which the evaluation of a DAG in sparse polynomials takes the operations `IPOW`
and `DPOW`, converted the exponent to `unsigned`, the type of `mc::pow( SPoly, n )`: **a real exponent lost its
fractional part and a negative one wrapped round, without an exception** -- `pow(x,0.3)` gave 1, `pow(x,2.7)` gave
`x^2`, `pow(x+y,2.7)` gave `(x+y)^2` expanded, and `pow(x,-3)` gave `x^4294967293`.  These operations now throw
`std::runtime_error` ("operation not permitted") as the square root, the exponential and the division do, so that a
caller expanding an expression in sparse polynomials can tell that it is not a polynomial; a real exponent that is
a non-negative integer (`pow(x,3.)`) gives the power.  The DAG makes a `DPOW` for a positive real exponent other
than an integer and 0.5, an `IPOW` for an integer one, so the expressions affected are the real powers and the
negative integer powers.  CANON's flattening met them in the functions of a model with parameters: `pow(p,0.3)*x`
was flattened to `x`.  Test: `test/POLYSYMB/SPOLY-CHECK.cpp` (2 checks).

### Networks read from torch.save: activation recognised from pre-activation bounds alone

`mc::NETIO::read_dict` (and with it `ANN::read_data`, `NETIO.read_dict` in Python) recognises the activation of the
hidden layers of an `ANNmodel` that does not name it from the bounds held in the file.  It needed the bounds before
and after the activation of a layer (`pre` and `post`); files that keep the pre-activation bounds only -- those of
`test/ML/CPWL-KAN-Models`, for instance -- were refused.  When no set holds `post`, the activation is now the one
for which interval arithmetic through each layer, from the pre-activation bounds of the layer before, gives back
those of the file, in a bound set that was not tightened (no entry `obbt`, or None); one activation only must
match.  `config["activation"]`, where present, still decides.  Tests: `test/ML/test_KAN.cpp`, with two networks
whose bounds hold the pre-activations only (ReLU and tanh) and a file whose only such bounds were tightened, which
is refused (`dict_ann_prerelu.pt`, `dict_ann_pretanh.pt`, `dict_bad_preobbt.pt`, from `test_KAN_dict.py`).

### Networks read from torch.save: types "ANN" and "KAN", a single set of bounds

`mc::NETIO::read_dict` (and with it `ANN::read_data`, `KAN::read_data`, `NETIO.read_dict` in Python) refused the
dense networks of the updated files of `test/ML/CPWL-KAN-Models`, whose `model_type` is `"ANN"`: "unknown model
type 'ANN'".  It now takes `"ANN"` and `"KAN"` as `"ANNmodel"` and `"KANmodel"`, the names that `Dict::type` keeps,
so that `ANN::set_data`, `KAN::set_data` and the fits take these files unchanged.  The activation of the hidden
layers is still recognised from the bounds held in the file where `config` does not name it, now also from a single
set of bounds -- entry `bounds` itself holding `layers`, as in these files -- besides the named sets, each with its
own entry `bounds`.  The six dense networks of `CPWL-KAN-Models` read (ReLU, named in `config`), and their values
in a DAG (`mc::FFANN`) equal a forward pass in double precision to 1e-15, their interval bounds on the input box
those of the file; the ten KANs, unchanged, read as before.  Tests: `test/ML/test_KAN.cpp`, with a KAN of type
`"KAN"` and two dense networks of type `"ANN"` with a single set of bounds, before and after the activations
(sigmoid) or before only (ReLU) (`dict_kan_short.pt`, `dict_ann_flatsigmoid.pt`, `dict_ann_prereluflat.pt`, from
`test_KAN_dict.py`).  The documentation of `read_data`, in C++ and Python, names both types; `test/ML/sim_NN` reads
the ten Ackley networks of `CPWL-KAN-Models` unchanged (RMS error 0.003 to 0.028 at 2000 random points).

### Sparse polynomial models: monomial form in the model variables

`SCVar::to_monomial( false )`, `SCVar::unscale` and `SCVar::scale` -- and the same of `SICVar` -- compose the
coefficients of each variable, which are polynomials in the other variables, with that variable rescaled.  These
coefficients did not carry their participating variables, which the product needs to go through the variables in
order: from order 2 in a variable other than the first, with a coefficient that depends on an earlier variable,
**the polynomial returned was wrong** -- an assertion (`_slift1D`) in a build with assertions.  The smallest case
is `x0*x1^2` at order 3.  The form in the scaled variables, the models themselves and their bounds were not
affected; a model in one variable was not either.  CANON's Chebyshev cuts in the monomial basis without scaling
(`SCPOLY.BASIS = MONOM`, `SCPOLY.SCALE` off; not a default) took this form.  Test: `src/pymcpp/check_scmodel.py`,
on both models (2 checks each).

### Documentation

The API reference on Read the Docs, rendered from the same docstrings (`docs/conf.py` only; no change to the module):

* **Overloaded functions** -- 37 of the 122 rows of the API page, and the overloaded methods of the classes, read
  "Overloaded function." with the signature `(*args, **kwargs)`: each now shows the first paragraph of text of its
  overloads, and each overload is an entry of its own with its signature and its text (as in CRONOS's reference).
* **The property `name` of the enumerations** (59) had its getter's signature read as a type (`name(self`): it reads
  "Name of the value.".  The docstrings of properties written `type: description` (444) keep their type; the 37
  written in prose -- options of `SQuad`, members of the polynomial and model classes -- are no longer cut at their
  first colon, the text before it shown as a type.

In the headers and the docstrings of the module:

* **Encodings of a piecewise-linear function** (`mc::FFPWLU::Options::ENCODING`, and `KAN.Options.ENCODING` in
  Python): the page of `FFPWLU` called every encoding of a polyhedral relaxation exact.  `BIN` and `SOS2` are, while
  `HULL` and `CONT` relax the graph of the functions by a convex hull -- of each function, or of the functions of the
  operation jointly -- which tightens only as the range of the operand narrows.  The page, the enumeration and the
  docstrings of `KAN.Options` now say so.

### Releases

* **The version is checked in eight files** (`tools/ci/check_version.py`, and so `make check`): `src/makefile`,
  `CITATION.cff` and the bibtex entries of `README.md` and `README_PYPI.md` join the four it checked, which were
  bumped by hand until now.
* **A tag must name the version of the files**: the job `abi` of the workflow `wheels`, which `publish` needs, runs
  `check_version.py --expect` with the version of the tag.  A tag pushed before the bump would have published
  wheels that report the previous version.
* `INSTALL.md`'s "Releasing" lists the steps of a release, Read the Docs included: it installs the release that
  `docs/requirements.txt` pins, so its builds fail between the push of the bump and the upload of the wheels.
  The PyPI page lists every tutorial notebook (six were missing: `dag_incidence`, `slift`, `ffcustom`, `fflin`,
  `ffdet`, `ffsymmat`).
* `notebook/pyproject.toml`, the environment of the notebooks (`uv run --with jupyter jupyter lab`), is named
  `mcpp-notebooks` and described; it takes Python 3.11 or later, as matplotlib 3.11 and SciPy 1.17 do (it asked for
  3.14), and no longer installs torchaudio and torchvision, which no notebook imports.  `notebook/uv.lock` follows.
* The file `CHANGES`, with short notes on the versions from 2.1 to 5.0, is removed: `CHANGES.md` holds the
  releases from 5.0.3 on, and the git history keeps the file.

## 5.2.1 (2026-12-11)

A patch release, by the rule INSTALL.md's "Releasing" states: no class shared with dependent modules changed
layout and pybind11 is still 3.0.4, so the 5.2 ABI fingerprint holds and a module built against 5.2.0 -- CRONOS's
`cronos`, CANON's `canon` -- needs no rebuild.  The interval functions below are in the headers: such a module
keeps those it was compiled with until it is rebuilt.

### Intervals: a range outside the domain of a function is refused

One rule for `mc::Interval` and the Boost intervals (`mcboost.hpp`): a function evaluated on a range that is not
within its domain throws -- `mc::Interval::Exceptions` and `std::runtime_error` respectively.  The end points
follow the domain of each function: zero is accepted by the square root, `x*log(x)` and a positive real power, not
by the logarithm or the other real powers.  Test: `test/INTERVAL/INT_domain.cpp`, the same checks for both types.

The division is left as each type has it, and with it the inverse and the negative integer powers: with zero in
the divisor, `mc::Interval` throws and the Boost intervals return an unbounded range.

**Results that change with the Boost intervals.**  The functions of `boost::numeric` take their argument over
the part of the range that is in the domain, without a sign that the range left it, and `Op<T>` passed that on:
`sqrt([-1,4])` was `[0,2]`, `log([0,2])` was `[-inf, log 2]`, `pow([-1,2], 0.83)` was `[0, 2^0.83]`, `tan([1,2])`
was the whole line, `asin([-2,0.5])` was `asin([-1,0.5])`.  These now throw, as do `xlog`, `lmtd`, `rlmtd` and
the powers of a number on such ranges.  A program that relied on the restricted range must give the function a
range within its domain; a constraint propagation (`FFGraph::reval`) still contracts an operand to the domain, in
its backward step.

Fixed with it, for ranges that are within the domain:

* Boost: a positive real power of `[0,0]` was not a number, and is the point 0.  In a polyhedral image, a variable
  fixed at zero by branching or by bound tightening gave a range that is not a number to a term `x^p` and to every
  operation above it.
* Boost: `xlog` of `[0,0]` was not a number, and `xlog` of a range that starts at zero lost the value at that
  end: `xlog([0,0.1])` returned the point `0.1*log(0.1)`, **which is not an enclosure**, and returns
  `[0.1*log(0.1), 0]`.  `lmtd` and `rlmtd` lost the value at a zero end in the same way and refuse such a range.
* `mc::Interval`: a real power took the logarithm of the range, which throws for a range that starts at zero:
  `pow([0,2], 0.83)` was refused.  For a positive exponent it returns `[0, 2^0.83]`, and the point 0 for `[0,0]`.

### Chebyshev polynomials outside [-1,1]

`cheb` of an interval -- `mc::Interval` and, through `mc::cheb_interval`, the Boost, FILIB++ and PROFIL intervals
-- took its argument over the part within `[-1,1]` and refused an argument outside: `cheb([-2,2], 3)` was
`[-1,1]`, where the polynomial ranges over `[-26,26]`.  The polynomials are defined everywhere, and the range is
now the true one: outside `[-1,1]` a Chebyshev polynomial is monotone on each side, so that the range over such a
part is spanned by the values at its two ends.  **Results change** for an argument that is not within `[-1,1]`.

### Polyhedral images: no tangent where the slope is not finite

`x^p` with `0<p<1` and `x*log(x)` have a vertical tangent at `x = 0`.  Over a range that starts there, the cut
that `PolImg` wrote at that end had an infinite coefficient and a right-hand side that is not a number, which a
solver may take as an infeasible model.  `PolImg::add_linearization_cut` adds no cut at a point where the value or
the slope is not finite: the bound of the variable holds what a vertical tangent would.  The images of these terms
have one cut less over such a range; `sqrt` was not affected.  Test: `test/RELAX/LINREL_tangent.cpp`.

### Determinants: zero entries of the matrix

`FFDet` passed the n^2 entries of its matrix as operands, constants included, and expanded the determinant over
all of them: a matrix with many zeros -- the Jacobian of a dynamic model, a banded matrix -- cost as much as a
dense one.  An entry that is the constant zero is now a structural zero:

* the operation takes the other entries only, row by row, and the Laplace expansion, the cofactors, the
  relaxations (the expression tree of `AUX` included) and the backward propagation leave out the minors and the
  terms that the zeros cancel: 13 products where a dense matrix takes 186 for a 6x6 Jacobian with 17 nonzero
  entries, `3n-4` for a tridiagonal matrix.  The values, the bounds and the McCormick relaxations are those that
  the zeros gave as values; the polyhedral relaxation of `AUX` has fewer auxiliary variables and cuts;
* `MAXSIZE` (12) limits the size of the expansion, not of the matrix: a matrix with zero entries is expanded,
  whatever its size up to 64, as long as its expansion has no more minors than a dense matrix of that size.  A
  tridiagonal matrix of size 64 takes 188 products; a dense matrix is limited to `MAXSIZE` as before;
* the determinant of a matrix that is structurally singular -- a row or a column of zeros, or any pattern that
  leaves no permutation with a nonzero product -- is the constant zero, and no operation is inserted;
* a dense matrix gives the same bounds and relaxations as before, to the last digit, with interval evaluations up
  to twice as fast.

**What changes for a matrix with zero entries**: its operation has fewer operands, and so have its Jacobian,
tangent and adjoint operations; the options of the operation are shared by the determinants of that size *and
with the same zero entries* in a DAG, each pattern having a map of its own (`mc::Det(n, zero)`, whose operands
are the entries that are not structural zeros; `entries()`, `structurally_singular()`, `expansion_size()`).
The other constant entries are operands, as before.  Tests: `test/DAG/DAG_det.cpp`, `check_ffdet.py`.

Fixed with it: `ffdet.hpp` did not compile without `MC__USE_ARMADILLO` (an undeclared name in the cofactors by
LU factorization).

### Documentation

On Read the Docs, the tutorials are the notebooks of `notebook/`, copied at each build (the link `docs/notebooks`
is gone, with which the links between notebooks were lost), and the API reference lists the 25 names of the
module that it lacked.  Read the Docs installs the released `pymcpp` (pinned in `docs/requirements.txt`, which
`tools/ci/check_version.py` keeps at the version of the repository) instead of compiling the checkout, which
took about 9 minutes and 5.5 GB of memory on two cores: the reference is that of the release.

Python and C++ share one documentation site: the Read the Docs build runs Doxygen on the headers and publishes the
C++ reference at `cpp/` (https://pymcpp.readthedocs.io/en/latest/cpp/), with a page "C++ reference" in the
Python pages that leads to it; Read the Docs installs Doxygen and Graphviz.  The README has a section
"Documentation" that links both.  The new CMake target `doc` generates the same pages locally, in
`build/doc/html`, without Python and without warnings stopping it; INSTALL.md describes it ("C++
documentation").  (Review of the JOSS submission, issue #11.)

The documentation sources are in one directory, `docs/`: the Sphinx pages of the Python module as before,
`docs/doxygen/` for the C++ reference (`MC++.dox`, the main page `MC++.txt`, the figures in `fig/`; formerly
`doc/`), and `docs/images/` for the logos that the README, the Sphinx pages and the Doxygen pages share.  Without
CMake, the C++ pages are now generated with `cd docs/doxygen && doxygen MC++.dox`, into `docs/doxygen/html`.

### Checks

`make check` parses the type stub `pymcpp.pyi` after the build writes it, and fails on a syntax error: editors and
type checkers reject a stub that is not valid Python, as CRONOS's was (`FFModel.add_equation`).

## 5.2.0 (2026-12-06)

A minor version, by the rule INSTALL.md's "Releasing" states: classes shared with dependent modules changed.
`FFOp` has four more virtual functions (the tangent and adjoint hooks below), `FFDAGEXT` and the operation on a
multilayer perceptron changed layout, and the latter is another type, `FFANN`.  A module built on `pymcpp`
(CRONOS's `cronos`, CANON's `canon`) must be rebuilt against 5.2 and require `pymcpp~=5.2.0`.  The ABI
fingerprint for 5.2 is recorded in `tools/abi/`.

### Networks: `ANN`, `KAN` and their fits

The multilayer perceptron `mc::MLP` is `mc::ANN`, and `mc::MLPREG`, the same network with its weights as
variables, is `mc::ANNFit` (`ann.hpp`, `annfit.hpp`).  `mc::KAN` and `mc::KANFit` (`kan.hpp`, `kanfit.hpp`) are
their counterparts for Kolmogorov-Arnold networks with piecewise-linear edges; a `KANFit` takes its edge
parameters in one of four forms (`RELU`, `RELU1`, `KNOT`, `KNOTFREE`).  `ANNFit::initial` and `KANFit::initial`
return starting points of a fit.  In a DAG, a network is the external operation `mc::FFMAP<T,MAP>` on the object
that holds it, with its Jacobian, tangent and adjoint operations: `FFANN`, `FFKAN`, `FFANNFit` and `FFKANFit`
are aliases, replacing `FFMLP` and its companions.  `ANN::Options::TANGENT` and `ADJOINT` have the differentiation
insert one pass through the network per sweep in place of the Jacobian where that is cheaper.

`mc::NETIO` (`netio.hpp`) holds the readers of network files: ONNX files and TorchScript modules as before, and
the dictionaries saved by `torch.save`, read without any other library.  In Python: `ANN`, `ANNFit`, `KAN`,
`KANFit` and their operations.

Fixed: the Jacobian of `FFANNFit` was written row-wise and read column-wise, so that a network with several
outputs returned wrong derivatives without an error; `FFANN` and `FFANNFit` could not be evaluated in the reverse
mode of AD (`mc::B`).  The interface of `ANNFit` changed with this: it mirrors that of `ANN`.

### Piecewise-linear univariates: `PWLU`, `FFPWLU`

`mc::PWLU` also holds a continuous piecewise-linear function on the whole real line, extended by its end
segments (construction from breakpoints, values and end slopes, or from a sum of ReLU terms; `restrict`, `hull`),
and `mc::FFPWLU` is such a function as an operation of a DAG.  Sums and differences of estimators whose
breakpoints part by rounding no longer throw `PWLU::Exceptions::RANGE`.

### External operations

* **Tangent and adjoint hooks.**  An external operation could only give its partial derivatives entry by entry.
  `FFOp` gains optional hooks for the product of its Jacobian with a direction, on either side, so that an
  operation whose natural derivative is a product -- a linear solve, a sensitivity system, a pass through a
  network -- need not form its Jacobian.
* **One home per object and per DAG** (`mc::FFHOME`).  An operation held its own copy of its object and was
  identified by the address of the object passed: a network changed and inserted again returned the operation of
  the former network, and two different expression trees of the same shape on the same operands were taken for
  one.  A DAG now holds one copy of each distinct object, which the operations on it share and which a copy of
  the DAG copies.
* **Operands of different DAGs are refused** at the insertion; they were inserted as they were.
* **New operations**: `mc::FFDet` (`ffdet.hpp`), the determinant of a square matrix, and `mc::FFLogDet`,
  `FFTrInv`, `FFEigMax`, `FFEigMin` (`ffsymmat.hpp`), criteria of optimal design on a symmetric matrix given by
  a triangle -- each with interval bounds, relaxations, derivatives and backward propagation.

### Sparse polynomials: `SPoly`, `SPolyBnd`, `FFSPoly`, `SQuad`

* **The basis belongs to the polynomial.**  An `SPoly` read the static option `SPoly::options.BASIS` whenever it
  was evaluated, multiplied or displayed, so that a polynomial built in one basis was read in another once the
  option changed.  It now carries its basis, given at construction.
* **`mc::SPolyBnd`** (`spolybnd.hpp`, new) holds what was written several times.  The range bounders (`NAIVE`,
  `LSB`, `BERNSTEIN`, `EIGEN`) of `SCModel` and `SICModel` are its own and bound an `SPoly` too.  The relaxations
  of a polynomial in a polyhedral image are static methods: Bernstein corner cuts, cuts linear in the monomials,
  cuts of quadratic forms with their eigenvalue decomposition, and the variables of the monomials with the cuts
  of their basis functions and products, without a DAG (`add_monomial_variables`).  The relaxation SCM of the
  external operations is built on it.  It needs no Armadillo.
* **`mc::FFSPoly`** (`ffspoly.hpp`, formerly `ffspol.hpp`) is rewritten as an external operation on a set of
  polynomials: interval bounds by the bounders, backward propagation, derivatives as polynomials, and the
  relaxations of `mc::FFEXTERN`, among them McCormick (MC), Bernstein cuts (SCM) and auxiliary variables (AUX).
  The last takes the polynomials as linear in their monomials, shared among them, as quadratic forms in a vector
  of monomials, or both (`AUXFORM`), with the products as chains or multilinear terms (`PRODUCT`) and the cuts of
  the forms set by `DCCUTS` and `PSDCUTS`.  The polynomial part of a dense Taylor or Chebyshev model converts to
  it.
* **`mc::SQuad`** (`squad.hpp`), the quadratisation of sparse polynomials, is in MC++ again; CANON keeps the
  optimisation of the forms in a class derived from it.  `SQuad::tighten` left out none of the redundant
  conditions it meant to (operator precedence), and lost its insertions under `NDEBUG`: both fixed.
* **Python**: `FFSPoly`, `SPolyBnd`, `SQuad` and `FFQuad` are bound.  `FFMon`, `FFPoly` and `FFVect` held the
  addresses of the Python objects passed to them, freed once these were collected; they refer to the nodes of
  the DAG.  Also fixed: the power zero of a monomial, its exponents divided by zero, `monom` in the Chebyshev
  basis, and the assignment of `SPoly::Options`.

### Polynomial models

Wrong enclosures, each reproduced and fixed: the bounder `BERNSTEIN` of `TModel` and `CModel` did not enclose
the polynomial part (`x + y` on [-1,1]^2 at order 3 was bounded by [-2, 0.667]); three defects of the univariate
functions of `SCModel` and `SICModel`.  The move constructor of a variable of the dense models read two members
that it had not initialised.

### Polyhedral images: `PolImg`

* **Cuts without an operation of a DAG**: `append_cuts_IPOW`, `append_cuts_CHEB` and `append_cuts_PROD` beside
  `append_cuts_TIMES` and `append_cuts_SQR`, all of which now take auxiliary variables of the image as operands.
* **Fixed, invalid cuts**: the envelopes of a product of four or more factors (wrong for an even number of
  factors, incomplete from five on); the cuts of a Chebyshev operation whose operand range has one end at -1 or
  1 without being [-1,1] -- any other range is now refused.  A product whose ranges are not centred at zero is
  relaxed as a chain of bilinear terms.
* **Secants over narrow ranges** are written so that an LP solver does not discard their coefficients.
* **Dependents that are constants** no longer crash `generate_cuts`, nor the sparse lifting.
* **`Options::SANDWICH_ADDBKPT`** (on by default): the linearization cuts at the breakpoints of a variable are
  added to those of the sandwich rule.  They used to count in `SANDWICH_MAXCUT` and take the place of others, so
  that a relaxation refined with more breakpoints could be looser on the convex side of a term.  The cuts of an
  image change only where a variable has breakpoints; set the option off for the former rule.

### Intervals, McCormick relaxations and constraint propagation

* `Op<T>::cheb` of the Boost, FILIB++ and PROFIL intervals returned [-1,1] whatever the interval and the order;
  `tanh` and `cosh` of PROFIL intervals overestimated without limit (`tanh([-2,2])` was [-26.8,26.8]).
* The envelopes of the univariate terms in `mccormick.hpp` returned their value and slope in a `static` array,
  shared by the threads of the process: relaxations computed by several threads could be wrong.
* `FFGraph::reval`: with Boost intervals, a factor of a product was tightened through a division by a range that
  contains zero; a bound that is not a number is now taken as no information, where the propagation reported an
  infeasible model; the propagation through a linear sum is linear in its number of terms.

### DAG

`FFGraph::veval` no longer builds a map of the variables at every scenario.  The constructors of `FFDom` default
to Legendre-Gauss-Radau nodes, as a default-constructed `FFDom` does (they took Legendre-Gauss nodes).

### Python, notebooks, build

* **Notebooks**: `ffann`, `ffkan`, `ffspoly`, `ffdet`, `ffsymmat`, and the former scripts of `notebook/` as
  notebooks; `polimage` solves its relaxations with SciPy.  `README_PYPI.md` is the page of `pymcpp` on PyPI.
* **Build**: `mchsl.hpp` and the option `ENABLE_HSL` are removed (nothing in MC++ used them; see CRONOS's
  `ffblock.hpp`).  A Torch-enabled `pymcpp` built from the source distribution is compiled against pybind11
  3.0.4, not the copy that PyTorch bundles.  `CUSTOM_PYTHON_PATH` may be relative.
* **Checks**: `make check` in `test/POLYSYMB` and the Python checks `src/pymcpp/check_*.py` cover the classes
  above; the ABI fingerprint lists the sparse polynomials.

### Results that change

* `MLP`, `MLPREG` and their operations are renamed (above), and code using `MLPREG` follows the interface of
  `ANNFit`; `ffspol.hpp` is `ffspoly.hpp`, with another interface.
* An `SPoly` keeps the basis it was built in.
* `FFDom( lo, up, n_elem )` and the other constructors without a node type give Legendre-Gauss-Radau nodes.
* A Chebyshev operation whose operand does not range over [-1,1] is refused in a polyhedral image.
* The cuts of a polyhedral image with breakpoints have the tangents of `SANDWICH_ADDBKPT`.

## 5.1.1 (2026-11-12)

A patch release, by the rule INSTALL.md's "Releasing" states: no class shared with dependent modules changed
layout and pybind11 is still 3.0.4, so the 5.1 ABI fingerprint holds (`check_abi.py`: "MC++ 5.1.1 keeps the 5.1
fingerprint") and a module built against 5.1.0 -- CRONOS's `cronos` -- needs no rebuild.

### Wheels for Python 3.15; macOS 15 as the floor

Wheels are built for CPython 3.10 to 3.15 (cibuildwheel 4.3).  Under 3.15 the interpreter aborted at exit
once `pymcpp` had been imported: the `EllipsoidError` and `EllImgError` types were held in function-local
`static py::exception` objects, destroyed after the interpreter had finalized.  They are held as released
handles now, as pybind11's `docs/advanced/exceptions.rst` prescribes.

GitHub retired its macOS 14 runner image on 2026-11-02, so the macOS wheels are built on `macos-15` and
`MACOSX_DEPLOYMENT_TARGET` follows to 15.0: the Homebrew Boost and Armadillo bottles target the runner's OS,
and delocate refuses a wheel that claims less.  **The macOS wheels need macOS 15 or later.**  On macOS 14,
`pip install pymcpp` picks the 5.1.1 sdist over the 5.1.0 wheel and builds from source, which needs Boost and
Armadillo; `pip install --prefer-binary pymcpp`, or `pymcpp==5.1.0`, keeps the wheel.

`wheels.yml` filtered its push and pull-request triggers on `branches: [version-5.0]`, which does not exist,
so only tags and manual runs ever built wheels.  It names `version-5` now.

### Variable-length arrays removed

`CModel::_interpolation`, `TModel::_scale_bernstein` and both variants of `PolImg::_pwmccormick_cuts`
declared arrays sized at run time: a GCC/Clang extension, not C++, which `cl.exe` rejects -- the reason the
Windows wheels are pinned to clang-cl.  In `_pwmccormick_cuts` they held `PolVar<T>` (168 bytes with
`Interval`), as many as the product of the two variables' breakpoint counts, on the stack, where an overflow
is silent.  They are `std::vector`s now, and the library and its tests compile clean under `-Werror=vla`.
The external operation in `test/DAG/DAG_external.cpp` and `DAG_doxygen.cpp`, which the Doxygen pages
reproduce, did the same in `deriv()` and is fixed likewise.  Results are unchanged: the tests that reach
these paths (`CM-1D`, `CM-2D`, `TM-1D`, `TM-2D`, `SCM-Bernstein`, `LINREL_1d`, `LINREL_2d`, `PWLREL_1d`,
`DAG_external`) print byte-identical output.

### Compiler warnings

`override` on the overriding members of `FFPartial`, `FFIntegral` and `FFEval` (`ocbase.hpp`); the unused
`fact` in `fabs(CVar)` (`cmodel.hpp`) removed; the misleading indentation in `BASE_OC::eval_lagrange`
corrected.  No change in behaviour: the `RESCALE` scaling already ran once per row, after the inner loop, as
the indentation now shows.

### The release gate, CI and documentation

`check` no longer runs the `notebook/*.py` examples: they print rather than assert.  `check.yml` runs the gate
in CI on every push and pull request, followed by the JOSS paper's notebook, whose last cell asserts every
figure the paper quotes.  `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md` and `CITATION.cff` are added, the JOSS paper
sources are under `paper/`, and the Sphinx documentation is titled PyMC++.

## 5.1.0 (2026-10-26)

A minor version, by the rule INSTALL.md's "Releasing" states: a class shared with dependent modules changed
layout.  `FFSubgraph` gained two members, so it -- and `FFDAGEXT` and `FFMLP`, which hold one by value --
are not binary-compatible with 5.0.x, and a module built on `pymcpp` (CRONOS's `cronos`) must be rebuilt
against 5.1.  The ABI fingerprint for 5.1 is recorded in `tools/abi/`.

### The evaluation paths restore the value slots they found

Every evaluation of a subgraph -- `eval`, `SDFAD`, `SDBAD`, `TAD`, `compose`, `substitute` -- binds each
operation output's value slot to a working entry for the sweep and used to NULL the slots on exit.  A slot
can legitimately hold something before the sweep: a solver embedded as an external operation whose setup
evaluates the model's subgraph inside the enclosing evaluation, with the model's own variables as the
operation's inputs.  The nested sweep nulled slots the outer sweep was still reading through: a segfault.
`FFSubgraph::save_val()` records the slots as a sweep finds them and `unset_wk()` puts them back; all
seven paths use them, on the exception path too.

### `FFSubgraph` from Python

`pymcpp.FFSubgraph` is bound: `FFBase.subgraph()` returns one, it can be held, inspected (`len`, indexing
and iteration over its `FFOp`s, `l_op`, `len_tap`, `len_wrk`) and passed to `FFGraph.eval`, `reval` and
`veval`, so an expression evaluated repeatedly is traversed once.  The subgraph keeps its DAG alive.
`notebook/dag_incidence.py` reads a DAG's incidence pattern off one.

### The release gate

`cmake --build build --target check` runs, in order and stopping at the first failure: the version
written in three places agreeing (`tools/ci/check_version.py` -- `doc/MC++.dox` had stayed at 5.0.3
through 5.0.4), the ABI fingerprint against the recorded one, the Python checks (`src/pymcpp/check_*.py`,
starting with `check_ffgraph.py`: construction, evaluation, the subgraph as an object, the slot guard
from Python, forward against backward derivatives), the Python examples, and Doxygen with no warning
allowed.  Fourteen documentation defects that the last step found are fixed.

### Sparse differentiation: a correctness fix and the cost brought down to the nonzeros

`SBAD` truncated the adjoint of a dependent to its seed, skipping what the node's consumers hand back.
Right only for a dependent nothing else reads: a dependent consumed by another dependent's expression had
a wrong row (`{s, t}` with `t = 2s + x_0 x_1` gave `(2, 1)` for `(6, 9)`), and a dependent that is itself an
independent lost its column from every other row (`{s, x_1}`).  Both silent.  The seed now starts the
accumulation.  `check_ffgraph.py` section E gates both shapes against `SFAD`.

`SDFAD` and `SDBAD` swept every operation of the subgraph once per independent, or once per dependent:
`n x |ops|`, quadratic where the Jacobian's nonzero count is linear.  Each column of `SDFAD` now sweeps
the independent's forward cone (through `FFVar::opuse`), each row of `SDBAD` the dependent's backward
cone, in topological order within the subgraph.  On a tridiagonal system with `nnz = 3n`, measured by
`test/DAG/DAG_sparsead_scaling`: `SFAD` from `n^2.16` to `n^1.25` (298 ms to 5.8 ms at `n = 800`), `SBAD`
from `n^2.49` to `n^1.19` (1024 ms to 5.4 ms); a dense row from 450 ms to 2.0 ms in `SBAD`.  The symbolic
entries and their order are unchanged (`DAG_differentiate` byte-identical).  What remains above linear
at large `n` is the cost of inserting each entry into a DAG that grows with it, which the driver now
separates out as microseconds per entry.

### Known

* On a dense row formed as a left-deep chain (`s += sqr(x_i)`), `SFAD` stays quadratic: the forward cone
  of `x_i` holds every later addition for one entry.  That is the forward/reverse asymmetry, and `SBAD`
  is the routine for that row.

## 5.0.4 (2026-10-08)

Type comparisons that hold across extension modules (`mc::type_cast`); the patch-release rule, the ABI
fingerprint and its CI check.

## 5.0.3 (2026-10-07)

License and third-party notices.
