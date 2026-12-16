# Installing MC++

## What MC++ is

MC++ is a toolkit for the construction, manipulation and evaluation of factorable functions.  Expression trees
are described by directed acyclic graphs (DAGs) and can comprise any finite combination of unary and binary
operations from a default library; the DAGs can be extended with external operations -- affine and polynomial
subexpressions, multi-layer perceptrons, nested DAGs, and through [CRONOS](https://github.com/omega-icl/cronos)
systems of algebraic and differential equations.  Version 5 provides the construction and differentiation of
expression trees (forward and reverse accumulation), their recursive decomposition into linear/polynomial
subexpressions and transcendental operations, nested expression trees, and a range of bounding arithmetics:
intervals, eigenvalues, ellipsoids, McCormick relaxations, Taylor and Chebyshev models, polyhedral and
superposition relaxations.

MC++ is a header-only C++ library in the `mc::` namespace.  Its Python binders form the library PyMC++, built
with [pybind11](https://pybind11.readthedocs.io/) and imported as the module `pymcpp`.  Expression trees built with MC++ are used by
[CANON](https://github.com/omega-icl/canon) for local and global optimisation and by
[MAGNUS](https://github.com/omega-icl/magnus) for model development and analysis.

## Option A: PyMC++ from PyPI

```
pip install pymcpp
```

installs pre-built wheels for Python 3.10 to 3.15 on Linux x86-64 (glibc >= 2.27), macOS 15+ (Apple silicon)
and Windows x86-64, with no further dependency.  The notebooks in `notebook/` run as they are.  Build from
source when you need the C++ headers, a different interval backend, the Torch option, or a `pymcpp`
built against the same headers and pybind11 release as another module that exchanges objects with it (CRONOS's
`cronos`, for instance).

With the Torch option, `pymcpp` can be built from the source distribution on PyPI against the `torch` installed in
the environment.  Without build isolation -- so that CMake finds that `torch` -- pip does not install the build
requirements, which come first, with pybind11 at the release of the wheels:

```
pip install torch
pip install "scikit-build-core>=0.10" "pybind11==3.0.4" "pybind11-stubgen>=2.5" ninja cmake
pip install pymcpp --no-binary pymcpp --no-build-isolation -C cmake.define.ENABLE_TORCH=ON
```

Modules exchange objects only when built with the same pybind11 internals: with another pybind11 -- 3.1, say, or the
copy that PyTorch bundles -- `pymcpp` would not exchange objects with the `cronos-mcpp` and `canon-mcpp` wheels,
built with 3.0.4, and the configuration warns.  The module finds the Torch libraries where it was built against
them: rebuild it after upgrading `torch`.

## Option B: building from source with CMake

### Requirements

| dependency | version | role |
|---|---|---|
| C++ compiler | C++20 | GCC, Clang or MSVC (the PyPI wheels are built on Linux, macOS and Windows) |
| CMake | >= 3.18 | |
| Boost | | the default interval arithmetic (`MC_INTERVAL_LIBRARY=BOOST`) |
| BLAS / LAPACK | | |
| Armadillo | | dense linear algebra |
| PROFIL/BIAS or FILIB++ | optional | alternative interval backends (`PROFIL_HOME`, `FILIB_HOME`) |
| PyTorch (libtorch, CPU) | optional | the Torch interface (`ENABLE_TORCH`) |
| Python | >= 3.10, development headers | for PyMC++ (`pymcpp`) |
| pybind11 | **>= 3.0.3, not 3.1.0** (3.0.4 recommended) | the binders |
| pybind11-stubgen | optional | generates the `pymcpp.pyi` type stub |

pybind11 is taken from the vendored `extern/pybind11` (a git submodule: `git submodule update --init`) if
present, otherwise from an installed pybind11 package.  Release 3.1.0 has a `keep_alive` regression on rejected
overloads that breaks the binders; 3.0.3 is the first release with the virtual-base detection and the
string-ownership fix the binders rely on.

### Configure

```
git clone --recurse-submodules https://github.com/omega-icl/mcpp.git
cmake -S mcpp -B build
```

Everything is found without help when installed in standard places.  The main options:

| option | default | |
|---|---|---|
| `MC_INTERVAL_LIBRARY` | `BOOST` | interval backend: `BOOST`, `PROFIL` (set `PROFIL_HOME`), `FILIB` (set `FILIB_HOME`), `NONVERIFIED` |
| `ENABLE_TORCH` | OFF | the Torch interface; `TORCH_PYTHON_PREFIX` points at the torch package or its CMake directory, else torch is imported from the build's Python |
| `MC__USE_FADBAD` | OFF | FADBAD++ forward AD (`src/3rdparty/fadbad++`) in place of the default implementation -- FADBAD++ is restricted to non-commercial use, see Licence |
| `MC_ARMA_WRAPPER` | OFF | link Armadillo's runtime wrapper library instead of using Armadillo header-only with BLAS/LAPACK linked directly (the wrapper also pulls in whatever Armadillo was built with, e.g. ARPACK and MPI) |
| `ENABLE_EXAMPLES` | OFF | build every program under `test/` (the FADBAD ones need `MC__USE_FADBAD`) |
| `PYMCPP_STUBS` | ON | generate and install `pymcpp.pyi` (skipped, with a warning, if `pybind11-stubgen` is not importable) |
| `CUSTOM_PYTHON_PATH` | | a Python executable or a virtual-environment root, to build against a specific Python |
| `CMAKE_BUILD_TYPE` | `Release` | `Release` is `-O2`; `Debug` is `-O0 -g` |
| `PYMCPP_INSTALL_DIR`, `MCPP_NOTEBOOK_INSTALL_DIR` | `lib`, `notebook` | installation subdirectories |

### Build, install, test

```
cmake --build build -j
cmake --install build --prefix <prefix>
```

installs the headers in `<prefix>/include`, the `pymcpp` module and its `.pyi` stub in `<prefix>/lib`, and the
notebooks in `<prefix>/notebook`.  Then, with `<prefix>/lib` on the Python path:

```python
import pymcpp
```

With `-DENABLE_EXAMPLES=ON`, every program under `test/` is built as an executable in the build directory.

For a wheel build with scikit-build-core, pass `-DPYMCPP_INSTALL_DIR=.` and install only the `python_modules`
component.

### Using the headers in another project

MC++ v5 installs its headers but exports no CMake package yet.  A project using them adds `<prefix>/include`
(or `<MC++>/src/mc` from the source tree, plus `src/3rdparty/fadbad++` under `MC__USE_FADBAD`) to its include
path, and defines the macros its MC++ build used: `MC__USE_THREAD`, `MC__USE_TADIFF`, `MC__USE_ARMADILLO`, the
interval backend (`MC__USE_BOOST`, `MC__USE_PROFIL` or `MC__USE_FILIB`), and `MC__USE_TORCH` or
`MC__USE_FADBAD` when enabled.  CRONOS does this through its `MCPP_ROOT` variable.

### C++ documentation

The headers carry their documentation for Doxygen, with `docs/doxygen/MC++.txt` as the main page.  It is published with the
documentation of the Python module, at [pymcpp.readthedocs.io/en/latest/cpp](https://pymcpp.readthedocs.io/en/latest/cpp/).
To generate it locally, in a configured build directory,

```
cmake --build build --target doc
```

writes the HTML pages to `build/doc/html` (open `index.html`); the target needs no other one, and no Python.
Without CMake, `cd docs/doxygen && doxygen MC++.dox` writes them to `docs/doxygen/html`.  Graphviz's `dot` adds the class and include
diagrams; without it, the target makes the pages without them.  `docs/doxygen/MC++.dox` is written for Doxygen 1.15: an
older Doxygen prints a notice for each setting it does not know, and still makes the pages.

### Modules that exchange objects with `pymcpp`

A module built on `pymcpp`'s types (CRONOS's `cronos`, for one) receives `FFVar`, `FFGraph`, ... objects from it.
pybind11 shares types between modules only when both were built against the same internals, so build the two
modules with **the same pybind11 release** and **the same MC++ headers**, and rebuild both after any header
change.  A mismatch typically shows as `free(): invalid pointer` or a segmentation fault the first time the two
modules exchange an object.

Layouts depend on the **configuration** as well as on the version: `MC__USE_THREADLOCAL` changes `FFBase` (and so
`FFGraph`), `MC__USE_THREAD` changes `Vect`, `MC__USE_ARMADILLO` the Chebyshev and Taylor model classes, and the
interval library the template operations.  Build a module that exchanges objects with `pymcpp` with the definitions of
MC++'s `mc` CMake target (`MC__USE_THREAD MC__USE_TADIFF MC__USE_ARMADILLO`, the Boost interval library, not
`MC__USE_THREADLOCAL`), as `pymcpp`'s wheels are.

## Releasing

A module built on `pymcpp` (CRONOS's `cronos` and CANON's `canon` require `pymcpp~=5.2.1`: 5.2.1 or a later 5.2.x)
is compiled against MC++'s headers and then uses objects created by a separately compiled `pymcpp`.  That holds only
if the two agree on those classes' binary layout, hence the rule for **patch releases** (x.y.z to x.y.z+1):

* **allowed**: bug fixes inside functions, new free functions, new classes, documentation;
* **a new minor version** (x.y+1.0) for anything else that a dependent module can see: a member added, removed or
  reordered in a class shared with other modules (`FFBase`, `FFGraph`, `FFVar`, `FFNum`, `FFOp`, `FFSubgraph`, the
  operation classes `FFPartial`, `FFEval`, `FFIntegral`, `FFCustom`, `FFDAGEXT`, `FFLin`, `FFANN`, `FFVect`, ...), a
  virtual function added or reordered in one, a change of the configuration macros above, or **another pybind11
  release** (pinned in `pyproject.toml`).

**The check.**  `tools/abi/abi_fingerprint.cpp` prints the layout of those classes (`sizeof`, `alignof`, whether
polymorphic), the configuration and the pybind11 version and internals number, built with `pymcpp`'s own definitions:

```bash
cmake --build build --target abi_fingerprint
python tools/abi/check_abi.py build/abi_fingerprint          # compares with tools/abi/fingerprint-X.Y-<platform>.txt
```

It passes when the fingerprint matches the one recorded for the minor version, and fails otherwise, showing what
changed.  On the pybind11 line the INTERNALS number binds -- it is what decides whether two modules can exchange
objects, and pybind11 keeps it across patch releases -- while a different pybind11 version with the same internals
is noted, not failed.  The CI job `abi` runs it on every push, and publishing a release requires it.  At a new
minor version,
record its fingerprint (`check_abi.py build/abi_fingerprint --record`) and commit the file.  Record it in the
WHEELS' configuration -- no Torch, the vendored pybind11 -- in a build directory of its own, so that the record
carries the definitions and the pybind11 of the wheels:
`cmake -S . -B build-abi -DENABLE_TORCH=OFF -DPYMCPP_VENDORED_PYBIND11=ON && cmake --build
build-abi --target abi_fingerprint && python3 tools/abi/check_abi.py build-abi/abi_fingerprint --record`.  Only Linux x86-64 is
recorded: a source change shows on any platform.  The fingerprint cannot see everything -- a virtual function
reordered without a size change, a member's type changed to one of the same size -- so the rule still applies where
the check is silent.

**The steps of a release.**

1. Write the new version in the files that `tools/ci/check_version.py` lists -- it names each file and the value it
   holds -- and the date of the tag in the heading of `CHANGES.md` and in `date-released` of `CITATION.cff`.
2. `cmake --build build --target check` passes; push the branch and let the workflows `check` and `wheels` pass on it.
3. Tag that commit `vX.Y.Z` (an annotated tag) and push the tag.  The workflow `wheels` runs again and its job
   `publish` uploads the wheels and the source distribution to PyPI, once the version of every file is the tag's and
   the ABI fingerprint holds.
4. Read the Docs installs the release that `docs/requirements.txt` pins, so its builds fail from the push of the
   bump until the wheels are on PyPI.  Once they are, rebuild `latest`, and build the version of the new tag.

## Troubleshooting

| symptom | cause |
|---|---|
| `extern/pybind11` is empty | the submodule is not checked out: `git submodule update --init`, or clone with `--recurse-submodules` |
| `pybind11-stubgen` warning at configure time | `pip install pybind11-stubgen` into the build's Python, or `-DPYMCPP_STUBS=OFF` |
| `ENABLE_TORCH=ON, but torch could not be imported` | install `torch` into the build's Python, or set `TORCH_PYTHON_PREFIX` |
| warning `pybind11 X found ... will not exchange objects with them` | the build found a pybind11 other than 3.0.x (an sdist build has no `extern/pybind11`): `pip install pybind11==3.0.4`, or check out the submodule |
| `PROFIL_HOME not set` / `FILIB_HOME not set` | the chosen interval backend's prefix must be given (cache or environment variable) |
| crash when another module exchanges objects with `pymcpp` | the two modules were built from different MC++ headers or pybind11 releases: rebuild both from clean |
| the Python docstrings or stub look stale after a header change | rebuild `pymcpp` (the stub is regenerated after each build) |

## License

MC++ is published under the Eclipse Public License 2.0, with the GNU General Public License, version 2 or later,
as a Secondary License (see [LICENSE](LICENSE)).

**FADBAD++** (`MC__USE_FADBAD=ON`, off by default) is a separate work by Ole Stauning and Claus Bendtsen,
distributed free of charge for non-commercial use only: commercial use requires a licence from its authors.  MC++
is built and distributed without it, with its own forward-AD implementation; anyone enabling FADBAD++ takes on
that restriction for the resulting binaries.
