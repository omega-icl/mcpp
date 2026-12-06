# Changes

## 5.2.0 (2026-12-03)

A minor version, by the rule INSTALL.md's "Releasing" states: classes shared with dependent modules changed.
`FFOp` has four more virtual functions (the tangent and adjoint hooks below), and the operation on a
multilayer perceptron and `FFDAGEXT` changed layout (1632 to 1168 bytes, now derived from `FFHOME`); the
former is also another type, `FFANN`, an alias of `FFMAP` (below).  A module built on `pymcpp` (CRONOS's
`cronos`) must be rebuilt against 5.2 and require `pymcpp~=5.2.0`.  Code using `MLPREG` follows the new
interface of `ANNFit` (below).  The ABI fingerprint for 5.2 is recorded in `tools/abi/`.

### FFDet: the determinant of a square matrix as an external operation

`ffdet.hpp` (new): `mc::FFDet<T>`, the determinant of an n-by-n matrix of DAG variables, given row by row, as an
external operation -- `Op( A )` -- with its Jacobian, tangent and adjoint operations (`GradDET`,
`TanDET`, `AdjDET`).  It is `FFMAP` on the map `mc::Det<T>`, which it keeps to itself, one per size: the determinant
of the same entries is one operation of a DAG.  Its options, `Op.options`, are those of the determinant
(`MEANVALUE`, `MAXSIZE`, `REVAL`, `TANGENT`, `ADJOINT`) alongside those of its relaxations (`RELAX`, ...), shared by
the operations on a determinant of that size in a DAG -- the derivative operations included -- and changeable after
the insertion; a copy of the DAG has its own.  `mc::Det` can be used on its own, with options of its own.  In
Python, `pymcpp.FFDet`, which takes the matrix as nested or flat lists of `FFVar` and numbers.

* **Evaluation**: an LU factorization with partial pivoting in double precision (Armadillo's under
  `MC__USE_ARMADILLO`, one of its own otherwise); in the other arithmetics (intervals,
  McCormick, spectral bounds, Chebyshev and superposition models), the Laplace expansion along the rows with the
  minors of the last rows reused -- the exact polynomial, in n·2ⁿ⁻¹ products and no division.  The
  division-free alternatives through the powers of the matrix (Faddeev-LeVerrier, Berkowitz, Bird) give much wider
  bounds: 13, 5 and 1.8 times the range for LeVerrier, Bird and the Laplace expansion on random 4x4 interval
  matrices, 5000, 1600 and 22 times on 8x8.  Beyond `MAXSIZE` (12), only the evaluations in double precision and
  with forward derivatives are available.
* **Interval bounds**: the Laplace expansion intersected with the mean-value form from Jacobi's formula
  (`MEANVALUE`, on by default), whose overestimation vanishes with the width of the box: 1.01 times the range on
  4x4 matrices of radius 0.001, against 1.84 for the Laplace expansion alone.
* **Derivatives** (Jacobi's formula): the cofactors -- in double precision, from a singular value decomposition
  under `MC__USE_ARMADILLO`, by the backward differentiation of the Laplace expansion otherwise (both defined for a
  singular matrix too), from the inverse of the LU factors beyond `MAXSIZE` without Armadillo; by the backward
  differentiation of the Laplace expansion in the other arithmetics.  As for every `FFMAP`, the derivative operations have no derivative of their own.
* **Relaxations**: those of `FFEXTERN`; with `AUX`, through the expression tree of the Laplace expansion, an
  auxiliary variable for each minor: on random 4x4 matrices, the range of the determinant over the polyhedral
  relaxation is 1.01 to 1.3 times the exact range, against 1.2 to 1.8 with the McCormick relaxations (`MC`).
* **Backward propagation** (`REVAL`): the determinant is affine in each entry, det = a_ij C_ij + R_ij, and an entry
  is contracted to (y - R_ij)/C_ij where the bounds on its cofactor exclude zero.
* Tests: `test/DAG/DAG_det.cpp` and `src/pymcpp/check_ffdet.py` (in the `check` target).

### FFLogDet, FFTrInv, FFEigMax, FFEigMin: criteria of optimal design on a symmetric matrix

`ffsymmat.hpp` (new), for functions of a symmetric matrix as external operations, whose operands are the n(n+1)/2
entries of a triangle, packed row by row: the upper one by default, the lower one with `Op( A, Op.LOWER )`, reordered
at the insertion so that a DAG holds one layout.  `mc::FFSYMMAP<T,MAP>` is `FFMAP` on such a map, kept by the
operation, one per size, as `FFDet` does.  The maps derive from `mc::SymMatMap<T,MAP>`, which holds what they share:
the members `FFMAP` asks of a map, the LDLᵀ factorization in any arithmetic, the proof that a box is positive
definite, and the McCormick relaxations and spectral bounds of a convex or concave function from its tangents and
the spectrum of its Hessian.  `mc::SymMat` gathers the packing, the eigenvalues -- `arma::eig_sym` under
`MC__USE_ARMADILLO`, the cyclic Jacobi method otherwise -- the inverse of a positive-definite matrix, and bounds on
the eigenvalues of a symmetric interval matrix: the best of Gershgorin's, Rohn's and, up to `MAXHERTZ` (8), Hertz's,
exact from 2ⁿ⁻¹ vertex matrices.  The functions, with their Jacobian, tangent and adjoint operations, and options
`CENTRED`, `CHOLESKY`, `MAXHERTZ`, `REVAL`, `TANGENT`, `ADJOINT` alongside those of their relaxations:
* `mc::FFLogDet<T>` on `mc::LogDet<T>`: log det A, the criterion of D-optimal design, concave (`LOGDET`);
* `mc::FFTrInv<T>` on `mc::TrInv<T>`: tr A⁻¹, the criterion of A-optimal design, convex (`TRINV`);
* `mc::FFEigMax<T>`, `mc::FFEigMin<T>` on `mc::EigMax<T>`, `mc::EigMin<T>` (`mc::SymEigMap`): λ_max(A), convex, and
  λ_min(A), the criterion of E-optimal design, concave (`EIGMAX`, `EIGMIN`), on any symmetric matrix.

In Python, `pymcpp.FFLogDet`, `pymcpp.FFTrInv`, `pymcpp.FFEigMax` and `pymcpp.FFEigMin`, which take a symmetric matrix as nested lists, or a triangle as a
flat list (`lower=True` for the lower one).

* **Domain**: positive-definite matrices.  In double precision, NaN off them, as the logarithm of a negative number;
  in the arithmetics on bounds, every matrix of the box must be shown positive definite -- by the bound λ̲ on the
  smallest eigenvalue or the interval factorization -- and the evaluation throws otherwise.
* **Evaluation**: a Cholesky factorization in double precision (`arma::log_det_sympd`, `arma::inv_sympd` under
  `MC__USE_ARMADILLO` from Armadillo 11, one of its own otherwise); the LDLᵀ factorization without square roots in
  the other arithmetics, with W = L⁻¹: log det A = Σ log d_k, tr A⁻¹ = Σ (1 + Σ_{i<k} w_ki²)/d_k.  The gradients are
  A⁻¹ and -A⁻², their off-diagonal entries doubled.
* **Interval bounds**: the intersection of the interval LDLᵀ factorization (`CHOLESKY`), the centred forms at the
  midpoint (`CENTRED`: the tangent, valid on the box on the side of convexity or concavity; on the other, the
  second-order Taylor bound, from the Hessian bounded by λ̲) and bounds of their own: Hadamard's inequality above and
  n log λ̲ below for the log-determinant; Σ 1/a_ii below, since (A⁻¹)_ii ≥ 1/a_ii, and n/λ̲ above for the trace of
  the inverse.  On random boxes of 3x3 to 5x5 matrices, the interval factorization overestimates the lower end of
  the log-determinant by up to 25% of the exact range, far ahead of Ostrowski's bound, n log λ_min and the
  first-order mean-value form (each 1 to 27 times the range); the second-order bound improves on it on the
  narrowest boxes and on larger matrices (0.4 against 1.3 times the range at 12x12, radius 0.005); the tangent and
  Hadamard's inequality bound the upper end within a few percent.  For the trace of the inverse, the tangent and
  the factorization bound the lower end within 10% of the range, and the factorization and the Taylor bound the
  upper end within 40% on all but the widest boxes, where n/λ̲ is what remains.
* **Relaxations**: McCormick (`MC`) and spectral (`SB`) by default.  On the exact side -- above the log-determinant,
  below the trace of the inverse, the side that D- and A-optimality need -- the tangents, valid on the whole
  positive-definite cone; on the other, the tangent of the αBB estimator or the interval bound.  The spectral bounds
  take the spectrum of the Hessian in the packed entries, [-2/λ̲², -1/λ̄²] and [2/λ̄³, 4/λ̲³], and the relaxation `SB`
  then has exact tangents at 2m+1 points, against one at the midpoint for `MC`: on the prototype, half the gap of
  the LP relaxation on the exact side of the log-determinant.  With `AUX`, through the expression tree of the LDLᵀ
  factorization, tighter still on wide boxes (0.09 against 0.3 times the range below the log-determinant, 4x4,
  radius 0.15), where its pivots stay positive.
* **Backward propagation** (`REVAL`): the diagonal is contracted, by Hadamard's inequality for the
  log-determinant, log a_jj ≥ y_L - Σ_{i≠j} log a_ii^U, and by 1/a_jj ≤ y_U - Σ_{i≠j} 1/a_ii^U for the trace of the
  inverse.
* **Extreme eigenvalues**: a symmetric eigendecomposition in double precision (`arma::eig_sym`, the cyclic Jacobi
  method otherwise); the gradient v vᵀ, a subgradient where the eigenvalue is multiple.  No expression in the other
  arithmetics nor expression tree (`AUX`): these throw.  Interval bounds: at the far end, those on the eigenvalues
  of the interval matrix -- exact with Hertz's method, checked against the vertices of the box; at the near end,
  Weyl's inequality, the diagonal entries and the tangent at the midpoint (`CENTRED`): bounds 1.0 to 1.26 times the
  sampled range on 2x2 to 4x4 boxes (1.05 to 1.4 without the tangent).  The tangents v^T A v are the exact side of the relaxations everywhere; on the
  other, the αBB estimators where the eigenvalue stays simple on the box (Hessian spectrum within [0, 4/g̲],
  g̲ the gap of the midpoint less twice ρ(R)), the interval bound otherwise.  Gradient bounds: v vᵀ for a unit
  vector, tightened by Davis-Kahan's sin θ ≤ ρ(R)/(g - ρ(R)).  Backward propagation: a_ii ≤ y_U for the largest,
  a_ii ≥ y_L for the smallest.
* `Specbnd::set( n, D, N, FB, SB )` (new) sets the result of an operation whose bounds are computed otherwise, for
  the spectral bounds of these maps; the relaxation `SB` of `FFEXTERN` leaves a side with an unbounded spectral
  bound to the interval bound, in place of infinite or NaN coefficients.
* In Python, `FFDet`, `FFLogDet`, `FFTrInv`, `FFEigMax` and `FFEigMin` return a copy of the dependent, in place of
  a reference into the DAG: such a reference outlived its DAG, and pybind11, which looks up the registered
  instances before making one, could hand it back for a later object at the same address -- a crash (bus error)
  after a DAG was destroyed while the variable of an operation lived on.
* Tests: `test/DAG/DAG_logdet.cpp`, `test/DAG/DAG_trinv.cpp`, `test/DAG/DAG_eig.cpp`, `src/pymcpp/check_fflogdet.py`,
  `src/pymcpp/check_fftrinv.py` and `src/pymcpp/check_ffeig.py` (in the `check` target).

### PWLU: sums and differences of estimators whose breakpoints part by rounding

`PWLU::operator+=` and `operator-=` threw `PWLU::Exceptions::RANGE` when the estimator on the left had more than one
segment left past the last breakpoint of the other: the breakpoints, matched within `BKPTATOL`/`BKPTRTOL` one by
one, part by up to that tolerance each, and the gaps add up -- 1e-11 after the log-pivots of a 5x5 LDLᵀ
factorization, five times `BKPTATOL`.  Those segments now take the last slope of the other estimator, as a single
one did, as long as their total length is within the tolerances times the number of segments.  On random boxes of
5x5 positive-definite matrices, the superposition models of the log-determinant failed on 8 to 9 boxes in 10 and
now evaluate, enclosing the sampled values.  In Python, the exceptions of `PWLU`, `PWCU` and their superposition
models are translated into `RuntimeError` with their message, in place of pybind11's "Caught an unknown
exception!".

### Bernstein bounder of the Taylor and Chebyshev models

The bounder `BERNSTEIN` of `TModel` and `CModel` did not enclose the range of the polynomial part: `x + y` on
[-1,1]² at order 3 was bounded by [-2, 0.667].  The table of the exponents of the Bernstein coefficients
(`PolyModel::_ext_expmon`, every exponent up to the Bernstein order) restarted from the last monomial of the model
at each total order above it, so that it held duplicates and missed the exponents of high total order -- for two
variables at order 3, 13 distinct exponents of 16, the corners (3,3), (3,2), (2,3) among the missing ones.  The
exponents of total order up to the Bernstein order still come first, in the graded order of the model; the others
now follow by a plain count over the tensor product, each one once, which also lifts the limit that the graded
count put on the total order.  On four functions of 2 to 4 variables at orders 2, 3 and 5, the bound was not an
enclosure in 32 cases of 48 for the two models, leaving out up to 58% of the range; it now is in all, within 15% of the
sampled range at twice the order of the model.  The other bounders and the sparse models (`SCModel`, `SICModel`,
whose Bernstein form is their own) are unchanged.

### SPoly: the basis belongs to the polynomial

A sparse polynomial (`SPoly`) had no basis of its own: its values, derivatives, products and display read the static
option `SPoly::options.BASIS` when they were computed, so that a polynomial built in one basis was read in another
once the option changed, and code working in the Chebyshev basis had to write the static -- shared by every
environment and thread -- before each operation (CANON's `SQuad` did).  The basis is now a member of the polynomial,
`SPoly::basis()`:

* it is `options.BASIS` when the polynomial is constructed -- the option is the default basis of the polynomials
  constructed from then on --, or the one given to the constructors from a monomial or from a coefficient map,
  `SPoly( mapmon, BASIS )`;
* it is carried by the results of the operations -- sums, products, powers, derivatives (`diff`), factors (`factor`)
  -- and by the display, and it changes with `convert( BASIS )` only, which now converts from the basis of the
  polynomial (it converted from the static option, and left it as it was: a second call converted again);
* an operation between two polynomials in different bases throws `SPoly::Exceptions::WRONGBASIS`, unless one of them
  is the same in both bases -- no variable at a power above one (`basisfree()`), a constant or a variable for instance
  --, which then takes the basis of the other.  Where both are, a constant gives way, and otherwise the result is in
  the basis of the left operand;
* `operator==`, `lt_SPoly` and `ismultiple` tell apart the same coefficients in two bases.

Code that sets `options.BASIS` and then builds its polynomials works as before.  What changes is a polynomial used
after the option was changed: it stays what it was.  `SLiftEnv` has an option `BASIS` for the polynomials of the lifted
expressions (negative by default: the default basis of the sparse polynomials when a variable is lifted), and
`SLiftEnv::insert_dag` transcribes a polynomial in its own basis.  In Python, `SPoly.basis`, `SPoly.basisfree`, the
argument `basis` of the constructors, `SLiftEnv.Options.BASIS`; the exceptions of `SPoly` and `FFPoly` are raised as
`RuntimeError` with their message, in place of pybind11's "Caught an unknown exception!".

Three defects found on the way: `operator!=` between two `SPoly` did not compile (it named `operator==` with explicit
template arguments, which the standard library's overloads took too); the products of `SPoly`, `SCModel` and
`SICModel` inserted the variable of a lifted monomial within an `assert`, so that a program built on MC++ with
`-DNDEBUG` lost it -- a product of two polynomials did not return (MC++'s own builds do not define `NDEBUG`); and
`SPoly::Options::operator=`, below.

### SPolyBnd: range bounders of the sparse polynomials and of the sparse models

The range bounders of the sparse polynomial models were written twice, in `SCModel` and in `SICModel`, and a sparse
polynomial (`SPoly`) had none.  The new class template `SPolyBnd<T,KEY,COMP>` (`spolybnd.hpp`) holds them once, for a
map from monomials to coefficients read in the monomial or the Chebyshev basis: `naive`, `LSB` (Lin & Stadtherr),
`bernstein` and the new `eigen`, as static functions templated in the type of the coefficients (real or interval) and
in the arithmetic of the bound (the interval type, McCormick relaxations, ...).  `SPolyBnd::bound` intersects the bounds
of a set of bounders (`Options::BOUNDER`, the naive bounder if empty; `Options::BERNSTEIN_ORDER`), from the bounds of
the basis functions in each variable or, for an `SPoly` in its own basis, from the ranges of its variables
(`SPolyBnd::basis` computes the former from the latter; variables in [-1,1] when none is given).  Errors are
`SPolyBnd::Exceptions`: a range outside [-1,1] for a variable at a power above one in the Chebyshev basis, a variable
without a range, a basis that is neither.

- `EIGEN` is new for sparse polynomials: the quadratic and linear terms are bounded together by completing the square
  along the eigenvectors of the quadratic part, one eigenvalue decomposition per block of variables coupled by bilinear
  terms, the variables without a quadratic term apart.  `(x+y)^2` on [-1,1]^2 is bounded by its range [0,4], where
  `LSB` gives [-2,4].  An interval coefficient enters by its midpoint, the rest multiplying the bound of its term.
- The Bernstein bounder takes the box of the variables from the bounds of the first-order basis functions, when the
  caller gives them, instead of [-1,1] for every variable.  The Bernstein coefficients of the basis functions over
  [-1,1] are kept in one table per basis, shared by the models and protected by a mutex, in place of a table per model
  and per variable.
- `SCModel` and `SICModel` call these bounders.  `Options::BOUNDER_TYPE` remains a single choice, with two more values,
  `EIGEN` and `HYBRID` (the intersection of `LSB` and `EIGEN`, as in `CModel`), numbered after the existing ones;
  `BOUNDER_NAME` has five entries.  `to_bernstein` and `bound_bernstein` are unchanged.  In Python, `SCModel.Options`
  gains `BOUNDER.BERNSTEIN` and `BERNSTEIN_ORDER`, which the binder had left out, and both models `BOUNDER.EIGEN` and
  `BOUNDER.HYBRID`.

The bounds of the two models are unchanged, to the last bit, on 532 cases (seven functions of 2 to 4 variables, both
bases, orders 1 to 5, each bounder as the default of the model and called on its own, without and with bounds of the
basis functions), except where the former code was wrong:

- `LSB` with bounds of the basis functions given by the caller (`SCVar::bound(bndbasis, ...)`) bounded a bilinear term
  with the bound of its second variable twice -- the two operands of a product read and advanced the same iterator:
  `x*y` for x in [-0.5,0.8], y in [-0.4,0.75] was bounded by [-0.3,0.5625], not an enclosure of [-0.375,0.6].  The
  bounds without them (variables in [-1,1], as in the arithmetic of the models) were not affected.
- `SICModel` in the monomial basis completed the square in a variable when the lower bound of the coefficient of its
  square was away from zero, then divided by the midpoint of that coefficient: with a midpoint at zero, as for
  [-1,1] x^2 + x, the bound was NaN, and so was the model that used it (6 of the 532 cases).  The test is now on the
  midpoint, as in the Chebyshev basis.
- The Bernstein bounder kept the Bernstein form of the basis functions of a variable without their basis: after a
  change of `options.BASIS` on a model, a variable that had been bounded before was bounded in the former basis --
  T4 - T2 on [-1,1], of range [-1.125,2], by [-1,1.333].

`SCModel::get_basis`, `get_bndmon` and their counterparts in `SICModel` could not be instantiated (a const map
subscripted, a member of `SMon` that does not exist, a vector written past its size); they now compile and call
`SPolyBnd::basis`.  `spolybnd.hpp` is in the lists of installed headers (CMake and `src/mc/mc.mk`).  New checks:
`test/POLYSYMB/SPOLYBND-CHECK.cpp` (97 checks); `POLYBND-TEST.cpp` covers `EIGEN` and `HYBRID` of the sparse models;
`src/pymcpp/check_scmodel.py` (18 checks, in `make check`) the bounders of the two models in Python.

### FFSPoly: sparse polynomials as an operation with bounds, relaxations and derivatives

`FFSPoly` (header `ffspoly.hpp`, formerly `ffspol.hpp`) is rewritten as an operation on an object, the new map
`SPolyMap`: it derives from `mc::FFEXTERN` for its relaxations, and through it from `mc::FFHOME` for its options, as
`FFDAGEXT` does (see "FFSPoly: directly on FFEXTERN" below).

- **Insertion.** `Op(P)` for a polynomial of DAG variables (`SPoly<FFVar const*,lt_FFVar>`, `FFPoly` in Python), as
  before; `Op(P, X)` for a polynomial keyed by positions in the vector of operands `X` (`SPoly<unsigned>`); `Op(P, M)`
  for a polynomial with keys of any type and a map `M` from the keys to DAG variables.  Each form takes a vector of
  polynomials too, and makes one operation with one result per polynomial on the variables of all of them.  The
  operation keeps the polynomials keyed by the positions of its operands, each in its own basis.
- **Fixed: the variables given had to outlive the operation.**  The operation kept the polynomial as given, keyed by
  pointers to the caller's `FFVar` objects: evaluating the DAG after these were gone read freed memory (reported by
  the address sanitizer).  Nothing of what is given is kept now.
- **Fixed: no relaxation.**  The evaluation knew a fixed list of arithmetics, without the polyhedral image, spectral
  bounds, Chebyshev or superposition models, so that every relaxation of the operation failed ("No evaluation
  method").  All the relaxations of `mc::FFEXTERN` are available (`options.RELAX`: INT, MC, AUX, SB, SCM, PWCS, PWLS).
  AUX has an auxiliary variable for each monomial (see "FFSPoly: directly on FFEXTERN" below); in the Chebyshev basis
  it uses the cuts of the Chebyshev operations where the operands range over [-1,1], and expands the Chebyshev
  polynomials by their recurrence otherwise.
- **Fixed: termwise interval bounds only.**  The interval bound is the termwise one intersected with the bounds of
  the bounders in `options.BOUNDER` (`SPolyBnd`: NAIVE, LSB, BERNSTEIN, EIGEN; LSB and EIGEN by default;
  `options.BERNSTEIN_ORDER`): `x^2 - 2xy + y` on [0,1]^2, of range [0,1], was bounded by [-2,2], and is by
  [-0.043,1.016] by default and by [0,1] with BERNSTEIN.  The options are those of the home: changed after the
  insertion, they apply from the next evaluation.  A variable at a power above one in a polynomial in the Chebyshev
  basis needs interval bounds within [-1,1], and the evaluation says so otherwise (the interval `cheb` intersects its
  argument with [-1,1] silently).
- **Backward propagation** of interval bounds through the termwise expansion (`options.REVAL`).
- **Differentiation.**  The derivative polynomials that are not zero are inserted as one `FFSPoly` operation on the
  same operands, in the home of the first for its options: same bounders and relaxations, differentiable again
  (`mc::FFMAP` alone has no second derivative).  The former code inserted one operation per partial derivative.
- **Lifting arithmetic** (`SLiftVar`): the polynomial is expanded, or lifted as a whole where the environment keeps
  the factors or lifts the integer powers, as before.
- **Polynomial models.**  `FFSPoly::polynomial(CV)` gives the polynomial part of an `SCVar` in its scaled variables
  and in the basis of the model; `polynomial(CV, rem)` the midpoint polynomial of an `SICVar` with the bound `rem` of
  the rest of its interval coefficients; `FFSPoly::scaled(model, M)` the scaled variables as DAG expressions, the
  operands of these polynomials.  The remainder is not carried by the operation.

Changed: the header name; the name of the operation in a DAG (`SPOLY[...]`); `Op(P)` returns an `FFVar` by value;
`FFSPoly::insert(monomial, dag)` is gone (`SLiftEnv::insert_dag` transcribes a monomial), `insert(P, dag)` -- the
expansion into ordinary operations -- remains.  New check: `test/POLYSYMB/FFSPOLY-CHECK.cpp` (48 checks);
`test/DAG/DAG_external.cpp` includes the new header, its sections on polynomials otherwise unchanged.

### SPolyBnd: polyhedral relaxations of the sparse polynomials; the relaxation SCM of the external operations

The relaxation of a polynomial in a polyhedral image was written three times: the Bernstein corner cuts of the
relaxation SCM in `mc::FFEXTERN`, the termwise expansion of `FFSPoly`, and the cuts of the polynomial models in
CANON (`MINLPBND`).  `SPolyBnd` (`spolybnd.hpp`) now holds the constructions -- Bernstein corner cuts, cuts linear
in the monomials, cuts for quadratic forms in the monomials -- for a polynomial with or without a remainder; see
the page of `SPolyBnd`.

- **Bernstein corner cuts.**  `SPolyBnd::bernstein_cuts(coefbern, degmax, slopes, shifts)` gives the cuts as data:
  two per vertex of the box, the tangent plane of the polynomial at the vertex shifted to enclose the control
  points, for real or interval coefficients.  `add_bernstein_cuts(img, op, Res, rem, degmax, getvar, scaled, slopes,
  shifts)` appends them to a polyhedral image with the scaled variables as auxiliaries, shifted by the remainder
  `rem`; the map `scaled` is shared by the polynomials of an image.
- **Cuts linear in the monomials.**  `SPolyBnd::monomials(coefmon, BASIS, var, mapmon, expand, product)` adds to a
  map the monomials of a polynomial that it lacks, in any arithmetic -- in a DAG, expressions that the polynomials in
  the same variables share; `monomial(mon, ...)` gives one.  The Chebyshev polynomials are operations or come from
  their recurrence (`expand`); the product of the basis functions of a monomial is a chain of binary products
  (`SPolyBnd::BILINEAR`, the default: bilinear envelopes one after the other in a polyhedral image, over any ranges)
  or one product operation (`SPolyBnd::MULTILINEAR`: the envelopes of the multilinear term, which the image has for
  ranges centred at zero -- those of the Chebyshev polynomials of variables in [-1,1] -- and a chain with auxiliary
  variables for other ranges).  `add_monomial_cuts(img, op,
  Res, rem, coefmon, mapmon)` appends the equality, or the two inequalities with a remainder, that ties the value of
  the polynomial to the polyhedral variables of its monomials.
- **Cuts for quadratic forms in the monomials** (the forms of CANON's `SQuad`: maps from pairs of pointers to
  monomials to coefficients).  `add_quadratic_cuts(img, op, Res, rem, form, mapmon, mapprod, opt)` encloses a
  function within a remainder of a form, and `add_quadratic_cuts(img, op, type, form, ...)` compares a form with
  zero; `add_quadratic_terms` adds a form to existing cuts.  A product of two monomials is a quadratic term of the cut
  where the image keeps such terms (`AGGREG_LQ` and `ALLOW_QUAD`), or else an auxiliary variable with the cuts of a
  square or a bilinear term, shared through `mapprod`.  With `QuadOptions::DCCUTS`, each separable part of a form
  (`separate`) is given a variable and decomposed by its eigenvalues (`factorize`) into squares of linear terms in
  the monomials (`DCTOL`, `DCMAXRATIO`).  These are the cuts of CANON's `MINLPBND`, moved here.
- `spolybnd.hpp` names `mc::PolImg`, `mc::PolVar` and `mc::PolCut` without including `polimage.hpp`: the polynomial
  models include `spolybnd.hpp` and need neither the DAG nor the images.  The caller of the `add_` functions
  includes `polimage.hpp`.
- **`mc::FFEXTERN`, relaxation SCM**: made of the above.  Its two steps are virtual (`_propagate_SCM`,
  `_bernstein_SCM`); `_generate_corner_cuts` and `_append_SCMcuts` are gone.
- **Fixed: the corner cuts were not the tangent planes.**  The Bernstein coefficient at a vertex of the box, and the
  one next to it in each variable, were looked up by a key that did not match those of the coefficients wherever a
  Bernstein index was zero: at all the vertices but one of them in each variable, the value read was zero and the
  plane was not the tangent one.  The cuts were valid, since any plane is shifted to enclose the control points, but
  loose: for `x0*x1` they are now the bilinear envelopes, exact at the vertices of the box, and for the determinant
  of a 2x2 matrix over a box the mean width of the relaxation at sample points goes from 1.80 to 0.34.  The lookup
  also compared monomials of different lengths past the end of the shorter one.  The cuts of every operation with
  the relaxation SCM change.
- **Fixed: cuts in the wrong operands.**  The scaled variables were tied to the first operands of the operation,
  in number equal to the operands of the first result: a result that does not depend on all the operands -- or an
  operand whose range is a point, which the model takes as a constant -- had its cuts written in the wrong
  variables, a relaxation that cut off points of the graph (21 of 80 sample points for `x1*x2 + x2^2` as an
  operation on `(x0,x1,x2)`); results in different operands, or a result that is constant over the box, ended in an
  exception (`std::bad_array_new_length`, `std::length_error`).  The cuts of a result are in the operands that it
  depends on, and a constant result has none.
- **`FFSPoly`, relaxation SCM**: from the Bernstein coefficients of the polynomials themselves over the ranges of
  the operands, without a polynomial model or a remainder.  The Bernstein degree in each operand is the higher of
  `SCMODORD` and `SCBERNORD`, as for the other operations, or the degree of the polynomial if higher: a polynomial
  of a degree above `SCMODORD` is not truncated (for a polynomial of degree 5 in two variables with the default
  order 3, the bounds of the result are its range [-2.25,2.14], against [-2.53,2.51] through a model), and one of a
  degree within `SCMODORD` has the cuts of its model.  An operand at a point is a constant.
- **`SPolyBnd::to_bernstein`** returns all the coefficients, one per point of the grid of the Bernstein indices,
  those to which every term contributes zero too (three of the four of `x*y` on [0,1]^2): the hull and the cuts
  need them over ranges other than [-1,1].  A variable whose range is a point is taken at that point.
- **Fixed: envelopes of a multilinear term with four or more factors** (`mc::PolImg`, cuts of the product
  operation `prod(n, x)` over ranges centred at zero).  For an even number of factors from four on, half of the
  cuts were those of the wrong sign pattern and cut off points of the graph (13 of 216 sample points for four
  factors, and a lower bound of -0.896 for a minimum of -1 in CANON); from four factors on, the enumeration of the
  sign patterns skipped some, and the envelopes were incomplete (14 cuts of 16 with four factors, 26 of 32 with
  five).  There is one cut per sign vector, 2^n, exact at the vertices of the box; the cuts for three factors are
  unchanged.  Operands that are all constants or at a point give an equality.  New `PolImg::append_cuts_PROD(VarR,
  vVar, op)`, beside `append_cuts_TIMES` and `append_cuts_SQR`.
- New errors of `SPolyBnd::Exceptions`: `NOMON` (5), `SIZE` (6).

New check: `test/POLYSYMB/SPOLYREL-CHECK.cpp` (66 checks: coefficients, corner cuts, monomials and their products,
envelopes of multilinear terms, cuts in an image -- Bernstein, linear and quadratic in the monomials --, relaxation
SCM of expression trees and of `FFSPoly`); two checks added to `SPOLYBND-CHECK.cpp`.

### SCModel, SICModel: univariate functions

Three defects of the univariate functions of the sparse polynomial models, each a wrong enclosure:

- `SICModel` with `Options::MIXED_IA` -- the bound of a model intersected with the bound of the same expression in
  interval arithmetic -- took, for 19 functions (`inv`, `exp`, `log`, `xlog`, `pow` with an integer or a real exponent,
  `cheb`, `cos`, `sin`, `tan`, `acos`, `asin`, `atan`, `cosh`, `sinh`, `tanh`, `erf`, `erfc`, `fabs`), the square root
  of the range of the argument as that interval bound: `log(x)` for x in [1.2,3], of range [0.182,1.099], was bounded
  by [1.095,1.101], and an argument with a nonpositive lower bound raised the square-root error of the interval type
  (`exp(x)` for x in [-1,2]).  Each function now takes its own interval bound, as in `SCModel`.  `MIXED_IA` is off by
  default; without it the models were not affected.
- `erfc` of an `SCVar` returned a model of `erf`: `erfc(x)` for x in [-1,2], of range [0.0047,1.843], was bounded by
  [-1.122,1.173].  `SICModel` was right.
- `pow(x,n)` of an `SICVar` with a negative integer `n` returned `x^|n|`: `pow(x,-2)` for x in [0.5,3] was bounded by
  [0.25,9] for a range [0.111,4].  It is now `pow(inv(x),-n)`, as in `SCModel`.

New check: `test/POLYSYMB/SMODEL-MIXED-CHECK.cpp` -- 25 functions, alone and in a composite expression, in the two
models, with and without `MIXED_IA` (100 checks; 27 failed before).

### SPoly: assignment of the options

`SPoly::Options::operator=` copied `DISPLEN` into `DISPLINE`: an assignment turned the one-line display on unless
the number of digits was zero.

### Python: `FFMon`, `FFPoly` and `FFVect` refer to the nodes of the DAG

`pymcpp.FFMon` and `pymcpp.FFPoly` are keyed on pointers to DAG variables, and held the addresses of the Python
objects passed to their constructors -- freed as soon as these were collected: a polynomial returned by a function
that built it from local variables displayed other variables, then crashed.  The constructors and `FFPoly.var` now
take the node of the DAG that the variable stands for (`FFGraph::find_var`), which lives as long as the DAG does, the
rule that already holds for an `FFVar`; a variable that does not belong to a DAG raises `ValueError`.
`pymcpp.FFVect.__call__` returns its dependents as variables of their own, as `FFGraph.add_vars` does, in place of
references to the nodes of the DAG (the return fixed in `FFDet` and the operations on a symmetric matrix).  New
`src/pymcpp/check_ffpoly.py`, in the `check` target.

### SMon, SPoly: the power zero of a monomial, its exponents divided by zero, `monom` in the Chebyshev basis

Found while checking the Python binders (below), each reproduced before it was fixed:

- **`SMon::operator*=( 0 )`** kept the variables of the monomial at exponent zero.  The result compared equal to the
  constant monomial but was another key in a coefficient map (`lt_SMon` does not expect an exponent zero): a
  polynomial could hold two constant terms.  The power zero of a monomial is now the constant monomial.
- **`SMon::operator/=( 0 )`** was an integer division by zero -- a crash.  It throws `Exceptions::DIV`, as a factor
  above the least exponent does (the description of `DIV` said "greatest common exponent").
- **`monom( n, P, k, true )`** for sparse polynomials took the Chebyshev polynomial of the first factor only: the flag
  was not passed down the recursion, so that `monom(2, {x,y}, {2,3}, true)` was `T2(x) y^3`.
- An assertion of `SMon::operator-=` compared an iterator with the end of another map.

`test/POLYSYMB/SPOLY-CHECK.cpp` has six more checks (58).

### Python: `FFSPoly` and `SPolyBnd`; the binders of `SMon`, `FFMon`, `SPoly` and `FFPoly`

- **`pymcpp.FFSPoly`** (`src/pymcpp/ffspoly.cpp`): the three ways of inserting polynomials -- an `FFPoly`, an `SPoly`
  with a list of DAG variables, an `SPoly` with a dictionary -- and lists of polynomials; the options of the
  polynomials (`BOUNDER`, `BERNSTEIN_ORDER`, `REVAL`) and of their relaxations (`RELAX`, `SCMODORD`, ...), with the
  relaxation strategies of `FFDet` and the bounders of `SPolyBnd`.  Operands of different DAGs raise `ValueError`.
- **`pymcpp.SPolyBnd`** (`src/pymcpp/spolybnd.cpp`): `bound(pol, bndvar)` for an `SPoly` or an `FFPoly` over a box
  given as a dictionary of intervals -- [-1,1] for every variable without one -- with the options `BOUNDER` and
  `BERNSTEIN_ORDER`.
- New `src/pymcpp/check_ffspoly.py` (114 checks, in the `check` target) and `notebook/tutorial_spoly.ipynb`; a page
  for `FFSPoly` in the C++ documentation.

The binders of `SMon`, `FFMon`, `SPoly` and `FFPoly` were checked operation by operation:

- **Fixed: crashes.**  `mon / 0` (above) and `prod(n, v)` with fewer than `n` polynomials in `v`, which read past
  the list, ended the interpreter; the latter raises `ValueError`.
- **Fixed: errors without a description.**  The errors of the monomials -- a subtraction that is not defined, a
  division of the exponents -- were raised as "Caught an unknown exception!"; they are `RuntimeError` with the
  description of `SMon::Exceptions`.
- **Fixed: `display` ignored the options.**  The defaults of `SPoly.display` and `FFPoly.display` were the options at
  the import of the module, not at the call as documented.  A coefficient dictionary is accepted as well as a list
  of pairs.
- **Fixed: any integer was taken for a basis.**  A basis other than 0 (monomial) or 1 (Chebyshev) -- in a
  constructor, in `convert`, as `options.BASIS` -- gave a polynomial that displayed as the Chebyshev one and
  evaluated to something else, or to nothing.  `ValueError`.
- **Fixed: variables of different DAGs.**  The variables of a DAG are told apart by their type and index, so that
  `FFMon(x0) + FFMon(y0)` with `y0` of another DAG was `[x0]^2`, and a product of such `FFPoly` an assertion failure
  (or a wrong polynomial without assertions).  The constructors and the operations between monomials and between
  polynomials raise `ValueError`, as the operations between such variables raise an error.
- **Added.**  `-p` and `+p`; `p -= (mon, coef)` alongside `+=`; `k * mon`; the comparisons of monomials in the
  graded lexicographic order of the coefficient maps (`sorted`); `copy.copy` and `copy.deepcopy`; pickling of
  `SMon` and `SPoly`; `eval` at DAG variables, which gives the expression of the terms (numbers stand for
  constants).
- The documentation says what `setvar` holds (the variables of the terms the polynomial was built from, those that
  cancelled out included) and that a coefficient dictionary is taken as given, zero coefficients included.

`src/pymcpp/check_ffpoly.py` covers the above (121 checks, 54 before).

### SPolyBnd: no need of Armadillo; where the bases and the products are named

- **Armadillo.**  `spolybnd.hpp` included Armadillo whether or not MC++ was compiled with it (`MC__USE_ARMADILLO`).
  The class now needs no library: the Bernstein coefficients and the corner cuts are plain vectors, and the
  eigenvalue decompositions -- of the bounder `EIGEN` and of `factorize` -- are Armadillo's under
  `MC__USE_ARMADILLO`, as before, and by cyclic Jacobi rotations otherwise.  With Armadillo the results are those of
  before, bit for bit (cut dumps of 21 relaxations); without, the eigenvalues of 60 forms of up to 89 monomials
  agree with Armadillo's to 10 digits and the forms are recovered to 1e-13.
- **Changed: the corner cuts as data.**  `bernstein_cuts` and `add_bernstein_cuts` take
  `std::vector<std::vector<double>> slopes` -- `slopes[k]` holds the coefficients of cut `k` -- and
  `std::vector<double> shifts`, in place of `arma::mat` and `arma::vec`.  `mc::FFEXTERN` stores them so
  (`ffextern.hpp` no longer includes Armadillo itself; `scmodel.hpp`, `sicmodel.hpp`, `ellipsoid.hpp` and
  `ocbase.hpp` still do, unconditionally).
- **Changed: the enumerations.**  `SPolyBnd::Options` defined `BASIS_TYPE` and `PRODUCT_TYPE` without an option of
  either type.  The basis of a polynomial is that of `mc::SPoly`: `SPoly::Options::MONOM` and `CHEB` are the values
  of the basis arguments (`SPolyBnd::t_spoly::Options::CHEB`), and `SPolyBnd::Options::BASIS_TYPE` is gone.  The
  product of the basis functions of a monomial is an argument of `monomial` and `monomials`: `PRODUCT_TYPE` is an
  enumeration of the class, `SPolyBnd::BILINEAR` and `SPolyBnd::MULTILINEAR`.  CANON follows (`minlpbnd.hpp`).

`test/POLYSYMB/SPOLYREL-CHECK.cpp` checks the decompositions of 40 forms, whichever way they are computed (67
checks).

### Intervals of Boost, FILIB++ and PROFIL: the Chebyshev polynomials

`Op<T>::cheb` of the three interval libraries returned [-1,1] whatever the interval and the order -- order 0 and 1
included.  It is the range of the polynomial over the interval, as `mc::Interval` gives it: `mc::cheb_interval`
(`mcop.hpp`), from the values at the two ends, computed by the recurrence in the arithmetic of the library, and the
extreme values reached in between.  The interval is intersected with [-1,1], as `mc::Interval` does; one that does
not meet [-1,1] is an error (`std::domain_error`).  The wheels of `pymcpp` use Boost: `pymcpp.cheb(Interval(0,
0.5), 2)` was [-1,1] and is [-1,-0.5], and the bounds of a polynomial in the Chebyshev basis (`SPolyBnd`,
`FFSPoly`) over a box within [-1,1] are those of the C++ library with `mc::Interval`.  Checked with Boost only:
FILIB++ and PROFIL are not installed where this was written.  `test/POLYSYMB/SPOLYBND-CHECK.cpp`: 105 checks.

### External operations: operands of different DAGs are refused

An external operation -- `FFDet`, `FFSPoly`, a network, any of them -- took the DAG of its first operand in one and
made the operands of another DAG operands as they were: the operation was inserted without an error, with nodes of
the other DAG among its operands.  The insertion (`FFBase::_insert_nary_external_operation`, every form, and the
binary one) and `FFHOME::_dag_of`, before a home is made, now throw `FFBase::Exceptions::DAG`, as an operation
between variables of different DAGs does.  In Python the errors of the DAG are `RuntimeError` with their
description, where they were "Caught an unknown exception!".  `check_ffdet.py`: 52 checks.

### FFSPoly: polynomial parts of the dense polynomial models

`FFSPoly::polynomial(CVar)` and `polynomial(TVar)` give the polynomial part of a dense Chebyshev or Taylor model as
a sparse polynomial in the scaled variables of the model -- the terms that are not zero, in the Chebyshev or the
monomial basis, keyed by the positions of the variables -- and `FFSPoly::scaled(model, X)` these variables as
expressions of the DAG variables `X`, as the sparse models had them.  `ffspoly.hpp` includes neither `cmodel.hpp`
nor `tmodel.hpp`.  In Python: `FFSPoly.polynomial(var)` for `CVar`, `TVar`, `SCVar` and `SICVar` (the latter with
the bound of the rest of the coefficients), `FFSPoly.scaled(model, var)` with a list or a dictionary.
`test/POLYSYMB/FFSPOLY-CHECK.cpp`: 59 checks; `check_ffspoly.py`: 127 checks.

### Python: `prod` and `monom` of FFDep and FFInv; the ABI fingerprint

`prod(n, x)` and `monom(n, x, k)` of `FFDep` and `FFInv` read past the list with `n` beyond its length, as those
of the polynomials did: `ValueError`.  The ABI fingerprint lists the sparse polynomials and their lifting too
(`SMon`, `SPoly`, `FFMon`, `FFPoly`, `FFSPoly`, `SLiftEnv`, `SLiftVar`); the record for 5.2 on linux-x86_64 is
updated.  `check_ffpoly.py`: 123 checks.

### FFSPoly: directly on FFEXTERN; monomials shared in the relaxation AUX; choice of the products

* **`SPoly(var, coef, BASIS)`.**  The constructor of a polynomial from a variable takes a basis, as those from a
  monomial and from a map of monomials do: a variable alone is the same in both bases, and the basis given is the
  one of the powers and products formed from it.  In Python, `SPoly(0, basis=SPoly.Options.CHEB)` and
  `FFPoly(X[0], basis=...)` were refused (`TypeError`), and only `SPoly(SMon(0), basis=...)` gave a variable whose
  products are in the Chebyshev basis.
* **Hierarchy.**  `FFSPoly` derives from `FFEXTERN<T,SPolyMap<T>>` directly, not through `FFMAP`: it is an
  operation with an evaluation and a differentiation of its own -- its derivative is another `FFSPoly`, on the
  derivative polynomials -- as `FFDAGEXT` is.  It used `FFMAP` for the dispatch of the evaluation over the
  arithmetics only, replaced its insertion and its differentiation, and `SPolyMap::Options` carried `TANGENT` and
  `ADJOINT` unused: both are removed.  No change of results: the cuts of the relaxations SCM and MC of 30 cases are
  identical to the bit, and so are those of AUX for the other operations (`FFDAGEXT`, `FFDet`).
* **`FFEXTERN`: virtual steps for the relaxation AUX** (`_propagate_AUX`, `_cuts_AUX`), as for SCM.  By default the
  object evaluates its expression tree in the polyhedral image of the operation, as before; an operation with a
  relaxation of its own in auxiliary variables writes its variables and cuts there.
* **Relaxation AUX of `FFSPoly`.**  One auxiliary variable per monomial, shared by the polynomials of the operation
  (`SPolyMap::monomials`); each polynomial is one equality, linear in its monomials
  (`SPolyBnd::add_monomial_cuts`), in place of a chain of sums with an auxiliary variable each; each monomial is
  the product of the basis functions of its operands.  On 19 polynomial cases the relaxation is as tight as before
  -- the same mean width at 80 points of each box, by linear programming, and one case tighter through the range of
  the bounders -- with 3 to 15 fewer auxiliary variables and 3 to 15 fewer cuts; two polynomials with a monomial in
  four operands in common take 9 auxiliary variables and 42 cuts in one operation, 12 and 54 in two.  The range of a
  result in the image is now the termwise one intersected with that of the bounders (`options.BOUNDER`).
* **`options.PRODUCT`** (`BILINEAR`, the default, or `MULTILINEAR`; `SPolyBnd::PRODUCT_TYPE`): how a monomial with
  three basis functions or more is relaxed.  BILINEAR: a chain of binary products in the order of the operands, the
  monomials sharing their common partial products.  MULTILINEAR: the envelopes of the multilinear term where the
  ranges of the basis functions are all centred at zero -- Chebyshev polynomials of operands in [-1,1], odd powers
  over centred ranges -- and the chain otherwise.  Over a box centred at zero the chain encloses one monomial exactly
  as tightly as its envelopes (the facets of the envelopes are combinations of the bilinear ones; measured equal to
  1e-7), so that MULTILINEAR is never the tighter of the two: it trades the auxiliary variables of the partial
  products for a number of cuts that doubles with each basis function (9 auxiliary variables and 52 cuts against 6
  and 60 on the example above in the Chebyshev basis), and it loses what the shared partial products say about
  several monomials together (mean width 2.58 against 2.22 on a polynomial with odd powers in products over
  [-1,1]^3).
* **`PolImg`: a multilinear term over ranges that are not centred at zero** (`prod(n, x)` in a DAG,
  `append_cuts_PROD`) is relaxed as a chain of binary products in the order of the operands, with auxiliary
  variables for the partial products, in place of the exception `NOTALLOWED`.
* **Python.**  `FFSPoly.Options.PRODUCT`, with `FFSPoly.Options.BILINEAR` and `MULTILINEAR` (the enumeration
  `SPolyBnd.PRODUCT_TYPE`).

`test/POLYSYMB/FFSPOLY-CHECK.cpp`: 73 checks, with the cuts of the relaxation AUX solved for their auxiliary
variables at the points of the graph by a small simplex method; `SPOLYREL-CHECK.cpp`: 67; `SPOLY-CHECK.cpp`: 60.
`check_ffpoly.py`: 130 checks; `check_ffspoly.py`: 150 checks, those by linear programming with SciPy where it is
installed.  `notebook/tutorial_spoly.ipynb` builds polynomials from variables in the Chebyshev basis, compares the
bounds of the relaxations MC, AUX and SCM by linear programming, draws them along a line, and shows the two products
and the monomials shared by several polynomials.  The ABI fingerprint of `FFSPoly` changes (1216 to 1408 bytes); the
record for 5.2 on linux-x86_64 is updated.

### SQuad: quadratic forms of sparse polynomials, back from CANON

`squad.hpp` (in MC++ again: it had moved to CANON): `mc::SQuad<KEY,COMP>` reformulates a set of sparse polynomials
(`mc::SPoly`) as quadratic forms in a vector of monomials, with auxiliary monomials, their defining equalities and
optional reduction constraints (`process`, `MatFct`, `MatRed`), positive semi-definite conditions (`tighten`,
`MatPSD`), parameters treated like coefficients (`set_parameter`, `ParFct`) and a check against the polynomials
(`check`).  The class is the one of CANON without the minimisation of the number of auxiliary variables by
mixed-integer programming, which stays there in `mc::SQuadOpt`, derived from it: `mc::SQuad` needs no solver.

* **Options of a derived class.**  `SQuad::options` is a reference: to the options of the object, or to those of a
  class derived from `mc::SQuad` whose options extend `SQuad::Options` (protected constructors `SQuad(Options&)` and
  `SQuad(SQuad const&, Options&)`), so that the members of `mc::SQuad` and those of the derived class read one set
  of options.  Options are still copied with the object.
* **No LAPACK wrapper.**  `separate` and `factorize` are those of `mc::SPolyBnd`, whatever `MC__USE_ARMADILLO`.
* **Exceptions**: `mc::SQuad::Exceptions` has `INTERNAL` only; the errors of the optimisation are CANON's.
* **Python**: `pymcpp.SQuad` (polynomials `SPoly`) and `pymcpp.FFQuad` (polynomials `FFPoly`), with `process`,
  `check`, `tighten`, `set_parameter`, `erase_fct`, `poly`, `SetMon`, `MatFct`, `ParFct`, `MatRed`, `MatPSD` and
  `options`; a quadratic form is a dictionary `{(monomial, monomial): coefficient}`.  CANON's `SQuadOpt` and
  `FFQuadOpt` are subclasses of them.
* **Tests** (from `canon/test/POLYSYMB`): `test/POLYSYMB/SQUAD-CHECK.cpp`, 45 checks, 5 of them of a derived class
  with options of its own; the demonstrations `SQUAD-TEST.cpp` (without the optimisation and the search for
  reductions of CANON) and `SCM-QUAD-2D.cpp`; `src/pymcpp/check_squad.py`, 74 checks.  The quadratic forms are those
  of CANON before the move: its checks of `SQuad`, run on `SQuadOpt`, print what they printed.

### FFSPoly: the polynomials as quadratic forms in the relaxation AUX

`options.AUXFORM`, a set of `MONOM` and `QUAD` (`{MONOM}` by default, and if empty): the forms of the polynomials
whose cuts the relaxation AUX of `FFSPoly` appends.  `MONOM` is the relaxation as it was: one equality per polynomial,
linear in its monomials, each monomial the product of the basis functions of its operands (`options.PRODUCT`).
With `QUAD`, the polynomials of the operation in a basis are quadratic forms in a vector of monomials, built by
`mc::SQuad` for all of them (`SPolyMap::quadratic`, kept with the map and rebuilt when its options change): one
equality per polynomial and one per auxiliary monomial of the vector, quadratic in the monomials
(`SPolyBnd::add_quadratic_cuts`).  Every product of two monomials is an auxiliary variable with the cuts of a
bilinear term or of a square, or stays a quadratic term of the cuts in an image that keeps them (`ALLOW_QUAD` and
`AGGREG_LQ`).  With both forms, the cuts are on the same variables for the monomials that the forms have in
common.

* **`options.SQUAD`**: the options of `mc::SQuad` (`ORDER`, `PREPROC`, `REDUC`, ...); the basis is that of the
  polynomials.  The member is not named `QUAD`, which is the enumerator of the form in the same scope.
* **`options.DCCUTS`** (0, 1 or 2): the products of two monomials separately; each separable part of a form
  decomposed into squares of linear terms in the monomials (difference of convex terms) in place of its products;
  or both -- by two calls of `add_quadratic_cuts`, whose `QuadOptions::DCCUTS` stays a flag.  `options.DCTOL` and
  `options.DCMAXRATIO` are those of `SPolyBnd::QuadOptions`.
* **`options.PSDCUTS`** (0, 1 or 2): the positive semi-definite conditions of `SQuad::tighten` on pairs of
  monomials, and on triplets too.
* **Measured**, by linear programming over the cuts.  The six-hump camel function over [-2,2]x[-1,1] (range
  [-1.03, 5.73]): [-38.68, 42.41] with `MONOM` (35 cuts, 6 auxiliary variables), [-11.80, 7.40] with `QUAD` (36, 9),
  [-11.11, 7.15] with `PSDCUTS = 1` (44, 9).  (x²-y)²+(x-1)² expanded, over [-1.5,1.5]x[-0.5,2]: lower bound -3.88
  with `MONOM`, -2.80 with `QUAD`, -0.73 with `DCCUTS = 1`, 0 with `PSDCUTS = 1`.  Neither form is the tighter in
  general (x²y-xy²+x²y²-xy over [-1,1]²: -2 with `MONOM`, -3 with `QUAD`), and both together are at least as tight
  as each: on two polynomials of degree four in four operands, [-2.55, 0.60] with `MONOM`, [-2.30, 0.68] with
  `QUAD`, [-2.30, 0.60] with both.  The cuts of every setting have a solution at every sampled point of the graph
  of the polynomials, in both bases, over boxes within and beyond [-1,1]^n.
* **Python.**  `FFSPoly.Options.AUXFORM` (the set `AUXFORM_FFSPOLY` of `FFSPoly.Options.AUXFORM_TYPE`, with
  `FFSPoly.Options.MONOM` and `QUAD`; any iterable may be assigned), `SQUAD` (`SQuad.Options`), `DCCUTS`, `DCTOL`,
  `DCMAXRATIO`, `PSDCUTS`.
* **Fixed: `SQuad::tighten` under `NDEBUG`.**  The terms of the positive semi-definite conditions were inserted
  inside `assert`: compiled with `-DNDEBUG`, `MatPSD` held as many forms as without, all empty (6 forms and 0 terms
  for 18 on two polynomials in two variables).  The builds of MC++ and CANON do not define `NDEBUG`; a program
  including the headers may.
* **Fixed: `SQuad::tighten` left out none of the conditions it meant to.**  In the monomial basis, a monomial
  whose exponents are all even is not negative, and the square of a sum of such monomials says nothing that their
  signs do not: it was meant to be left out.  The test read `!mon.gcexp() % 2`, which is `(!mon.gcexp()) % 2` --
  true for the constant monomial alone, never for two monomials -- so that every such condition was kept.  It is
  now `mon.gcexp() % 2 == 0`; and the squares of the sums of two such monomials are left out with triplets too,
  where they were kept only because the conditions on triplets were built on them.  The conditions of the six-hump
  camel function go from 10 to 8 (`(1 + x²)²` and `(1 + y²)²` are gone), those of a form in x², y² and z² with
  triplets from 34 to 24; none changes in the Chebyshev basis.  The relaxations are the same with fewer cuts: on
  70 relaxations of `FFSPoly` with `PSDCUTS` (7 sets of polynomials, both bases, 5 settings), the 2340 bounds
  compared by linear programming are equal to 2e-15, with 1 to 10 fewer cuts in 25 of the 35 in the monomial basis;
  the bounds of CANON's `MINLPBND` with `PSDQUADCUTS` on 4 models are equal to 9 digits, with fewer cuts in the
  quadratisations in the monomial basis.  This holds for a relaxation whose variables for such monomials have
  ranges that are not negative, as those of `FFSPoly` and `MINLPBND` do.  `SQUAD-CHECK.cpp`: 50 checks;
  `check_squad.py`: 78.

`test/POLYSYMB/FFSPOLY-CHECK.cpp`: 91 checks, the bounds over the cuts by bisection on the feasibility of a small
simplex method, in agreement with SciPy's; `SQUAD-CHECK.cpp`: 46.  `check_ffspoly.py`: 182 checks.  The notebook
`notebook/tutorial_spoly.ipynb` is renamed `notebook/ffspoly.ipynb`, with a section on the quadratic forms.
`FFSPoly<I>` changes size (1408 to 1600 bytes); the ABI record for 5.2 on linux-x86_64 is updated.

### Notebooks: `ffann`, `ffkan`, the scripts as notebooks, `polimage` with SciPy

* **`notebook/ffann.ipynb`** replaces `ann.ipynb`, `tutorial_ann.ipynb` and `tutorial_nn.ipynb`.  It is
  `tutorial_ann` -- data, an `ANNFit` read from ONNX in a DAG, Adam on the loss and gradient of the DAG, an `ANN`
  from the trained weights, `FFANN` in a DAG -- for a network with ReLU activations.  The ONNX file is written by
  PyTorch's current exporter (`dynamo=True`), with the weights kept in the file (`external_data=False`:
  `ANNFit.read_data` does not read weights stored beside the file, the default of that exporter); the TorchScript
  exporter, deprecated since PyTorch 2.9, is no longer called.  The exporter needs the `onnxscript` package, added
  to `notebook/pyproject.toml`; without it the notebook writes the graph with the `onnx` package.
* **`notebook/ffkan.ipynb`** (new): the same five steps for a Kolmogorov-Arnold network with piecewise-linear
  edges -- a `KANFit` 2-8-8-1 with 7 ReLU terms an edge (2024 parameters) started from `KANFit.initial`, in a DAG
  with `FFKANFit` and its adjoint; the loss and gradient checked against the same network written in PyTorch
  (4e-16); Adam; a `KAN` from the trained parameters, its edges drawn; `FFKAN` in a DAG, with derivatives, interval
  bounds and McCormick relaxations.
* **`notebook/polimage.ipynb`**: the linear programs over the cuts are solved with `scipy.optimize.linprog` in
  place of Gurobi; the relaxation is drawn from above as well as from below.
* **The scripts of `notebook/` are notebooks**: `ffcustom`, `fflin`, `slift` and `dag_incidence` (the last without
  its command line), with the code of the scripts and a few lines of text.  `ffunc.py` and `tutorial_ann.py` were
  exports of notebooks, and `generate_relaxations_3d.py` and `generate_relaxations_3d2.py` drew the figure of
  `joss_paper.ipynb` (and saved it for the paper): removed.
* **Removed**: `ann.ipynb`, `tutorial_nn.ipynb`, `tutorial_ann.ipynb`, the eight scripts, `peak_ReLU_20L2.pt`
  (read by `ann.ipynb`; `test/ML` has its own) and `polimage.lp` (written by Gurobi).  The networks
  `test/ML/ackley2d_*.pt` that `tutorial_nn.ipynb` read stay, for `test/ML/sim_NN.cpp`.
* `notebook/README.md` lists the notebooks, what each shows and what it needs; `docs/tutorials.rst`,
  `README_PYPI.md` (which linked a `sim_NN.ipynb` that does not exist), `README.md`, `INSTALL.md` and the
  installation of the notebooks in `CMakeLists.txt` follow.

### SPolyBnd, PolImg: the variables of monomials in an image without a DAG

The relaxation of a polynomial through its monomials needed a DAG for one step: the variables of the monomials,
with the cuts of the powers or Chebyshev polynomials of the variables and of their products.  `FFSPoly` evaluated
an expression tree of its map in an image of its own; CANON inserts the monomials in the DAG of the model.

* **`PolImg::append_cuts_IPOW`, `append_cuts_CHEB`**: the cuts of `x^k` and `T_k(x)` for a variable of the image
  -- of a DAG, auxiliary, or a constant -- beside `append_cuts_TIMES`, `append_cuts_SQR` and `append_cuts_PROD`.
  They are the cuts of the DAG operations (`_add_cuts_IPOW` and `_add_cuts_CHEB` are split as those of a product
  and of a square already were): identical on 25 cases, 181 cuts.  They are linear whatever `options.ALLOW_NLIN`,
  which leaves an operation of a DAG to a solver: without an operation, nothing names the function.
* **`SPolyBnd::add_monomial_variables`** (static; for a coefficient map or a set of monomials): appends to an image
  the variables of the monomials, from the polyhedral variables of the variables, and fills the map that
  `add_monomial_cuts` and `add_quadratic_cuts` take.  A basis function is a power, or a Chebyshev polynomial: with
  the cuts of `append_cuts_CHEB` for a variable that ranges over [-1,1], by the recurrence for another -- variable
  by variable.  Products are chains with an auxiliary variable for each partial product, or multilinear terms where
  the ranges are centred (`product`).  Basis functions and partial products are entered in the map under their own
  monomials, so that polynomials given one after the other share them.  With `relax` off, the monomials of order
  two or more are auxiliary variables with their ranges and no cut, for the equalities of quadratic forms to
  define.  `SPolyBnd::monomial_range` is that range: the product of the ranges of the basis functions, a Chebyshev
  polynomial of a variable within [-1,1] with its own range rather than the bound of the recurrence.
* **The program can make the variables of the monomials**: a last argument `newvar(mon, range)` of
  `add_monomial_variables` returns the variable of a monomial of order two or more -- basis functions and partial
  products included -- in place of an auxiliary variable.  An auxiliary variable lasts as long as the cuts of the
  image and holds no breakpoints (`PolVar::add_breakpt` needs a variable of a DAG); a program that refines its
  relaxation with breakpoints on the monomials gives them free variables of a DAG this way, which keep their
  breakpoints from an image to the next.  Same cuts as with auxiliary variables; a variable made in another image
  is refused (`Exceptions::IMAGE`).  By MIP on three polynomials with products of squares, five refinements at the
  point of the relaxation: the bounds stay valid, and rise further with the breakpoints on the monomials than on
  the variables alone (-0.99 to -0.18 for one of minimum -0.001; no change for a polynomial without such products).
* **`FFSPoly`: the relaxation AUX is these calls.**  `_cuts_AUX` calls `add_monomial_variables`, then
  `add_monomial_cuts` and `add_quadratic_cuts`; no expression tree is evaluated for it (the tree stays for the
  backward propagation).  `SPolyMap::monomials` and its dictionary are removed.  Three things change with it.  The
  Chebyshev polynomials were expanded for all the operands as soon as one at a power above one did not range over
  [-1,1]; the choice is now made operand by operand.  An expanded polynomial of an operand within [-1,1] has the
  range of the Chebyshev polynomial.  And with both forms of `AUXFORM`, the vector of monomials of the quadratic
  forms takes the basis functions and the partial products of the form MONOM, with their cuts, where it only took
  its monomials.  By LP on 196 relaxations (14 sets of polynomials and boxes, both bases, 7 settings of the forms),
  6048 bounds of the results over the box and with the operands at a point: none looser (1.4e-14), 362 tighter, by
  up to 3.0; the form QUAD alone and the form MONOM in the monomial basis are unchanged; all the pointwise bounds
  hold the values of the polynomials.  The images are smaller: over the 112 relaxations with the form MONOM,
  10656 cuts become 10528 and 2415 auxiliary variables 2181.
* **Fixed: the cuts of a Chebyshev operation were wrong for an operand range with one end at -1 or 1.**
  `PolImg::_add_cuts_CHEB` makes the cuts of `T_k` over [-1,1] and refuses another range, but its test threw only
  when both ends differed (`&&` for `||`): over [-1,0.8], [-0.5,1] or [0,1] it went on with the secant between the
  ends of the range, which does not bound the polynomial.  `T_4` over [-1,0.8]: cuts violated at 184 of 401 points
  of the graph, by up to 1.9; over [-0.5,1], at 400.  Such a range is now refused (`Exceptions::CHEB`), for the
  operation of a DAG and for `append_cuts_CHEB`; a check of `SPOLYREL-CHECK.cpp` relaxed Chebyshev operations over
  [-0.5,1]^4 without looking at the cuts, and now expects the refusal.  `add_monomial_variables` and `FFSPoly` only
  ask for these cuts over [-1,1].
* **Fixed on the way**: `PolImg::_add_cuts_CHEB` with a constant operand appended the cut and went on to look the
  constant up among the variables of the image (no return); by inspection, a DAG folds such an operation.

`test/POLYSYMB/SPOLYREL-CHECK.cpp`: 98 checks (31 new).  `FFSPoly<I>` changes size (1600 to 1216 bytes); the ABI
record for 5.2 on linux-x86_64 is updated.

### PolImg: the cuts at breakpoints can be added to those of the sandwich rule

The outer approximation of the convex side of a univariate term has at most `SANDWICH_MAXCUT` linearization cuts.
With breakpoints on the operand, the cuts at the ends and at the breakpoints come first and count in that number:
the points of `SANDWICH_RULE` only fill what is left, so that up to `SANDWICH_MAXCUT`-2 breakpoints displace them
without adding a cut.  A relaxation refined with more breakpoints can then be looser on that side -- the piecewise
cuts of the other side and of the products only tighten.  Seen in CANON on `x^2*y^2 - x^2 - y^2 + (x^4+y^4)/2`: the
bound went from -0.9375 to -1.0078 at the second refinement, below the bound without breakpoints (-1), the
tangents of `x^2` over [-1.5,2] having moved from {-1.5, -0.625, 0.25, 1.125, 2} to {-1.5, -1.25, -1.075, 0.4625,
2}.  The relaxations are valid throughout.

* **`PolImg::Options::SANDWICH_ADDBKPT`** (off by default: nothing changes without it): the cuts over the range are
  made as without breakpoints, then one is added at each breakpoint where there is none yet.  The cuts only
  accumulate from a refinement to the next, at the price of up to `SANDWICH_MAXCUT`-2 more cuts for each term --
  rows in two variables of the image, no variable and no binary.  In Python, `PolImg.Options.SANDWICH_ADDBKPT`.
  With it the sequence above is -1, -1, -0.625, -0.625, -0.547, -0.531, -0.531, with 252 cuts after six
  refinements for 240.  The option is declared where `PolImg::Options` had room: the size of the class and the
  offsets of its other options are unchanged.

`test/POLYSYMB/SPOLYREL-CHECK.cpp`: 100 checks (2 new).

### Taylor and Chebyshev models: the move constructor of a variable

The move constructor of `mc::PolyVar`, the base of the variables of the dense Taylor and Chebyshev models (`TVar`,
`CVar`), swapped two members that it had not initialised: the flag of the bounds by order (`_bndord_uptd`) and the
pointer to the remainder (`_bndrem`).  The values moved were right, but reading the uninitialised flag is undefined
behaviour, which the sanitizer reports (`load of value 200, which is not a valid value for type 'bool'`), and the
variable moved from was left with both members indeterminate.  They are initialised.

### FFHOME: an object may read the options of its home

`ffhome_traits<O>` may define `copy( O const& obj, std::shared_ptr<OPT> const& popt )` besides `copy( obj )`: the
copy that a home holds -- made at the first insertion of the object in a DAG, or for a copy of the DAG -- is then
made with the options of that home, which it can read.  This is how `mc::Det` takes the options of `FFDet`: without
it, the copy in a DAG would keep options of its own, out of reach after the insertion, and a copy of the DAG would
read the options of the original.  Classes whose traits define `copy( obj )` only are unchanged.

### Building with the Torch option from the source distribution

The commands of `docs/index.rst` installed the build requirements without pinning pybind11, and the source
distribution has no `extern/pybind11`: a Torch-enabled `pymcpp` built from it took the latest pybind11 (3.1) or the
copy that PyTorch bundles in its include directory (3.1 with torch 2.15), whose internals differ from those of 3.0.4
-- and it would not exchange objects with the `cronos-mcpp` and `canon-mcpp` wheels.  The commands now pin
`pybind11==3.0.4` (`docs/index.rst`, and a new paragraph of `INSTALL.md`); CMake puts the include directory of the
pybind11 it finds ahead of PyTorch's, as it does for the vendored copy, and warns about a pybind11 other than 3.0.x.

### FFDom: the constructors default to Legendre-Gauss-Radau nodes

`FFDom( lo, up, n_elem )`, `FFDom( elem_bnd )` and `FFDom( lo, elem_len )` took Legendre-Gauss nodes (`LG`) when no
type was given, while a default-constructed `FFDom` -- the member's own default -- has Legendre-Gauss-Radau nodes
(`LGR`): the same domain had two node families depending on how it was written.  The three constructors now default
to `LGR`, with 4 nodes as before.  **Source change:** a domain declared without a type changes node family; give
`FFDom::LG` to keep Gauss nodes.  Nothing in MC++ relies on the default.

### Names: `ANN` and `ANNFit` for `MLP` and `MLPREG`; `ann.hpp`, `annfit.hpp`, `kan.hpp`

The multilayer perceptron `mc::MLP` is now `mc::ANN`, and `mc::MLPREG`, the same network with its weights
as variables, is `mc::ANNFit` -- beside `mc::KAN` and `mc::KANFit` (below).  Their operations in a DAG, all
aliases of `FFMAP` (below), are `FFANN`, `FFGradANN`, `FFTanANN`, `FFAdjANN` and `FFANNFit`, `FFGradANNFit`,
`FFTanANNFit`, `FFAdjANNFit`; the network of an operation is returned by `map()`; the operations display as
`ANN[...]` and `ANNFit[...]`.  The headers are named after the
networks, the operations being in `ffmap.hpp`: `ann.hpp` (was `ffmlp.hpp`), `annfit.hpp` (was
`ffmlpreg.hpp`) and `kan.hpp` (was `ffkan.hpp`).  The entries below use the new names.

* Kept for one version, deprecated: the header `ffmlp.hpp`, which includes `ann.hpp` and declares `MLP`,
  `FFGradMLP`, `FFTanMLP` and `FFAdjMLP` as aliases of the new names, and `FFMLP` as a class derived from
  `FFANN` that keeps the accessor `pMLP()` of 5.1 (the network of an operation is now `map()`); and in Python
  `pymcpp.MLP` and `pymcpp.FFMLP`, which return `ANN` and `FFANN` with a `DeprecationWarning` and are not
  listed in the type stub.
* Not kept: `MLPREG`, `FFMLPREG` and `ffmlpreg.hpp`, whose interface changes in this version anyway; in
  Python, the keyword `mlp` of `FFMLP.__call__` is `ann`, the property `FFMLP.MLP` is `FFANN.ANN`, and
  `RELAX_FFMLP` is `RELAX_FFANN`.
* The tests and notebooks follow: `test/ML/test_ANN*.cpp`, `test_ANNFit*.cpp`, `notebook/ann.ipynb`,
  `notebook/tutorial_ann.ipynb`.

### HSL removed

`mchsl.hpp` (`mc::FFHSL`, wrapping the HSL routines MC13, MC21 and MC33) is removed, with the CMake option
`ENABLE_HSL`, the macro `MC__USE_HSL` and the `FLAG_HSL`/`LIB_HSL` settings of `makeoptions.mk`: nothing in MC++
used it.  Its successor is CRONOS's `ffblock.hpp` (`mc::FFBLOCK`), which uses HSL under `CRONOS__WITH_HSL` and
SuiteSparse BTF otherwise.

### Constraint propagation through products with Boost intervals

The backward propagation of `FFGraph::reval` tightened each factor of `z = x*y` with `z/y` (and the divisor
of `z = x/y` with `x/z`).  When the result and the other operand both contain zero, the tightened operand is
unconstrained, since `y` may be zero.  `mc::Interval` throws on a divisor containing zero, and the operation
was skipped; Boost returns `[0,0]/[0,1] = [0,0]`, and the factor was forced to zero.  With Boost intervals,
constraint propagation could then report a feasible model as infeasible, e.g. with complementarity
constraints `mu*g = 0` and `mu` in `[0,1]` (CANON's first-order optimality cuts).  The tightening is now
skipped in that case, whatever the interval arithmetic; results with `mc::Interval` are unchanged.

### Hyperbolic tangent and cosine with PROFIL intervals

`mcprofil.hpp` passed `tanh` and `cosh` on to PROFIL, which evaluates them from `exp` in interval arithmetic,
`tanh` as `(e^x-e^-x)/(e^x+e^-x)`.  On an interval this overestimates without limit (`tanh([-2,2])` came out as
`[-26.8,26.8]`, `tanh([-400,400])` as `[-inf,inf]`) and gives NaN once `exp` overflows; `cosh` was up to twice
too wide and could go below one.  A network with `tanh` activations then had infinite or NaN bounds, and
a model built on it could be reported infeasible.  Both are now bounded from their values at points, still in
PROFIL's rounded arithmetic: the end points for `tanh`, kept within `[-1,1]`, and the points of least and
greatest magnitude for `cosh`.

### Constraint propagation through a linear sum in linear time

The backward propagation through `FFLin` summed the terms of the other operands afresh for each operand: a
number of interval operations quadratic in the number of operands.  The constraint propagation of an `ANN`
runs through such sums, about 127,000 interval operations a pass for three hidden layers of 40 neurons.  The
terms are now summed once, backwards then forwards, which gives the same bounds in a linear number of
operations.  In CANON's `ann_peaks` example, for the same search, constraint propagation takes 10 s instead
of 68 s with Boost intervals, and 1.9 s instead of 7.5 s with `mc::Interval`.

### Constraint propagation: a bound that is not a number is no information

`FFGraph::reval` intersected the ranges it propagates with whatever an operation returned.  A result with a
NaN bound -- an operation that fails in the arithmetic: infinity over infinity after an overflow, zero times
an unbounded range, `tanh` of a wide range with PROFIL before the fix above -- made the propagation report
infeasibility with Boost and PROFIL intervals, and put NaN bounds on the variables with `mc::Interval`.  Such
a result is now left unbounded in the forward pass and skipped in the backward pass, as when the operation
throws.  `FFOp::_inter` is the intersection to use in the `reval` of an external operation, as `FFLin` does.
Boost also returns such bounds for an operation undefined on a whole range, e.g. the square root of a
negative range: this alone no longer makes the propagation infeasible, as with `mc::Interval` and PROFIL,
where the operation throws.  Test: `test/DAG/DAG_reval_nan`.

### Secant cuts over narrow ranges

`PolImg` writes the secant of a univariate term through `(xL,yL)` and `(xU,yU)` as
`(xU-xL)·Y - (yU-yL)·X <= (xU-xL)·yL - (yU-yL)·xL`, without a division; both coefficients vanish with the range
of `X`.  LP solvers discard the coefficients under a threshold (1e-13 in Gurobi, 1e-9 in HiGHS) and scale their
rows: over a range of width 1e-13 the cut for `x^2` lost its `X` term in Gurobi, what was left of it was
infeasible on its own, and a polyhedral relaxation that held the solution of the model was reported infeasible;
HiGHS lost one or both terms from widths of 1e-9.  The row is the same, but when both coefficients are below 0.5
it is now multiplied by the power of two that brings the larger one into [0.5,1), which changes no digit of it,
and its right-hand side is taken from the end point that leaves both of them on the feasible side (the two
agree but for the rounding of the products).  `PolImg::add_secant_cut` appends it, for the convex and concave
univariate terms, the piecewise-linear terms between two knots and the absolute value; cuts over ranges of 0.5
or more are as before.  `test/RELAX/LINREL_secant.cpp` checks the cuts of seven terms over ranges from 1e-3 down
to a few units in the last place.

### McCormick relaxations computed by several threads

The envelopes of the univariate terms in `mccormick.hpp` (`tanh`, `erf`, `atan`, `sinh`, odd powers, Chebyshev
polynomials, `cos` and `sin`, `tan`, `asin` and `acos`, the step functions) returned their value and slope in
an array that was `static` in the function, hence shared by all the threads of the process.  A thread could
read the envelope that another thread had just written for another range, and its relaxation or subgradient was
then that of the other term: not a relaxation of its own.  With two threads on two cores, about one relaxation
of `tanh` in a thousand differed from the one computed by a thread alone.  In CANON, a set enclosure on eight
threads of a network with `tanh` activations, relaxed by McCormick propagation (`ANN::Options::MC`), had a part
of the set contracted away for it.  These arrays are now `thread_local`, and so are the iteration counters of
the golden-section searches in `mccormick.hpp`, `polimage.hpp` and `tmodel.hpp`, which were shared too.  The
values on one thread are unchanged, and so is the cost.  Test: `test/MCCORMICK/MC_threads`.

### Cuts for squares and products of auxiliary variables in a polyhedral image

`PolImg::append_cuts_SQR` and `PolImg::append_cuts_TIMES` add the cuts of a square or a product between
variables of an image, outside the evaluation of a DAG.  They found their operands through the DAG variable,
so an operand that is an auxiliary variable of the image (`PolVar(PolImg*, range)`, e.g. a linear combination
of variables defined by a cut) failed an assertion, and was a null pointer dereference under `NDEBUG`.  Each
operand may now be a DAG variable, an auxiliary variable or a constant (`PolVar(double)`); a variable that
does not belong to the image throws `PolImg::Exceptions::ENVMIS`.  An auxiliary variable now holds the
subdivision of its own range: without it the semilinear cuts failed on such a variable with
`BREAKPOINT_TYPE` `CONT` or `BIN` (the default).  The cuts for DAG variables are unchanged, and no class
changes layout.  `test/RELAX/LINREL_aux.cpp` checks the new cuts on a grid of points.  CANON's cuts from the
eigenvalue decomposition of quadratic forms (`MINLPBND::Options::DCQUADCUTS`) need this.

### Functions that do not depend on the variables in a polyhedral image or a sparse lifting

`PolImg::generate_cuts` reached the subtree of each dependent through its DAG variable, which a constant
dependent -- the zero objective of a feasibility problem, say -- does not have: a null pointer dereference.
A dependent without DAG variable, a constant or an auxiliary variable of the image, is now skipped, as there
are no cuts to generate for it.  `SLiftEnv::insert_dag` asserted on the zero polynomial, which it now
inserts as the constant 0.  No class changes layout.  `test/RELAX/LINREL_constant.cpp` checks both (it
crashed before the change).  CANON's models without objective (`MINLPBND`, `MINLPREF`) rely on this.

### Multilayer perceptrons in the reverse mode of AD

`FFANN` and `FFANNFit` could not be evaluated in `BADType<double>` (`mc::B`, or `fadbad::B` under
`MC__USE_FADBAD`): a numeric reverse-mode gradient of a DAG holding either threw, so that CANON's `NLPSLV`
with `GRADMETH = BAD` stopped before its first iteration.  Each output of the network is now one node of the
tape, whose partial derivatives are the Jacobian of the network computed by `ANN::grad` or `ANNFit::grad` in
double precision, rather than one node per neuron.  `mc::B::_nary` makes a node with n operands, and
`mc::bad_node` does so for either reverse-mode type.  On the training loss of a network with 2 inputs, 3
layers of 40 and one output over 100 samples (3441 weights), the gradient takes 7 ms, against 53 ms for the
symbolic gradient `FFGraph::BAD` (345,000 operations, 1.8 s to build); the two agree to 2e-17.  No class
changes layout.  `test/ML/test_ANN_reverse.cpp` compares the reverse mode with the forward mode and the
symbolic gradient, also under `MC__USE_FADBAD`.

### Piecewise-linear univariates: `PWLU` on the real line, `FFPWLU`

* `mc::PWLU` also holds a continuous piecewise-linear function on the whole real line, extended beyond
  its end breakpoints by its end segments: a constructor from breakpoints, values and end slopes,
  `relu` (from a sum of ReLU terms), `val(x, true)`, `slope`, `restrict` (exact range on an interval),
  `hull` (convex or concave envelope), `bkpts` and `compose`.
* `mc::FFPWLU` (`ffpwlu.hpp`) is the external operation for such functions of one operand, with one
  result per function.  It is exact where the arithmetic allows: the range in interval arithmetic, the
  envelopes in McCormick arithmetic, and the summand of a variable in superposition models (reduced to
  `SupModel::Options::MAX_SUBDIV` segments); other operands and Chebyshev models go through the
  abs-normal form.  The static `FFPWLU::value` and `slope` evaluate a single function.
* In a polyhedral image, `FFPWLU::Options::ENCODING` selects the convex hull of each function by cuts
  (`HULL`), or a subdivision of the operand at the breakpoints with continuous, binary or SOS2
  variables (`CONT`, `BIN`, `SOS2`); `DEFAULT` follows `PolImg::Options::BREAKPOINT_TYPE`.  The
  functions of an operation share one subdivision, unless `SEPARATE` is set.  A function with a
  breakpoint that the image leaves out, within its tolerances of another one, is enclosed between two
  piecewise-linear functions on the subdivision, so that the relaxation remains valid.
* `PolImg::add_subdivision` and `add_subdivision_cut` build a subdivision once and express several
  functions on it; `add_semilinear_cuts` calls them, with the same cuts as before.
* Tests: `test/DAG/DAG_pwlu.cpp` (35 checks), `test/RELAX/LINREL_pwlu.cpp` (104 relaxations).

### Kolmogorov-Arnold networks: `KAN`

`mc::KAN` (`kan.hpp`) mirrors `mc::ANN` for networks whose layers sum edge functions of one variable:
`set_data`, `append_data` (a layer given as its edges) and `read_data`; evaluation in the arithmetics
of MC++, each edge as in `FFPWLU`; `grad`, `tang` and `adj`; `reval`; and an expression tree with one
`FFPWLU` per input of a layer and one `FFLin` per output, whose encoding in a polyhedral image is set
by `KAN::Options::ENCODING` and `SEPARATE`.  The edges are piecewise linear (`mc::PWLU`); `KAN::Layer`
is where other types -- splines, polynomials -- would be added.  On a network with widths 2-5-5-5-1
and 520 segments: 0.4 us for a value, 0.8 us for the Jacobian, 12 us for interval bounds.  Test:
`test/ML/test_KAN.cpp` (60 checks).

`test/ML/sim_NN.cpp` and `notebook/sim_NN.ipynb` simulate surrogates of the Ackley function of two
variables -- three Kolmogorov-Arnold networks and three dense networks, `test/ML/ackley2d_*.pt` -- as
`FFKAN` and `FFANN` operations, against the function itself.

### Networks as external operations: `FFMAP`, with `FFANN` and `FFKAN`

`mc::FFMAP<T, MAP>` (`ffmap.hpp`), with `FFGradMAP`, `FFTanMAP` and `FFAdjMAP`, is the external operation
on a network held by an object of class `MAP`: the former classes `FFMLP`, `FFGradMLP`, `FFTanMLP` and
`FFAdjMLP`, with the network as a template argument.  `mc::FFANN<T>` is the alias `FFMAP<T, ANN<T>>`
and `mc::FFKAN<T>` is `FFMAP<T, KAN<T>>`, likewise for the derivative operations, so that a
Kolmogorov-Arnold network is inserted in a DAG, differentiated, relaxed and propagated backward as a
multilayer perceptron is.  The network of the DAG is returned by `map()`.  A forward declaration of the operation as a class template, `template <typename T> class FFMLP;` in
5.1, does not match an alias.
With `Options::RELAX` set to `AUX`, the relaxation of an `FFKAN` goes through the encodings of its
edges; it is by McCormick relaxations by default.  Test: `test/ML/test_FFKAN.cpp` (14 checks).

The operands of the operation are those of the map, which gives their number by `nvar()`: the inputs of
an `ANN` or a `KAN`, and the inputs followed by the weights of an `ANNFit`.  `mc::FFANNFit<T>` is
therefore `FFMAP<T, ANNFit<T>>` as well, with `FFGradANNFit`, `FFTanANNFit` and `FFAdjANNFit`; its own
operation classes are gone from `annfit.hpp`, with identical results.  The operands may be given in two
parts (`Op(X, W, &reg)`), for any map.  A wrong number of operands at the insertion, or an output that
does not exist, throws `std::runtime_error` for every map, where `FFANN` and `FFKAN` had an assertion.

`ffmap.hpp` knows of no class of object and includes none: `FFMAP` is the operation on any class with the
members it asks for (see its documentation, and the 2-norm in `test/DAG/DAG_doxygen_map.cpp`).  Two things
tied it to the networks and have gone:

* the accessors `ANN()` and `ANNFit()`, aliases of `map()` for these two classes, and `pMLP()`: `map()`
  serves every map, as it did for `FFKAN` and `FFKANFit`.  In Python, `Op.ANN`, `Op.KAN`, `Op.ANNFit` and
  `Op.KANFit` are unchanged.
* the rule that chooses between the passes and the Jacobian (below), whose constants were timed on dense
  networks and which read `nwei()` from the map.  The map is now asked, through two optional members,
  `tangent_pays(nSweep)` and `adjoint_pays(nSweep)`: `ANN`, `KAN`, `ANNFit` and `KANFit` answer with the
  same rule as before (`NETIO::passes_pay`), and a map without these members has its passes whenever
  `TANGENT` and `ADJOINT` are set.  `nwei()` is no longer asked of a map.

### Network files: `NETIO`

`mc::NETIO` (`netio.hpp`) holds the readers of network files, with no other library: ONNX files and
TorchScript Modules as before, and now the dictionaries saved by `torch.save` (`model_type`, `config`,
`state_dict`, `normalization`), with a reader of the zip archive and of the pickle format of its own
(`read_pickle`, `read_dict`).  A `KANmodel` is read by `KAN::read_data` and an `ANNmodel` by
`ANN::read_data`, which tells a dictionary from a TorchScript Module by its content.  The min-max
scalings of the file are folded into the first and last layers, so that the network maps raw inputs to
raw outputs.  The activation of a dense network is the one named in `config`, else the one matching
the bounds held in the file, else the one given to `read_dict`.  Where the type, the sizes or the
scalings of the file are also wanted, the file is read once with `NETIO::read_dict` and the dictionary
given to `KAN::set_data` or `ANN::set_data`; `read_data` does both.  Test: `test/ML/test_KAN.cpp`, on
files made by `test/ML/test_KAN_dict.py`.

### Python: `KAN` and `FFKAN`

`pymcpp.KAN` and `pymcpp.FFKAN` mirror `ANN` and `FFANN`: a network is given by its layers of `PWLU`
edges or read from a dictionary of `torch.save`, and inserted in a DAG by `FFKAN()(X, NN)`.  The
network that the DAG holds is `FFKAN.map` (also `FFKAN.KAN`); `FFANN.map` is added beside `FFANN.ANN`.
`PWLU` gains the constructor from breakpoints, values and end slopes, `relu`, `val(x, extend)`, `slope`
and `bkpts`.  `pymcpp.NETIO.read_dict` returns the dictionary of a file (`type`, `widths`, scalings),
which `KAN.set_data` and `ANN.set_data` accept.  `src/pymcpp/check_ffmap.py`, in the `check` target, runs the same checks on `FFANN` and
`FFKAN` against their networks evaluated in plain Python.

### Logo

`doc/mcpp-logo.svg`, `doc/mcpp-logo-dark.svg` (the two colours swapped, for dark backgrounds),
`doc/mcpp-logo-55.svg` (55 pixels high, its colours following the colour scheme of the browser) and
`doc/mcpp-logo-256.png`.  The logo is at the top of `README.md` (light or dark with the GitHub theme) and of
`README_PYPI.md` (the PNG by its address on GitHub, since PyPI resolves no relative path), in the header and as
the icon of the Doxygen pages (`PROJECT_LOGO`, `PROJECT_ICON`), and in the Sphinx documentation
(`html_theme_options["logo"]`, `html_favicon`).

### The page of `pymcpp` on PyPI

`README_PYPI.md` is the page of `pymcpp` on PyPI, written for Python users: installation, what the
module does class by class, an example, the notebooks.  `README.md` remains the page of the
repository, C++ first.

### Tangent and adjoint hooks for external operations

An external operation could only give its partial derivatives, entry by entry, and the differentiation
formed the products with them: an operation whose natural derivative is a product -- a linear solve, a
sensitivity system, a pass through a network -- had to build its whole Jacobian.  `FFOp` gains two
optional hooks: `tangent()`, which inserts the directional derivative of the results along the tangents
of the operands, and `adjoint()`, which inserts the contribution of the operation to the adjoints of its
operands.  `has_tangent(nSweep)` and `has_adjoint(nSweep)` say whether to use them, given the number of
sweeps that will go through the operation, so that an operation can keep its Jacobian where that is the
cheaper.  The forward engines (`FAD`, `SFAD`, `DFAD`) and the backward ones (`BAD`, `SBAD`, `DBAD`) call
them; an operation without them is differentiated as before.  The Doxygen section on external operations
has a complete example, which is also `test/DAG/DAG_doxygen_hooks.cpp`.

`BAD` and its variants refused any subgraph holding a linear operator without an adjoint (`ocbase.hpp`).
Such an operator is now differentiated with respect to the independents in forward mode, inside the
backward sweep: in `DAG_linear_operator` the line "BAD d E/du (evolution, thru OpP)" goes from an
exception to the result `FAD` gives.

### Multilayer perceptrons

* `ANN::Options::TANGENT` and `ADJOINT` (off by default) have the differentiation of an `FFANN` insert
  `FFTanANN` and `FFAdjANN` -- one pass through the network per sweep -- in place of the Jacobian
  `FFGradANN`, where that is estimated to be the cheaper from the sizes of the network and the number of
  sweeps.  `ANN::tang` and `ANN::adj` are the passes.
* `ANN::grad` in double computes the Jacobian by passes through the layers -- forward, or one evaluation
  with the rows carried backward where the outputs are no more than the inputs -- instead of FADBAD++'s
  forward mode: 88 to 10 us for 2 inputs and 4 layers of 40, 6.9 to 0.14 ms for 200 inputs and 5 outputs,
  1.1 s to 8 ms for 500 inputs and layers of 1000.  `grad` in interval and other arithmetics is unchanged.
* Torch (`read_data`, `EVALTORCH`): a read that failed left the new module attached to the previous
  network; activations were matched by substring (`LeakyReLU` read as ReLU, `Tanhshrink` as Tanh); two
  `Linear` layers in a row had their activations shifted; a layer without bias was refused; a bias read
  before its weight wrote out of bounds.  All fixed, and a module is now checked against the network read
  from it at two points.  The parameters no longer accumulate gradients, the Jacobian takes one backward
  pass where the module takes batches, and modules are evaluated in double precision.
* `ANN` has an assignment operator (the implicit one was deleted).
* `ANN::Options::RELU2ABS` and `SIG2EXP` changed after the expression tree of the network was built -- after
  a polyhedral relaxation or a constraint propagation, say -- were ignored by these, which kept the former
  forms of the ReLU and sigmoid activations while the other evaluations used the new ones.  The tree is built
  again when they change, in `ANN` and `ANNFit`; all the options of an `ANN` in a DAG can now be changed after
  the insertion (`Op.map().options`).
* **ONNX as a second front end.** `ANN::read_data` reads a file whose name ends with `.onnx` with a protobuf
  decoder of its own (`mc::NETIO`, `netio.hpp`) and no other library, so that the pymcpp wheels, built
  without Torch, read trained networks too.  The graph must be a chain from its input to its output: `Gemm`
  (`transA` = 0, any `alpha`, `beta`, `transB`), or `MatMul` and `Add`, for each dense layer, with the weights
  as initializers or `Constant` nodes in float, double or float16; `BatchNormalization` after a dense layer,
  folded into it; `Relu`, `Tanh`, `Sigmoid`; and `Identity`, `Dropout`, `Flatten`, `Reshape`, `Squeeze`,
  `Unsqueeze`, `Cast`.  Anything else -- another node, a skip connection, a second input, weights stored
  outside the file -- is refused with the reason, and the ANN is left as it was.  This reads the exports of
  PyTorch (`torch.onnx.export`, Gemm or MatMul and Add), scikit-learn (skl2onnx) and Keras (tf2onnx), whose
  values agree with ONNX Runtime to its precision.  A network read from ONNX is evaluated by MC++
  (`EVALTORCH` has no effect).  The reader of TorchScript Modules moved to `NETIO` as well, unchanged.

### Networks whose weights are variables: `ANNFit` and `FFANNFit` mirror `ANN` and `FFANN`

* **Wrong derivatives, silently.**  The Jacobian operation of `FFANNFit` wrote its entries row-wise and
  `FFANNFit::deriv` read them column-wise: with more than one output, `FAD`, `BAD` and their variants
  returned the derivatives of other outputs in other operands (off by 2.5 on a 2-output test network).  And
  `FFANNFit` had no bounds or relaxations at all: an interval or McCormick evaluation threw.
* `FFANNFit` is an `FFEXTERN` operation, as `FFANN` (both are `FFMAP`, see above): interval bounds, McCormick, polyhedral (AUX), spectral,
  Chebyshev and superposition relaxations by the options of the handle, constraint propagation, one home per
  `ANNFit` and per DAG, `map()` by reference, options changed after the insertion.  Its differentiation
  inserts the Jacobian `FFGradANNFit`, or with `ANNFit::Options::TANGENT` and `ADJOINT` (off by default, as
  for `ANN`) the directional derivative `FFTanANNFit` and the adjoint `FFAdjANNFit`, one pass through the
  network per sweep -- always the cheaper here, the Jacobian having `nout*(nin+nwei)` entries.
* `ANNFit::grad`, `tang` and `adj` work by passes through the layers: the Jacobian in the inputs and the
  weights costs one backward pass per output, in place of `FADType` with `nin+nwei` directions (a cost in
  the square of the number of weights).  `AUTODIFF` selects the mode in other arithmetics; its default is
  `B` for `ANNFit`.
* `ANNFit::read_data` reads the structure and the weights of a trained network from ONNX, from a `torch.save`
  dictionary (scalings folded into the first and last layers) or from TorchScript, as `ANN::read_data` does;
  `set_data(ann.data())` takes them from the layers of an `ANN` -- `ANN::data()` is new -- and `set_data(dict)`
  from a dictionary read beforehand.  `weights()` holds the weights read or taken, in the ordering of the
  operands, and `data(w)` gives the layers of `ANN::set_data` for any weights -- a trained `ANNFit` becomes an
  `ANN`, and an `ANN` the starting point of an `ANNFit`.
* Torch (`ANNFit::Options::EVALTORCH`, for a Module whose layers have biases): the weights of the operands
  are written into a copy of the Module per thread, and the Jacobian, tangent and adjoint come from Torch's
  backward passes; they agree with MC++ to 1e-15.  Writing the weights in costs as much as the pass, and MC++
  is the faster: 63 against 514 us for the Jacobian of 12,705 weights and 5 outputs, 6.7 against 15 ms for
  a million weights.
* **Interface changed** from that of `MLPREG` in 5.1 to that of `ANN`: an `ANNFit` is evaluated on its
  operands, the inputs then the weights -- `eval(valin, valout)` in place of `eval(y, x, w)`;
  `set_structure(nin, {{nneu, activ}, ...})` in place of the pair, and `append_layer`; `ANNFit::ACTIV_TYPE`
  in place of `MLPREG::Options::ACTIVTYPE` (same values); `nvar()`, `uid()`, `layers()`; `FFGRADMLPREG` is
  `FFGradANNFit`.  The call operators of `FFANNFit` keep their arguments, with a copy policy and vector
  forms added.
* Python: `ANNFit` and `FFANNFit` are bound as `ANN` and `FFANN` are (`FFANNFit.ANNFit` and `options` after
  the insertion, `ANNFit.data` for `ANN.set_data`), and checked by `check_ffextern.py`.  The notebook
  `notebook/tutorial_ann.ipynb` samples MATLAB's `peaks` at Sobol points, reads the network from ONNX as an
  `ANNFit`, trains its 3,441 weights with PyTorch's Adam on the loss and gradient of the MC++ DAG (`bdiff` with
  `ADJOINT`, `veval` over mini-batches), then evaluates, differentiates, bounds and relaxes the trained `ANN`
  in a DAG.

### Kolmogorov-Arnold networks whose edge parameters are variables: `KANFit` and `FFKANFit`

`mc::KANFit` (`kanfit.hpp`) is to `mc::KAN` what `ANNFit` is to `ANN`: the structure of a Kolmogorov-Arnold
network with piecewise-linear edges -- its inputs, and the number of nodes and of terms `R` of the edges of
each layer -- evaluated on its operands, the inputs followed by the parameters of its edges.  The edge from
input `i` to node `j` is `c + v u + sum_r a_r max(w_r u + b_r, 0)`, the form in which the `torch.save`
dictionaries hold a network; the parameters of a layer come in the order of the dictionary (all `c`, all `v`,
then `a`, `w`, `b`; `offsets(l)` gives where each kind starts).

* Evaluation in the arithmetics of MC++, `grad`, `tang` and `adj` by passes through the layers (one
  backward pass per output for the Jacobian), constraint propagation and polyhedral relaxation through its
  own expression tree, options `RELU2ABS`, `AUTODIFF`, `TANGENT`, `ADJOINT` as for `ANNFit`.
* In a DAG: `mc::FFKANFit<T>` is `FFMAP<T, KANFit<T>>`, with `FFGradKANFit`, `FFTanKANFit` and
  `FFAdjKANFit` -- no operation class of its own.  A training loss is written and differentiated as with
  `FFANNFit`.  An operand may be a constant: with the `w` and `b` of the edges given as constants, the
  breakpoints are fixed and only `c`, `v` and `a` are fitted.
* To and from `KAN`: `read_data` and `set_data(dict)` take the structure and the parameters of a dictionary,
  with its scalings folded into the first and last layers as `KAN::read_data` does; `set_data(kan.data())`
  takes them from the edges of a `KAN`, one term per breakpoint; `weights()` holds the parameters, and
  `data(w)` gives the layers of `KAN::set_data` for any parameters -- a trained `KANFit` becomes a `KAN`.
  Both conversions are exact.
* The parameters are those of the dictionary, redundant ones included: the scale of `a_r` against `w_r` and
  `b_r`, and the `c` of the edges into one node, which only count through their sum.
* Python: `pymcpp.KANFit` and `pymcpp.FFKANFit`, bound as `ANNFit` and `FFANNFit` are.
* Tests: `test/ML/test_KANFit.cpp` (10 checks: values against `KAN` to 1e-14, passes against forward AD and
  differences, relaxations, four dictionaries, the round trip from a `KAN`, the gradient of a training loss
  with free and with fixed breakpoints); `check_ffmap.py` (17 checks).

### Starting points of a fit: `ANNFit::initial` and `KANFit::initial`

* `ANNFit::initial(seed)` returns starting weights in the ordering of the operands, drawn as
  `Options::INIT` has it: `TORCH` (default: weights and biases uniform in +/-1/sqrt(n) for a layer with n
  inputs, as `torch.nn.Linear`), `GLOROT` (weights uniform in +/-sqrt(6/(n+m)) with m neurons, biases at
  zero), `HE` (weights normal with variance 2/n, biases at zero) or `ZERO`.
* `KANFit::initial(xlower, xupper, seed)` does so for the parameters of the edges, for inputs between
  `xlower` and `xupper`.  With `Options::INIT` at `GRID` (default), the breakpoints of an edge are on a uniform
  grid over the range of its input: the range given for an input of the network and, for the layers after,
  the range that a node takes over `Options::INITSAM` points (1000) drawn within the ranges of the inputs.
  The slopes are uniform in +/-1/sqrt(n) and the `a_r` normal with deviation `Options::INITA`/sqrt(n R) (1;
  at 0 the network starts linear), both over the half-width of the range, so that nodes and outputs have
  ranges of order one whatever the number of layers.  `RANDOM` (every parameter uniform in +/-0.5) and `ZERO`
  are the alternatives.
* Neither changes the object -- `weights()` are as they were -- and another seed gives another start.  A
  seed gives the same values with every compiler and library, up to the rounding of the last digit: the
  generator, `mc::NETIO::Random`, is the 64-bit Mersenne twister of the standard library with uniform and
  normal variates of its own, the distributions of the standard library being implementation-defined.
* On fits of two functions of two inputs (400 points, 300 L-BFGS iterations with the gradient of `adj`, 8
  seeds), a KAN 2-5-5-1 with 7 terms an edge reaches a median training loss of 0.0067 and 0.0002 from `GRID`,
  against 0.092 and 0.011 from `RANDOM`.  The ranges of the nodes are taken over points because ranges
  propagated from those of the inputs widen with every layer, the nodes of a seventh layer visiting a
  hundredth of such grids: with them, the same fits give 0.0063 and 0.0003 against 0.0033 and 0.0003 with 5
  layers, and 0.011 to 0.061 against 0.0004 to 0.0007 with 7 layers of 10 nodes (two seeds).
* Python: `ANNFit.initial(seed=0)`, `KANFit.initial(xlower, xupper, seed=0)`, and `INIT`, `INITA`, `INITSAM`
  in their `Options`.
* Tests: a check more in `test_ANNFit` (15: ranges and variances of the schemes, seeds, reference weights from
  an independent implementation of the generator) and in `test_KANFit` (11: grids against the ranges of the
  inputs and of the nodes, outputs of order one, the schemes, ranges refused, reference parameters);
  `check_ffmap.py` (20 checks).

### Forms of a `KANFit`: `RELU1` (`w = 1`), `KNOT` and `KNOTFREE` (values at knots, normalised within the map)

The parameters of an edge are chosen with the structure, `set_structure(nin, layers, form)` and the
constructor, since they set the number of operands; `form()` tells which. `RELU`, the default, is the form so
far: `c`, `v` and `a_r`, `w_r`, `b_r` of each term, as the dictionaries have them.

* `RELU1` has `w_r = 1` in every term and the parameters `c`, `v`, `a_r`, `b_r` only (2+2R an edge for 2+3R).
  Nothing is lost: a term with `w_r` of either sign is one with `w_r = 1` and other `a_r`, `b_r`, `v`, `c`,
  and the scale of `a_r` against `w_r` and `b_r`, which no data can tell, is gone.  `set_data(kan, form)`,
  `set_data(dict, msg, form)` and `read_data(file, disp, form)` convert a network exactly -- a trained one
  with 135 of its 280 `w` negative to 2e-14.
* `KNOT` has for parameters the values of each edge at `R+2` uniform knots: the ends of the range of its
  input and `R` breakpoints between them.  The network is normalised within the map: the ranges of the inputs
  are given (`set_range`, [-1,1] by default), a node of a hidden layer is the average of its edges, and the
  values of these edges are the parameters through a function into [-1,1], `Options::SQUASH`: `TANH`
  (default), `CLIP`, or `NONE` -- the parameters themselves, with `bounds()` giving the box [-1,1] to a
  solver that takes bounds.  The hidden nodes are then within [-1,1], the range of the edges that leave
  them, whatever the parameters: a fit needs no bound or constraint, no breakpoint leaves the range of its
  input, and `initial(seed)` needs no range.  The output layer sums its edges, with their values as
  parameters.  `data()` gives the `KAN` of any parameters, exactly; a network cannot be taken or read in
  this form.
* `KNOTFREE` is the form `KNOT` with knots that are parameters too: `R` more for each edge, after the values
  of its layer, which set the `R+1` gaps between its knots in proportion to `exp(g_0), ..., exp(g_{R-1}), 1`.
  The breakpoints are in order and within the range of the input whatever these parameters, which are free
  as well; at zero the knots are uniform, and `initial` starts there.
* All three go through the passes and the expression tree of the form `RELU`, on the parameters of that
  form that theirs stand for: values, `grad`, `tang`, `adj`, relaxations and constraint propagation, in a DAG as
  `FFKANFit` and its derivative operations.
* `set_range(xlower, xupper)` gives the ranges of the inputs, part of the network in the form `KNOT` and
  those of `initial(seed)` in every form; a dictionary sets them.  `set_data` and `read_data` now keep the
  options of the object.
* On the fits of the entry above (2-5-5-1 with 7 breakpoints an edge, median training / test loss): `RELU`
  0.0067 / 0.0094 and 0.0002 / 0.0002 with 920 parameters; `RELU1` 0.0067 / 0.0084 and 0.0002 / 0.0002
  with 640; `KNOT` 0.0038 / 0.016 and 0.0002 / 0.0006 with 360, and `KNOTFREE` 0.0008 / 0.014 and 0.0001 /
  0.0007 with 640 (40 starts each) -- a lower training loss with nothing given to the solver, lower again
  with free knots, and a higher test loss than the forms `RELU` on these two functions.
* Python: `KANFit(nin, layers, form)`, `KANFit.RELU`, `RELU1`, `KNOT`, `KNOTFREE`, `form`, `set_range`, `xlower`,
  `xupper`, `initial(seed)`, `bounds()`, `Options.SQUASH`.
* Tests: six checks more in `test_KANFit` (17): each form against the form `RELU` or an evaluation of its
  own, passes against forward AD and differences, in a DAG, relaxations, conversions, starting parameters
  against an independent implementation of the generator, a training loss; `check_ffmap.py` (53 checks).

### External operations: one home per object and per DAG

* An `FFANN` or `FFDAGEXT` operation held its own copy of its network or expression tree, taken at the
  insertion, and was identified by the address of the object passed: a network changed and inserted again
  returned the operation of the former network, and **two different expression trees of the same shape on
  the same operands were taken for one operation** (`x0*x1` and `x0+x1` both evaluated to `x0*x1`).
  Silent.  An object now has one home per DAG -- the object, copied once (policy `COPY`) or the one given
  (`SHALLOW`, `TRANSFER`), and the options of the operations on it -- shared by all its operations,
  derivative operations included.  An object is found again by a stamp of its content (`ANN::uid()`,
  `DAGEXT::uid()`), so a changed object is another operation.
* The options can be changed after the insertion, and every operation of the home follows: the
  relaxation options through the handle's `options`, the network's or tree's own through `map()` or
  `DAGEXT()`, which return the object of the DAG by reference (`pDAGEXT()` is deprecated).
  The Jacobian of an expression tree is differentiated once per tree instead of at every call.
* Python: `FFANN.options` and `FFDAGEXT.options` can be changed after the call; `FFANN.ANN`,
  `FFDAGEXT.DAGEXT` and `attached` are new.  `options` is a reference member now: a binding of a class
  derived from `FFEXTERN` by `def_readwrite("options", ...)` must become a property.
* The homes are a base class of their own, `mc::FFHOME<O, OPT>` (`ffhome.hpp`), from which `FFEXTERN`
  derives, so that the external operations of the libraries built on MC++ that hold an object get the
  same homes -- CANON's `FFNLPSLV` holds its NLP solver this way.  `ffhome_traits<O>::copy` copies an
  object that its copy constructor cannot (a solver that needs a DAG of its own for its copy, say), and
  `Home::aux` keeps what the operations of a class share on the object (a cache of solutions, the tree of
  a Jacobian).  `FFEXTERN<T, O>::Options` is `FFEXTERN_OPTIONS<T, O>`, now at namespace scope, and
  `ffextern_uid()` is `ffhome_uid()`.
* `FFHOME<O, OPT>::dag_options( dag )`: the options of the operations on an object of type `O` in a DAG, one
  entry per home, the operations that differentiation made included -- for code that receives a DAG and holds
  none of the handles that built it (`mc::FFANN<I>::dag_options( &DAG )`, or from a library built on MC++,
  CRONOS's `FFODESLV::dag_options( &DAG )`).  A DAG made with `FFGraph::insert` has homes and options of its
  own, so such code can set them without touching the operations of the DAG it was given.
* Documentation: the layers of the operations on an object -- `FFOp`, `FFHOME` (options that stay accessible
  and can be changed after the insertion, in one home per object and per DAG), `FFEXTERN` (bounds and
  relaxations), `FFMAP` (a complete operation on any object that is a function of its operands), with
  `FFDAGEXT` beside it -- are stated in the comments of these classes, with what each asks of the object,
  and in a new section of the page on expression trees, "How do I define an external operation on an
  object?".  Its example, the 2-norm as a map, is `test/DAG/DAG_doxygen_map.cpp`.  The comment of `FFMAP`
  said that `grad`, `tang` and `adj` were needed in double precision only; they are member templates in the
  arithmetics of the operation, and a map also provides `varin()` and an evaluation of its own expression
  tree in `PolVar` for the relaxation `AUX`.
* **A map without that evaluation crashed under `RELAX = AUX`**: a member template `eval` applied to
  `PolVar` operates on variables of a polyhedral image outside of any DAG evaluation, and read through a
  null pointer (`polimage.hpp`).  The 21 operations of `PolVar` that checked for this only with
  `MC__POLIMG_CHECK` defined now always do, as the compound assignments did, and throw
  `PolImg::Exceptions::NOTALLOWED`; `FFEXTERN` clears the current operation of the object's tree before
  the evaluation, so that one left by an earlier evaluation cannot hide the case, and reports the
  relaxation `AUX` as one that the object cannot provide with a `std::runtime_error` that says what is
  missing -- also where other relaxations of the operation succeed.  The image of a DAG of 2537
  operations takes the same time (0.47 ms).  Test: a check more in `test/ML/test_FFKAN.cpp` (15).

### DAG evaluation

`FFGraph::veval` evaluated each scenario with the `FFGraph::eval` that builds, at every call, a hash map from
the variables to their values, with one allocation per variable: on a subgraph with thousands of variables -- a
network whose weights are variables -- this cost more than the evaluation itself.  Each thread of `veval` now
builds that map once and keeps it for all its scenarios, through the overload of `eval` that takes it
(`ndxVar`), which `veval` used only when `MC__VEVAL_USE_NDXVAR` was defined; the macro is gone.  For one
`FFANNFit` operation on 3,443 variables, 300 to 130 us per scenario for the loss and its gradient in the
weights.  For repeated calls of `eval` with the same variables, pass `ndxVar` likewise.

### Compiler warnings

`-Wmaybe-uninitialized` from the default constructor of `mc::B<T>` (`bdiff.hpp`) wherever an `ANN` was
differentiated in interval or McCormick arithmetic, and from `inter()` of two `SCVar` (`scmodel.hpp`);
`-Walloc-size-larger-than=` from GCC 15 on the allocation in the backward sweep through linear operators
(`ffunc.hpp`); `-Wmaybe-uninitialized` from the constructors of a variable or constant in a DAG (`ffunc.hpp`),
which copied the object before two of its members were set.

### Tests

`test/DAG/DAG_tangent`, `DAG_adjoint`, `DAG_doxygen_hooks`, `DAG_dagext_home`; `test/ML/test_ANN_tangent`,
`test_ANN_adjoint`, `test_ANN_grad`, `test_ANN_copy`, `test_ANN_torch` (with `test_ANN_torch.py` and the
modules it generates), `test_ANN_ident`, `test_ANN_home`, `test_ANN_onnx` (with `test_ANN_onnx.py` and the ONNX
models it generates), `test_ANNFit` (rewritten), `test_ANNFit_torch`; `src/pymcpp/check_ffextern.py` in the release
gate.  `test_ANN`, `DAG_external`, `DAG_unittests` and `FFDAGEXT_2d` print the same output
as 5.1.1.

`test/POLYSYMB/SPOLY-CHECK` (the sparse polynomials in both bases: values, derivatives, factors, conversion, options,
the basis of a polynomial and the operations between bases), `SLIFT-CHECK` (the basis of the lifted polynomials),
`NDEBUG-CHECK` (products of polynomials and of sparse models with `NDEBUG` defined) and `POLYBND-TEST` (every
bounder of `TModel`, `CModel` and `SCModel` encloses the sampled range of the polynomial part); `make check` in that
folder runs the four.

### CMake: a relative `CUSTOM_PYTHON_PATH`

* `CUSTOM_PYTHON_PATH` is a cache entry of type PATH (it was STRING): a relative path given on the command line
  (`-DCUSTOM_PYTHON_PATH=../.venv`) is stored absolute.  Left relative, it was read from the build directory when
  the build regenerated its files after a change of `CMakeLists.txt`, and the build stopped with
  "CUSTOM_PYTHON_PATH='...' does not exist".  A build directory configured before this change recovers at its
  next regeneration: the relative value is resolved against the source directory, then the build directory.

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
