#!/usr/bin/env python3
"""check_fftrinv.py -- the trace of the inverse of a symmetric positive-definite matrix as an external operation of
a DAG from Python: FFTrInv.

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check fails.  Every
check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

The operation is checked against the cofactors in plain Python: values and gradients (minus the square of the
inverse, its off-diagonal entries doubled) in double precision, NaN off the positive-definite cone; matrices given as
nested symmetric lists, or as flat lists of the upper or lower triangle, with constant entries; interval bounds
against sample values, with and without the centred forms; McCormick relaxations and piecewise-linear superposition
models at sample points; the Jacobian, forward and backward, and the tangent and adjoint operations; the options of
the operation changed after the insertion, shared by the operations on the same entries; the polyhedral relaxations
selected by `options.RELAX`; the backward propagation of bounds; and what is refused.
"""
import itertools
import math
import random
import sys

import pymcpp as mc

n_pass = n_fail = 0


def check(what, got, want, tol=0.):
    global n_pass, n_fail
    ok = (abs(got - want) <= tol) if isinstance(want, (int, float)) and not isinstance(want, bool) else (got == want)
    n_pass += ok; n_fail += (not ok)
    print("  %-78s got=%-18s want=%-18s %s" % (what, repr(got) if not isinstance(got, float) else "%.12g" % got,
                                                 repr(want) if not isinstance(want, float) else "%.12g" % want,
                                                 "PASS" if ok else "FAIL"))


def section(title):
    print("\n--- " + title)


def idx(n):
    """Entries (i, j), i <= j, of the upper triangle, row by row."""
    return [(i, j) for i in range(n) for j in range(i, n)]


def full(z, n):
    """Full n-by-n matrix (row by row) of the packed upper triangle z."""
    A = [0.] * (n * n)
    for k, (i, j) in enumerate(idx(n)):
        A[i * n + j] = A[j * n + i] = z[k]
    return A


def leibniz(a, n):
    """Determinant of the n-by-n matrix with entries a (row by row), by the Leibniz formula."""
    d = 0.
    for p in itertools.permutations(range(n)):
        inv = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        t = -1. if inv % 2 else 1.
        for i in range(n):
            t *= a[i * n + p[i]]
        d += t
    return d


def inverse(z, n):
    """Inverse of the matrix of packed entries z (row by row), by the cofactors."""
    A = full(z, n)
    d = leibniz(A, n)
    Ai = [0.] * (n * n)
    for i in range(n):
        for j in range(n):
            m = [A[k * n + l] for k in range(n) for l in range(n) if k != i and l != j]
            Ai[j * n + i] = (-1.) ** (i + j) * (leibniz(m, n - 1) if n > 1 else 1.) / d
    return Ai


def trinv(z, n):
    Ai = inverse(z, n)
    return sum(Ai[i * n + i] for i in range(n))


def packed_gradient(z, n):
    """Gradient of tr inv in the packed entries: minus the square of the inverse, off-diagonal entries doubled."""
    Ai = inverse(z, n)
    return [-(1. if i == j else 2.) * sum(Ai[i * n + k] * Ai[k * n + j] for k in range(n)) for i, j in idx(n)]


def spd(n):
    """Random positive-definite matrix, packed: B B^T + n I."""
    B = [[rng.uniform(-1., 1.) for _ in range(n)] for _ in range(n)]
    A = [sum(B[i][k] * B[j][k] for k in range(n)) + (n if i == j else 0.) for i in range(n) for j in range(n)]
    return [A[i * n + j] for i, j in idx(n)]


def box(z, n, delta):
    A = full(z, n)
    return [mc.Interval(z[k] - delta * math.sqrt(A[i * n + i] * A[j * n + j]),
                        z[k] + delta * math.sqrt(A[i * n + i] * A[j * n + j])) for k, (i, j) in enumerate(idx(n))]


def point(B, pv=0.3):
    if rng.random() < pv:
        return [b.l if rng.random() < 0.5 else b.u for b in B]
    return [b.l + rng.random() * (b.u - b.l) for b in B]


def operations(G, F):
    """Names of the external operations that F depends on."""
    return " ".join(sorted({str(op).split("[")[0].strip() for op in G.subgraph(F).l_op if "[" in str(op)}))


def gradient(G, F, X, x, backward=False):
    """Dense gradient of the scalar F at x by forward or backward differentiation, and the operations in it."""
    rows, cols, dF = (G.bdiff if backward else G.fdiff)([F], X)
    g = [0.] * len(X)
    for c, v in zip(cols, G.eval(dF, X, x)):
        g[c] = v
    return g, operations(G, dF)


def dist(u, v):
    return max(abs(a - b) for a, b in zip(u, v))


rng = random.Random(5)

section("Values and gradients in double precision")
err_v = err_g = 0.
for n in range(1, 6):
    G = mc.FFGraph()
    X = G.add_vars(n * (n + 1) // 2)
    L = mc.FFTrInv()(X)
    z = spd(n)
    err_v = max(err_v, abs(G.eval([L], X, z)[0] - trinv(z, n)))
    err_g = max(err_g, dist(gradient(G, L, X, z, backward=True)[0], packed_gradient(z, n)))
check("values against the Leibniz formula, n = 1..5", err_v, 0., 1e-12)
check("gradient against the inverse, off-diagonal entries doubled, n = 1..5", err_g, 0., 1e-12)
G = mc.FFGraph()
X = G.add_vars(3)
L = mc.FFTrInv()(X)
check("indefinite matrix [[1, 2], [2, 1]]: NaN", math.isnan(G.eval([L], X, [1., 2., 1.])[0]), True)

section("The operation in a DAG")
G = mc.FFGraph()
X = G.add_vars(3)
Op = mc.FFTrInv()
L = Op([[X[0], X[1]], [X[1], X[2]]])
x = [2., 1., 3.]
check("2x2 matrix as nested lists: value (2 + 3) / 5", G.eval([L], X, x)[0], 1., 1e-14)
check("as a flat list of the upper triangle: the same operation", str(Op(X)), str(L))
check("as a flat list of the lower triangle: the same operation", str(Op([X[0], X[1], X[2]], lower=True)), str(L))
check("from another FFTrInv object: the same operation", str(mc.FFTrInv()(X)), str(L))
check("name of the operation", Op.name.split("[")[0], "TRINV")
G3 = mc.FFGraph()
Y = G3.add_vars(6)                                   # a00 a01 a02 a11 a12 a22
Lu = mc.FFTrInv()(Y)
Ll = mc.FFTrInv()([Y[0], Y[1], Y[3], Y[2], Y[4], Y[5]], lower=True)   # a00 a10 a11 a20 a21 a22
check("3x3: the lower triangle row by row is the upper one column by column", str(Ll), str(Lu))
E = mc.FFTrInv()([[X[0], 1.], [1., X[2]]])
check("constant entries given as numbers", G.eval([E], X, x)[0], 1., 1e-14)
F = mc.sqr(L) + X[0]
check("inside an expression", G.eval([F], X, x)[0], 1. + 2., 1e-12)

section("Interval bounds against sample values")
for n, r in ((2, 0.1), (3, 0.01), (3, 0.1), (4, 0.05)):
    G = mc.FFGraph()
    X = G.add_vars(n * (n + 1) // 2)
    Op = mc.FFTrInv()
    L = Op(X)
    encl = True
    wc = wn = ws = 0.
    for t in range(5):
        B = box(spd(n), n, r)
        Op.options.CENTRED = True
        bc = G.eval([L], X, B)[0]
        Op.options.CENTRED = False
        bn = G.eval([L], X, B)[0]
        vals = [trinv(point(B), n) for _ in range(300)]
        lo, up = min(vals), max(vals)
        encl = encl and bc.l <= lo + 1e-10 and bc.u >= up - 1e-10 and bn.l <= lo + 1e-10 and bn.u >= up - 1e-10
        wc += bc.u - bc.l
        wn += bn.u - bn.l
        ws += up - lo
    Op.options.CENTRED = True
    print("  n = %d, radius %g: width / sampled range, with the centred forms %.3g, without %.3g" % (n, r, wc / ws, wn / ws))
    check("n = %d, radius %g: both bounds enclose 300 sample values" % (n, r), encl, True)
    check("n = %d, radius %g: the centred forms do not widen them" % (n, r), wc <= wn + 1e-12, True)
G = mc.FFGraph()
X = G.add_vars(3)
L = mc.FFTrInv()(X)
try:
    G.eval([L], X, [mc.Interval(1.), mc.Interval(0.5, 2.), mc.Interval(1.)])
    check("box holding an indefinite matrix raises RuntimeError", False, True)
except RuntimeError:
    check("box holding an indefinite matrix raises RuntimeError", True, True)

section("McCormick relaxations")
G = mc.FFGraph()
X = G.add_vars(6)
L = mc.FFTrInv()(X)
B = box(spd(3), 3, 0.1)
ok = True
for s in range(30):
    p = point(B, 0.)
    M = G.eval([L], X, [mc.McCormick(b, v) for b, v in zip(B, p)])[0]
    ok = ok and M.cv <= trinv(p, 3) + 1e-12 <= M.cc + 2e-12
check("McCormick relaxations: cv <= tr inv <= cc at 30 points", ok, True)
ok = True
for nd in (4, 16):
    mod = mc.PWLSModel(6)
    P = G.eval([L], X, [mc.PWLSVar(mod, k, b, nd) for k, b in enumerate(B)])[0]
    ok = ok and all(P.l() - 1e-10 <= trinv(point(B), 3) <= P.u() + 1e-10 for _ in range(30))
check("piecewise-linear superposition models (4 and 16 divisions): enclose 30 sample values", ok, True)

section("Derivatives in a DAG: Jacobian, tangent and adjoint operations")
for n in (2, 3, 4):
    G = mc.FFGraph()
    X = G.add_vars(n * (n + 1) // 2)
    Op = mc.FFTrInv()
    L = Op(X)
    z = spd(n)
    g = packed_gradient(z, n)
    gF, oF = gradient(G, L, X, z)
    gB, oB = gradient(G, L, X, z, backward=True)
    check("%dx%d: forward and backward gradient = packed inverse" % (n, n), max(dist(gF, g), dist(gB, g)), 0., 1e-12)
    check("%dx%d: by the Jacobian operation" % (n, n), (oF, oB), ("GradTRINV", "GradTRINV"))
    Op.options.TANGENT = Op.options.ADJOINT = True
    gF, oF = gradient(G, L, X, z)
    gB, oB = gradient(G, L, X, z, backward=True)
    check("%dx%d: with options TANGENT and ADJOINT, the same gradient" % (n, n), max(dist(gF, g), dist(gB, g)), 0., 1e-12)
    check("%dx%d: by the tangent and adjoint operations" % (n, n), (oF, oB), ("TanTRINV", "AdjTRINV"))
    Op.options.TANGENT = Op.options.ADJOINT = False

section("Options of the operation")
G = mc.FFGraph()
X = G.add_vars(10)
Op = mc.FFTrInv()
L = Op(X)
B = box(spd(4), 4, 0.005)
w1 = (lambda b: b.u - b.l)(G.eval([L], X, B)[0])
Op.options.CENTRED = False
w0 = (lambda b: b.u - b.l)(G.eval([L], X, B)[0])
print("  widths with and without the centred forms: %.6g, %.6g" % (w1, w0))
check("CENTRED changed after the insertion: the operation follows", w1 < w0, True)
Op2 = mc.FFTrInv()
L2 = Op2(X)
check("another FFTrInv object on the same entries: the options of the home", Op2.options.CENTRED, False)
o = mc.FFTrInv.Options()
check("default options of the trace of the inverse", (o.CENTRED, o.CHOLESKY, o.MAXHERTZ, o.REVAL, o.TANGENT, o.ADJOINT),
      (True, True, 8, True, False, False))
check("default relaxations: MC and SB", sorted(str(r).split(".")[-1] for r in o.RELAX), ["MC", "SB"])
Op.options.CENTRED = True

section("Polyhedral relaxations")
G = mc.FFGraph()
X = G.add_vars(6)
Op = mc.FFTrInv()
L = Op(X)
B = box(spd(3), 3, 0.1)
sizes = {}
for relax in (Op.options.MC, Op.options.SB, Op.options.AUX):
    Op.options.RELAX = {relax}
    img = mc.PolImg()
    PX = [mc.PolVar(img, x, b) for x, b in zip(X, B)]
    img.generate_cuts(G.eval([L], X, PX))
    sizes[str(relax).split(".")[-1]] = (len(img.cuts), len(img.aux))
print("  (cuts, auxiliary variables):", sizes)
check("McCormick (MC): cuts at the midpoint, no auxiliary variable", sizes["MC"][0] > 0 and sizes["MC"][1] == 0, True)
check("spectral (SB): cuts at 2m+1 = 13 points, both sides", sizes["SB"], (26, 0))
check("through the LDL^T factorization (AUX): cuts and auxiliary variables", sizes["AUX"][0] > 0 and sizes["AUX"][1] > 0, True)

section("Backward propagation of bounds")
G = mc.FFGraph()
X = G.add_vars(2)
Op = mc.FFTrInv()
L = Op([[X[0], 0.], [0., X[1]]])                            # 1/a + 1/b
IX, IL = G.reval([L], [mc.Interval(0., 1.5)], X, [mc.Interval(0.5, 4.), mc.Interval(1., 2.)],
                 1e10 * mc.Interval(-1., 1.), 10)
check("tr inv diag(a, b) <= 1.5, a in [0.5, 4], b in [1, 2]: a in [1, 4]", (round(IX[0].l, 9), round(IX[0].u, 9)), (1., 4.))
Op.options.REVAL = False
IX2, IL2 = G.reval([L], [mc.Interval(0., 1.5)], X, [mc.Interval(0.5, 4.), mc.Interval(1., 2.)],
                   1e10 * mc.Interval(-1., 1.), 10)
check("with REVAL off, the entries are left as they are", (IX2[0].l, IX2[0].u), (0.5, 4.))

section("Refusals")
G = mc.FFGraph()
X = G.add_vars(6)
for what, A in (("a 2x3 matrix", [[X[0], X[1], X[2]], [X[3], X[4], X[5]]]),
                ("a non-symmetric matrix", [[X[0], X[1]], [X[2], X[3]]]),
                ("a flat list of 5 entries", X[:5])):
    try:
        mc.FFTrInv()(A)
        check(what + " raises ValueError", False, True)
    except ValueError:
        check(what + " raises ValueError", True, True)

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
