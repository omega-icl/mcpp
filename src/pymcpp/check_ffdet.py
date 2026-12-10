#!/usr/bin/env python3
"""check_ffdet.py -- the determinant of a square matrix as an external operation of a DAG from Python: FFDet.

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check
fails.  Every check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

The operation is checked against the Leibniz formula in plain Python: values and cofactors in double
precision, a singular matrix included; interval bounds against the exact range (the determinant is affine
in each entry, so its extrema are at vertices of the box), with and without the mean-value form, and
interval cofactors; matrices given as nested or flat lists, with constant entries; McCormick relaxations at
sample points; the Jacobian, forward and backward, and the tangent and adjoint operations; the options of
the operation -- those of the determinant and of its relaxations -- changed after the insertion, shared by
the operations on the same entries; the polyhedral relaxations selected by `options.RELAX`; the backward
propagation of bounds; zero entries -- which are not operands, a matrix that is structurally singular, a
tridiagonal matrix beyond the size limit of a dense one --; the size limit of the Laplace expansion; and what
is refused.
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


def cofactors(a, n):
    """Cofactors of the matrix a, row by row."""
    if n == 1:
        return [1.]
    C = []
    for i in range(n):
        for j in range(n):
            m = [a[k * n + l] for k in range(n) for l in range(n) if k != i and l != j]
            C.append((-1.) ** (i + j) * leibniz(m, n - 1))
    return C


def exact_range(box, n):
    """Range of the determinant over a box of entries: min and max over its vertices."""
    vals = [leibniz(list(v), n) for v in itertools.product(*[(b.l, b.u) for b in box])]
    return min(vals), max(vals)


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


rng = random.Random(3)

section("Values and cofactors in double precision")
err_v = err_g = 0.
for n in range(1, 6):
    G = mc.FFGraph()
    X = G.add_vars(n * n)
    D = mc.FFDet()(X)
    a = [rng.uniform(-1., 1.) for _ in range(n * n)]
    err_v = max(err_v, abs(G.eval([D], X, a)[0] - leibniz(a, n)))
    err_g = max(err_g, dist(gradient(G, D, X, a, backward=True)[0], cofactors(a, n)))
check("values against the Leibniz formula, n = 1..5", err_v, 0., 1e-13)
check("gradient against the cofactors (Jacobi's formula), n = 1..5", err_g, 0., 1e-13)
G = mc.FFGraph()
X = G.add_vars(9)
D = mc.FFDet()(X)
a = [1., 2., 3., 2., 4., 6., 0., 1., 5.]          # rank 2
check("singular 3x3 matrix: determinant 0", G.eval([D], X, a)[0], 0., 1e-14)
check("singular 3x3 matrix: cofactors, the adjugate transposed", dist(gradient(G, D, X, a)[0], cofactors(a, 3)), 0., 1e-13)

section("Interval bounds against the exact range")
for n, r in ((2, 0.3), (3, 0.01), (3, 0.3), (4, 0.05)):
    G = mc.FFGraph()
    X = G.add_vars(n * n)
    Op = mc.FFDet()
    D = Op(X)
    wl = wm = 0.
    encl = True
    for t in range(5):
        box = [mc.Interval(c - r, c + r) for c in (rng.uniform(-1., 1.) for _ in range(n * n))]
        lo, up = exact_range(box, n)
        Op.options.MEANVALUE = False
        bl = G.eval([D], X, box)[0]
        Op.options.MEANVALUE = True
        bm = G.eval([D], X, box)[0]
        encl = encl and bl.l <= lo + 1e-12 and bl.u >= up - 1e-12 and bm.l <= lo + 1e-12 and bm.u >= up - 1e-12
        wl += (bl.u - bl.l) / (up - lo)
        wm += (bm.u - bm.l) / (up - lo)
    print("  n = %d, radius %g: width / range width, Laplace %.3g, with the mean-value form %.3g" % (n, r, wl / 5, wm / 5))
    check("n = %d, radius %g: both bounds enclose the exact range" % (n, r), encl, True)
    check("n = %d, radius %g: the mean-value form does not widen them" % (n, r), wm <= wl + 1e-12, True)
G = mc.FFGraph()
X = G.add_vars(9)
D = mc.FFDet()(X)
box = [mc.Interval(c - 0.1, c + 0.1) for c in (rng.uniform(-1., 1.) for _ in range(9))]
IG = gradient(G, D, X, box, backward=True)[0]
inside = True
for s in range(30):
    b = [x.l + rng.random() * (x.u - x.l) for x in box]
    inside = inside and all(g.l - 1e-12 <= c <= g.u + 1e-12 for g, c in zip(IG, cofactors(b, 3)))
check("interval cofactors enclose those at 30 points of the box", inside, True)

section("The operation in a DAG")
G = mc.FFGraph()
X = G.add_vars(4)
Op = mc.FFDet()
D = Op([[X[0], X[1]], [X[2], X[3]]])
x = [2., -1., 0.5, 3.]
check("2x2 matrix as nested lists: value", G.eval([D], X, x)[0], 6.5, 1e-14)
check("as a flat list, row by row: the same operation", str(Op([X[0], X[1], X[2], X[3]])), str(D))
check("from another FFDet object: the same operation", str(mc.FFDet()(X)), str(D))
check("name of the operation", Op.name.split("[")[0], "DET")
F = mc.sqr(D) + X[0]
check("inside an expression", G.eval([F], X, x)[0], 6.5 ** 2 + 2., 1e-12)
E = mc.FFDet()([[X[0], 1.], [1., X[1]]])
check("constant entries given as numbers", G.eval([E], X, x)[0], -3., 1e-14)
T = mc.FFDet()([[X[0], X[1], X[2]], [0., X[3], 1.], [0., 0., 2.]])
check("upper-triangular with constant zeros: product of the diagonal", G.eval([T], X, x)[0], 12., 1e-14)
B = G.eval([T], X, [mc.Interval(1., 2.)] * 4)[0]
check("its bounds: [2, 8], the exact range", (B.l, B.u), (2., 8.))

section("McCormick relaxations")
G = mc.FFGraph()
X = G.add_vars(9)
D = mc.FFDet()(X)
box = [mc.Interval(c - 0.2, c + 0.2) for c in (rng.uniform(-1., 1.) for _ in range(9))]
ok = True
for s in range(30):
    p = [b.l + rng.random() * (b.u - b.l) for b in box]
    M = G.eval([D], X, [mc.McCormick(b, v) for b, v in zip(box, p)])[0]
    ok = ok and M.cv <= leibniz(p, 3) + 1e-12 <= M.cc + 2e-12
check("McCormick relaxations: cv <= det <= cc at 30 points", ok, True)

section("Derivatives in a DAG: Jacobian, tangent and adjoint operations")
for n, singular in ((2, False), (3, False), (4, True)):
    G = mc.FFGraph()
    X = G.add_vars(n * n)
    Op = mc.FFDet()
    D = Op(X)
    a = [rng.uniform(-1., 1.) for _ in range(n * n)]
    if singular:
        a[3 * n:4 * n] = [a[j] - a[n + j] for j in range(n)]      # row 4 = row 1 - row 2
    C = cofactors(a, n)
    tag = "%dx%d%s" % (n, n, ", singular" if singular else "")
    gF, oF = gradient(G, D, X, a)
    gB, oB = gradient(G, D, X, a, backward=True)
    check("%s: forward and backward gradient = cofactors" % tag, max(dist(gF, C), dist(gB, C)), 0., 1e-12)
    check("%s: by the Jacobian operation" % tag, (oF, oB), ("GradDET", "GradDET"))
    Op.options.TANGENT = Op.options.ADJOINT = True
    gF, oF = gradient(G, D, X, a)
    gB, oB = gradient(G, D, X, a, backward=True)
    check("%s: with options TANGENT and ADJOINT, the same gradient" % tag, max(dist(gF, C), dist(gB, C)), 0., 1e-12)
    check("%s: by the tangent and adjoint operations" % tag, (oF, oB), ("TanDET", "AdjDET"))
    Op.options.TANGENT = Op.options.ADJOINT = False

section("Options of the operation")
G = mc.FFGraph()
X = G.add_vars(16)
Op = mc.FFDet()
D = Op(X)
box = [mc.Interval(c - 0.005, c + 0.005) for c in (rng.uniform(-1., 1.) for _ in range(16))]
w1 = (lambda b: b.u - b.l)(G.eval([D], X, box)[0])
Op.options.MEANVALUE = False
w0 = (lambda b: b.u - b.l)(G.eval([D], X, box)[0])
print("  widths with and without the mean-value form: %.6g, %.6g" % (w1, w0))
check("MEANVALUE changed after the insertion: the operation follows", w1 < w0, True)
Op2 = mc.FFDet()
D2 = Op2(X)
check("another FFDet object on the same entries: the options of the home", Op2.options.MEANVALUE, False)
check("default options of the determinant", (mc.FFDet.Options().MEANVALUE, mc.FFDet.Options().MAXSIZE,
      mc.FFDet.Options().REVAL, mc.FFDet.Options().TANGENT, mc.FFDet.Options().ADJOINT), (True, 12, True, False, False))
Op.options.MEANVALUE = True

section("Polyhedral relaxations")
G = mc.FFGraph()
X = G.add_vars(9)
Op = mc.FFDet()
D = Op(X)
box = [mc.Interval(c - 0.3, c + 0.3) for c in (rng.uniform(-1., 1.) for _ in range(9))]
sizes = {}
for relax in (Op.options.MC, Op.options.AUX):
    Op.options.RELAX = {relax}
    img = mc.PolImg()
    PX = [mc.PolVar(img, x, b) for x, b in zip(X, box)]
    img.generate_cuts(G.eval([D], X, PX))
    sizes[str(relax).split(".")[-1]] = (len(img.cuts), len(img.aux))
print("  (cuts, auxiliary variables):", sizes)
check("McCormick (MC): cuts, no auxiliary variable", sizes["MC"][0] > 0 and sizes["MC"][1] == 0, True)
check("through the Laplace expansion (AUX): cuts and auxiliary variables", sizes["AUX"][0] > 0 and sizes["AUX"][1] > 0, True)


def linear_cuts(img, fixed={}):
    """The cuts as (type, {variable: coefficient}, rhs), the variables in `fixed` moved to the right-hand side and
    the variables of the image other than the entries named R."""
    cuts = []
    for c in img.cuts:
        terms, rhs = {}, c.rhs
        for v, a in zip(c.var, c.coef):
            if v.name in fixed:
                rhs -= a * fixed[v.name]
            else:
                name = v.name if v.name.startswith("x") else "R"
                terms[name] = terms.get(name, 0.) + a
        cuts.append((str(c.type), terms, rhs))
    return cuts


box = [mc.Interval(0.5), mc.Interval(-1., 1.), mc.Interval(1., 2.), mc.Interval(2., 3.)]
for relax in ("MC", "AUX"):
    G = mc.FFGraph()                  # a DAG of its own: the options are those of the home of the DAG
    X = G.add_vars(4, "x")
    Op = mc.FFDet()
    Op.options.RELAX = {getattr(Op.options, relax)}
    cuts = []
    for A in ([[0.5, X[1]], [X[2], X[3]]], [[X[0], X[1]], [X[2], X[3]]]):
        img = mc.PolImg()
        img.generate_cuts(G.eval([Op(A)], X, [mc.PolVar(img, x, b) for x, b in zip(X, box)]))
        cuts.append((len(img.cuts), all(not v.name.startswith("C") for c in img.cuts for v in c.var), img))
    check("%s: a constant first entry: as many cuts as with the entry fixed by its bounds, none in a constant" % relax,
          (cuts[0][0], cuts[0][1]), (cuts[1][0], True))
    if relax == "MC":
        c0, c1 = linear_cuts(cuts[0][2]), linear_cuts(cuts[1][2], {"x0": 0.5})
        err = max(abs(a[2] - b[2]) + max(abs(a[1].get(k, 0.) - b[1].get(k, 0.)) for k in set(a[1]) | set(b[1]))
                  for a, b in zip(c0, c1))
        check("MC: the same cuts as with the entry fixed by its bounds", err, 0., 1e-12)

section("Backward propagation of bounds")
G = mc.FFGraph()
X = G.add_vars(2)
Op = mc.FFDet()
D = Op([[X[0], 1.], [1., X[1]]])                            # det = ab - 1
IX, ID = G.reval([D], [mc.Interval(0.)], X, [mc.Interval(0.5, 4.), mc.Interval(0.5, 1.)], 1e10 * mc.Interval(-1., 1.), 10)
check("det = 0 with a in [0.5, 4], b in [0.5, 1]: a in [1, 2]", (round(IX[0].l, 9), round(IX[0].u, 9)), (1., 2.))
Op.options.REVAL = False
IX2, ID2 = G.reval([D], [mc.Interval(0.)], X, [mc.Interval(0.5, 4.), mc.Interval(0.5, 1.)], 1e10 * mc.Interval(-1., 1.), 10)
check("with REVAL off, the entries are left as they are", (IX2[0].l, IX2[0].u), (0.5, 4.))

section("Zero entries")
G = mc.FFGraph()
X = G.add_vars(7, "x")
Op = mc.FFDet()
D = Op([[X[0], X[1], 0.], [X[2], X[3], X[4]], [0, X[5], X[6]]])     # tridiagonal: zeros as numbers
x = [2., 1., -1., 3., 0.5, 4., 1.5]
nz = (0, 1, 3, 4, 5, 7, 8)                                           # positions of the other entries, row by row
full = [0.] * 9
for k, v in zip(nz, x):
    full[k] = v
check("tridiagonal 3x3: value", G.eval([D], X, x)[0], leibniz(full, 3), 1e-13)
check("the operation takes the 7 entries that are not the constant zero", len(G.subgraph([D]).l_op[-1].varin), 7)
check("from another FFDet object, as a flat list with FFVar zeros: the same operation",
      str(mc.FFDet()([X[0], X[1], mc.FFVar(0.), X[2], X[3], X[4], mc.FFVar(0.), X[5], X[6]])), str(D))
C = [cofactors(full, 3)[k] for k in nz]
check("forward and backward gradient = cofactors of those entries",
      max(dist(gradient(G, D, X, x)[0], C), dist(gradient(G, D, X, x, True)[0], C)), 0., 1e-12)
box = [mc.Interval(v - 0.2, v + 0.2) for v in x]
fullbox = [mc.Interval(0.)] * 9
for k, b in zip(nz, box):
    fullbox[k] = b
lo, hi = exact_range(fullbox, 3)
B = G.eval([D], X, box)[0]
print("  bounds [%.6g, %.6g], exact range [%.6g, %.6g]" % (B.l, B.u, lo, hi))
check("interval bounds enclose the exact range", B.l <= lo + 1e-12 and hi <= B.u + 1e-12, True)
IX, ID = G.reval([D], [mc.Interval(leibniz(full, 3))], X, box, mc.Interval(-1e20, 1e20))
check("backward propagation keeps the point", all(b.l <= v <= b.u for b, v in zip(IX, x)), True)
Op.options.RELAX = {Op.options.AUX}
img = mc.PolImg()
img.generate_cuts(G.eval([D], X, [mc.PolVar(img, v, b) for v, b in zip(X, box)]))
sizes = {"tridiagonal": (len(img.cuts), len(img.aux))}
H = mc.FFGraph()                                                     # a dense matrix, in a DAG of its own
Y = H.add_vars(9, "y")
OpH = mc.FFDet()
OpH.options.RELAX = {OpH.options.AUX}
img = mc.PolImg()
img.generate_cuts(H.eval([OpH(Y)], Y, [mc.PolVar(img, v, mc.Interval(-1., 1.)) for v in Y]))
sizes["dense"] = (len(img.cuts), len(img.aux))
print("  AUX relaxation, (cuts, auxiliary variables):", sizes)
check("AUX: the tridiagonal matrix takes fewer cuts and auxiliary variables than a dense one",
      sizes["tridiagonal"][0] < sizes["dense"][0] and sizes["tridiagonal"][1] < sizes["dense"][1], True)
S = mc.FFDet()([[X[0], 0., X[1]], [X[2], 0., X[3]], [X[4], 0., X[5]]])
check("a column of zeros, structurally singular: the constant zero, no operation",
      (G.eval([S], X, x)[0], operations(G, [S])), (0., ""))
n = 20                                                               # tridiagonal, beyond MAXSIZE for a dense matrix
G = mc.FFGraph()
X = G.add_vars(3 * n - 2)
A, k = [[0.] * n for _ in range(n)], 0
for i in range(n):
    for j in range(max(0, i - 1), min(n, i + 2)):
        A[i][j] = X[k]
        k += 1
D = mc.FFDet()(A)
a = [rng.uniform(-1., 1.) for _ in range(3 * n - 2)]
val = dict(zip((str(v) for v in X), a))
f0, f1 = 1., a[0]
for i in range(1, n):                                                # three-term recurrence of the leading minors
    f0, f1 = f1, val[str(A[i][i])] * f1 - val[str(A[i][i - 1])] * val[str(A[i - 1][i])] * f0
check("tridiagonal 20x20: value against the three-term recurrence", G.eval([D], X, a)[0], f1, 1e-12)
B = G.eval([D], X, [mc.Interval(v - 0.01, v + 0.01) for v in a])[0]
check("tridiagonal 20x20 in interval arithmetic: bounds that hold the value", B.l <= f1 <= B.u, True)

section("Size limit and refusals")
n = 14
G = mc.FFGraph()
X = G.add_vars(n * n)
D = mc.FFDet()(X)
a = [rng.uniform(-1., 1.) for _ in range(n * n)]
check("14x14 in double precision, beyond MAXSIZE = 12: a value", math.isfinite(G.eval([D], X, a)[0]), True)
try:
    G.eval([D], X, [mc.Interval(-1., 1.)] * (n * n))
    check("14x14 in interval arithmetic raises RuntimeError", False, True)
except RuntimeError:
    check("14x14 in interval arithmetic raises RuntimeError", True, True)
G = mc.FFGraph()
X = G.add_vars(6)
for what, A in (("a 2x3 matrix", [[X[0], X[1], X[2]], [X[3], X[4], X[5]]]), ("a flat list of 6 entries", X)):
    try:
        mc.FFDet()(A)
        check(what + " raises ValueError", False, True)
    except ValueError:
        check(what + " raises ValueError", True, True)

G = mc.FFGraph()
X = G.add_vars(3, "x")
H = mc.FFGraph()
Y = H.add_vars(3, "y")
for what, op in (("entries of two DAGs", lambda: mc.FFDet()([[X[0], Y[1]], [1., X[2]]])),
                 ("entries of two DAGs, the other one first", lambda: mc.FFDet()([[Y[0], X[1]], [1., X[2]]])),
                 ("the product of variables of two DAGs", lambda: X[0] * Y[1])):
    try:
        op()
        check(what + ": RuntimeError naming the DAGs", False, True)
    except RuntimeError as e:
        check(what + ": RuntimeError naming the DAGs", "different DAGs" in str(e), True)
check("nothing was inserted in either DAG", (len(G.subgraph(X).l_op), len(H.subgraph(Y).l_op)), (3, 3))

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
