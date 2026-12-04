#!/usr/bin/env python3
"""check_ffeig.py -- the extreme eigenvalues of a symmetric matrix as external operations of a DAG from Python:
FFEigMax and FFEigMin.

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check fails.  Every
check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

The operations are checked in plain Python: values against the closed form for 2x2 matrices and the Rayleigh
quotient, gradients against finite differences; matrices given as nested symmetric lists, or as flat lists of the
upper or lower triangle, with constant entries, indefinite ones included; interval bounds against sample values and,
at their far end, the vertices of the box; McCormick relaxations at sample points; the Jacobian, forward and backward,
and the tangent and adjoint operations; the options of the operation changed after the insertion; the polyhedral
relaxations MC and SB; the backward propagation of bounds; and what is refused -- the relaxation AUX and the
arithmetics without an expression of the eigenvalues.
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
    return [(i, j) for i in range(n) for j in range(i, n)]


def full(z, n):
    A = [0.] * (n * n)
    for k, (i, j) in enumerate(idx(n)):
        A[i * n + j] = A[j * n + i] = z[k]
    return A


def extreme(z, n, big):
    """Extreme eigenvalue by the power method on a shifted matrix."""
    A = full(z, n)
    s = sum(abs(a) for a in A) + 1.
    B = [(A[i * n + j] if big else -A[i * n + j]) + (s if i == j else 0.) for i in range(n) for j in range(n)]
    x = [1. + 0.1 * k for k in range(n)]
    lam = 0.
    for _ in range(20000):
        y = [sum(B[i * n + j] * x[j] for j in range(n)) for i in range(n)]
        nrm = math.sqrt(sum(v * v for v in y))
        l = sum(a * b for a, b in zip(x, y))
        x = [v / nrm for v in y]
        if abs(l - lam) < 1e-15 * abs(l):
            break
        lam = l
    return lam - s if big else s - lam


def fdgrad(z, n, big):
    g = []
    for k in range(len(z)):
        zp, zm = list(z), list(z)
        zp[k] += 1e-6
        zm[k] -= 1e-6
        g.append((extreme(zp, n, big) - extreme(zm, n, big)) / 2e-6)
    return g


def sym(n, shift=0.):
    return [rng.uniform(-1., 1.) + (shift * (i + 1) if i == j else 0.) for i, j in idx(n)]


def point(B, pv=0.3):
    if rng.random() < pv:
        return [b.l if rng.random() < 0.5 else b.u for b in B]
    return [b.l + rng.random() * (b.u - b.l) for b in B]


def operations(G, F):
    return " ".join(sorted({str(op).split("[")[0].strip() for op in G.subgraph(F).l_op if "[" in str(op)}))


def gradient(G, F, X, x, backward=False):
    rows, cols, dF = (G.bdiff if backward else G.fdiff)([F], X)
    g = [0.] * len(X)
    for c, v in zip(cols, G.eval(dF, X, x)):
        g[c] = v
    return g, operations(G, dF)


def dist(u, v):
    return max(abs(a - b) for a, b in zip(u, v))


rng = random.Random(9)

for OP, big, TAG in ((mc.FFEigMax, True, "EIGMAX"), (mc.FFEigMin, False, "EIGMIN")):
    name = OP.__name__

    section(name + ": values")
    err = 0.
    for n in range(1, 6):
        G = mc.FFGraph()
        X = G.add_vars(n * (n + 1) // 2)
        E = OP()(X)
        z = sym(n)
        err = max(err, abs(G.eval([E], X, z)[0] - extreme(z, n, big)))
    check(name + ": against the power method, n = 1..5", err, 0., 1e-9)
    G = mc.FFGraph()
    X = G.add_vars(3)
    Op = OP()
    E = Op([[X[0], X[1]], [X[1], X[2]]])
    x = [2., 1., 2.]
    check(name + ": [[2, 1], [1, 2]] as nested lists", G.eval([E], X, x)[0], 3. if big else 1., 1e-14)
    check(name + ": [[1, 2], [2, 1]], indefinite", G.eval([E], X, [1., 2., 1.])[0], 3. if big else -1., 1e-14)
    check(name + ": as a flat list of the upper triangle: the same operation", str(Op(X)), str(E))
    check(name + ": as a flat list of the lower triangle: the same operation", str(Op(X, lower=True)), str(E))
    check(name + ": name of the operation", Op.name.split("[")[0], TAG)
    C = OP()([[X[0], 1.], [1., X[2]]])
    check(name + ": constant entries given as numbers", G.eval([C], X, x)[0], 3. if big else 1., 1e-14)

    section(name + ": interval bounds")
    for n, r in ((2, 0.1), (3, 0.01), (3, 0.2)):
        m = n * (n + 1) // 2
        G = mc.FFGraph()
        X = G.add_vars(m)
        E = OP()(X)
        encl = exact = True
        for t in range(5):
            z = sym(n)
            B = [mc.Interval(v - r, v + r) for v in z]
            b = G.eval([E], X, B)[0]
            vals = [extreme(point(B), n, big) for _ in range(200)]
            encl = encl and b.l <= min(vals) + 1e-9 and b.u >= max(vals) - 1e-9
            verts = [extreme(list(v), n, big) for v in itertools.product(*[(c.l, c.u) for c in B])]
            far = max(verts) if big else min(verts)
            exact = exact and abs((b.u if big else b.l) - far) < 1e-8
        check(name + ": n = %d, radius %g: bounds enclose 200 sample values" % (n, r), encl, True)
        check(name + ": n = %d, radius %g: the far end is that of the vertices (exact)" % (n, r), exact, True)

    section(name + ": McCormick relaxations")
    G = mc.FFGraph()
    X = G.add_vars(6)
    E = OP()(X)
    B = [mc.Interval(v - 0.05, v + 0.05) for v in sym(3)]
    ok = True
    for s in range(30):
        p = point(B, 0.)
        M = G.eval([E], X, [mc.McCormick(b, v) for b, v in zip(B, p)])[0]
        ok = ok and M.cv <= extreme(p, 3, big) + 1e-9 <= M.cc + 2e-9
    check(name + ": cv <= eigenvalue <= cc at 30 points", ok, True)

    section(name + ": derivatives")
    for n in (2, 3):
        G = mc.FFGraph()
        X = G.add_vars(n * (n + 1) // 2)
        Op = OP()
        E = Op(X)
        z = sym(n, 1.)
        g = fdgrad(z, n, big)
        gF, oF = gradient(G, E, X, z)
        gB, oB = gradient(G, E, X, z, backward=True)
        check(name + ": %dx%d: forward and backward gradient against finite differences" % (n, n),
              max(dist(gF, g), dist(gB, g)), 0., 1e-7)
        check(name + ": %dx%d: by the Jacobian operation" % (n, n), (oF, oB), ("Grad" + TAG, "Grad" + TAG))
        Op.options.TANGENT = Op.options.ADJOINT = True
        gF, oF = gradient(G, E, X, z)
        gB, oB = gradient(G, E, X, z, backward=True)
        check(name + ": %dx%d: by the tangent and adjoint operations" % (n, n), (oF, oB), ("Tan" + TAG, "Adj" + TAG))
        Op.options.TANGENT = Op.options.ADJOINT = False

    section(name + ": options and relaxations")
    G = mc.FFGraph()
    X = G.add_vars(6)
    Op = OP()
    E = Op(X)
    B = [mc.Interval(v - 0.01, v + 0.01) for v in sym(3, 1.)]
    w1 = (lambda b: b.u - b.l)(G.eval([E], X, B)[0])
    Op.options.CENTRED = False
    w0 = (lambda b: b.u - b.l)(G.eval([E], X, B)[0])
    Op.options.CENTRED = True
    check(name + ": CENTRED changed after the insertion: the operation follows", w1 < w0, True)
    check(name + ": default relaxations: MC and SB", sorted(str(r).split(".")[-1] for r in OP.Options().RELAX), ["MC", "SB"])
    sizes = {}
    for relax in (Op.options.MC, Op.options.SB):
        Op.options.RELAX = {relax}
        img = mc.PolImg()
        img.generate_cuts(G.eval([E], X, [mc.PolVar(img, x, b) for x, b in zip(X, B)]))
        sizes[str(relax).split(".")[-1]] = len(img.cuts)
    print("  cuts:", sizes)
    check(name + ": cuts from MC and SB", sizes["MC"] > 0 and sizes["SB"] > sizes["MC"], True)
    Op.options.RELAX = {Op.options.AUX}
    try:
        img = mc.PolImg()
        img.generate_cuts(G.eval([E], X, [mc.PolVar(img, x, b) for x, b in zip(X, B)]))
        check(name + ": the relaxation AUX alone raises", False, True)
    except Exception as e:
        check(name + ": the relaxation AUX alone raises", True, True)
    Op.options.RELAX = {Op.options.MC, Op.options.SB}
    try:
        mod = mc.SCModel(3)
        G.eval([E], X, [mc.SCVar(mod, k, b) for k, b in enumerate(B)])
        check(name + ": sparse Chebyshev models raise RuntimeError", False, True)
    except RuntimeError:
        check(name + ": sparse Chebyshev models raise RuntimeError", True, True)

    section(name + ": backward propagation")
    G = mc.FFGraph()
    X = G.add_vars(2)
    E = OP()([[X[0], 0.], [0., X[1]]])
    Y = [mc.Interval(-1e10, 1.)] if big else [mc.Interval(1., 1e10)]
    IX, IE = G.reval([E], Y, X, [mc.Interval(0., 2.), mc.Interval(0.5, 1.5)], 1e10 * mc.Interval(-1., 1.), 10)
    check(name + ": the diagonal within the eigenvalue bounds", (IX[0].l, IX[0].u), (0., 1.) if big else (1., 2.))

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
