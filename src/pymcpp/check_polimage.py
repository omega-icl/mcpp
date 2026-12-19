#!/usr/bin/env python3
"""check_polimage.py -- polyhedral relaxations (PolImg) from Python: quotients and negative integer powers.

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check
fails.  Every check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

What is checked: the cuts of `c/x`, `x/y` and `pow(x,-n)` hold at the points of their graph, and are finite,
over a range of one sign and over a range that contains zero, an end included.  Over the latter the quotient
has two branches, or one that is unbounded: the interval type returns an unbounded range for the result, and
the image holds no cut for the operation -- it held the cuts of a range of one sign, which exclude the graph.
With `options.ALLOW_QUAD` the image holds the product in place of the quotient, and with `IPOW` in
`options.ALLOW_NLIN` the power as it is, whatever the range.  An `FFDAGEXT` operation with the relaxation
`AUX` over a box where its expression tree has such a quotient gives an unbounded range to its result and no
cut from the quotient.
"""
import sys

import pymcpp as mc

n_pass = n_fail = 0


def check(what, got, want, tol=0.):
    global n_pass, n_fail
    ok = (abs(got - want) <= tol) if isinstance(want, (int, float)) and not isinstance(want, bool) else (got == want)
    n_pass += ok; n_fail += (not ok)
    print("  %-78s got=%-14s want=%-14s %s" % (what, repr(got) if not isinstance(got, float) else "%.12g" % got,
                                                 repr(want) if not isinstance(want, float) else "%.12g" % want,
                                                 "PASS" if ok else "FAIL"))


def section(title):
    print("\n--- " + title)


def image(f, box, **options):
    """Polyhedral image of f over a box: (image, variables of the image, result), or the message of the
    exception raised by the evaluation or by the cut generation."""
    G = mc.FFGraph()
    X = G.add_vars(len(box))
    F = [f(*X)]
    img = mc.PolImg()
    for key, val in options.items():
        setattr(img.options, key, val)
    PX = [mc.PolVar(img, x, mc.Interval(*b)) for x, b in zip(X, box)]
    try:
        R = G.eval(F, X, PX)
    except RuntimeError as e:
        return "evaluation: " + str(e)
    try:
        img.generate_cuts(R)
    except RuntimeError as e:
        return "cuts: " + str(e)
    return img, PX, R[0], G


def finite(res):
    """Whether every coefficient and right-hand side of the cuts of an image is finite."""
    return all(abs(c.rhs) < float("inf") and all(abs(a) < float("inf") for a in c.coef) for c in res[0].cuts)


def violation(res, fun, box, n=41):
    """Largest violation of the linear cuts of an image in two or three variables (operands, then result)
    over a grid of points of the graph of fun; -1 if the image has a cut that is not linear."""
    img, PX, PR, G = res
    ids = [P.id for P in PX] + [PR.id]
    worst = 0.
    grids = [[lo + (up - lo) * k / (n - 1) for k in range(n)] for lo, up in box]
    points = [[a] for a in grids[0]] if len(box) == 1 else [[a, b] for a in grids[0] for b in grids[1]]
    for x in points:
        try:
            val = x + [fun(*x)]
        except ZeroDivisionError:       # a point of the range that is not in the domain
            continue
        for c in img.cuts:
            if c.nqvar or c.type not in (c.EQ, c.LE, c.GE):
                return -1.
            lhs = sum(c.coef[i] * val[ids.index(c.var[i].id)] for i in range(c.nvar))
            if c.type != c.GE: worst = max(worst, lhs - c.rhs)
            if c.type != c.LE: worst = max(worst, c.rhs - lhs)
    return worst


# ------------------------------------------------------------------ A. ranges of one sign
section("A. Quotients and negative powers over a range of one sign: the cuts hold on the graph")
cases = [
    ("1/x, x in [0.5,2]",          lambda x: 1. / x,         lambda x: 1. / x,     [(0.5, 2.)]),
    ("1/x, x in [-0.82,-0.1]",     lambda x: 1. / x,         lambda x: 1. / x,     [(-0.82, -0.1)]),
    ("-2/x, x in [0.5,2]",         lambda x: -2. / x,        lambda x: -2. / x,    [(0.5, 2.)]),
    ("-2/x, x in [-2,-0.5]",       lambda x: -2. / x,        lambda x: -2. / x,    [(-2., -0.5)]),
    ("x/y, y in [0.5,2]",          lambda x, y: x / y,       lambda x, y: x / y,   [(-1., 2.), (0.5, 2.)]),
    ("x/y, y in [-2,-0.5]",        lambda x, y: x / y,       lambda x, y: x / y,   [(-1., 2.), (-2., -0.5)]),
    ("pow(x,-2), x in [0.5,2]",    lambda x: mc.pow(x, -2),  lambda x: x ** -2,    [(0.5, 2.)]),
    ("pow(x,-2), x in [-2,-0.5]",  lambda x: mc.pow(x, -2),  lambda x: x ** -2,    [(-2., -0.5)]),
    ("pow(x,-3), x in [0.5,2]",    lambda x: mc.pow(x, -3),  lambda x: x ** -3,    [(0.5, 2.)]),
    ("pow(x,-3), x in [-2,-0.5]",  lambda x: mc.pow(x, -3),  lambda x: x ** -3,    [(-2., -0.5)]),
]
for name, f, fun, box in cases:
    res = image(f, box)
    if isinstance(res, str):
        check(name + ": relaxed", res, "an image")
        continue
    check(name + ": cuts", len(res[0].cuts) > 0, True)
    check(name + ": largest violation on the graph", violation(res, fun, box), 0., 1e-9)

# ------------------------------------------------------------------ B. ranges that contain zero
section("B. Over a range that contains zero: an unbounded range, and no cut that excludes the graph")
INF = float("inf")
cases = [
    ("1/x, x in [-0.82,0.053]",    lambda x: 1. / x,         lambda x: 1. / x,     [(-0.82, 0.053)], (-INF, INF)),
    ("1/x, x in [0,1]",            lambda x: 1. / x,         lambda x: 1. / x,     [(0., 1.)],       (1., INF)),
    ("1/x, x in [-1,0]",           lambda x: 1. / x,         lambda x: 1. / x,     [(-1., 0.)],      (-INF, -1.)),
    ("-2/x, x in [-1,0.5]",        lambda x: -2. / x,        lambda x: -2. / x,    [(-1., 0.5)],     (-INF, INF)),
    ("x/y, y in [-1,2]",           lambda x, y: x / y,       lambda x, y: x / y,   [(1., 2.), (-1., 2.)],
     (-INF, INF)),
    ("x/y, y in [0,2]",            lambda x, y: x / y,       lambda x, y: x / y,   [(1., 2.), (0., 2.)], (0.5, INF)),
    ("pow(x,-1), x in [-1,0.5]",   lambda x: mc.pow(x, -1),  lambda x: 1. / x,     [(-1., 0.5)],     (-INF, INF)),
    ("pow(x,-2), x in [-1,0.5]",   lambda x: mc.pow(x, -2),  lambda x: x ** -2,    [(-1., 0.5)],     (1., INF)),
    ("pow(x,-3), x in [-1,0.5]",   lambda x: mc.pow(x, -3),  lambda x: x ** -3,    [(-1., 0.5)],     (-INF, INF)),
    ("pow(x,-2), x in [0,1]",      lambda x: mc.pow(x, -2),  lambda x: x ** -2,    [(0., 1.)],       (1., INF)),
]
for name, f, fun, box, rng in cases:
    res = image(f, box)
    if isinstance(res, str):
        check(name + ": relaxed", res, "an image")
        continue
    got = (res[2].rng.l, res[2].rng.u)
    check(name + ": range of the result", got[0] <= rng[0] and got[1] >= rng[1] and INF in (-got[0], got[1]), True)
    check(name + ": no cut that is not finite", finite(res), True)
    check(name + ": largest violation on the graph", violation(res, fun, box), 0., 1e-9)
    check(name + ": no cut", len(res[0].cuts), 0)

# ------------------------------------------------------------------ C. operations kept as they are
section("C. The product in place of the quotient (ALLOW_QUAD), the power as it is (ALLOW_NLIN)")
for name, f, box in [("1/x, x in [-0.82,0.053]", lambda x: 1. / x, [(-0.82, 0.053)]),
                     ("x/y, y in [-1,2]", lambda x, y: x / y, [(1., 2.), (-1., 2.)])]:
    res = image(f, box, ALLOW_QUAD=True)
    ok = isinstance(res, tuple)
    check(name + ", ALLOW_QUAD: relaxed", ok, True)
    if ok:
        cuts = res[0].cuts
        check(name + ", ALLOW_QUAD: one equality with one product",
              (len(cuts), cuts[0].type == cuts[0].EQ, cuts[0].nqvar), (1, True, 1))
res = image(lambda x: mc.pow(x, -2), [(-1., 0.5)], ALLOW_NLIN={mc.FFOp.IPOW})
ok = isinstance(res, tuple)
check("pow(x,-2), x in [-1,0.5], IPOW in ALLOW_NLIN: relaxed", ok, True)
if ok:
    cuts = res[0].cuts
    check("pow(x,-2), IPOW in ALLOW_NLIN: one cut, the operation", (len(cuts), cuts[0].type == cuts[0].NLIN),
          (1, True))
res = image(lambda x: mc.pow(x, 3), [(-1., 0.5)])
check("positive powers are not concerned: pow(x,3), x in [-1,0.5] has cuts",
      isinstance(res, tuple) and len(res[0].cuts) > 0, True)

# ------------------------------------------------------------------ D. FFDAGEXT, relaxation AUX
section("D. FFDAGEXT: the relaxation AUX of an expression tree with a quotient")


def dagext(relax, box):
    """Image of y = x0 + 1/(x1 - x0) as an FFDAGEXT operation: (number of cuts, number of auxiliary
    variables, range of y, cuts all finite), or the message of the exception."""
    Gi = mc.FFGraph()
    U = Gi.add_vars(2)
    D = mc.DAGEXT(Gi, U, [U[0] + 1. / (U[1] - U[0])])
    G = mc.FFGraph()
    X = G.add_vars(2)
    Op = mc.FFDAGEXT()
    Op.options.RELAX = relax
    Y = Op(X, D)
    img = mc.PolImg()
    PX = [mc.PolVar(img, x, mc.Interval(*b)) for x, b in zip(X, box)]
    try:
        R = G.eval(Y, X, PX)
        img.generate_cuts(R)
    except RuntimeError as e:
        return str(e)
    return (len(img.cuts), len(img.aux), (R[0].rng.l, R[0].rng.u), finite((img,)))


O = mc.FFDAGEXT.Options
apart, across = [(0., 1.), (2., 3.)], [(0., 1.), (0.5, 3.)]      # x1 - x0 in [1,3], then in [-0.5,3]
r1 = dagext({O.AUX}, apart)
print("        {AUX}, x1-x0 in [1,3]:", r1)
check("denominator of one sign: cuts, auxiliary variables, a bounded range",
      isinstance(r1, tuple) and r1[0] > 0 and r1[1] > 0 and r1[2][0] <= 1. / 3. and 2. <= r1[2][1] < INF and r1[3], True)
r2 = dagext({O.AUX}, across)
print("        {AUX}, x1-x0 in [-0.5,3]:", r2)
check("zero in the range of the denominator: relaxed, an unbounded range",
      isinstance(r2, tuple) and r2[2] == (-INF, INF), True)
if isinstance(r1, tuple) and isinstance(r2, tuple):
    check("and the cuts of the sum and the difference alone, finite", (r2[0] < r1[0], r2[0], r2[3]), (True, 2, True))

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
