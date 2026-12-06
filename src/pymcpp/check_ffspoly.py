#!/usr/bin/env python3
"""check_ffspoly.py -- sparse polynomials as an external operation of a DAG from Python (FFSPoly), and their range
bounders (SPolyBnd).

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check fails.  Every
check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

The polynomials are random ones in three variables, in the monomial and in the Chebyshev basis, checked against
their evaluation in plain Python: the bounders of SPolyBnd, one by one and intersected, against the range sampled
over the box, for polynomials keyed on integers and on DAG variables; the three ways of inserting polynomials in a
DAG -- FFPoly, SPoly with a list of variables, SPoly with a dictionary -- one by one and as lists; values, interval
bounds and McCormick relaxations of the operation; its derivatives, forward and backward, first and second, which
are operations of the same kind; its options -- bounders and relaxations -- changed after the insertion; the
polyhedral relaxations selected by `options.RELAX`; the backward propagation of bounds; the polynomial parts of the
polynomial models -- dense and sparse Chebyshev models, Taylor models -- inserted on their scaled variables; and what
is refused.
"""
import itertools
import math
import random
import sys

import pymcpp as mc

n_pass = n_fail = 0
MONOM, CHEB = int(mc.SPoly.Options.MONOM), int(mc.SPoly.Options.CHEB)
BND = mc.SPolyBnd.Options


def check(what, got, want, tol=0.):
    global n_pass, n_fail
    ok = (abs(got - want) <= tol) if isinstance(want, (int, float)) and not isinstance(want, bool) else (got == want)
    n_pass += ok; n_fail += (not ok)
    print("  %-88s got=%-18s want=%-18s %s" % (what, repr(got) if not isinstance(got, float) else "%.12g" % got,
                                                 repr(want) if not isinstance(want, float) else "%.12g" % want,
                                                 "PASS" if ok else "FAIL"))


def section(title):
    print("\n--- " + title)


def raises(op, exc=RuntimeError):
    try:
        op()
    except exc:
        return True
    return False


def cheb(k, x):
    """Chebyshev polynomial of the first kind T_k at x."""
    t0, t1 = 1., x
    for _ in range(k):
        t0, t1 = t1, 2. * x * t1 - t0
    return t0


def value(terms, basis, x):
    """Value at x of the polynomial with the terms {exponents: coefficient} in the given basis."""
    val = 0.
    for exps, coef in terms.items():
        for xi, k in zip(x, exps):
            coef *= cheb(k, xi) if basis == CHEB else xi ** k
        val += coef
    return val


def derivative(terms, basis, x, i, h=1e-6):
    """Derivative in variable i by central differences: enough for a check to 1e-6."""
    xp, xm = list(x), list(x)
    xp[i] += h; xm[i] -= h
    return (value(terms, basis, xp) - value(terms, basis, xm)) / (2. * h)


def random_terms(rng, nvar=3, nterms=7, maxdeg=3):
    """Random terms {exponents: coefficient}: a constant, and terms of degree at most maxdeg in each variable."""
    terms = {(0,) * nvar: rng.uniform(-1., 1.)}
    while len(terms) < nterms:
        exps = tuple(rng.choice((0, 0, 1, 1, 2, maxdeg)) for _ in range(nvar))
        if sum(exps):
            terms[exps] = rng.uniform(-2., 2.)
    return terms


def spoly(terms, basis):
    """The terms as an SPoly in the variables 0, 1, ..."""
    return mc.SPoly({mc.SMon({i: k for i, k in enumerate(exps) if k}): c for exps, c in terms.items()}, basis)


def ffpoly(terms, basis, X):
    """The terms as an FFPoly in the DAG variables X."""
    return mc.FFPoly({mc.FFMon({X[i]: k for i, k in enumerate(exps) if k}): c for exps, c in terms.items()}, basis)


def sample(rng, box, n):
    """The vertices of the box, then points drawn in it."""
    pts = [list(v) for v in itertools.product(*[(b.l, b.u) for b in box])]
    return pts + [[b.l + rng.random() * (b.u - b.l) for b in box] for _ in range(n)]


def operations(G, F):
    """Names of the external operations that F depends on."""
    return " ".join(sorted({str(op).split("[")[0].strip() for op in G.subgraph(F).l_op if "[" in str(op)}))


rng = random.Random(7)
box = [mc.Interval(-0.9, 0.6), mc.Interval(-0.4, 1.), mc.Interval(0.2, 0.8)]      # within [-1,1]: both bases
CASES = [(basis, random_terms(rng)) for basis in (MONOM, CHEB) for _ in range(3)]
PTS = sample(rng, box, 400)
TAG = {MONOM: "monomial", CHEB: "Chebyshev"}

section("SPolyBnd: the bounders against the range sampled over the box")
B = mc.SPolyBnd()
check("default options: the bounder LSB, Bernstein degree 0", (str(B.options.BOUNDER), B.options.BERNSTEIN_ORDER),
      ("{LSB}", 0))
for c, (basis, terms) in enumerate(CASES):
    p = spoly(terms, basis)
    vals = [value(terms, basis, x) for x in PTS]
    lo, up = min(vals), max(vals)
    rngbox = {i: b for i, b in enumerate(box)}
    width = {}
    encl = True
    for name, bounders in (("naive", []), ("LSB", [BND.LSB]), ("BERNSTEIN", [BND.BERNSTEIN]), ("EIGEN", [BND.EIGEN]),
                           ("all", [BND.LSB, BND.BERNSTEIN, BND.EIGEN])):
        B.options.BOUNDER = bounders
        b = B.bound(p, rngbox)
        encl = encl and b.l <= lo + 1e-12 and b.u >= up - 1e-12
        width[name] = b.u - b.l
    tag = "polynomial %d (%s basis): " % (c, TAG[basis])
    print("  %ssampled range %.4f, widths " % (tag, up - lo) + ", ".join("%s %.4f" % kv for kv in width.items()))
    check(tag + "every bounder encloses the sampled range", encl, True)
    check(tag + "the intersection is no wider than any of them", width["all"] <= min(width.values()) + 1e-12, True)
    B.options.BOUNDER = [BND.BERNSTEIN]
    B.options.BERNSTEIN_ORDER = 6
    b6 = B.bound(p, rngbox)
    check(tag + "Bernstein degree 6: encloses, no wider than at the degree of the polynomial",
          (b6.l <= lo + 1e-12 and b6.u >= up - 1e-12, b6.u - b6.l <= width["BERNSTEIN"] + 1e-12), (True, True))
    B.options.reset()

section("SPolyBnd: polynomials in DAG variables, default box, refusals")
G = mc.FFGraph()
X = G.add_vars(3, "x")
basis, terms = CASES[0]
p, P = spoly(terms, basis), ffpoly(terms, basis, X)
B.options.BOUNDER = [BND.LSB, BND.EIGEN]
b, bP = B.bound(p, {i: bx for i, bx in enumerate(box)}), B.bound(P, {x: bx for x, bx in zip(X, box)})
check("FFPoly and SPoly with the same terms: the same bounds", (bP.l, bP.u), (b.l, b.u))
b, bP, b1 = B.bound(p), B.bound(P), B.bound(p, {i: mc.Interval(-1., 1.) for i in range(3)})
check("no box: the variables in [-1,1]", ((b.l, b.u), (bP.l, bP.u)), ((b1.l, b1.u), (b1.l, b1.u)))
bpt = B.bound(p, {0: 0.3, 1: box[1], 2: box[2]})
vals = [value(terms, basis, [0.3] + x[1:]) for x in PTS]
check("a number for a variable at a point: encloses the range sampled there",
      bpt.l <= min(vals) + 1e-12 and bpt.u >= max(vals) - 1e-12, True)
check("a variable without a range: RuntimeError", raises(lambda: B.bound(p, {0: box[0]})), True)
t3 = mc.SPoly(mc.SMon(0, 3), 1., CHEB)
check("Chebyshev basis, a variable at a power above one outside [-1,1]: RuntimeError",
      raises(lambda: B.bound(t3, {0: mc.Interval(0., 2.)})), True)
b = B.bound(t3, {0: mc.Interval(-1., 1.)})
check("the same within [-1,1]: T3 in [-1,1]", (b.l, b.u), (-1., 1.))
B.options.BOUNDER = []
t2 = mc.SPoly(mc.SMon(0, 2), 1., CHEB)
b, c = B.bound(t2, {0: mc.Interval(0., 0.5)}), mc.cheb(mc.Interval(0., 0.5), 2)
check("over a part of [-1,1], the range of the Chebyshev polynomial there: T2 over [0, 0.5] is [-1, -0.5]",
      max(abs(b.l + 1.), abs(b.u + 0.5), abs(c.l + 1.), abs(c.u + 0.5)), 0., 1e-14)
B.options.BOUNDER = [BND.LSB, BND.EIGEN]
B.options.BOUNDER.add(BND.BERNSTEIN)
B.options.BOUNDER.discard(BND.LSB)
check("the set of bounders: add, discard, membership, length",
      (str(B.options.BOUNDER), BND.EIGEN in B.options.BOUNDER, len(B.options.BOUNDER)), ("{BERNSTEIN, EIGEN}", True, 2))
check("assigning anything but bounders: TypeError", raises(lambda: setattr(B.options, "BOUNDER", 3), TypeError), True)

section("FFSPoly: the three ways of inserting polynomials")
for c, (basis, terms) in enumerate(CASES):
    G = mc.FFGraph()
    X = G.add_vars(3, "x")
    p, P = spoly(terms, basis), ffpoly(terms, basis, X)
    F = [mc.FFSPoly()(P), mc.FFSPoly()(p, X), mc.FFSPoly()(p, {0: X[0], 1: X[1], 2: X[2]})]
    err = max(abs(f - value(terms, basis, x)) for x in PTS[:40] for f in G.eval(F, X, x))
    check("polynomial %d (%s basis): FFPoly, SPoly with a list, SPoly with a dictionary: values at 40 points"
          % (c, TAG[basis]), err, 0., 1e-12)
G = mc.FFGraph()
X = G.add_vars(3, "x")
pols = [spoly(terms, basis) for basis, terms in CASES[:3]]
Pols = [ffpoly(terms, basis, X) for basis, terms in CASES[:3]]
ref = [value(terms, basis, PTS[9]) for basis, terms in CASES[:3]]
for what, F in (("a list of FFPoly", mc.FFSPoly()(Pols)), ("a list of SPoly with a list", mc.FFSPoly()(pols, X)),
                ("a list of SPoly with a dictionary", mc.FFSPoly()(pols, dict(enumerate(X))))):
    check(what + ": one operation, three dependents, their values",
          (len(F), operations(G, F), max(abs(f - r) for f, r in zip(G.eval(F, X, PTS[9]), ref)) < 1e-12),
          (3, "SPOLY", True))
x, y = mc.SPoly(0), mc.SPoly(1)
F = mc.FFSPoly()(x * x - y, [X[0] + X[1], X[2] * X[2]])
check("operands that are expressions: (x0+x1)^2 - x2^2 at (1, 2, 3)", G.eval([F], X, [1., 2., 3.])[0], 0., 1e-14)
F = mc.FFSPoly()(mc.SPoly(5) * mc.SPoly(9), {5: X[0], 9: X[2], 7: X[1]})
check("a dictionary with any keys, some of them unused: x0*x2 at (1, 2, 3)", G.eval([F], X, [1., 2., 3.])[0], 3., 0.)
u, v = mc.SPoly(mc.SMon(0, 2), 1., CHEB), mc.SPoly(mc.SMon(1, 2), 1., MONOM)
F = mc.FFSPoly()([u, v], X[:2])
check("polynomials in different bases in one operation: T2(x0), x1^2 at (0.5, 3)", G.eval(F, X, [0.5, 3., 0.]),
      [-0.5, 9.])

section("FFSPoly: interval bounds and McCormick relaxations")
for c, (basis, terms) in enumerate(CASES):
    G = mc.FFGraph()
    X = G.add_vars(3, "x")
    Op = mc.FFSPoly()
    F = Op(spoly(terms, basis), X)
    vals = [value(terms, basis, x) for x in PTS]
    lo, up = min(vals), max(vals)
    tag = "polynomial %d (%s basis): " % (c, TAG[basis])
    width = {}
    encl = True
    for name, bounders in (("termwise", []), ("default", [BND.LSB, BND.EIGEN]), ("with BERNSTEIN", [BND.LSB, BND.EIGEN,
                                                                                               BND.BERNSTEIN])):
        Op.options.BOUNDER = bounders
        b = G.eval([F], X, box)[0]
        encl = encl and b.l <= lo + 1e-12 and b.u >= up - 1e-12
        width[name] = b.u - b.l
    print("  %ssampled range %.4f, widths " % (tag, up - lo) + ", ".join("%s %.4f" % kv for kv in width.items()))
    check(tag + "interval bounds enclose the sampled range, whatever the bounders", encl, True)
    check(tag + "the bounders changed after the insertion are followed: more of them, no wider",
          width["with BERNSTEIN"] <= width["default"] + 1e-12 <= width["termwise"] + 2e-12, True)
    ok = True
    for x in PTS[8:38]:
        M = G.eval([F], X, [mc.McCormick(b, xi) for b, xi in zip(box, x)])[0]
        ok = ok and M.cv <= value(terms, basis, x) + 1e-12 <= M.cc + 2e-12
    check(tag + "McCormick relaxations: cv <= value <= cc at 30 points", ok, True)

section("FFSPoly: derivatives, as operations of the same kind")
for c, (basis, terms) in enumerate(CASES):
    G = mc.FFGraph()
    X = G.add_vars(3, "x")
    F = mc.FFSPoly()(spoly(terms, basis), X)
    x = PTS[11]
    g = [derivative(terms, basis, x, i) for i in range(3)]
    tag = "polynomial %d (%s basis): " % (c, TAG[basis])
    for name, diff in (("forward", G.fdiff), ("backward", G.bdiff)):
        rows, cols, dF = diff([F], X)
        gd = [0.] * 3
        for j, val in zip(cols, G.eval(dF, X, x)):
            gd[j] = val
        check(tag + name + " gradient against central differences",
              max(abs(a - b) for a, b in zip(gd, g)), 0., 1e-6)
        check(tag + name + ": the derivative polynomials, one operation", operations(G, dF), "SPOLY")
    rows, cols, dF = G.bdiff([F], X)
    rows2, cols2, d2F = G.fdiff(dF, X)
    h = 1e-5
    err = 0.
    for k, (r, j) in enumerate(zip(rows2, cols2)):
        i = cols[r]
        xp, xm = list(x), list(x)
        xp[j] += h; xm[j] -= h
        fd = (derivative(terms, basis, xp, i) - derivative(terms, basis, xm, i)) / (2. * h)
        err = max(err, abs(G.eval([d2F[k]], X, x)[0] - fd))
    check(tag + "second derivatives against central differences", err, 0., 1e-4)
    check(tag + "second derivatives: polynomials again", operations(G, d2F), "SPOLY")

section("FFSPoly: options")
Op = mc.FFSPoly()
o = mc.FFSPoly.Options()
check("default options of the polynomials", (str(o.BOUNDER), o.BERNSTEIN_ORDER, o.REVAL), ("{LSB, EIGEN}", 0, True))
check("default options of the relaxations", (str(o.RELAX), o.SCMODORD, o.SCBERNORD), ("{MC}", 3, 0))
check("default product of the basis functions in the relaxation AUX, an enumeration of SPolyBnd",
      (o.PRODUCT == mc.FFSPoly.Options.BILINEAR, mc.FFSPoly.Options.PRODUCT_TYPE is mc.SPolyBnd.PRODUCT_TYPE,
       mc.FFSPoly.Options.MULTILINEAR == mc.SPolyBnd.MULTILINEAR), (True,) * 3)
check("the bounders are those of SPolyBnd, the relaxation strategies those of FFDet",
      (mc.FFSPoly.Options.BOUNDER_TYPE is mc.SPolyBnd.Options.BOUNDER_TYPE,
       mc.FFSPoly.Options.RELAX_TYPE is mc.FFDet.Options.RELAX_TYPE, Op.Options.BERNSTEIN == BND.BERNSTEIN),
      (True,) * 3)
check("not attached before the first call", Op.attached, False)
Op.options.BOUNDER = [Op.Options.BERNSTEIN]
Op.options.RELAX = {Op.Options.SCM, Op.Options.AUX}
G = mc.FFGraph()
X = G.add_vars(3, "x")
F = Op(pols[0], X)
check("options set before the call: those of the operation",
      (Op.attached, str(Op.options.BOUNDER), str(Op.options.RELAX)), (True, "{BERNSTEIN}", "{AUX, SCM}"))
Op.options.BERNSTEIN_ORDER = 5
Op.options.REVAL = False
Op.options.PRODUCT = Op.Options.MULTILINEAR
check("the product set on the operation", Op.options.PRODUCT == mc.SPolyBnd.MULTILINEAR, True)
Op.options.reset()
check("reset: the defaults again", (str(Op.options.BOUNDER), str(Op.options.RELAX), Op.options.BERNSTEIN_ORDER,
                                    Op.options.REVAL, Op.options.PRODUCT == Op.Options.BILINEAR),
      ("{LSB, EIGEN}", "{MC}", 0, True, True))
check("assigning anything but strategies: TypeError", raises(lambda: setattr(Op.options, "RELAX", 3), TypeError), True)

section("FFSPoly: polyhedral relaxations")
basis, terms = CASES[1]
G = mc.FFGraph()
X = G.add_vars(3, "x")
Op = mc.FFSPoly()
F = Op(spoly(terms, basis), X)
sizes = {}
images = {}
for name in ("MC", "AUX", "SCM"):
    Op.options.RELAX = {getattr(Op.Options, name)}
    img = mc.PolImg()
    PX = [mc.PolVar(img, x, b) for x, b in zip(X, box)]
    PF = G.eval([F], X, PX)
    img.generate_cuts(PF)
    sizes[name] = (len(img.cuts), len(img.aux))
    images[name] = (img, PF[0])
print("  (cuts, auxiliary variables):", sizes)
check("McCormick (MC): cuts, no auxiliary variable", sizes["MC"][0] > 0 and sizes["MC"][1] == 0, True)
check("through the expression of the terms (AUX): cuts and auxiliary variables",
      sizes["AUX"][0] > 0 and sizes["AUX"][1] > 0, True)
check("from the Bernstein form (SCM): two cuts per vertex of the box, and more", sizes["SCM"][0] >= 2 * 2 ** 3, True)
img, PF = images["MC"]
names = [str(x) for x in X]
viol = 0.
for x in PTS[:60]:
    val = dict(zip(names, x))
    f = value(terms, basis, x)
    for cut in img.cuts:
        lhs = sum(a * val.get(v.name, f) for v, a in zip(cut.var, cut.coef))
        kind = str(cut.type).split(".")[-1]
        if kind == "LE":
            viol = max(viol, lhs - cut.rhs)
        elif kind == "GE":
            viol = max(viol, cut.rhs - lhs)
        else:
            viol = max(viol, abs(lhs - cut.rhs))
check("MC: the graph of the polynomial satisfies every cut at 60 points", viol <= 1e-9, True)

section("FFSPoly: the relaxation AUX -- shared monomials, chains of bilinear terms or multilinear terms")
CHEB = mc.SPoly.Options.CHEB


def aux_image(pols, box, product, relax="AUX", keepquad=False, reduc=False, **options):
    """Polyhedral image of one FFSPoly operation on the polynomials over a box, with options of the operation."""
    G = mc.FFGraph()
    X = G.add_vars(len(box), "x")
    Op = mc.FFSPoly()
    F = Op(pols, X)
    Op.options.RELAX = {getattr(Op.Options, relax)}
    Op.options.PRODUCT = product
    for name, val in options.items():
        setattr(Op.options, name, val)
    Op.options.SQUAD.REDUC = reduc
    img = mc.PolImg()
    if keepquad:
        img.options.ALLOW_QUAD = img.options.AGGREG_LQ = True
    PX = [mc.PolVar(img, x, mc.Interval(*b)) for x, b in zip(X, box)]
    PF = G.eval(F, X, PX)
    img.generate_cuts(PF)
    return dict(G=G, X=X, F=F, img=img, PX=PX, PF=PF)


def lp_data(im):
    """Variables of the cuts with their ranges, and the cuts as rows."""
    rng, rows = {}, []
    for cut in im["img"].cuts:
        if cut.nqvar:
            continue
        row = {}
        for v, a in zip(cut.var, cut.coef):
            k = (str(v.id[0]), v.id[1])
            rng.setdefault(k, (v.rng.l, v.rng.u))
            row[k] = row.get(k, 0.) + a
        rows.append((str(cut.type).split(".")[-1], row, cut.rhs))
    return rng, rows


def lp_solve(im, objective=None, fix=None, tol=0.):
    """Minimum of a variable of the image, or of a combination [(variable, weight), ...], over its cuts (None if infeasible); feasibility alone without objective."""
    import numpy
    from scipy.optimize import linprog
    key = lambda v: (str(v.id[0]), v.id[1])
    rng, rows = lp_data(im)
    for v in im["PX"] + im["PF"]:
        rng.setdefault(key(v), (v.rng.l, v.rng.u))
    names = sorted(rng)
    pos = {k: i for i, k in enumerate(names)}
    bounds = [rng[k] for k in names]
    for v, val in (fix or ()):
        bounds[pos[key(v)]] = (val - 1e-9 * (1. + abs(val)), val + 1e-9 * (1. + abs(val)))
    Aub, bub, Aeq, beq = [], [], [], []
    for kind, row, rhs in rows:
        a = numpy.zeros(len(names))
        for k, c in row.items():
            a[pos[k]] += c
        if kind == "EQ":
            Aub += [a, -a]
            bub += [rhs + tol * (1. + abs(rhs)), -rhs + tol * (1. + abs(rhs))]
        elif kind == "LE":
            Aub.append(a)
            bub.append(rhs + tol * (1. + abs(rhs)))
        else:
            Aub.append(-a)
            bub.append(-rhs + tol * (1. + abs(rhs)))
    c = numpy.zeros(len(names))
    if objective is not None:
        for var, weight in ([objective] if isinstance(objective, tuple) else objective):
            c[pos[key(var)]] += weight
    res = linprog(c, A_ub=numpy.array(Aub) if Aub else None, b_ub=bub if Aub else None, bounds=bounds, method="highs")
    return res.fun if res.status == 0 else None


def lp_range(im, j):
    lo, up = lp_solve(im, (im["PF"][j], 1.)), lp_solve(im, (im["PF"][j], -1.))
    return (lo, -up)


v = [mc.SPoly(i, basis=CHEB) for i in range(4)]
pols4 = [v[0] * v[1] * v[2] * v[3] + v[0] * v[0] * v[1] * v[2] - v[3], v[0] * v[1] * v[2] * v[3] - 2. * v[1] * v[2] * v[3] + v[2] * v[2]]
check("the polynomials are built from variables constructed in the Chebyshev basis", [p.basis for p in pols4], [int(CHEB)] * 2)
U4 = [(-1., 1.)] * 4
B4 = [(-1., 0.8), (-0.6, 1.), (-0.9, 0.7), (0.2, 1.)]
BIL, MUL = mc.FFSPoly.Options.BILINEAR, mc.FFSPoly.Options.MULTILINEAR
joint = aux_image(pols4, U4, BIL)
apart = [aux_image([p], U4, BIL) for p in pols4]
nj = (len(joint["img"].cuts), len(joint["img"].aux))
na = (sum(len(a["img"].cuts) for a in apart), sum(len(a["img"].aux) for a in apart))
print("  (cuts, auxiliary variables): one operation", nj, "two operations", na)
check("two polynomials in one operation share their monomials: fewer auxiliary variables and cuts than in two",
      nj[0] < na[0] and nj[1] < na[1], True)
hull = aux_image(pols4, U4, MUL)
nh = (len(hull["img"].cuts), len(hull["img"].aux))
print("  (cuts, auxiliary variables): chains", nj, "multilinear terms", nh)
check("multilinear terms over [-1,1]^4: fewer auxiliary variables, more cuts", nh[1] < nj[1] and nh[0] > nj[0], True)
chainB, hullB = aux_image(pols4, B4, BIL), aux_image(pols4, B4, MUL)
check("over a box that is not centred the multilinear terms are chains: the same numbers of cuts and variables",
      (len(hullB["img"].cuts), len(hullB["img"].aux)), (len(chainB["img"].cuts), len(chainB["img"].aux)))
try:
    import numpy
    import scipy.optimize
    have_lp = True
except ImportError:
    have_lp = False
    print("  (numpy or scipy not available: the checks by linear programming are skipped)")
if have_lp:
    rng = random.Random(7)
    for tag, box in (("[-1,1]^4", U4), ("a box that is not centred", B4)):
        pts = [[rng.uniform(*b) for b in box] for _ in range(25)] + [[b[k % 2] for k, b in enumerate(box)]]
        vals = [[p.eval(dict(enumerate(x))) for p in pols4] for x in pts]
        for name, product, relax in (("AUX chains", BIL, "AUX"), ("AUX multilinear terms", MUL, "AUX"), ("SCM", BIL, "SCM"), ("MC", BIL, "MC")):
            im = aux_image(pols4, box, product, relax)
            infeasible = 0
            for x, f in zip(pts, vals):
                fix = list(zip(im["PX"], x)) + list(zip(im["PF"], f))
                if lp_solve(im, fix=fix, tol=1e-9) is None:
                    infeasible += 1
            check("%s, %s: the cuts have a solution at every point of the graph of the polynomials" % (tag, name), infeasible, 0)
            rngs = [lp_range(im, j) for j in range(2)]
            encl = all(r[0] is not None and r[0] <= min(f[j] for f in vals) + 1e-7 and r[1] >= max(f[j] for f in vals) - 1e-7
                       for j, r in enumerate(rngs))
            check("  the bounds of the results over the cuts enclose their sampled values", encl, True)
    single = [v[0] * v[1] * v[2] * v[3]]
    rc, rh = lp_range(aux_image(single, U4, BIL), 0), lp_range(aux_image(single, U4, MUL), 0)
    widths = []
    pts = [[rng.uniform(-1., 1.) for _ in range(4)] for _ in range(20)]
    for product in (BIL, MUL):
        im = aux_image(single, U4, product)
        w = 0.
        for x in pts:
            fix = list(zip(im["PX"], x))
            w += -lp_solve(im, (im["PF"][0], -1.), fix=fix) - lp_solve(im, (im["PF"][0], 1.), fix=fix)
        widths.append(w / 20.)
    print("  one monomial in four operands over [-1,1]^4, mean width at 20 points: chain %.6f, envelopes %.6f" % tuple(widths))
    check("over a box centred at zero the chain encloses one monomial as tightly as its multilinear envelopes",
          abs(widths[0] - widths[1]) < 1e-7 and abs(rc[0] - rh[0]) < 1e-7 and abs(rc[1] - rh[1]) < 1e-7, True)

section("FFSPoly: the relaxation AUX -- polynomials as quadratic forms in their monomials")
OPT = mc.FFSPoly.Options
MONOM, QUAD = OPT.MONOM, OPT.QUAD
Op = mc.FFSPoly()
check("default: the form MONOM, products of two monomials separately, no positive semi-definite cuts",
      (repr(Op.options.AUXFORM), Op.options.DCCUTS, Op.options.PSDCUTS, Op.options.DCTOL, Op.options.DCMAXRATIO), ("{MONOM}", 0, 0, 1e-12, 10.))
check("AUXFORM is a set of FFSPoly.Options.AUXFORM_TYPE", type(Op.options.AUXFORM).__name__, "AUXFORM_FFSPOLY")
Op.options.AUXFORM = [QUAD]
Op.options.AUXFORM.add(MONOM)
check("assigned from a list, then added to in place", (repr(Op.options.AUXFORM), len(Op.options.AUXFORM), QUAD in Op.options.AUXFORM), ("{MONOM, QUAD}", 2, True))
Op.options.AUXFORM.discard(MONOM)
check("discard", [f for f in Op.options.AUXFORM], [QUAD])
check("a form that is not an AUXFORM_TYPE is refused", raises(lambda: setattr(Op.options, "AUXFORM", [1.5]), (TypeError, RuntimeError)), True)
check("SQUAD holds the options of the decomposition (SQuad.Options)", (type(Op.options.SQUAD).__qualname__, Op.options.SQUAD.REDUC), ("SQuad.Options", False))
Op.options.SQUAD.REDUC = True
check("  its fields are set in place", Op.options.SQUAD.REDUC, True)
Op.options.reset()
check("reset", (repr(Op.options.AUXFORM), Op.options.SQUAD.REDUC), ("{MONOM}", False))

SETTINGS = (("MONOM", {}), ("QUAD", dict(AUXFORM=[QUAD])), ("QUAD, DCCUTS 1", dict(AUXFORM=[QUAD], DCCUTS=1)),
            ("QUAD, DCCUTS 2", dict(AUXFORM=[QUAD], DCCUTS=2)), ("QUAD, PSDCUTS 1", dict(AUXFORM=[QUAD], PSDCUTS=1)),
            ("QUAD, PSDCUTS 2", dict(AUXFORM=[QUAD], PSDCUTS=2)), ("QUAD, SQUAD.REDUC", dict(AUXFORM=[QUAD], reduc=True)),
            ("MONOM and QUAD", dict(AUXFORM=[MONOM, QUAD])), ("MONOM and QUAD, DCCUTS 2, PSDCUTS 2", dict(AUXFORM=[MONOM, QUAD], DCCUTS=2, PSDCUTS=2)))
W4 = [(-2., 1.), (-0.5, 1.5), (-1., 3.), (0.5, 2.)]
for basis, bname in ((mc.SPoly.Options.MONOM, "monomial basis"), (CHEB, "Chebyshev basis")):
    w = [mc.SPoly(i, basis=basis) for i in range(4)]
    quartic = [w[0] * w[1] * w[2] * w[3] + w[0] * w[0] * w[1] * w[2] - w[3], w[0] * w[1] * w[2] * w[3] - 2. * w[1] * w[2] * w[3] + w[2] * w[2]]
    counts = {name: (len(im["img"].cuts), len(im["img"].aux)) for name, im in ((name, aux_image(quartic, B4, BIL, **kw)) for name, kw in SETTINGS)}
    print("  %s, (cuts, auxiliary variables):" % bname, counts)
    check("%s: the decomposition into squares, the positive semi-definite conditions and the reduction constraints each add cuts" % bname,
          all(counts[name][0] > counts["QUAD"][0] for name, _ in SETTINGS[2:7]), True)
    check("  both forms: their cuts on common monomial variables, fewer auxiliary variables than the two apart",
          counts["MONOM and QUAD"][0] == counts["MONOM"][0] + counts["QUAD"][0] and counts["MONOM and QUAD"][1] <= counts["MONOM"][1] + counts["QUAD"][1], True)
    kept = aux_image(quartic, B4, BIL, keepquad=True, AUXFORM=[QUAD])
    nq = sum(cut.nqvar for cut in kept["img"].cuts)
    check("  an image that keeps quadratic terms has the products of two monomials in its cuts, with fewer auxiliary variables",
          nq > 0 and len(kept["img"].aux) < counts["QUAD"][1], True)
    if not have_lp:
        continue
    rng = random.Random(11)
    for tag, box in (("a box within [-1,1]^4", B4), ("a box beyond [-1,1]^4", W4)):
        pts = [[rng.uniform(*b) for b in box] for _ in range(15)] + [[b[k % 2] for k, b in enumerate(box)]]
        vals = [[p.eval(dict(enumerate(x))) for p in quartic] for x in pts]
        infeasible, ranges = 0, {}
        for name, kw in SETTINGS:
            im = aux_image(quartic, box, BIL, **kw)
            for x, f in zip(pts, vals):
                if lp_solve(im, fix=list(zip(im["PX"], x)) + list(zip(im["PF"], f)), tol=1e-9) is None:
                    infeasible += 1
            ranges[name] = [lp_range(im, j) for j in range(2)]
        check("%s, %s: the cuts of the %d settings have a solution at every point of the graph of the polynomials" % (bname, tag, len(SETTINGS)), infeasible, 0)
        inside = lambda a, b: all(ra[0] >= rb[0] - 1e-7 and ra[1] <= rb[1] + 1e-7 for ra, rb in zip(a, b))
        check("  both forms bound the polynomials at least as tightly as each of them",
              inside(ranges["MONOM and QUAD"], ranges["MONOM"]) and inside(ranges["MONOM and QUAD"], ranges["QUAD"]), True)
        check("  and the cuts added to the form QUAD never loosen its bounds", all(inside(ranges[name], ranges["QUAD"]) for name, _ in SETTINGS[2:7]), True)
    x, y = w[0], w[1]
    box = [(-1., 1.)] * 2
    square = [x * x + x * y, x * y + y * y]                         # their sum is (x + y)^2
    lows = []
    for kw in ({}, dict(AUXFORM=[QUAD]), dict(AUXFORM=[QUAD], PSDCUTS=1)):
        im = aux_image(square, box, BIL, **kw)
        lows.append(lp_solve(im, [(im["PF"][0], 1.), (im["PF"][1], 1.)]))
    print("  %s, lower bound of x^2+xy + xy+y^2 over [-1,1]^2: MONOM %.6f, QUAD %.6f, with PSDCUTS %.6f" % (bname, *lows))
    check("%s: the positive semi-definite cuts see that the sum of x^2+xy and xy+y^2 is a square" % bname,
          lows[0] < -0.5 and lows[1] < -0.5 and abs(lows[2]) < 1e-7, True)
    mixed = [x * x * y * y - 2. * x * y + x * x * x * y]
    box = [(-1., 2.), (0., 1.5)]
    rngs = [lp_range(aux_image(mixed, box, BIL, AUXFORM=[QUAD], DCCUTS=dc), 0) for dc in (0, 1, 2)]
    print("  %s, x^2 y^2 - 2 x y + x^3 y over [-1,2]x[0,1.5]: DCCUTS 0 [%.4f, %.4f], 1 [%.4f, %.4f], 2 [%.4f, %.4f]" % (bname, *rngs[0], *rngs[1], *rngs[2]))
    check("%s: with DCCUTS 2 the bounds are within those of DCCUTS 0 and 1" % bname,
          all(rngs[2][0] >= r[0] - 1e-7 and rngs[2][1] <= r[1] + 1e-7 for r in rngs[:2]), True)
    if basis == CHEB:
        check("  the squares raise the lower bound from %.4f to %.4f" % (rngs[0][0], rngs[1][0]), rngs[1][0] > rngs[0][0] + 1., True)

G = mc.FFGraph()
X = G.add_vars(2, "x")
Op = mc.FFSPoly()
x, y = mc.SPoly(0), mc.SPoly(1)
F = Op(x * x * y * y - 2. * x * y + x * x * x * y, X)
Op.options.RELAX = {OPT.AUX}


def ncuts():
    img = mc.PolImg()
    PX = [mc.PolVar(img, X[0], mc.Interval(-1., 2.)), mc.PolVar(img, X[1], mc.Interval(0., 1.5))]
    img.generate_cuts(G.eval([F], X, PX))
    return len(img.cuts)


n = [ncuts()]
Op.options.AUXFORM = [QUAD]
n.append(ncuts())
Op.options.PSDCUTS = 1
n.append(ncuts())
Op.options.AUXFORM = []
Op.options.PSDCUTS = 0
n.append(ncuts())
check("options changed between two relaxations of an operation are those of the next one; no form is MONOM", n[1] != n[0] and n[2] > n[1] and n[3] == n[0], True)

section("FFSPoly: backward propagation of bounds")
G = mc.FFGraph()
X = G.add_vars(2, "x")
Op = mc.FFSPoly()
F = Op(mc.SPoly(0) * mc.SPoly(1) - 1., X)                           # x0 x1 - 1
start = [mc.Interval(0.5, 4.), mc.Interval(0.5, 1.)]
IX, IF = G.reval([F], [mc.Interval(0.)], X, start, 1e10 * mc.Interval(-1., 1.), 10)
check("x0 x1 = 1 with x0 in [0.5, 4], x1 in [0.5, 1]: x0 in [1, 2]", (round(IX[0].l, 9), round(IX[0].u, 9)), (1., 2.))
Op.options.REVAL = False
IX, IF = G.reval([F], [mc.Interval(0.)], X, start, 1e10 * mc.Interval(-1., 1.), 10)
check("with REVAL off, the operands are left as they are", (IX[0].l, IX[0].u), (0.5, 4.))

section("FFSPoly: polynomial parts of the polynomial models, on their scaled variables")


def fun(x, y):
    return mc.exp(x) * y - y * y * x + mc.cos(x - y)


box2 = [mc.Interval(-1., 1.5), mc.Interval(-0.7, 1.7)]
pts2 = sample(rng, box2, 40)
G = mc.FFGraph()
X = G.add_vars(2, "x")
for name, model, var, basis in (("CModel", mc.CModel(2, 4), mc.CVar, CHEB),
                                ("TModel", mc.TModel(2, 4), mc.TVar, MONOM)):
    f = fun(var(model, 0, box2[0]), var(model, 1, box2[1]))
    p = mc.FFSPoly.polynomial(f)
    F = mc.FFSPoly()(p, mc.FFSPoly.scaled(model, X))
    err = max(abs(G.eval([F], X, x)[0] - f.P(x)) for x in pts2)
    out = max(max(G.eval([F], X, x)[0] + f.R.l - math.exp(x[0]) * x[1] + x[1] * x[1] * x[0] - math.cos(x[0] - x[1]),
                  math.exp(x[0]) * x[1] - x[1] * x[1] * x[0] + math.cos(x[0] - x[1]) - G.eval([F], X, x)[0] - f.R.u)
              for x in pts2)
    check(name + ": the operation on the scaled variables is the polynomial part of the model", err, 0., 1e-11)
    check(name + ": its basis, its degree; with the remainder it encloses the function",
          (p.basis, p.maxord() <= 4, out < 1e-9), (basis, True, True))
    check(name + ": a list of other than the variables of the model: RuntimeError",
          raises(lambda: mc.FFSPoly.scaled(model, X[:1])), True)
for name, model, var in (("SCModel", mc.SCModel(4), mc.SCVar), ("SICModel", mc.SICModel(4), mc.SICVar)):
    f = fun(var(model, 3, box2[0]), var(model, 7, box2[1]))
    scal = mc.FFSPoly.scaled(model, {3: X[0], 7: X[1]})
    if name == "SCModel":
        p = mc.FFSPoly.polynomial(f)
        F = mc.FFSPoly()(p, scal)
        err = max(abs(G.eval([F], X, x)[0] - f.P({3: x[0], 7: x[1]})) for x in pts2)
        check(name + ": the operation on the scaled variables is the polynomial part of the model", err, 0., 1e-11)
    else:
        p, rem = mc.FFSPoly.polynomial(f)
        F = mc.FFSPoly()(p, scal)
        out = 0.
        for x in pts2:
            IP, v = f.IP({3: x[0], 7: x[1]}), G.eval([F], X, x)[0]
            out = max(out, v + rem.l - IP.l, IP.u - v - rem.u)
        check(name + ": the midpoint polynomial with the bound of the rest encloses the interval polynomial",
              out < 1e-9, True)
    check(name + ": the keys of the model, its basis", (sorted(p.setvar), p.basis), ([3, 7], int(model.options.BASIS)))
    check(name + ": a variable that is not one of the model: RuntimeError",
          raises(lambda: mc.FFSPoly.scaled(model, {5: X[0]})), True)

section("FFSPoly: what is refused")
G = mc.FFGraph()
X = G.add_vars(3, "x")
H = mc.FFGraph()
Y = H.add_vars(3, "y")
x, y, z = (mc.SPoly(i) for i in range(3))
for what, op in (("a polynomial without a variable", lambda: mc.FFSPoly()(mc.FFPoly(2.))),
                 ("an empty list of polynomials", lambda: mc.FFSPoly()([])),
                 ("a key beyond the list of variables", lambda: mc.FFSPoly()(x * z, X[:2])),
                 ("a key that is not in the dictionary", lambda: mc.FFSPoly()(x * z, {0: X[0]}))):
    check(what + ": RuntimeError", raises(op), True)
for what, op in (("a list of operands of two DAGs", lambda: mc.FFSPoly()(x * y, [X[0], Y[1]])),
                 ("a dictionary of operands of two DAGs", lambda: mc.FFSPoly()([x, y], {0: Y[0], 1: X[1]}))):
    check(what + ": ValueError", raises(op, ValueError), True)
check("FFPoly in the variables of two DAGs: ValueError",
      raises(lambda: mc.FFSPoly()(mc.FFPoly(X[0]) * mc.FFPoly(Y[1])), ValueError), True)
check("a list of FFPoly in the variables of two DAGs: ValueError",
      raises(lambda: mc.FFSPoly()([mc.FFPoly(X[0]) ** 2, mc.FFPoly(Y[1]) ** 2]), ValueError), True)

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
