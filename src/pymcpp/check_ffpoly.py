#!/usr/bin/env python3
"""check_ffpoly.py -- sparse polynomials from Python: monomials and polynomials in the variables of a DAG (FFMon,
FFPoly) and the dependents of a vectorized operation (FFVect), what they refer to once the Python variables they were
built from are gone; the basis of a polynomial (SPoly, FFPoly), monomial or Chebyshev -- set at its construction,
kept whatever becomes of the default, changed by a conversion only -- with the operations between polynomials in
different bases; and the operations of the monomials and polynomials themselves (SMon, FFMon, SPoly, FFPoly): those
that are not defined, which raise an error with its description, the order of the monomials, copies and pickling,
the unary operators, the display, the evaluation at DAG variables, what is refused -- a basis that is neither the
monomial nor the Chebyshev one, the variables of different DAGs.

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check fails.  Every
check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

FFMon and FFPoly are keyed on pointers to DAG variables.  These are the nodes of the DAG, which live as long as the
DAG does -- not the Python objects passed to the constructors, which are collected as soon as nothing refers to
them: a polynomial built in a function from local variables used to hold the addresses of freed objects.  The
dependents of FFVect are returned as variables of their own, like those of FFGraph.add_vars.
"""
import copy
import gc
import pickle
import sys

import pymcpp as mc

n_pass = n_fail = 0


def check(what, got, want, tol=0.):
    global n_pass, n_fail
    ok = (abs(got - want) <= tol) if isinstance(want, float) else (got == want)
    n_pass += ok; n_fail += (not ok)
    print("  %-92s got=%-22s want=%-22s %s" % (what, repr(got) if not isinstance(got, float) else "%.12g" % got,
                                                 repr(want) if not isinstance(want, float) else "%.12g" % want,
                                                 "PASS" if ok else "FAIL"))


def section(title):
    print("\n--- " + title)


def churn(G, n=200):
    """Collect what can be, then create and drop Python variables so that freed addresses are reused."""
    gc.collect()
    junk = [G.add_var("junk%d" % i) for i in range(n)]
    junk += [mc.FFVar(float(i)) for i in range(n)]
    del junk
    gc.collect()


section("FFMon: built from variables that go out of scope")
G = mc.FFGraph()


def monomial(G):
    X = G.add_vars(3, "x")
    return mc.FFMon(X[0], 2), mc.FFMon({X[1]: 1, X[2]: 3})


m1, m2 = monomial(G)
churn(G)
check("FFMon(var, ord): the variable and its order", (str(m1), m1.tord), ("[x0]^2", 2))
check("FFMon(dict): the variables and their orders", (str(m2), m2.tord), ("[x1]·[x2]^3", 4))
check("their product", str(m1 + m2), "[x0]^2·[x1]·[x2]^3")
check("the variables of a monomial are those of the DAG", [(str(v), k) for v, k in (m1 + m2).expr],
      [("x0", 2), ("x1", 1), ("x2", 3)])

section("FFPoly: built from variables that go out of scope")
G = mc.FFGraph()


def polynomial(G):
    X = G.add_vars(3, "x")
    P = [mc.FFPoly(x) for x in X]
    Q = mc.FFPoly()
    Q.var(X[2])
    return (P[0] + P[1] * P[1] - 2. * Q) ** 2, mc.FFPoly(mc.FFMon(X[0], 3), 0.5)


p, q = polynomial(G)
churn(G)
Y = G.add_vars(1, "y")
check("the variables of the polynomial", sorted(str(v) for v in p.setvar), ["x0", "x1", "x2"])
check("its number of monomials and its order", (p.nmon, p.maxord()), (6, 4))
x = sorted(p.setvar, key=str)
check("its value at (0.5, -0.5, 0.75)", p.eval({x[0]: 0.5, x[1]: -0.5, x[2]: 0.75}), (0.5 + 0.25 - 1.5) ** 2, 1e-14)
check("its derivative in x1 at that point", p.diff(x[1]).eval({x[0]: 0.5, x[1]: -0.5, x[2]: 0.75}),
      2. * (0.5 + 0.25 - 1.5) * 2. * (-0.5), 1e-14)
check("FFPoly(mon, coef)", str(q), "5.00000e-01 [x0]^3")
check("its product with a variable created since: the last monomial", str(p * mc.FFPoly(Y[0])).split(" ")[-1],
      "[x1]^4·[y0]")
for i in range(20):                         # repeated construction and collection
    p, q = polynomial(G)
    churn(G, 50)
check("after 20 rounds of construction and collection, the variables", sorted({str(v)[:1] for v in p.setvar}), ["x"])

section("Variables that do not belong to a DAG")
for what, build in (("FFMon(var)", lambda: mc.FFMon(mc.FFVar(1.))),
                    ("FFMon(dict)", lambda: mc.FFMon({mc.FFVar(2.): 1})),
                    ("FFPoly(var)", lambda: mc.FFPoly(mc.FFVar(1.))),
                    ("FFPoly.var(var)", lambda: mc.FFPoly().var(mc.FFVar(1.)))):
    try:
        build()
        check(what + ": ValueError", False, True)
    except ValueError:
        check(what + ": ValueError", True, True)

section("FFVect: dependents returned as variables of their own")
G = mc.FFGraph()
X = G.add_vars(2, "x")
fun = mc.Vect(G, X, [[mc.exp(X[0]) * X[1]], [X[0] - X[1], X[0] * X[1]]])
Op = mc.FFVect()
F = Op(fun)
check("three dependents", len(F), 3)
check("their values at (0, 2)", G.eval(F, X, [0., 2.]), [2.0, -2.0, 0.0])
F2 = Op(fun)
check("a second call gives the same nodes, in Python objects of their own",
      ([str(f) for f in F2] == [str(f) for f in F], any(a is b for a, b in zip(F, F2))), (True, False))
names = [str(f) for f in F]
del F2
churn(G)
check("after collection, the dependents and their values", ([str(f) for f in F], G.eval(F, X, [0., 2.])),
      (names, [2.0, -2.0, 0.0]))

section("SPoly: the basis of a polynomial")
MONOM, CHEB = mc.SPoly.Options.MONOM, mc.SPoly.Options.CHEB
pt = {0: 0.3, 1: -0.6}
val = (0.3 + 0.36 - 2.) ** 3


def maxabs(poly):
    """Largest coefficient of a polynomial in absolute value."""
    return max([abs(c) for c in poly.coefmon.values()] + [0.])


def raises(op, text):
    try:
        op()
    except RuntimeError as e:
        return text in str(e)
    return False


def raises_type(op, exc):
    try:
        op()
    except exc:
        return True
    return False


mc.SPoly.options.BASIS = MONOM
x, y = mc.SPoly(0), mc.SPoly(1)
pm = (x + y * y - 2.) ** 3
mc.SPoly.options.BASIS = CHEB
u, v = mc.SPoly(0), mc.SPoly(1)
pc = (u + v * v - 2.) ** 3
check("the basis is the default at the construction", (pm.basis, pc.basis), (int(MONOM), int(CHEB)))
check("a variable is the same in both bases, the polynomial is not", (x.basisfree, pm.basisfree), (True, False))
for dflt in (CHEB, MONOM):
    mc.SPoly.options.BASIS = dflt
    tag = "default %s: " % str(dflt).split(".")[-1]
    check(tag + "the polynomials keep their basis", (pm.basis, pc.basis), (int(MONOM), int(CHEB)))
    check(tag + "value of the polynomial built in the monomial basis", pm.eval(pt), val, 1e-13)
    check(tag + "value of the polynomial built in the Chebyshev basis", pc.eval(pt), val, 1e-13)
    check(tag + "derivatives carry the basis", (pm.diff(1).basis, pc.diff(1).basis), (int(MONOM), int(CHEB)))
    check(tag + "value of the derivative in y, both", max(abs(q.diff(1).eval(pt) - 3. * (0.3 + 0.36 - 2.) ** 2 * (-1.2))
                                                              for q in (pm, pc)), 0., 1e-12)
    check(tag + "squares and products carry the basis", (mc.sqr(pc).basis, (pm * pm).basis, (2. * pc - 1.).basis),
          (int(CHEB), int(MONOM), int(CHEB)))
mc.SPoly.options.BASIS = MONOM
check("sum of polynomials in different bases: RuntimeError", raises(lambda: pm + pc, "different bases"), True)
check("product of polynomials in different bases: RuntimeError", raises(lambda: pm * pc, "different bases"), True)
check("division by a polynomial: RuntimeError with the message of SPoly", raises(lambda: pm / (x + 1.), "Division"), True)
check("a variable built in the other basis takes the basis of the polynomial",
      ((pc * x).basis, (x * pc).basis, (pm * u).basis, (pc + x).basis), (int(CHEB), int(CHEB), int(MONOM), int(CHEB)))
check("... with the same values", max(abs((pc * x).eval(pt) - 0.3 * val), abs((x * pc).eval(pt) - 0.3 * val)), 0., 1e-13)
check("a constant gives way to a variable", ((1. + u).basis, (2. * u).basis, (u - 1.).basis), (int(CHEB),) * 3)
check("two variables built in different bases: the basis of the left one", ((x * u).basis, (u * x).basis),
      (int(MONOM), int(CHEB)))
q = mc.SPoly(pc.coefmon, basis=CHEB)
check("constructed from a coefficient dictionary with a basis", (q.basis, q == pc, q.eval(pt)), (int(CHEB), True, pc.eval(pt)))
check("constructed from a coefficient dictionary without one: the default", mc.SPoly(pc.coefmon).basis, int(MONOM))
check("the same coefficients read in the other basis: another polynomial", mc.SPoly(pc.coefmon) == pc, False)
xc, yc = mc.SPoly(0, basis=CHEB), mc.SPoly(1, 2., basis=CHEB)
check("constructed from a variable with a basis: that basis, the coefficient, and still the same in both bases",
      (xc.basis, yc.basis, yc.coefmon[mc.SMon(1)], xc.basisfree), (int(CHEB), int(CHEB), 2., True))
check("its powers and products are in that basis whatever the default", ((xc * xc).basis, (xc * yc * xc).basis, str(xc * xc)),
      (int(CHEB), int(CHEB), "5.00000e-01 + 5.00000e-01 T2[0]"))
check("constructed from a variable with the other basis", ((mc.SPoly(0, basis=MONOM) ** 2).basis, str(mc.SPoly(0, basis=MONOM) ** 2)),
      (int(MONOM), "1.00000e+00 [0]^2"))
check("constructed from a variable without one: the default", (mc.SPoly(0) ** 2).basis, int(mc.SPoly.options.BASIS))
check("constructed from a variable with a basis that does not exist: ValueError", raises_type(lambda: mc.SPoly(0, basis=2), ValueError), True)
Gb = mc.FFGraph()
Xb = Gb.add_vars(2)
fc = mc.FFPoly(Xb[0], basis=CHEB) * mc.FFPoly(Xb[0], 3., basis=CHEB)
check("FFPoly constructed from a DAG variable with a basis: its products are in that basis",
      (fc.basis, fc.nmon, abs(fc.eval({Xb[0]: 0.3}) - 3. * 0.09) < 1e-14), (int(CHEB), 2, True))
check("FFPoly constructed from a DAG variable with a basis that does not exist: ValueError",
      raises_type(lambda: mc.FFPoly(Xb[0], basis=2), ValueError), True)
t3 = mc.SPoly(mc.SMon(0, 3), 1., basis=CHEB)
check("constructed from a monomial with a basis: T3(x) at 0.3", t3.eval(pt), 4. * 0.3 ** 3 - 3. * 0.3, 1e-14)
q = mc.SPoly(pm)
q.convert(CHEB)
check("conversion: the new basis, the same value, the coefficients of the polynomial built in that basis",
      (q.basis, abs(q.eval(pt) - val) < 1e-13, maxabs(q - pc) < 1e-12),
      (int(CHEB), True, True))
q.convert(MONOM)
check("and back", (q.basis, maxabs(q - pm) < 1e-12), (int(MONOM), True))
check("the display is in the basis of the polynomial", ("T2" in str(pc), "T2" in str(pm), "^2" in str(pm)),
      (True, False, True))

section("FFPoly: the basis of a polynomial")
G = mc.FFGraph()
X = G.add_vars(2, "x")
mc.FFPoly.options.BASIS = MONOM
P = (mc.FFPoly(X[0]) + mc.FFPoly(X[1]) ** 2) ** 2
check("the basis at the construction, and the default of FFPoly is its own", (P.basis, mc.SPoly.options.BASIS),
      (int(MONOM), int(MONOM)))
mc.FFPoly.options.BASIS = CHEB
Q = (mc.FFPoly(X[0]) + mc.FFPoly(X[1]) ** 2) ** 2
check("built with the Chebyshev basis as the default", (Q.basis, P.basis), (int(CHEB), int(MONOM)))
ptX = {X[0]: 0.3, X[1]: -0.6}
check("values of both", max(abs(P.eval(ptX) - 0.66 ** 2), abs(Q.eval(ptX) - 0.66 ** 2)), 0., 1e-14)
check("sum of the two: RuntimeError", raises(lambda: P + Q, "different bases"), True)
R = mc.FFPoly(P)
R.convert(CHEB)
check("converted: the coefficients of the one built in that basis",
      (R.basis, maxabs(R - Q) < 1e-13), (int(CHEB), True))
mc.FFPoly.options.BASIS = MONOM

section("SLiftEnv: the basis of the lifted polynomials")
E = mc.SLiftEnv(G)
check("default: that of the sparse polynomials (negative)", E.options.BASIS, -1)
E.options.BASIS = CHEB
check("set to the Chebyshev basis", E.options.BASIS, int(CHEB))



def error(op, exc=RuntimeError):
    """The message of the error of type exc that op raises; None if it raises none."""
    try:
        op()
    except exc as e:
        return str(e)
    return None


def has(text, part):
    return text is not None and part in text


section("SMon, FFMon: operations that are not defined, the power zero, order, copies")
G = mc.FFGraph()
X = G.add_vars(3, "x")
for name, mon in (("SMon", lambda i, k=1: mc.SMon(i, k)), ("FFMon", lambda i, k=1: mc.FFMon(X[i], k))):
    one = mon(0, 0)
    check(name + ": subtracting a monomial that is not a subset: RuntimeError with its description",
          has(error(lambda: mon(0) - mon(1)), "not a proper subset"), True)
    check(name + ": dividing the exponents by more than the least one: RuntimeError with its description",
          has(error(lambda: (mon(0, 4) + mon(1, 2)) / 3), "Division"), True)
    check(name + ": dividing the exponents by zero: RuntimeError", has(error(lambda: mon(0, 2) / 0), "Division"), True)
    m0 = mon(0, 2) * 0
    check(name + ": a monomial to the power zero is the constant monomial: equal, no variable, the same hash",
          (m0 == one, m0.tord, m0.expr, hash(m0) == hash(one), {one: 1}.get(m0)), (True, 0, [], True, 1))
    check(name + ": k * mon as mon * k", (3 * mon(1) == mon(1, 3), (mon(0, 4) + mon(1, 2)) / 2 == mon(0, 2) + mon(1)),
          (True, True))
    mons = [mon(0) + mon(1), mon(2), mon(0, 2), one, mon(0)]
    p = sum((mc.SPoly(m) if name == "SMon" else mc.FFPoly(m) for m in mons[1:]),
            mc.SPoly(mons[0]) if name == "SMon" else mc.FFPoly(mons[0]))
    check(name + ": sorted() lists monomials in the order of a coefficient map", sorted(mons) == list(p.coefmon), True)
    check(name + ": the comparisons", (one < mon(0), mon(0) <= mon(0), mon(0, 2) > mon(2), mon(0) >= mon(0, 2)),
          (True, True, True, False))
    m = mon(0, 2) + mon(1)
    c, d = copy.copy(m), copy.deepcopy(m)
    c += mon(2)
    check(name + ": copies are monomials of their own", (d == m, c == m, c == m + mon(2)), (True, False, True))
m = mc.SMon({0: 2, 3: 1})
check("SMon: pickled and back", pickle.loads(pickle.dumps(m)) == m, True)

section("SPoly, FFPoly: unary operators, monomial terms, products, copies")
for name, var, mon in (("SPoly", lambda i: mc.SPoly(i), lambda i, k: mc.SMon(i, k)),
                       ("FFPoly", lambda i: mc.FFPoly(X[i]), lambda i, k: mc.FFMon(X[i], k))):
    x = [var(i) for i in range(3)]
    p = x[0] * x[1] - 2. * x[2] + 1.
    check(name + ": -p and +p", ((-p) + p == 0. * p, (-p) == -1. * p, (+p) == p, (+p) is p), (True, True, True, False))
    q = copy.copy(p)
    q += (mon(2, 2), 3.)
    q -= (mon(2, 2), 3.)
    check(name + ": p += (mon, coef) then p -= (mon, coef): p again", q == p, True)
    check(name + ": prod(3, [x, y, z])", mc.prod(3, x) == x[0] * x[1] * x[2], True)
    check(name + ": prod of more factors than polynomials given: ValueError",
          has(error(lambda: mc.prod(5, x[:2]), ValueError), "fewer"), True)
    q = copy.deepcopy(p)
    q += 1.
    check(name + ": copies are polynomials of their own", (copy.copy(p) == p, q == p), (True, False))
for name, x in (("FFDep", [mc.FFDep().indep(i) for i in range(2)]), ("FFInv", [mc.FFInv().indep(i) for i in range(2)])):
    check(name + ": prod and monom of more factors than entries given: ValueError",
          (has(error(lambda: mc.prod(5, x), ValueError), "fewer"),
           has(error(lambda: mc.monom(5, x, [1, 2]), ValueError), "fewer")), (True, True))
p = (mc.SPoly(0) + mc.SPoly(1)) ** 3
p.convert(CHEB)
q = pickle.loads(pickle.dumps(p))
check("SPoly: pickled and back, with its basis", (q == p, q.basis), (True, int(CHEB)))

section("SPoly, FFPoly: the display follows the options at the time of the call")
for cls, p in ((mc.SPoly, mc.SPoly(mc.SMon(0, 2)) + 1.), (mc.FFPoly, mc.FFPoly(mc.FFMon(X[0], 2)) + 1.)):
    name = cls.__name__
    cls.options.BASIS, cls.options.DISPLEN = CHEB, 2
    txt = cls.display(p.coefmon)
    cls.options.BASIS, cls.options.DISPLEN = MONOM, 5
    check(name + ": display of a coefficient dictionary with the options set since the import: Chebyshev, 2 digits",
          ("T2" in txt, "1.00e+00 " in txt), (True, True))
    check(name + ": a list of pairs as the dictionary", cls.display(list(p.coefmon.items())) == cls.display(p.coefmon),
          True)
    check(name + ": the arguments given take precedence", "T2" in cls.display(p.coefmon, BASIS=CHEB), True)

section("SPoly, FFPoly: a basis that is neither the monomial nor the Chebyshev one")
for cls, mon in ((mc.SPoly, mc.SMon(0, 2)), (mc.FFPoly, mc.FFMon(X[0], 2))):
    name = cls.__name__
    for what, op in (("constructed from a monomial", lambda: cls(mon, 1., 7)),
                     ("constructed from a dictionary", lambda: cls({mon: 1.}, basis=2)),
                     ("converted", lambda: cls(mon).convert(-1)),
                     ("as the default", lambda: setattr(cls.options, "BASIS", 5)),
                     ("in the display", lambda: cls.display({mon: 1.}, 4))):
        check(name + " " + what + ": ValueError", has(error(op, ValueError), "basis"), True)
    check(name + ": the default is left as it was", cls.options.BASIS, int(MONOM))

section("SPoly, FFPoly: evaluation at DAG variables")
p = (mc.SPoly(0) + mc.SPoly(1) ** 2) ** 2
P = (mc.FFPoly(X[0]) + mc.FFPoly(X[1]) ** 2) ** 2
F = [p.eval({0: X[0], 1: X[1]}), P.eval({X[0]: X[0], X[1]: X[1]}), p.eval({0: X[0] * X[2], 1: 2.}),
     P.eval({X[0]: X[2], X[1]: 2})]
check("the expressions of the terms: values at (0.5, -1.5, 3)", G.eval(F, X, [0.5, -1.5, 3.]),
      [(0.5 + 2.25) ** 2, (0.5 + 2.25) ** 2, (1.5 + 4.) ** 2, (3. + 4.) ** 2])
check("at numbers only, integers included: a float", (p.eval({0: 1, 1: 2}), P.eval({X[0]: 1, X[1]: 2.})), (25., 25.))
t3 = mc.SPoly(mc.SMon(0, 3), 1., CHEB)
check("in the Chebyshev basis: T3(x0) at 0.3", G.eval([t3.eval({0: X[0]})], X, [0.3, 0., 0.])[0],
      4. * 0.3 ** 3 - 3. * 0.3, 1e-15)

section("FFMon, FFPoly: variables of different DAGs")
H = mc.FFGraph()
Y = H.add_vars(3, "y")
a, b = mc.FFMon(X[0]), mc.FFMon(Y[1])
p, q = mc.FFPoly(X[0]) + 1., mc.FFPoly(Y[1])
for what, op in (("FFMon from a dictionary", lambda: mc.FFMon({X[0]: 1, Y[1]: 2})),
                 ("FFMon +", lambda: a + b), ("FFMon -", lambda: a - b), ("FFMon +=", lambda: a.__iadd__(b)),
                 ("FFMon -=", lambda: a.__isub__(b)), ("FFMon hull", lambda: a.hull(b)),
                 ("FFPoly from a dictionary", lambda: mc.FFPoly({a: 1., b: 2.})),
                 ("FFPoly +", lambda: p + q), ("FFPoly -", lambda: p - q), ("FFPoly *", lambda: p * q),
                 ("FFPoly +=", lambda: p.__iadd__(q)), ("FFPoly -=", lambda: p.__isub__(q)),
                 ("FFPoly *=", lambda: p.__imul__(q)), ("FFPoly += (mon, coef)", lambda: p.__iadd__((b, 1.))),
                 ("FFPoly -= (mon, coef)", lambda: p.__isub__((b, 1.))), ("prod", lambda: mc.prod(2, [p, q]))):
    check(what + ": ValueError", has(error(op, ValueError), "different DAGs"), True)
check("the operands are left as they were", (str(a), str(p)), ("[x0]", "1.00000e+00 + 1.00000e+00 [x0]"))
check("constants belong to no DAG: they combine with either", (str(p * mc.FFPoly(2.)), str(mc.FFPoly(3.) + q)),
      ("2.00000e+00 + 2.00000e+00 [x0]", "3.00000e+00 + 1.00000e+00 [y1]"))

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
