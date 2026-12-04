#!/usr/bin/env python3
"""check_ffpoly.py -- sparse polynomials from Python: monomials and polynomials in the variables of a DAG (FFMon,
FFPoly) and the dependents of a vectorized operation (FFVect), what they refer to once the Python variables they were
built from are gone; and the basis of a polynomial (SPoly, FFPoly), monomial or Chebyshev -- set at its construction,
kept whatever becomes of the default, changed by a conversion only -- with the operations between polynomials in
different bases.

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check fails.  Every
check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

FFMon and FFPoly are keyed on pointers to DAG variables.  These are the nodes of the DAG, which live as long as the
DAG does -- not the Python objects passed to the constructors, which are collected as soon as nothing refers to
them: a polynomial built in a function from local variables used to hold the addresses of freed objects.  The
dependents of FFVect are returned as variables of their own, like those of FFGraph.add_vars.
"""
import gc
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

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
