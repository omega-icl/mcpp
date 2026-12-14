# Copyright (C) Benoit Chachuat, Imperial College London.
# All Rights Reserved.
# This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
# SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later
"""Checks of the range bounders of the sparse polynomial models in pymcpp (SCModel, SICModel): the values of
``Options.BOUNDER`` -- NAIVE, LSB, BERNSTEIN, EIGEN, HYBRID -- and ``Options.BERNSTEIN_ORDER``; each bounder encloses
the values of the polynomial part on a grid; HYBRID is within LSB and EIGEN.  The monomial forms of the polynomial
part (``to_monomial``), in the scaled variables and in the model variables, take its values on the grid.  Exits
non-zero when a check fails."""
import itertools
import math
import sys

import pymcpp as mc

nfail = 0


def check(what, ok):
    global nfail
    print(("  PASS  " if ok else "  FAIL  ") + what)
    if not ok:
        nfail += 1


I = mc.Interval
box = [I(-1., 1.5), I(-0.7, 1.7), I(-0.4, 1.9)]
grid = [[b.l + k * (b.u - b.l) / 6. for k in range(7)] for b in box]

for name, Model, Var in (("SCModel", mc.SCModel, mc.SCVar), ("SICModel", mc.SICModel, mc.SICVar)):
    print("\n--- " + name)
    B = Model.Options.BOUNDER
    check("the bounders are NAIVE, LSB, BERNSTEIN, EIGEN, HYBRID, numbered from 0",
          [int(b) for b in (B.NAIVE, B.LSB, B.BERNSTEIN, B.EIGEN, B.HYBRID)] == [0, 1, 2, 3, 4])

    def model(bounder, order=0):
        env = Model(3)
        env.options.BOUNDER_TYPE = bounder
        env.options.BERNSTEIN_ORDER = order
        X = [Var(env, i, b) for i, b in enumerate(box)]
        Y = (X[0] + X[1]) ** 2 - 3. * X[0] * X[2] + 2. * X[2] ** 2 + X[1] - mc.exp(0.5 * X[1]) * X[0]
        return env, Y

    # Values of the polynomial part on a grid, from the model with the default bounder
    env, Y = model(B.LSB)
    lo, up = math.inf, -math.inf
    for x in itertools.product(*grid):
        v = Y.P(dict(enumerate(x)))
        v = (v.l, v.u) if isinstance(v, I) else (v, v)
        lo, up = min(lo, v[0]), max(up, v[1])
    bnd = {}
    for tag, bounder, order in (("NAIVE", B.NAIVE, 0), ("LSB", B.LSB, 0), ("BERNSTEIN", B.BERNSTEIN, 0),
                                ("BERNSTEIN(6)", B.BERNSTEIN, 6), ("EIGEN", B.EIGEN, 0), ("HYBRID", B.HYBRID, 0)):
        env, Y = model(bounder, order)
        bnd[tag] = Y.bndpol()
        check("%s: [%.4g, %.4g] encloses the values on the grid [%.4g, %.4g]" % (tag, bnd[tag].l, bnd[tag].u, lo, up),
              bnd[tag].l <= lo + 1e-9 and bnd[tag].u >= up - 1e-9
              and env.options.BOUNDER_TYPE == bounder and env.options.BERNSTEIN_ORDER == order)
    check("HYBRID is within LSB and EIGEN, and tighter than one of them",
          bnd["HYBRID"].l >= max(bnd["LSB"].l, bnd["EIGEN"].l) - 1e-12
          and bnd["HYBRID"].u <= min(bnd["LSB"].u, bnd["EIGEN"].u) + 1e-12
          and bnd["HYBRID"].u - bnd["HYBRID"].l < max(bnd["LSB"].u - bnd["LSB"].l, bnd["EIGEN"].u - bnd["EIGEN"].l))
    check("BERNSTEIN at degree 6 is within BERNSTEIN at the degree of the model",
          bnd["BERNSTEIN(6)"].l >= bnd["BERNSTEIN"].l - 1e-12 and bnd["BERNSTEIN(6)"].u <= bnd["BERNSTEIN"].u + 1e-12)

    # Monomial forms of the polynomial part: in the scaled variables, and in the model variables.  The second
    # composes the coefficients of each variable -- polynomials in the other variables -- with that variable
    # rescaled; these coefficients did not carry their participating variables, and the products were wrong
    # from order 2 in a variable other than the first one (an assertion in a build with assertions)
    def mid(v):
        return 0.5 * (v.l + v.u) if isinstance(v, I) else v

    for tag, order, fct in (
            ("x0*x1^2 + x0^2*x1", 3, lambda X: X[0] * X[1] ** 2 + X[0] ** 2 * X[1]),
            ("sqrt(x0+x1+x2+4) - x0*x1*x2^2", 4,
             lambda X: mc.sqrt(X[0] + X[1] + X[2] + 4.) - X[0] * X[1] * X[2] ** 2)):
        env = Model(order)
        Y = fct([Var(env, i, b) for i, b in enumerate(box)])
        err = {}
        for scaled in (True, False):
            coefmon = Y.to_monomial(scaled)
            err[scaled] = 0.
            for x in itertools.product(*grid):
                s = [(2. * xi - b.l - b.u) / (b.u - b.l) for xi, b in zip(x, box)] if scaled else x
                val = sum(mid(c) * math.prod(s[i] ** e for i, e in mon.expr) for mon, c in coefmon.items())
                err[scaled] = max(err[scaled], abs(val - mid(Y.P(dict(enumerate(x))))))
        check("%s at order %d: the monomial form takes the values of the polynomial part on the grid, within %.1e in "
              "the scaled variables and %.1e in the model variables" % (tag, order, err[True], err[False]),
              err[True] <= 1e-9 and err[False] <= 1e-9)

print("\n" + ("FAILED: %d check(s)" % nfail if nfail else "All checks passed"))
sys.exit(1 if nfail else 0)
