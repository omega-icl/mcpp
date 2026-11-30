#!/usr/bin/env python3
"""check_ffmap.py -- networks as external operations of a DAG from Python: mc::FFMAP through its two
specializations, FFANN on an ANN and FFKAN on a KAN.

Run against the freshly built module (the `check` CMake target does), it exits non-zero when any check
fails.  Every check names what it tests and prints what it got, so a failure is a diagnosis, not a flag.

The same checks are run on both operations, each against its network evaluated in plain Python: the
values in a DAG, alone and inside an expression; the network that the DAG holds -- a copy, returned by
`map` and by `ANN` or `KAN` -- and what becomes of it when the network is changed and passed again; the
interval bounds; the Jacobian, forward and backward, and the tangent and adjoint operations that the
options of the network ask for; the polyhedral relaxations selected by `options.RELAX`; and what Python
holds of a DAG after the DAG is gone.  Then what is specific to a KAN: its layers given as PWLU edges, the
PWLU methods that define an edge on the real line, the encodings of the edges, and the data that are
refused.  Last, `NETIO.read_dict`: a file read once, then given to a KAN or an ANN by `set_data`.
"""
import gc
import math
import os
import sys

import pymcpp as mc

n_pass = n_fail = 0


def check(what, got, want, tol=0.):
    global n_pass, n_fail
    ok = (abs(got - want) <= tol) if isinstance(want, (int, float)) and not isinstance(want, bool) else (got == want)
    n_pass += ok; n_fail += (not ok)
    print("  %-70s got=%-18s want=%-18s %s" % (what, repr(got) if not isinstance(got, float) else "%.12g" % got,
                                                 repr(want) if not isinstance(want, float) else "%.12g" % want,
                                                 "PASS" if ok else "FAIL"))


def section(title):
    print("\n--- " + title)


def relax(G, F, X):
    """Polyhedral relaxation of F over a box: (number of cuts, number of auxiliary variables)."""
    img = mc.PolImg()
    box = [mc.Interval(-1., 1.), mc.Interval(-0.5, 2.)]
    PX = [mc.PolVar(img, x, b) for x, b in zip(X, box)]
    img.generate_cuts(G.eval(F, X, PX))
    return (len(img.cuts), len(img.aux))


def operations(G, F):
    """Names of the external operations that F depends on."""
    return " ".join(sorted({str(op).split("[")[0].strip() for op in G.subgraph(F).l_op if "[" in str(op)}))


def jacobian(G, F, X, x, backward=False):
    """Dense Jacobian of F at x by forward or backward differentiation, by rows, and the operations in it."""
    rows, cols, dF = (G.bdiff if backward else G.fdiff)(F, X)
    J = [[0.] * len(X) for _ in F]
    for r, c, v in zip(rows, cols, G.eval(dF, X, x)):
        J[r][c] = v
    return J, operations(G, dF)


def dist(A, B):
    """Largest difference between two lists, or lists of lists, of numbers."""
    if A and isinstance(A[0], (list, tuple)):
        return max(dist(a, b) for a, b in zip(A, B))
    return max(abs(a - b) for a, b in zip(A, B))


# ------------------------------------------------------------------ the two networks, and their values in Python
ANN_W = ([[0.1, 1., -1.], [0.2, 0.5, 1.], [-0.3, -1., 0.7]], [[0.1, 1., -2., 0.5], [0.3, -1., 1., 2.]])


def ann_network(scale=1.):
    NN = mc.ANN()
    NN.set_data([(ANN_W[0], mc.ANN.TANH),
                 ([[0.1 * scale, 1., -2., 0.5], [0.3, -1., scale, 2.]], mc.ANN.LINEAR)])
    return NN


def ann_reference(x, scale=1.):
    """Values and Jacobian of ann_network(scale) at x."""
    W2 = [[0.1 * scale, 1., -2., 0.5], [0.3, -1., scale, 2.]]
    h = [math.tanh(r[0] + r[1] * x[0] + r[2] * x[1]) for r in ANN_W[0]]
    y = [r[0] + sum(r[1 + k] * h[k] for k in range(3)) for r in W2]
    J = [[sum(r[1 + k] * (1. - h[k] ** 2) * ANN_W[0][k][1 + i] for k in range(3)) for i in range(2)] for r in W2]
    return y, J


# edges as (c, v, a, w, b): c + v u + sum_r a[r] max(w[r] u + b[r], 0); layer[j][i] from input i to output j
KAN_E = [[[(0.1, 0.5, [1., -0.8], [1., -1.5], [0.2, 0.3]), (-0.2, 0.3, [0.6], [2.], [0.5])],
          [(0., -0.4, [0.7, 0.4], [-1., 1.], [0.1, -0.6]), (0.3, 0.2, [-0.5], [1.], [-0.25])],
          [(0.2, 0.1, [0.9], [-2.], [0.4]), (0., 1., [-1.2, 0.3], [1., 1.], [0.15, -0.45])]],
         [[(0.05, 1., [0.5], [1.], [-0.1]), (0., -0.6, [0.8], [-1.], [0.2]), (0.1, 0.4, [-0.3], [1.5], [0.3])],
          [(-0.1, 0.2, [1.1], [-1.], [0.35]), (0.2, 0.7, [-0.4], [2.], [-0.5]), (0., -1., [0.6], [1.], [0.05])]]]


def kan_layers(scale=1.):
    return [[[mc.PWLU.relu(c * (scale if l else 1.), v, a, w, b) for (c, v, a, w, b) in row] for row in layer]
            for l, layer in enumerate(KAN_E)]


def kan_network(scale=1.):
    NN = mc.KAN()
    NN.set_data(kan_layers(scale))
    return NN


def kan_reference(x, scale=1.):
    """Values and Jacobian of kan_network(scale) at x (not at a breakpoint)."""
    def edge(e, u, s):
        c, v, a, w, b = e
        return (c * s + v * u + sum(ar * max(wr * u + br, 0.) for ar, wr, br in zip(a, w, b)),
                v + sum(ar * wr for ar, wr, br in zip(a, w, b) if wr * u + br > 0.))
    u, J = list(x), [[1. if i == k else 0. for k in range(len(x))] for i in range(len(x))]
    for l, layer in enumerate(KAN_E):
        s = scale if l else 1.
        ev = [[edge(e, u[i], s) for i, e in enumerate(row)] for row in layer]
        J = [[sum(ev[j][i][1] * J[i][k] for i in range(len(u))) for k in range(len(x))] for j in range(len(layer))]
        u = [sum(e[0] for e in row) for row in ev]
    return u, J


SPECS = [dict(name="FFANN", tag="ANN", Op=mc.FFANN, network=ann_network, reference=ann_reference),
         dict(name="FFKAN", tag="KAN", Op=mc.FFKAN, network=kan_network, reference=kan_reference)]
x0 = [0.3, -0.7]
points = [[0.3, -0.7], [-0.6, 0.45], [0.85, 0.1], [-0.15, -0.9]]

# ------------------------------------------------------------------ A-F. the same checks on both operations
for S in SPECS:
    name, tag = S["name"], S["tag"]

    section("A. %s: values in a DAG" % name)
    NN = S["network"]()
    G = mc.FFGraph()
    X, Z = G.add_vars(2), G.add_vars(2)
    Op = S["Op"]()
    check("before any call: attached", Op.attached, False)
    check("before any call: map is None", Op.map is None, True)
    F = Op(X, NN)
    check("number of results", len(F), 2)
    check("name of the operation", operations(G, F), tag)
    check("values: largest error over the points", max(dist(G.eval(F, X, x), S["reference"](x)[0]) for x in points),
          0., 1e-13)
    E = [F[0] * X[1] + mc.exp(F[1])]
    y0 = S["reference"](x0)[0]
    check("inside an expression", G.eval(E, X, x0)[0], y0[0] * x0[1] + math.exp(y0[1]), 1e-13)
    check("one result by its index", G.eval([Op(1, X, NN)], X, x0)[0], y0[1], 1e-13)

    section("B. %s: the network of the DAG" % name)
    net = Op.map
    check("after a call: attached", Op.attached, True)
    check("map is a copy, not the network passed", net is not None and net is not NN, True)
    check("map is the same object at each access", Op.map is net, True)
    check("%s is map" % tag, getattr(Op, tag) is net, True)
    W = Op(Z, NN)
    check("the same copy for the network on other variables", Op.map is net, True)
    Op2 = S["Op"]()
    F2 = Op2(X, NN)
    check("another %s object: the same operation" % name, F2[0].id == F[0].id, True)
    check("another %s object: the same copy" % name, Op2.map is net, True)
    NN2 = S["network"](scale=2.)
    Fnew = Op(X, NN2)
    check("another network: another DAG variable", Fnew[0].id != F[0].id, True)
    check("another network: another copy", Op.map is not net, True)
    check("values of the other network", dist(G.eval(Fnew, X, x0), S["reference"](x0, 2.)[0]), 0., 1e-13)
    check("values of the first network, unchanged", dist(G.eval(F, X, x0), y0), 0., 1e-13)

    section("C. %s: interval bounds" % name)
    NN = S["network"]()
    G = mc.FFGraph()
    X, Z = G.add_vars(2), G.add_vars(2)
    Op = S["Op"]()
    F, W = Op(X, NN), Op(Z, NN)
    B = G.eval(F, X, [mc.Interval(-1., 1.), mc.Interval(-1., 1.)])
    inside = all(B[k].l - 1e-12 <= S["reference"](x)[0][k] <= B[k].u + 1e-12 for x in points for k in range(2))
    check("bounds on [-1,1]^2 enclose the values at the points", inside, True)
    check("bounds are finite", all(math.isfinite(b.l) and math.isfinite(b.u) for b in B), True)

    section("D. %s: derivatives" % name)
    Jref = S["reference"](x0)[1]
    J, ops = jacobian(G, F, X, x0)
    check("forward: the Jacobian operation", ops, "Grad" + tag)
    check("forward: error", dist(J, Jref), 0., 1e-12)
    J, ops = jacobian(G, F, X, x0, backward=True)
    check("backward: the Jacobian operation", ops, "Grad" + tag)
    check("backward: error", dist(J, Jref), 0., 1e-12)
    NN.options.TANGENT = True
    check("TANGENT set on the network passed: no effect on the copy", jacobian(G, W, Z, x0)[1], "Grad" + tag)
    NN.options.TANGENT = False
    Op.map.options.TANGENT = True
    J, ops = jacobian(G, F, X, x0)
    check("TANGENT set on map: tangent operations at the next fdiff", ops, "Tan" + tag)
    check("tangent operations: error", dist(J, Jref), 0., 1e-12)
    Op.map.options.TANGENT = False
    Op.map.options.ADJOINT = True
    J, ops = jacobian(G, F, X, x0, backward=True)
    check("ADJOINT set on map: adjoint operations at the next bdiff", ops, "Adj" + tag)
    check("adjoint operations: error", dist(J, Jref), 0., 1e-12)
    Op.map.options.ADJOINT = False

    section("E. %s: relaxation options changed after the insertion" % name)
    check("options is the same object at each access", Op.options is Op.options, True)
    r_mc = relax(G, F, X)
    check("RELAX by default (MC): cuts, no auxiliary variable", r_mc[0] > 0 and r_mc[1] == 0, True)
    Op.options.RELAX = {Op.Options.INT}
    r_int = relax(G, F, X)
    check("RELAX = {INT}, set after: no auxiliary variable", r_int[1], 0)
    Op.options.RELAX = {Op.Options.AUX}
    r_aux = relax(G, F, X)
    check("RELAX = {AUX}, set after: auxiliary variables", r_aux[1] > 0, True)
    check("the same for the network on other variables", relax(G, W, Z) == r_aux, True)

    section("F. %s: what Python holds after the DAG is gone" % name)
    net, opt = Op.map, Op.options
    del G, X, Z, F, W, E, Fnew, F2, B, Op, Op2
    gc.collect()
    check("the network of the DAG: its sizes", (net.nin, net.nout), (2, 2))
    check("the options of the operation", opt.AUX in opt.RELAX and len(opt.RELAX) == 1, True)
    G = mc.FFGraph()
    X = G.add_vars(2)
    check("the network inserted in another DAG", dist(G.eval(S["Op"]()(X, net), X, x0), y0), 0., 1e-13)

# ------------------------------------------------------------------ G. KAN: edges, encodings, data refused
section("G. PWLU: an edge on the real line")
f = mc.PWLU([-1., 0., 1.], [1., 0., 1.], -1., 1.)
check("breakpoints: where the slope changes", f.bkpts, [0.])
check("value inside", f.val(0.5), 0.5, 1e-15)
check("value beyond the range, extended", f.val(7., True), 7., 1e-14)
check("slope beyond the range", f.slope(-7.), -1., 1e-15)
check("slope at a breakpoint: right derivative", f.slope(0.), 1., 1e-15)
g = mc.PWLU.relu(0.1, 0.5, [1., -0.8], [1., -1.5], [0.2, 0.3])
check("relu: breakpoints at -b/w", dist(g.bkpts, [-0.2, 0.2]), 0., 1e-15)
ref = lambda u: 0.1 + 0.5 * u + max(u + 0.2, 0.) - 0.8 * max(-1.5 * u + 0.3, 0.)
check("relu: values, extended", max(abs(g.val(u, True) - ref(u)) for u in (-5., -0.2, 0., 0.1, 0.2, 3.)), 0., 1e-14)

section("G'. KAN: layers and options")
NN = kan_network()
check("sizes", (NN.nin, NN.nout, NN.nlay), (2, 2, 2))
check("number of segments", NN.nwei > 0, True)
check("data: layers, outputs and inputs", [(len(L), len(L[0])) for L in NN.data], [(3, 2), (2, 3)])
check("data: an edge", dist(NN.data[0][0][0].bkpts, [-0.2, 0.2]), 0., 1e-15)
NB = mc.KAN()
for L in kan_layers():
    NB.append_data(L)
G = mc.FFGraph()
X = G.add_vars(2)
check("append_data layer by layer: the same network", G.eval(mc.FFKAN()(X, NB), X, x0) == G.eval(mc.FFKAN()(X, NN), X, x0),
      True)
try:
    NB.append_data([[mc.PWLU.relu(0., 1., [1.], [1.], [0.])] * 3])
    check("append_data of a layer with another number of inputs raises", False, True)
except ValueError:
    check("append_data of a layer with another number of inputs raises, the KAN unchanged", NB.nlay, 2)
try:
    NB.read_data("missing.pt")
    check("read_data of a missing file raises", False, True)
except RuntimeError:
    check("read_data of a missing file raises, the KAN unchanged", NB.nlay, 2)
check("ENCODING by default", NN.options.ENCODING, int(NN.Options.DEFAULT))
check("dag of the network: inputs and outputs", (len(NN.varin), len(NN.varout)), (2, 2))

section("G''. FFKAN: encodings of the edges")
Op = mc.FFKAN()
F = Op(X, NN)
Op.options.RELAX = {Op.Options.AUX}
res = {}
for enc in ("HULL", "CONT", "BIN", "SOS2"):
    Op.map.options.ENCODING = getattr(NN.Options, enc)
    res[enc] = relax(G, F, X)
    print("  %-5s %d cuts, %d auxiliary variables" % ((enc,) + res[enc]))
check("ENCODING is an option of the network of the DAG", Op.map.options.ENCODING, int(NN.Options.SOS2))
check("HULL: the fewest auxiliary variables", all(res["HULL"][1] < res[e][1] for e in ("CONT", "BIN", "SOS2")), True)
check("BIN: more auxiliary variables than CONT", res["BIN"][1] > res["CONT"][1], True)
Op.map.options.ENCODING = NN.Options.BIN
Op.map.options.SEPARATE = True
r_sep = relax(G, F, X)
check("SEPARATE: more auxiliary variables than on one subdivision", r_sep[1] > res["BIN"][1], True)

# ------------------------------------------------------------------ H. NETIO: a file read once
section("H. NETIO: a dictionary read once, then given to the network")
data = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "test", "ML")
for fname, Net, Op, kind in (("dict_kan_scaled.pt", mc.KAN, mc.FFKAN, "KANmodel"), ("dict_ann_tanh.pt", mc.ANN, mc.FFANN, "ANNmodel")):
    D = mc.NETIO.read_dict(os.path.join(data, fname))
    check("%s: type" % fname, D.type, kind)
    NF, ND = Net(), Net()
    NF.read_data(os.path.join(data, fname))
    ND.set_data(D)
    check("%s: sizes, from widths" % fname, (ND.nin, ND.nout), (D.widths[0], D.widths[-1]))
    check("%s: scaling of the inputs, one pair of bounds per input or none" % fname,
          len(D.xlower) in (0, ND.nin) and len(D.xupper) == len(D.xlower), True)
    G = mc.FFGraph()
    X = G.add_vars(ND.nin)
    x = [(D.xlower[i] + 0.3 * (D.xupper[i] - D.xlower[i])) if D.xlower else 0.3 for i in range(ND.nin)]
    check("%s: set_data(D) is the network of read_data" % fname, G.eval(Op()(X, ND), X, x) == G.eval(Op()(X, NF), X, x), True)
DK, DA = mc.NETIO.read_dict(os.path.join(data, "dict_kan_scaled.pt")), mc.NETIO.read_dict(os.path.join(data, "dict_ann_tanh.pt"))
NK = mc.KAN()
NK.set_data(DK)
try:
    NK.set_data(DA)
    check("KAN.set_data of a dense network raises", False, True)
except ValueError:
    check("KAN.set_data of a dense network raises, the KAN unchanged", NK.nin, DK.widths[0])
try:
    mc.ANN().set_data(DK)
    check("ANN.set_data of a Kolmogorov-Arnold network raises", False, True)
except ValueError:
    check("ANN.set_data of a Kolmogorov-Arnold network raises", True, True)
try:
    mc.NETIO.read_dict(os.path.join(data, "missing.pt"))
    check("read_dict of a missing file raises", False, True)
except RuntimeError:
    check("read_dict of a missing file raises", True, True)

section("I. Former names of the dense network")

import warnings

with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    check("pymcpp.MLP is pymcpp.ANN", mc.MLP is mc.ANN, True)
    check("pymcpp.FFMLP is pymcpp.FFANN", mc.FFMLP is mc.FFANN, True)
    check("each with a DeprecationWarning", [w.category is DeprecationWarning for w in caught], [True, True])
try:
    mc.MLPREG
    check("a name that never existed, or was not kept, raises AttributeError", False, True)
except AttributeError:
    check("a name that never existed, or was not kept, raises AttributeError", True, True)

section("J. KANFit: a Kolmogorov-Arnold network whose edge parameters are variables")

R = mc.KANFit(2, [(3, 2), (1, 3)])
check("sizes", (R.nin, R.nout, R.nlay, R.nwei, R.nvar, R.layers), (2, 1, 2, 3*2*8 + 1*3*11, 2 + 81, [(3, 2), (1, 3)]))
check("positions of the parameters of the second layer", R.offsets(1), [50, 53, 56, 65, 74, 83])
wk = [0.8 * math.cos(0.3 + 1.7 * i + 0.01 * i * i) for i in range(R.nwei)]
xk = [0.37, -0.52]
K = mc.KAN()
K.set_data(R.data(wk))
G = mc.FFGraph()
Z = G.add_vars(2)
ref = G.eval([mc.FFKAN()(Z, K)[0]], Z, xk)[0]
check("values against the KAN of data(wei)", R.eval(xk + wk)[0], ref, 1e-12)
J = R.grad(xk + wk)[0]
fd = []
for i in (0, 1, 7, 40, 60, 82):
    vp = xk + wk; vm = xk + wk
    vp[i] += 1e-6; vm[i] -= 1e-6
    fd.append(abs((R.eval(vp)[0] - R.eval(vm)[0]) / 2e-6 - J[i]))
check("Jacobian by passes against differences", max(fd), 0., 1e-6)
d = [math.sin(0.7 * i) for i in range(R.nvar)]
check("tangent pass", R.tang(xk + wk, d)[0], sum(a * b for a, b in zip(J, d)), 1e-12)
check("adjoint pass", dist(R.adj(xk + wk, [2.]), [2. * a for a in J]), 0., 1e-12)

G = mc.FFGraph()
Z = G.add_vars(2)
P = G.add_vars(R.nwei)
Op = mc.FFKANFit()
Y = Op(Z, P, R)
check("FFKANFit in a DAG", G.eval(Y, Z + P, xk + wk)[0], ref, 1e-12)
check("map is a copy, not the network passed", Op.KANFit is not None and Op.KANFit is not R, True)
check("operation named after the network", Op.name.startswith("KANFit["), True)
Op.KANFit.options.ADJOINT = True
Jd, ops = jacobian(G, Y, Z + P, xk + wk, backward=True)
check("gradient in a DAG with ADJOINT", dist(Jd[0], J), 0., 1e-12)
check("by the adjoint operation", "AdjKANFit" in ops and "GradKANFit" not in ops, True)
try:
    Op(Z, P[:-1], R)
    check("a wrong number of parameters raises", False, True)
except ValueError:
    check("a wrong number of parameters raises", True, True)

def kan_eval(K, x):
    G = mc.FFGraph()
    Z = G.add_vars(K.nin)
    return G.eval(mc.FFKAN()(Z, K), Z, x)


RD = mc.KANFit()
check("read_data of a dictionary", RD.read_data(os.path.join(data, "dict_kan_scaled.pt")), True)
KD = mc.KAN()
KD.read_data(os.path.join(data, "dict_kan_scaled.pt"))
xs = [0.3] * RD.nin
check("the network read, as KAN reads it", dist(RD.eval(xs + RD.weights), kan_eval(KD, xs)), 0., 1e-10)
RK = mc.KANFit()
RK.set_data(KD.data)
check("from the layers of a KAN, and back", dist(RK.eval(xs + RK.weights), kan_eval(KD, xs)), 0., 1e-10)
RN = mc.KANFit()
RN.set_data(mc.NETIO.read_dict(os.path.join(data, "dict_kan_scaled.pt")))
check("from a dictionary read once", RN.weights, RD.weights)
check("read_data of a dense network is refused", mc.KANFit().read_data(os.path.join(data, "dict_ann_tanh.pt")), False)

section("K. ANNFit from an ANN or a dictionary")

NA = ann_network()
RA = mc.ANNFit()
RA.set_data(NA.data)
check("from the layers of an ANN: sizes", (RA.nin, RA.nout, RA.nwei, len(RA.weights)), (NA.nin, NA.nout, 17, 17))
check("the layers back", RA.data(RA.weights), NA.data)
xa = [0.3, -0.4]
G = mc.FFGraph()
Z = G.add_vars(2)
check("values as the ANN gives them", dist(RA.eval(xa + RA.weights), G.eval(mc.FFANN()(Z, NA), Z, xa)), 0., 1e-14)
fname = os.path.join(data, "dict_ann_tanh.pt")
RF, RS, NF = mc.ANNFit(), mc.ANNFit(), mc.ANN()
RF.read_data(fname)
RS.set_data(mc.NETIO.read_dict(fname))
NF.read_data(fname)
check("read_data of a dictionary, and set_data of one read beforehand", RF.weights, RS.weights)
xf = [0.3] * RF.nin
G = mc.FFGraph()
Z = G.add_vars(RF.nin)
check("the network read, as ANN reads it", dist(RF.eval(xf + RF.weights), G.eval(mc.FFANN()(Z, NF), Z, xf)), 0., 1e-14)
try:
    mc.ANNFit().set_data(mc.NETIO.read_dict(os.path.join(data, "dict_kan_scaled.pt")))
    check("set_data of a Kolmogorov-Arnold network raises", False, True)
except ValueError:
    check("set_data of a Kolmogorov-Arnold network raises", True, True)

section("L. Starting points: ANNFit.initial and KANFit.initial")

U0 = 0.15979336337046079        # first uniform variate of the generator with seed 0 (independent implementation)
RI = mc.ANNFit(40, [(200, mc.ANNFit.TANH), (2, mc.ANNFit.LINEAR)])
w = RI.initial()
bnd = 1. / math.sqrt(40.)
check("ANNFit: as many as the weights, the ANNFit unchanged", (len(w), RI.weights), (RI.nwei, []))
check("TORCH by default: weights and biases within 1/sqrt(n)", (RI.options.INIT, 0.99 * bnd < max(abs(x) for x in w[:200 * 41]) <= bnd), (0, True))
check("first weight of seed 0, as the generator gives it", w[0], -bnd + 2. * bnd * U0, 1e-15)
check("a seed gives the same weights, another seed others", (RI.initial(3) == RI.initial(3), RI.initial(3) == RI.initial(4)), (True, False))
RI.options.INIT = mc.ANNFit.Options.GLOROT
w = RI.initial()
check("GLOROT: biases at zero, weights within sqrt(6/(n+m))", (max(abs(x) for x in w[::41][:200]), max(abs(x) for x in w[:200 * 41]) <= math.sqrt(6. / 240.)), (0., True))
RI.options.INIT = mc.ANNFit.Options.HE
w = RI.initial()
var = sum(x * x for x in w[:200 * 41]) / (200 * 40)
check("HE: biases at zero, weights of variance 2/n", (max(abs(x) for x in w[::41][:200]), abs(var / (2. / 40.) - 1.) < 0.05), (0., True))
RI.options.INIT = mc.ANNFit.Options.ZERO
check("ZERO", max(abs(x) for x in RI.initial()), 0.)

RK = mc.KANFit(2, [(3, 4), (1, 2)])
xl, xu = [0., -2.], [1., 3.]
p = RK.initial(xl, xu)
o = [k - RK.nin for k in RK.offsets(0)]
check("KANFit: as many as the parameters, the KANFit unchanged", (len(p), RK.weights), (RK.nwei, []))
check("GRID by default: w at one", (RK.options.INIT, RK.options.INITA, RK.options.INITSAM, min(p[o[3]:o[4]]), max(p[o[3]:o[4]])), (0, 1., 1000, 1., 1.))
check("breakpoints of the first layer on the grid of each input", dist([-b for b in p[o[4]:o[4] + 8]], [0.2, 0.4, 0.6, 0.8, -1., 0., 1., 2.]), 0., 1e-15)
check("first slope of seed 0, as the generator gives it", p[o[1]], (-1. + 2. * U0) / math.sqrt(2.) / 0.5, 1e-15)
check("linear part of an edge centred on its range", dist([p[o[0] + e] + p[o[1] + e] * (0.5, 0.5)[e % 2] for e in range(6)], [0.] * 6), 0., 1e-15)
check("a seed gives the same parameters, another seed others", (RK.initial(xl, xu, 3) == RK.initial(xl, xu, 3), RK.initial(xl, xu, 3) == RK.initial(xl, xu, 4)), (True, False))
o1 = RK.offsets(1)[0] - RK.nin
RK.options.INITSAM = 10
q = RK.initial(xl, xu)
check("INITSAM: other ranges for the nodes, the first layer as it was", (q[:o1] == p[:o1], q == p), (True, False))
RK.options.INITSAM = 1000
RK.options.INITA = 0.
q = RK.initial(xl, xu)
check("INITA at zero: no bend", (max(abs(x) for x in q[o[2]:o[3]]), q[o[1]]), (0., p[o[1]]))
RK.options.INIT = mc.KANFit.Options.RANDOM
q = RK.initial(xl, xu)
check("RANDOM: every parameter within 0.5", -0.5 <= min(q) < -0.4 and 0.4 < max(q) < 0.5, True)
RK.options.INIT = mc.KANFit.Options.ZERO
check("ZERO", max(abs(x) for x in RK.initial(xl, xu)), 0.)
RK.options.reset()
for what, a, b in (("too few bounds", [0.], [1.]), ("crossed bounds", xl, [1., -3.]), ("infinite bounds", xl, [1., math.inf])):
    try:
        RK.initial(a, b)
        check("%s raise ValueError" % what, False, True)
    except ValueError:
        check("%s raise ValueError" % what, True, True)

section("M. KANFit: the forms RELU1 (w = 1) and KNOT (values at knots, normalised within the map)")

F0 = mc.KANFit(2, [(3, 2), (1, 3)])
F1 = mc.KANFit(2, [(3, 2), (1, 3)], mc.KANFit.RELU1)
check("RELU1: form, sizes", (F0.form, F1.form, F1.nwei, F1.nvar), (mc.KANFit.RELU, mc.KANFit.RELU1, 3*2*6 + 1*3*8, 2 + 60))
check("RELU1: positions in the second layer, no w", F1.offsets(1), [38, 41, 44, 53, 53, 62])
w1 = [0.8 * math.cos(0.3 + 1.7 * i + 0.01 * i * i) for i in range(F1.nwei)]
w0 = []
for l in range(2):
    o = [k - 2 for k in F1.offsets(l)]
    w0 += w1[o[0]:o[3]] + [1.] * (o[5] - o[4]) + w1[o[4]:o[5]]
check("RELU1: values as the form RELU with w = 1", F1.eval(xk + w1)[0], F0.eval(xk + w0)[0], 1e-14)
J1 = F1.grad(xk + w1)[0]
fd = []
for i in (0, 1, 7, 30, 45, 61):
    vp = xk + w1; vm = xk + w1; vp[i] += 1e-6; vm[i] -= 1e-6
    fd.append(abs((F1.eval(vp)[0] - F1.eval(vm)[0]) / 2e-6 - J1[i]))
check("RELU1: Jacobian by passes against differences", max(fd), 0., 1e-6)
check("RELU1: adjoint pass", dist(F1.adj(xk + w1, [2.]), [2. * a for a in J1]), 0., 1e-12)
FD = mc.KANFit()
check("RELU1: read_data of a dictionary", FD.read_data(os.path.join(data, "dict_kan_scaled.pt"), form=mc.KANFit.RELU1), True)
check("RELU1: the network read, fewer parameters", (FD.form, FD.nwei < RD.nwei), (mc.KANFit.RELU1, True))
check("RELU1: its values, as the form RELU reads it", dist(FD.eval(xs + FD.weights), RD.eval(xs + RD.weights)), 0., 1e-10)
FD.set_data(KD.data, mc.KANFit.RELU1)
check("RELU1: from the layers of a KAN", dist(FD.eval(xs + FD.weights), kan_eval(KD, xs)) if FD.form == mc.KANFit.RELU1 else 1., 0., 1e-10)
FD.options.ADJOINT = True
FD.read_data(os.path.join(data, "dict_kan_scaled.pt"))
check("the options are kept by read_data", FD.options.ADJOINT, True)

FK = mc.KANFit(2, [(3, 4), (3, 2), (1, 3)], mc.KANFit.KNOT)
check("KNOT: form, sizes, positions", (FK.form, FK.nwei, FK.offsets(1)), (mc.KANFit.KNOT, 6*6 + 9*4 + 3*5, [38, 74]))
check("KNOT: ranges of the inputs, [-1,1] to begin with", (FK.xlower, FK.xupper), ([-1., -1.], [1., 1.]))
FK.set_range([0., -2.], [1., 3.])
check("KNOT: set_range", (FK.xlower, FK.xupper), ([0., -2.], [1., 3.]))
try:
    FK.set_range([0., 1.], [1., 1.])
    check("KNOT: ranges out of order raise ValueError", False, True)
except ValueError:
    check("KNOT: ranges out of order raise ValueError", True, True)

def knot_eval(F, x, w, squash):
    """the network on its own: values at the knots interpolated, hidden nodes as averages"""
    u = list(x); hmax = 0.
    for l, (nnod, R) in enumerate(F.layers):
        nin = len(u); hid = l + 1 < F.nlay; o = F.offsets(l)[0] - F.nin; y = [0.] * nnod
        for e in range(nnod * nin):
            i = e % nin
            lo, up = (F.xlower[i], F.xupper[i]) if l == 0 else (-1., 1.)
            sx = (u[i] - lo) / (up - lo) * (R + 1); k = min(max(int(math.floor(sx)), 0), R)
            v = [w[o + e * (R + 2) + k + m] for m in (0, 1)]
            if hid: v = [squash(t) for t in v]
            y[e // nin] += (v[0] + (sx - k) * (v[1] - v[0])) / (nin if hid else 1.)
        u = y
        if hid: hmax = max(hmax, max(abs(t) for t in u))
    return u, hmax

wn = [1.5 * math.cos(0.3 + 1.7 * i + 0.01 * i * i) for i in range(FK.nwei)]
xn = [0.37, 1.21]
for name, sq, fun in (("TANH", mc.KANFit.Options.TANH, math.tanh), ("CLIP", mc.KANFit.Options.CLIP, lambda t: min(max(t, -1.), 1.)), ("NONE", mc.KANFit.Options.NONE, lambda t: t)):
    FK.options.SQUASH = sq
    wq = wn if name != "NONE" else [t / 1.5 for t in wn]
    ref, hmax = knot_eval(FK, xn, wq, fun)
    check("KNOT %s: values against the interpolation of the values at the knots" % name, FK.eval(xn + wq)[0], ref[0], 1e-13)
    check("KNOT %s: hidden nodes within [-1,1]" % name, hmax <= 1., True)
    KK = mc.KAN(); KK.set_data(FK.data(wq))
    check("KNOT %s: the KAN of data(wei)" % name, kan_eval(KK, xn)[0], ref[0], 1e-12)
    Jn = FK.grad(xn + wq)[0]
    fd = []
    for i in range(0, FK.nvar, 5):
        vp = xn + wq; vm = xn + wq; vp[i] += 1e-6; vm[i] -= 1e-6
        fd.append(abs((FK.eval(vp)[0] - FK.eval(vm)[0]) / 2e-6 - Jn[i]))
    check("KNOT %s: Jacobian by passes against differences" % name, max(fd), 0., 1e-6)
    d = [math.sin(0.7 * i) for i in range(FK.nvar)]
    check("KNOT %s: tangent pass" % name, FK.tang(xn + wq, d)[0], sum(a * b for a, b in zip(Jn, d)), 1e-12)
    check("KNOT %s: adjoint pass" % name, dist(FK.adj(xn + wq, [2.]), [2. * a for a in Jn]), 0., 1e-12)
FK.options.SQUASH = mc.KANFit.Options.TANH
G = mc.FFGraph()
Z = G.add_vars(2); P = G.add_vars(FK.nwei)
Op = mc.FFKANFit()
Y = Op(Z, P, FK)
check("KNOT: FFKANFit in a DAG", G.eval(Y, Z + P, xn + wn)[0], FK.eval(xn + wn)[0], 1e-13)
Op.KANFit.options.ADJOINT = True
Jd, ops = jacobian(G, Y, Z + P, xn + wn, backward=True)
check("KNOT: gradient in a DAG with ADJOINT", dist(Jd[0], FK.grad(xn + wn)[0]), 0., 1e-12)
check("KNOT: by the adjoint operation", "AdjKANFit" in ops and "GradKANFit" not in ops, True)
p0 = FK.initial(3)
check("KNOT: initial(seed), a seed gives the same parameters, another seed others", (len(p0), p0 == FK.initial(3), p0 == FK.initial(4), p0 == FK.initial([0., -2.], [1., 3.], 3)), (FK.nwei, True, False, True))
check("KNOT: first parameters of seed 0, as the generator gives them", dist(FK.initial()[:2], [3.8002011672501994, 0.18061972520396596]), 0., 1e-13)
try:
    FK.initial([0., -2.], [1., 2.], 3)
    check("KNOT: initial over other ranges raises ValueError", False, True)
except ValueError:
    check("KNOT: initial over other ranges raises ValueError", True, True)
lo, up = FK.bounds()
check("KNOT: no bounds with TANH", (len(lo), max(lo), min(up)), (FK.nwei, -math.inf, math.inf))
FK.options.SQUASH = mc.KANFit.Options.NONE
lo, up = FK.bounds()
o2 = FK.offsets(2)[0] - 2
check("KNOT: bounds with NONE, values of the hidden layers in [-1,1]", (set(lo[:o2]), set(up[:o2]), set(lo[o2:]), set(up[o2:])), ({-1.}, {1.}, {-math.inf}, {math.inf}))
for what, call in (("set_data of a KAN", lambda: FK.set_data(KD.data, mc.KANFit.KNOT)), ("set_data of a dictionary", lambda: FK.set_data(mc.NETIO.read_dict(os.path.join(data, "dict_kan_scaled.pt")), mc.KANFit.KNOT))):
    try:
        call()
        check("KNOT: %s raises ValueError" % what, False, True)
    except ValueError:
        check("KNOT: %s raises ValueError" % what, True, True)
check("KNOT: read_data is refused, the KANFit unchanged", (FK.read_data(os.path.join(data, "dict_kan_scaled.pt"), form=mc.KANFit.KNOT), FK.form, FK.nwei), (False, mc.KANFit.KNOT, 87))

section("N. KANFit: the form KNOTFREE (knots from the parameters of their gaps)")

FF = mc.KANFit(2, [(3, 4), (3, 2), (1, 3)], mc.KANFit.KNOTFREE)
FF.set_range([0., -2.], [1., 3.])
check("form, sizes, positions", (FF.form, FF.nwei, FF.offsets(1)), (mc.KANFit.KNOTFREE, 6*10 + 9*6 + 3*8, [62, 98, 116]))
FK.options.SQUASH = mc.KANFit.Options.TANH
wf = []
for l in range(3):
    ok_, oe_ = [k - 2 for k in FK.offsets(l)]
    wf += wn[ok_:oe_] + [0.] * (FF.offsets(l)[2] - FF.offsets(l)[1])
check("parameters of the gaps at zero: the network of the form KNOT", FF.eval(xn + wf)[0], FK.eval(xn + wn)[0], 1e-13)

def gaps_eval(F, x, w):
    """the network on its own, knots from the parameters of their gaps"""
    u = list(x)
    for l, (nnod, R) in enumerate(F.layers):
        nin = len(u); hid = l + 1 < F.nlay; o = [k - F.nin for k in F.offsets(l)]; y = [0.] * nnod
        for e in range(nnod * nin):
            i = e % nin
            lo, up = (F.xlower[i], F.xupper[i]) if l == 0 else (-1., 1.)
            g = [math.exp(t) for t in w[o[1] + e * R:o[1] + (e + 1) * R]] + [1.]
            t = [lo]
            for d in g: t.append(t[-1] + (up - lo) * d / sum(g))
            k = 0
            while k < R and u[i] >= t[k + 1]: k += 1
            v = [w[o[0] + e * (R + 2) + k + m] for m in (0, 1)]
            if hid: v = [math.tanh(z) for z in v]
            y[e // nin] += (v[0] + (u[i] - t[k]) / (t[k + 1] - t[k]) * (v[1] - v[0])) / (nin if hid else 1.)
        u = y
    return u

wg = [1.2 * math.cos(0.5 + 1.3 * i + 0.01 * i * i) for i in range(FF.nwei)]
check("values against the interpolation of the values at the knots", FF.eval(xn + wg)[0], gaps_eval(FF, xn, wg)[0], 1e-12)
KK = mc.KAN(); KK.set_data(FF.data(wg))
check("the KAN of data(wei)", kan_eval(KK, xn)[0], FF.eval(xn + wg)[0], 1e-12)
Jg = FF.grad(xn + wg)[0]
fd = []
for i in range(0, FF.nvar, 5):
    vp = xn + wg; vm = xn + wg; vp[i] += 1e-6; vm[i] -= 1e-6
    fd.append(abs((FF.eval(vp)[0] - FF.eval(vm)[0]) / 2e-6 - Jg[i]))
check("Jacobian by passes against differences", max(fd), 0., 1e-6)
d = [math.sin(0.7 * i) for i in range(FF.nvar)]
check("tangent pass", FF.tang(xn + wg, d)[0], sum(a * b for a, b in zip(Jg, d)), 1e-11)
check("adjoint pass", dist(FF.adj(xn + wg, [2.]), [2. * a for a in Jg]), 0., 1e-11)
G = mc.FFGraph()
Z = G.add_vars(2); P = G.add_vars(FF.nwei)
Op = mc.FFKANFit()
Y = Op(Z, P, FF)
Op.KANFit.options.ADJOINT = True
Jd, ops = jacobian(G, Y, Z + P, xn + wg, backward=True)
check("gradient in a DAG with ADJOINT", dist(Jd[0], Jg), 0., 1e-11)
p0 = FF.initial(3)
o = [k - 2 for k in FF.offsets(0)]
check("initial(seed): the values of the form KNOT, parameters of the gaps at zero", (p0[o[0]:o[1]] == FK.initial(3)[:36], set(p0[o[1]:o[2]])), (True, {0.}))
try:
    FF.set_data(KD.data, mc.KANFit.KNOTFREE)
    check("set_data of a KAN raises ValueError", False, True)
except ValueError:
    check("set_data of a KAN raises ValueError", True, True)

print("\n%d passed, %d failed" % (n_pass, n_fail))
sys.exit(1 if n_fail else 0)
