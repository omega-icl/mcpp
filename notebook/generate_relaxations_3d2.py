# Execute after installing: pip install pymcpp==5.1.0 numpy matplotlib
import pymcpp as mc
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

DAG = mc.FFGraph()
X, Y = DAG.add_var('X'), DAG.add_var('Y')
F = mc.exp(X*Y) - 2*X**2*Y + 3
SGF = DAG.subgraph([F])
IX, IY = mc.Interval(-1,1), mc.Interval(0,2)
CM = mc.SCModel(3)
[FCM] = DAG.eval(SGF, [F], [X,Y], [mc.SCVar(CM,0,IX), mc.SCVar(CM,1,IY)])
SUP = mc.PWLSModel(2)
[FSU] = DAG.eval(SGF, [F], [X,Y], [mc.PWLSVar(SUP,0,IX,8), mc.PWLSVar(SUP,1,IY,8)])

from pathlib import Path
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

N = 31                         # 31 x 31 evaluation grid
xs = np.linspace(-1.0, 1.0, N)
ys = np.linspace(0.0, 2.0, N)
XX, YY = np.meshgrid(xs, ys, indexing='xy')
ZZ = np.exp(XX * YY) - 2 * XX**2 * YY + 3

mc_lo = np.empty_like(ZZ); mc_hi = np.empty_like(ZZ)
ch_lo = np.empty_like(ZZ); ch_hi = np.empty_like(ZZ)
su_lo = np.empty_like(ZZ); su_hi = np.empty_like(ZZ)

for i, (x, y) in enumerate(zip(XX.flat, YY.flat)):
    x, y = float(x), float(y)
    point = {0:x, 1:y}

    # McCormick: propagate on the original box; change only evaluation point.
    xm, ym = mc.McCormick(IX, x), mc.McCormick(IY, y)
    xm.sub(2, 0); ym.sub(2, 1)
    [fm] = DAG.eval(SGF, [F], [X, Y], [xm, ym])
    mc_lo.flat[i], mc_hi.flat[i] = fm.cv, fm.cc

    # Sparse Chebyshev: polynomial +/- the GLOBAL remainder interval.
    poly = FCM.P(point)
    ch_lo.flat[i], ch_hi.flat[i] = poly + FCM.R.l, poly + FCM.R.u

    # Piecewise-linear superposition: same precomputed model over entire box.
    su_lo.flat[i] = FSU.uval(point)
    su_hi.flat[i] = FSU.oval(point)

# Verify correct pointwise enclosures on the plotting grid.
for name, lower, upper in (('McCormick', mc_lo, mc_hi),
                            ('Chebyshev', ch_lo, ch_hi),
                            ('Superposition', su_lo, su_hi)):
    maximum_violation = max(float(np.max(lower-ZZ)), float(np.max(ZZ-upper)))
    print(f'{name:15s}: max sampled violation = {maximum_violation:+.2e}')
    if maximum_violation > 1e-7:
        raise AssertionError(f'{name} does not enclose f at all grid nodes')

# Original three-panel surfaces (no shadows or floor projections).
# Larger labels and a tighter horizontal gap are the only presentation changes.
# The exact function remains a thin black wireframe.
fig = plt.figure(figsize=(15.5, 5.8), facecolor='white')
blue, orange = '#2878B5', '#E69F00'
for k, (name, lower, upper) in enumerate([
    ('(a) McCormick', mc_lo, mc_hi),
    ('(b) Sparse Chebyshev, order 3', ch_lo, ch_hi),
    ('(c) PWL superposition, 8 segments', su_lo, su_hi),
]):
    ax = fig.add_subplot(1, 3, k+1, projection='3d')
    ax.plot_surface(XX, YY, lower, color=blue, alpha=0.53,
                    linewidth=0, antialiased=True, shade=False)
    ax.plot_surface(XX, YY, upper, color=orange, alpha=0.43,
                    linewidth=0, antialiased=True, shade=False)
    ax.plot_wireframe(XX, YY, ZZ, rstride=4, cstride=4,
                      color='#202020', linewidth=0.7, alpha=0.86)
    ax.set(xlim=(-1,1), ylim=(0,2), zlim=(-2,11), xlabel='$x$', ylabel='$y$', zlabel='$f$')
    ax.view_init(elev=24, azim=-62)
    ax.set_title(name, fontsize=15, pad=4)
    # Five evenly spaced ticks across each horizontal axis.
    ax.set_xticks(np.linspace(-1.0, 1.0, 5))
    ax.set_yticks(np.linspace(0.0, 2.0, 5))
    ax.xaxis.set_major_formatter(FormatStrFormatter('%g'))
    ax.yaxis.set_major_formatter(FormatStrFormatter('%g'))
    ax.set_zticks([-2, 2, 6, 10])
    ax.tick_params(labelsize=11, pad=0)
    # Offset the x=1.0 and y=0.0 labels at the shared front corner.
    ax.xaxis.set_tick_params(pad=0)
    ax.yaxis.set_tick_params(pad=0)
    ax.xaxis.label.set_size(15)
    ax.yaxis.label.set_size(15)
    ax.zaxis.label.set_size(15)
    ax.set_box_aspect((1.0,1.0,0.94), zoom=0.94)

legends = [Patch(facecolor=blue, alpha=0.6, label='Pointwise underestimator'),
           Patch(facecolor=orange, alpha=0.5, label='Pointwise overestimator'),
           Line2D([0], [0], color='#202020', lw=1.3, label='Exact $f(x,y)$')]
fig.legend(handles=legends, ncol=3, frameon=False,
           loc='lower center', bbox_to_anchor=(0.5, 0.015), fontsize=12)
fig.subplots_adjust(left=0.005, right=0.995, bottom=0.12, top=0.92,
                    wspace=-0.26)

# When run in the repository's notebook/ directory, save directly to paper/figures/.
outdir = Path(__file__).resolve().parent.parent / 'paper' / 'figures'
outdir.mkdir(parents=True, exist_ok=True)
for suffix in ('png', 'svg', 'pdf'):
    output = outdir / f'relaxations_3d.{suffix}'
    fig.savefig(output, dpi=300, bbox_inches='tight', pad_inches=.08)
    print('Saved:', output.resolve())
plt.show()
