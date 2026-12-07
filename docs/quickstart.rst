Quickstart
==========

One function, :math:`f(x, y) = e^{xy} - 2x^2 + 3`, on one graph, evaluated in five ways.

Building an expression graph
----------------------------

Functions are defined on a directed acyclic graph (DAG), ``FFGraph``, whose variables are of type ``FFVar``:

.. code-block:: python

   import pymcpp as mc

   G = mc.FFGraph()
   x, y = mc.FFVar(G, "x"), mc.FFVar(G, "y")
   f = mc.exp(x * y) - 2 * x**2 + 3

   G.output(G.subgraph([f]))  # print the operations that f is made of

Values and derivatives
----------------------

``eval`` evaluates dependents of the graph for given values of its variables, and ``veval`` at several points at
once. Derivatives are built on the graph, by reverse (``bdiff``) or forward (``fdiff``) differentiation, and
evaluated like any other expression:

.. code-block:: python

   print(G.eval([f], [x, y], [1., 0.5]))  # [2.6487...]
   print(G.veval([f], [x, y], [[1., 0.5], [2., 2.]]))  # [[2.6487...], [49.598...]]

   _, _, df = G.bdiff([f], [x, y])  # the gradient of f in x and y
   print(G.eval(df, [x, y], [1., 0.5]))  # [-3.1756..., 1.6487...]

Bounds
------

The same call with intervals for the variables returns guaranteed bounds on the range of the function over a box:

.. code-block:: python

   box = [mc.Interval(0., 1.), mc.Interval(0., 2.)]
   print(G.eval([f], [x, y], box))  # [2 : 10.389...]

Relaxations
-----------

With McCormick variables, it returns a convex and a concave relaxation of the function at the centre of the box, with
their subgradients:

.. code-block:: python

   mx = [mc.McCormick(b, 0.5 * (b.l + b.u)).sub(2, i) for i, b in enumerate(box)]
   r = G.eval([f], [x, y], mx)[0]
   print(r.cv, r.cc)  # 3.0 6.6945...

With the variables of a polyhedral image, it returns a relaxation as linear cuts, to hand to an LP or MILP solver:

.. code-block:: python

   img = mc.PolImg()
   p = [mc.PolVar(img, v, b) for v, b in zip([x, y], box)]
   img.generate_cuts(G.eval([f], [x, y], p))
   print(len(img.cuts), "cuts")  # 19 cuts

Where to go next
----------------

Each arithmetic and each external operation is introduced by a notebook in :doc:`tutorials`. The full list of
classes and functions is in the :doc:`api`.
