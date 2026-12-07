API reference
=============

Generated from the docstrings of the compiled ``pymcpp`` module.

Expression DAGs
---------------

.. currentmodule:: pymcpp

.. autosummary::
   :toctree: generated
   :nosignatures:

   FFGraph
   FFBase
   FFVar
   FFNum
   FFOp
   FFSubgraph
   FFCustom
   FFLin
   FFVect
   FFDet
   FFLogDet
   FFTrInv
   FFEigMax
   FFEigMin
   Vect
   FFDep
   FFInv
   FFMon
   FFPoly
   FFQuad
   FFSPoly
   SLift
   SLiftVar
   SMon
   SPoly
   SPolyBnd
   SQuad

``SLiftEnv`` is another name of ``SLift``.

The operators below act along the directions of a function -- the independent variables whose domains a model of
CRONOS declares (``cronos.FFModel.add_domain``): partial derivative, integral over the domains, value at a point.

.. autosummary::
   :toctree: generated
   :nosignatures:

   FFPartial
   FFIntegral
   FFEval

Interval and McCormick arithmetic
---------------------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   Interval
   McCormick
   Specbnd

Polynomial models
-----------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   TModel
   TVar
   CModel
   CVar
   SCModel
   SCVar
   SICModel
   SICVar

Superposition models
--------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   PWLSModel
   PWLSVar
   PWLU
   PWCSModel
   PWCSVar
   PWCU

Polyhedral and ellipsoidal images
---------------------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   PolImg
   PolVar
   PolCut
   Ellipsoid
   EllImg
   EllVar
   EllipsoidError
   EllImgError

``EllipsoidError`` and ``EllImgError`` are the exceptions of ``Ellipsoid`` and of ``EllImg``. The functions below
take and return ellipsoids: the unit ball, the image by an affine map, outer approximations of Minkowski sums and of
intersections, the intersection with a hyperplane, and the largest ellipsoid inscribed in a polytope.

.. autosummary::
   :toctree: generated
   :nosignatures:

   ell_unitball
   mtimes
   minksum_ea
   minksum_box
   minksum_interval
   intersection_ea
   hpintersection
   ellintersection_ia

Machine-learning models
-----------------------

Each model comes with the operation that embeds it in a DAG. ``FFANN``, ``FFKAN``, ``FFANNFit`` and
``FFKANFit`` are one and the same class of operation in MC++ -- ``FFMAP``, the operation on an object that is
a function of its operands -- on four classes of object; ``FFDAGEXT`` is the operation on an expression tree
(``DAGEXT``), which it differentiates symbolically. They share what their common base classes give them:

* the options can be changed after the call, and every operation on the object in that DAG follows: those of
  the operation in ``Op.options``, and those of the object through ``Op.ANN``, ``Op.KAN``, ``Op.ANNFit``,
  ``Op.KANFit`` or ``Op.DAGEXT`` -- the object of the DAG, a copy made at its first insertion there and shared
  by all the operations on it (``FFHOME`` in MC++);
* the relaxations of the operation are selected with ``Op.options.RELAX`` (``FFEXTERN`` in MC++).

A new class of operation is defined in C++: see "How do I define an external operation on an object?" in the
documentation of MC++.

.. autosummary::
   :toctree: generated
   :nosignatures:

   ANN
   FFANN
   ANNFit
   FFANNFit
   KAN
   FFKAN
   KANFit
   FFKANFit
   NETIO
   DAGEXT
   FFDAGEXT

Sets of option values
---------------------

An option that holds several values of an enumeration at once -- the relaxations of an operation, the bounders of a
sparse polynomial, the operations that ``FFInv`` may invert -- is a set with a class of its own. It is modified in
place (``add``, ``discard``), tested with ``in``, iterated over, or assigned a Python set, list or tuple of the
values. ``RELAX_FFDET`` is the class of ``Options.RELAX`` for ``FFDet``, ``FFLogDet``, ``FFTrInv``, ``FFEigMax``,
``FFEigMin`` and ``FFSPoly``.

.. autosummary::
   :toctree: generated
   :nosignatures:

   RELAX_FFDET
   RELAX_FFDAGEXT
   RELAX_FFANN
   RELAX_FFANNFit
   RELAX_FFKAN
   RELAX_FFKANFit
   AUXFORM_FFSPOLY
   BOUNDER_SPOLYBND
   NLINVSet

Functions
---------

.. autosummary::
   :toctree: generated
   :nosignatures:

   abs
   acos
   asin
   atan
   bstep
   cheb
   cos
   cosh
   cut
   diam
   dist
   erf
   erfc
   exp
   fabs
   fstep
   gtcond
   hull
   inter
   inv
   lmtd
   log
   ltcond
   machprec
   max
   mid
   min
   monom
   pow
   prod
   relu
   rlmtd
   sin
   sinh
   sqr
   sqrt
   tan
   tanh
   xlog
