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
   hull
   inter
   inv
   lmtd
   log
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
