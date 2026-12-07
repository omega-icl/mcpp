Tutorials
=========

Each notebook introduces one module of PyMC++. They are rendered with their
stored outputs; to run them yourself, grab them from the `notebook/
<https://github.com/omega-icl/mcpp/tree/version-5/notebook>`_ folder of the
repository, whose README tells what each of them needs.

The notebook ``joss_paper`` of that folder is not a tutorial: it gathers the
listings of the paper describing the library, and `runs in Colab
<https://colab.research.google.com/github/omega-icl/mcpp/blob/version-5/notebook/joss_paper.ipynb>`_
with no installation.

Expression trees and their arithmetics
--------------------------------------

.. toctree::
   :maxdepth: 1

   notebooks/ffunc
   notebooks/ffdep
   notebooks/dag_incidence
   notebooks/interval
   notebooks/mccormick
   notebooks/specbnd
   notebooks/cmodel
   notebooks/scmodel
   notebooks/supmodel
   notebooks/polimage
   notebooks/ellimage
   notebooks/slift

External operations of a DAG
----------------------------

An external operation has an evaluation, bounds, relaxations and derivatives
of its own. Each notebook introduces one operation or one family.

.. toctree::
   :maxdepth: 1

   notebooks/ffcustom
   notebooks/fflin
   notebooks/ffdet
   notebooks/ffsymmat
   notebooks/ffspoly
   notebooks/ffann
   notebooks/ffkan
