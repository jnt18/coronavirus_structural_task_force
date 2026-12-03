Task Force Validation Pipeliner
===============================

Validate every PDB entry that matches your RCSB searches, and keep the results up to date.

``tfvp`` rests entirely on the work of the `Coronavirus Structural Task Force
<https://github.com/thorn-lab/coronavirus_structural_task_force>`_: its curated structures, its
validation pipeline and its website. ``tfvp`` turns that pipeline into a Python package that
works for any organism, any folder layout and any set of validation steps.

Start with the :doc:`installation` and the :doc:`tutorial`. The :doc:`guide/index` explains each
argument of ``tfvp.Database``, the search-download-validate workflow, the validation steps and the
results; the :doc:`api/index` lists every class and function.

.. toctree::
   :caption: Getting started
   :maxdepth: 1

   installation
   tutorial

.. toctree::
   :caption: User guide
   :maxdepth: 2

   guide/index

.. toctree::
   :caption: Reference
   :maxdepth: 1

   api/index
   internals
