==========
Tutorials
==========

Each tutorial is a complete, tested simulation that you can reproduce and adapt.
Many compare their results with published values or the `NIST Standard Reference Simulation Website <https://www.nist.gov/programs-projects/nist-standard-reference-simulation-website>`_.

How to use the tutorials
========================

#. Start with the first two tutorials below: a Lennard-Jones fluid, and an HPC script with checkpointed restarts.
#. Find the tutorial closest to what you would like to accomplish.
#. Find its code at the same path in the source as its web page (e.g., ``tutorial/launch.html`` is ``tutorial/launch.py``). See ``python launch.py --help`` for options (e.g., ``--hours_terminate``).
#. Reproduce its expected result. The Python script writes a text input file, which is easier to read and runs directly with ``feasst < input.txt``.
#. Modify it with the :doc:`../plugin/text_interface` documentation, or ``feasst-menu --search`` and ``feasst-menu --doc``.
#. Before trusting a new model, compare the energy of a reference configuration (e.g., :doc:`Lennard-Jones <../plugin/monte_carlo/tutorial/tutorial_0_ref_configs>`, :doc:`SPC/E <../plugin/charge/tutorial/tutorial_0_spce_ref_config>`) with a trusted source, and check the :doc:`particle files <../particle/README>`.
#. :doc:`../CONTACT` us with the text input file if something goes wrong.

FEASST may also be used as a :doc:`Python module <../README_python>` or :doc:`C++ library <../plugin/README>`.

Getting started
===============

.. toctree::
   :glob:

   tutorial.ipynb
   launch

Ensembles and Monte Carlo basics
================================

.. toctree::
   :glob:

   ../plugin/monte_carlo/tutorial/tutorial*
   ../plugin/gibbs/tutorial/tutorial*
   ../plugin/morph/tutorial/tutorial*

Free energies and phase equilibria (flat histogram)
===================================================

.. toctree::
   :glob:

   ../plugin/flat_histogram/tutorial/tutorial*

Models and reference energies
=============================

.. toctree::
   :glob:

   ../plugin/models/tutorial/tutorial*
   ../plugin/charge/tutorial/tutorial*
   ../plugin/many_body/tutorial/tutorial*

Molecules and polymers
======================

.. toctree::
   :glob:

   ../plugin/chain/tutorial/tutorial*
   ../plugin/cluster/tutorial/tutorial*

Adsorption, confinement and reactions
=====================================

.. toctree::
   :glob:

   ../plugin/confinement/tutorial/tutorial*
   ../plugin/rxvb/tutorial/tutorial*

Virial coefficients and anisotropic particles
=============================================

.. toctree::
   :glob:

   ../plugin/mayer/tutorial/tutorial*
   ../plugin/aniso/tutorial/tutorial*
   ../plugin/patch/tutorial/tutorial*

Expanded ensembles
==================

.. toctree::
   :glob:

   ../plugin/beta_expanded/tutorial/tutorial*
   ../plugin/egce/tutorial/tutorial*

Analysis and performance
========================

.. toctree::
   :glob:

   ../plugin/steppers/tutorial/tutorial*
   ../plugin/fftw/tutorial/tutorial*
   ../plugin/netcdf/tutorial/tutorial*
   ../plugin/prefetch/tutorial/tutorial*

Extend FEASST
=============

.. toctree::
   :glob:

   ../plugin/example/tutorial/tutorial*
   ../plugin/server/tutorial/tutorial*
