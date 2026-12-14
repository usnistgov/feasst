***************************
C++ Interface
***************************

FEASST is also a C++ library.
``tutorial/tutorial.cpp`` is an example program.
After building FEASST with ``make install`` in ``/path/to/feasst/build`` (see the :doc:`home page <../index>`), build and run the example:

.. code-block:: bash

    cd /path/to/feasst/tutorial/
    mkdir build; cd build
    cmake ..   # finds FEASST in ../../build; otherwise edit CMAKE_PREFIX_PATH in ../CMakeLists.txt
    make
    ./tutorial

The main base classes, whose documentation lists all their subclasses:

* :cpp:class:`Random <feasst::Random>`: random number generator.
* :cpp:class:`Configuration <feasst::Configuration>`: identity and positions of particles and sites, and the spatial :cpp:class:`Domain <feasst::Domain>`.
* :cpp:class:`Model <feasst::Model>`: potential energy between two sites (see :cpp:class:`one <feasst::ModelOneBody>` and :cpp:class:`two <feasst::ModelTwoBody>` body Models).
* :cpp:class:`VisitModel <feasst::VisitModel>`: loops a Model over the selected particles and sites, or computes a many-body potential such as :cpp:class:`LongRangeCorrections <feasst::LongRangeCorrections>` or :cpp:class:`Ewald <feasst::Ewald>`.
* :cpp:class:`Potential <feasst::Potential>`: a Model and a VisitModel.
* :cpp:class:`Trial <feasst::Trial>`: a :cpp:class:`MonteCarlo <feasst::MonteCarlo>` trial move, accepted or rejected by :cpp:class:`Criteria <feasst::Criteria>`.
* :cpp:class:`FlatHistogram <feasst::FlatHistogram>`: Criteria that :cpp:class:`Bias <feasst::Bias>` along a :cpp:class:`Macrostate <feasst::Macrostate>`.
* :cpp:class:`Analyze <feasst::Analyze>` and :cpp:class:`Modify <feasst::Modify>`: run every fixed number of trials; an :cpp:class:`Action <feasst::Action>` runs once.

The C++ interface is organized by plugins.
A FEASST plugin is a collection of related classes.
Unnecessary plugins can be removed from the FEASST_PLUGINS variable in /path/to/feasst/CMakeLists.txt.
Similarly, plugins can also be added this way.
In both cases, FEASST must be reinstalled.

To find the plugin of a class, look at the link printed by ``feasst-menu --doc RandomMT19937`` (``plugin/math/...``), or search the headers with ``grep -r --include=*.h RandomMT19937``.

See :doc:`example/README` to create your own class or plugin.

The plugins and classes listed below represent all the publicly available capabilities of FEASST.

.. toctree::

   threads/README
   utils/README
   math/README
   configuration/README
   system/README
   monte_carlo/README
   models/README
   steppers/README
   actions/README
   flat_histogram/README
   patch/README
   mayer/README
   xtc/README
   chain/README
   shape/README
   confinement/README
   charge/README
   opt_lj/README
   cluster/README
   egce/README
   morph/README
   beta_expanded/README
   prefetch/README
   aniso/README
   example/README
   gibbs/README
   server/README
   model_expanded/README
   fftw/README
   netcdf/README
   mpi/README
   rxvb/README

