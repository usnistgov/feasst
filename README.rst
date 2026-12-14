*************************
FEASST
*************************

The Free Energy and Advanced Sampling Simulation Toolkit (FEASST) is free and open-source software for molecular- and particle-based simulations with Monte Carlo methods.
New users can start with the `website <https://feasst.nist.gov/>`_ (`DOI <https://doi.org/10.18434/M3S095>`_), `manuscript <https://doi.org/10.1063/5.0224283>`_, `GitHub discussion <https://github.com/usnistgov/feasst/discussions>`_ and a `five-minute video <https://www.nist.gov/video/how-use-feasst-0255-monte-carlo-molecular-simulation-software>`_.
Support FEASST with a `GitHub <https://github.com/usnistgov/feasst>`_ star or `manuscript <https://doi.org/10.1063/5.0224283>`_ citation!

What FEASST is for
==================

* Thermodynamic ensembles: `canonical <https://feasst.nist.gov/tutorial/tutorial.html>`__, `isothermal-isobaric <https://feasst.nist.gov/plugin/monte_carlo/tutorial/tutorial_1_lj_npt.html>`__, `grand canonical <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_01_lj_gcmc.html>`__, `Gibbs <https://feasst.nist.gov/plugin/gibbs/tutorial/tutorial_1_lj_gibbs.html>`__
* Free energies and vapor-liquid equilibria with flat histogram methods (Wang-Landau, transition matrix): `Lennard-Jones <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_04_lj_tm_parallel.html>`__, `SPC/E water <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_05_spce_tm_parallel.html>`__, `TraPPE alkanes <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_11_trappe_alkane.html>`__
* Adsorption and confinement: `CO2 in ZIF-8 <https://feasst.nist.gov/plugin/confinement/tutorial/tutorial_2_co2_zif8.html>`__, `porous networks <https://feasst.nist.gov/plugin/confinement/tutorial/tutorial_1_wca_pore.html>`__
* Second virial coefficients: `square well <https://feasst.nist.gov/plugin/mayer/tutorial/tutorial_0_square_well.html>`__, `proteins <https://feasst.nist.gov/plugin/mayer/tutorial/tutorial_8_b2_pdb.html>`__
* Molecules and polymers with configurational bias, reptation, crankshaft and pivot trials: `trimers <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_08_trimer_tm_parallel.html>`__, `options <https://feasst.nist.gov/plugin/chain/doc/TrialGrow_arguments.html>`__
* Charged systems with Ewald summation: `SPC/E water <https://feasst.nist.gov/plugin/charge/tutorial/tutorial_1_spce_nvt.html>`__, `primitive model electrolytes <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_06_rpm_tm_parallel.html>`__, `2D slab correction <https://feasst.nist.gov/plugin/charge/doc/SlabCorrection_arguments.html>`__
* Mixtures and expanded ensembles: `binary Mie <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_14_binary.html>`__, `semigrand <https://feasst.nist.gov/plugin/morph/README.html>`__, `temperature expanded <https://feasst.nist.gov/plugin/beta_expanded/README.html>`__
* Colloids and coarse-grained proteins: `patchy particles <https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_09_kf_tm_parallel.html>`__, `spherocylinders <https://feasst.nist.gov/plugin/patch/tutorial/tutorial_1_spherocylinders.html>`__, `antibodies <https://feasst.nist.gov/plugin/mayer/tutorial/tutorial_4_cgmab.html>`__, `precomputed anisotropic particles <https://feasst.nist.gov/plugin/aniso/README.html>`__
* Long runs: `OpenMP parallel flat histogram <https://feasst.nist.gov/plugin/flat_histogram/doc/CollectionMatrixSplice_arguments.html>`__ and `checkpoint restarts <https://feasst.nist.gov/plugin/utils/doc/Checkpoint_arguments.html>`__

Many tutorials check their results against published values or the `NIST Standard Reference Simulation Website <https://www.nist.gov/programs-projects/nist-standard-reference-simulation-website>`_, including those for Lennard-Jones, SPC/E water, TraPPE alkanes and the square well.

Use with an AI coding agent
===========================

AI coding agents can install and run FEASST by following the `FEASST skill <https://feasst.nist.gov/SKILL.md>`__, which pip also installs in ``feasst/.agents/skills/feasst/SKILL.md``.
For example, ask:

.. code-block:: text

    Install feasst with pip and follow https://feasst.nist.gov/SKILL.md.
    Simulate a Lennard-Jones fluid with NVT Monte Carlo at T=0.9 and density 0.003,
    compare the average energy per particle with the NIST Standard Reference
    Simulation Website, and report both values with their uncertainties.

Check the agent's scripts and comparison yourself before you trust new results.

Install
=======

.. code-block:: bash

    python3 -m venv ~/feasst; source ~/feasst/bin/activate  # or an existing env/conda
    pip3 install feasst                                     # or: pipx install feasst, uv tool install feasst
    feasst-menu                                             # interactive tutorial

* Linux (x86_64) with Python 3.9 to 3.14: pip installs a prebuilt FEASST.
* macOS and others: pip builds FEASST from source in a few minutes (faster with ``CMAKE_BUILD_PARALLEL_LEVEL=8``). First install a C++ compiler, CMake and the Python headers with your package manager (e.g., ``sudo apt install g++ cmake python3-dev python3-venv`` or Homebrew).
* Windows: use WSL.
* HPC: load a compiler and CMake first (``module avail``, ``module load``).
* Optimized for your processor: ``CMAKE_ARGS="-DFEASST_ARCH=native" pip3 install --no-binary feasst feasst``

Run a simulation
================

Write a simulation as a text script and run it with the ``feasst`` executable, or from Python with ``feasst.parse``.
``feasst-menu`` builds scripts interactively, and the `tutorials <https://feasst.nist.gov/>`_ have many examples.

.. code-block:: bash

    feasst < script.txt

To find a class, argument or particle file without the interactive menu:

.. code-block:: bash

    feasst-menu --search "cell list"
    feasst-menu --doc TrialTranslate

Text script example
~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    #!/bin/bash
    num_particles=500
    density=0.003
    beta=`python3 -c "print(1./0.9)"`
    length=`python3 -c "print(($num_particles/$density)**(1./3.))"`
    tpc=1e4
    feasst << EOF
    # Comments begin with the # symbol.
    # Compute average energy of LJ at T*=0.9, rho*=0.003
    # See https://mmlapps.nist.gov/srs/LJ_PURE/mc.htm
    MonteCarlo
    RandomMT19937
    #seed=1572362164
    Configuration cubic_side_length=$length particle_type=lj:/feasst/particle/lj.txt
    Potential Model=LennardJones VisitModel=VisitModelCell
    Potential VisitModel=LongRangeCorrections
    Checkpoint checkpoint_file=checkpoint.fst
    ThermoParams beta=$beta chemical_potential=-1
    Metropolis
    TrialTranslate weight=1 tunable_param=2
    Tune
    CheckEnergy trials_per_update=$tpc decimal_places=8
    Log trials_per_write=$tpc output_file=lj_eq.csv format=vertical
    Run until_num_particles=$num_particles particle_type=lj Trial=TrialAdd weight=2
    Run num_trials=1e5
    Remove name=Tune,Log
    WriteCheckpoint
    EOF
    
Restart from a checkpoint
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    #!/bin/bash
    write="trials_per_write=1e4 output_file=lj"
    feasst << EOF
    Restart checkpoint_file=checkpoint.fst
    Log $write.csv
    Movie $write.xyz
    Energy ${write}_en.csv
    Metropolis trials_per_cycle=1e4 cycles_to_complete=1e2
    Run until=complete
    EOF
    
Python
~~~~~~

.. code-block:: python

    import numpy as np
    import pandas as pd
    import feasst
    
    # Compare with T*=0.9,rho*=0.003 in https://mmlapps.nist.gov/srs/LJ_PURE/mc.htm.
    num_particles=500
    density=0.003
    beta=1./0.9
    length=np.power(num_particles/density, 1./3.)
    prefix='lj'
    write=f'trials_per_write=1e4 output_file={prefix}'
    
    mc = feasst.MonteCarlo()
    feasst.parse(mc, f"""RandomMT19937 seed=416974832
    Configuration cubic_side_length={length} particle_type=lj:/feasst/particle/lj.txt
    Potential Model=LennardJones VisitModel=VisitModelCell
    ThermoParams beta={beta} chemical_potential=1
    Metropolis
    TrialTranslate tunable_param=2
    Checkpoint checkpoint_file={prefix}_checkpoint.fst hours_per=1 max_hours=117.5667
    CheckEnergy trials_per_update=1e4 decimal_places=8
    Log {write}_eq.csv
    Movie {write}_eq.xyz
    Run until_num_particles={num_particles} Trial=TrialAdd particle_type=lj
    Metropolis trials_per_cycle=1e4 cycles_to_complete=10
    Run until=complete Stepper=Tune
    Remove name=Log,Movie""")
    
    print('# x-position of first particle/site.', mc.configuration(0).site_coord(0, 0, 0))
    assert mc.configuration(0).site_coord(0, 0, 0) != 0.
    
    feasst.parse(mc, f"""Metropolis trials_per_cycle=1e4 cycles_to_complete=1e2
    Log {write}.csv
    Movie {write}.xyz
    Energy {write}_en.csv
    CPUTime {write}_cpu.csv
    ProfileCPU {write}_profile.csv
    GhostTrialVolume {write}_pressure.csv trials_per_update=1e4
    Run until=complete""")
    
    print('# compare average energy with SRSW https://mmlapps.nist.gov/srs/LJ_PURE/mc.htm.')
    en = pd.read_csv('lj_en.csv')
    print('<U> =', en['average'][0]/num_particles, '+/-', en['block_stdev'][0]/num_particles)
    

Documentation
=============

See `feasst.nist.gov <https://feasst.nist.gov>`_. View the documentation for this version with ``feasst-menu``, or download it:

.. code-block:: bash

    curl -OL https://github.com/usnistgov/feasst/releases/download/v0.26.0/feasst-0.26.0-html.tar.gz
    tar -xf feasst-0.26.0-html.tar.gz
    xdg-open feasst-0.26.0-html/index.html  # macOS: open, WSL: wslview

Maintenance and license
=======================

* Developed and maintained at the National Institute of Standards and Technology (NIST), a US federal agency, with public releases since 2017.
* The `NIST license <https://feasst.nist.gov/LICENSE.html>`__ has no copyleft: FEASST may be used, modified and redistributed, including in commercial and closed-source software, free of charge. As a work of NIST employees it is considered to be in the public domain in the United States, and royalty-free rights are granted worldwide. It asks for acknowledgment of NIST and a notice on modified versions.
