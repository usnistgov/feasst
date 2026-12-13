***************************
Text Interface
***************************

The syntax of a FEASST text input file is follows.
Each line begins with the name of a class in FEASST, listed below.
The class name is then proceeded by space-separated pairs of argument names and values.
Minor version changes support the same text files, but major version changes do not.
For example, all text files for version v0.23.0 should also work with v0.23.1, but may not work with v0.24.0.
For updating to a newer version, see the change log below.

The classes, arguments and particle files may also be searched from the command line:

.. code-block:: bash

    feasst-menu --search "cell list"
    feasst-menu --doc TrialTranslate

.. toctree::
   :maxdepth: 1

   utils/doc/Checkpoint_arguments

Loops
=========================

Repeat lines of the text input file with different values.

.. toctree::
   :maxdepth: 1

   utils/doc/For_arguments
   utils/doc/EndFor_arguments

Random Number Generators
=========================

These are the number generators available for use.

.. toctree::
   :maxdepth: 1

   math/doc/RandomMT19937_arguments
   math/doc/RandomModulo_arguments

Configuration
============================

These classes describe the identity of the particles, their positions and the spatial domain in which they reside.

.. toctree::
   :maxdepth: 1

   configuration/doc/Configuration_arguments
   configuration/doc/Domain_arguments
   configuration/doc/PhysicalConstants

Nonbonded Isotropic Models
======================================

These classes include pair-wise (two-body) isotropic interactions models.

.. toctree::
   :maxdepth: 1

   system/doc/ModelEmpty_arguments
   system/doc/IdealGas_arguments
   system/doc/HardSphere_arguments
   system/doc/LennardJones_arguments
   system/doc/ModelTwoBodyFactory_arguments
   models/doc/SquareWell_arguments
   models/doc/LennardJonesAlpha_arguments
   models/doc/LennardJonesCutShift_arguments
   models/doc/LennardJonesForceShift_arguments
   models/doc/TablePotential_arguments
   models/doc/Mie_arguments
   models/doc/MieLambdaR_arguments
   models/doc/Yukawa_arguments
   models/doc/Jagla_arguments
   charge/doc/Coulomb_arguments
   charge/doc/DebyeHuckel_arguments
   charge/doc/ElectricField_arguments
   confinement/doc/HenryCoefficient_arguments
   server/doc/ModelServer_arguments
   example/doc/ModelExample_arguments

Nonbonded Potentials
==============================

These classes include various ways that interactions may be computed over a :cpp:class:`Selection <feasst::Select>` or the entire :cpp:class:`Configuration <feasst::Configuration>`.

.. toctree::
   :maxdepth: 1

   system/doc/Potential_arguments
   system/doc/VisitModel_arguments
   system/doc/DontVisitModel_arguments
   system/doc/VisitModelBond_arguments
   system/doc/VisitModelCell_arguments
   system/doc/VisitModelIntra_arguments
   system/doc/VisitModelIntraMap_arguments
   system/doc/LongRangeCorrections_arguments

Nonbonded Anisotropic Models
=====================================

These classes include anisotropic interactions.

.. toctree::
   :maxdepth: 1

   patch/doc/VisitModelInnerPatch_arguments
   patch/doc/MoviePatch_arguments
   aniso/doc/VisitModelInnerTable_arguments
   aniso/doc/TabulateTwoRigidBody3D_arguments

Long-Range Electrostatics
======================================

These classes include Ewald and long-range electrostatics.

.. toctree::
   :maxdepth: 1

   charge/doc/Ewald_arguments
   charge/doc/ChargeScreened_arguments
   charge/doc/ChargeScreenedIntra_arguments
   charge/doc/ChargeSelf_arguments
   charge/doc/SlabCorrection_arguments

Neighbor Lists
===========================

These classes store neighbors and their interaction energies.

.. toctree::
   :maxdepth: 1

   configuration/doc/NeighborCriteria_arguments
   system/doc/VisitModelInner_arguments
   system/doc/EnergyMap_arguments
   cluster/doc/EnergyMapNeighbor_arguments
   cluster/doc/EnergyMapNeighborCriteria_arguments

One-Body Potentials
==============================

These classes include zero- and one-body interactions.

.. toctree::
   :maxdepth: 1

   confinement/doc/Background_arguments
   confinement/doc/ZeroBackground_arguments
   confinement/doc/ModelHardShape_arguments
   confinement/doc/ModelLJShape_arguments
   confinement/doc/ModelTableCart1D_arguments
   shape/doc/ShapeFile_arguments
   shape/doc/Cuboid_arguments
   shape/doc/Cylinder_arguments
   shape/doc/FiniteCylinder_arguments
   shape/doc/FormulaSineWave_arguments
   shape/doc/HalfSpace_arguments
   shape/doc/Slab_arguments
   shape/doc/SlabSine_arguments
   shape/doc/Sphere_arguments

Bonded Interactions
=======================

The following bonded interactions are typically specified in fstprt files (see :doc:`../particle/README`):

.. toctree::
   :maxdepth: 1

   system/doc/RigidBond_arguments
   system/doc/RigidAngle_arguments
   system/doc/RigidDihedral_arguments
   system/doc/BondSquareWell_arguments
   system/doc/AngleSquareWell_arguments
   models/doc/BondHarmonic_arguments
   models/doc/AngleHarmonic_arguments
   models/doc/DihedralHarmonic_arguments
   models/doc/DihedralPeriodic_arguments
   models/doc/DihedralTraPPE_arguments
   models/doc/DihedralRyckaertBellemans_arguments
   models/doc/FENE_arguments

Thermodynamic Parameters
==========================

.. toctree::
   :maxdepth: 1

   system/doc/ThermoParams_arguments

Acceptance Criteria
==========================

These classes determine if a :cpp:class:`MonteCarlo <feasst::MonteCarlo>` :cpp:class:`Trial <feasst::Trial>` is accepted or rejected.

.. toctree::
   :maxdepth: 1

   monte_carlo/doc/Metropolis_arguments
   flat_histogram/doc/FlatHistogram_arguments
   mayer/doc/MayerSampling_arguments
   monte_carlo/doc/AlwaysReject_arguments

Constraints
==========================

These classes impose :cpp:class:`Constraints <feasst::Constraint>` on the acceptance :cpp:class:`Criteria <feasst::Criteria>`.

.. toctree::
   :maxdepth: 1

   monte_carlo/doc/ConstrainNumParticles_arguments
   egce/doc/AEqualB_arguments
   egce/doc/AHalfB_arguments

Monte Carlo Trials
==========================

These classes add :cpp:class:`Trials <feasst::Trial>`.

.. toctree::
   :maxdepth: 1

   monte_carlo/doc/TrialTranslate_arguments
   chain/doc/TrialParticlePivot_arguments
   monte_carlo/doc/TrialTransfer_arguments
   chain/doc/TrialGrow_arguments
   monte_carlo/doc/TrialAdd_arguments
   monte_carlo/doc/TrialRemove_arguments
   monte_carlo/doc/TrialVolume_arguments
   beta_expanded/doc/TrialBeta_arguments
   chain/doc/TrialCrankshaft_arguments
   chain/doc/TrialCrankshaftSmall_arguments
   chain/doc/TrialPivot_arguments
   chain/doc/TrialSwapSites_arguments
   charge/doc/TrialAddMultiple_arguments
   charge/doc/TrialRemoveMultiple_arguments
   charge/doc/TrialTransferMultiple_arguments
   cluster/doc/TrialAVB2_arguments
   cluster/doc/TrialAVB4_arguments
   cluster/doc/TrialRigidCluster_arguments
   cluster/doc/TrialTranslateCluster_arguments
   cluster/doc/TrialRotateCluster_arguments
   cluster/doc/TrialTransferAVB_arguments
   cluster/doc/TrialAddAVB_arguments
   cluster/doc/TrialRemoveAVB_arguments
   cluster/doc/TrialTransferAVBDivalent_arguments
   cluster/doc/TrialAddAVBDivalent_arguments
   cluster/doc/TrialRemoveAVBDivalent_arguments
   morph/doc/TrialMorph_arguments
   rxvb/doc/TrialRxVB_arguments

Analyze
==========================

:cpp:class:`Analyze <feasst::Analyze>` update/write every fixed number of trials, and do not change the simulation.

.. toctree::
   :maxdepth: 1

   steppers/doc/Check_arguments
   steppers/doc/Chirality2D_arguments
   steppers/doc/CPUTime_arguments
   steppers/doc/CriteriaWriter_arguments
   steppers/doc/Density_arguments
   steppers/doc/DensityProfile_arguments
   steppers/doc/Energy_arguments
   steppers/doc/ExtensiveMoments_arguments
   steppers/doc/HeatCapacity_arguments
   steppers/doc/Log_arguments
   steppers/doc/MeanSquaredDisplacement_arguments
   steppers/doc/Movie_arguments
   steppers/doc/NumParticles_arguments
   steppers/doc/ProfileCPU_arguments
   steppers/doc/Scattering_arguments
   steppers/doc/Volume_arguments
   steppers/doc/WallClockLimit_arguments
   chain/doc/AnalyzeBonds_arguments
   chain/doc/EndToEndDistance_arguments
   chain/doc/RadiusOfGyration_arguments
   charge/doc/CheckNetCharge_arguments
   cluster/doc/AnalyzeCluster_arguments
   example/doc/AnalyzeExample_arguments

Modify
============================

:cpp:class:`Modify <feasst::Modify>` update/write every fixed number of trials, but may change the simulation.

.. toctree::
   :maxdepth: 1

   steppers/doc/CheckEnergy_arguments
   steppers/doc/CriteriaUpdater_arguments
   steppers/doc/PairDistributionInner_arguments
   steppers/doc/ReadConfigFromFile_arguments
   steppers/doc/Tune_arguments
   steppers/doc/WrapParticles_arguments
   chain/doc/GhostTrialGrow_arguments
   morph/doc/GhostTrialMorph_arguments

Actions
==========================

:cpp:class:`Action <feasst::Action>` s happen once.

.. toctree::
   :maxdepth: 1

   actions/doc/Run_arguments
   actions/doc/Remove_arguments
   actions/doc/WriteCheckpoint_arguments
   actions/doc/WriteModelParams_arguments
   actions/doc/RefPotential_arguments
   actions/doc/OptPotential_arguments
   actions/doc/WriteStepper_arguments
   example/doc/ActionExample_arguments

Flat Histogram
==========================

:cpp:class:`FlatHistogram <feasst::FlatHistogram>` simulations :cpp:class:`Bias <feasst::Bias>` along a 1-dimensional :cpp:class:`Macrostate <feasst::Macrostate>`.

.. toctree::
   :maxdepth: 1

   flat_histogram/doc/FlatHistogram_arguments
   flat_histogram/doc/MacrostateNumParticles_arguments
   flat_histogram/doc/MacrostateEnergy_arguments
   beta_expanded/doc/MacrostateBeta_arguments
   flat_histogram/doc/WangLandau_arguments
   flat_histogram/doc/TransitionMatrix_arguments
   flat_histogram/doc/CollectionMatrix_arguments
   flat_histogram/doc/WLTM_arguments
   flat_histogram/doc/CollectionMatrixSplice_arguments
   flat_histogram/doc/Window_arguments
   flat_histogram/doc/WindowExponential_arguments
   flat_histogram/doc/WindowCustom_arguments
   flat_histogram/doc/WriteFileAndCheck_arguments

Gibbs Ensemble
===================

Simulate multiple :cpp:class:`Configuration <feasst::Configuration>` s and transfer particles and/or volume between them.

.. toctree::
   :maxdepth: 1

   gibbs/doc/TrialGibbsVolumeTransfer_arguments
   gibbs/doc/TrialGibbsParticleTransfer_arguments
   steppers/doc/GhostTrialVolume_arguments
   gibbs/doc/CheckConstantVolume_arguments

Change Log
================

Below is a list text interface changes that may affect older scripts.
Backwards incompatibility should remain for deprecated interface on minor version changes.
Renamed arguments are shown as Class::old_argument->new_argument.

v0.25.21 to v0.26.0
------------------------

* WLTM now counts cycles (sweeps) as soon as collect_flatness is reached, instead of only after the bias switches to TransitionMatrix.
  Scripts still run, but Steppers with start_after_cycle begin, and those with stop_after_cycle (e.g., Tune) end, earlier than before.
  Previously, macrostates could have few or no samples when min_sweeps was reached before min_flatness.
  To begin a Stepper only after the bias switches, as before, add start_after_phase=0.
* Added feasst --help and --version. Other command line arguments are now an error instead of ignored.
* GhostTrialVolume delta_volume is deprecated, and the default is now delta_volume_fraction=1e-4 instead of delta_volume=1e-4.
  The previous default, which did not depend on the volume, was often so small that truncated potentials had large errors because pairs rarely crossed the cutoff.
  The block_stdev now uses at least 10 blocks instead of 3. Checkpoints with GhostTrialVolume cannot be restarted.
* Added feasst-menu --doc CLASS and --search WORDS, to print arguments without the interactive menu.
* Python feasst.cd.cd->feasst.fstio.cd
* Python pyfeasst (renamed feasst in v0.25.19) can be imported again, with a deprecation warning. Use feasst.
  If the old pyfeasst is installed, "pip uninstall pyfeasst" before installing feasst.
* AngleSquareWell::minimum,maximum in particle files now print a deprecation warning. Use min_degrees,max_degrees.
  Checkpoints from particle files with the old names cannot be restarted.
* Remove[Trial,Analyze,Modify] (deprecated in v0.25.5) are now converted to Remove.
  If nothing has the given name, there is now a warning instead of an error.
* ProfileTrials (deprecated in v0.25.4) is now converted to ProfileCPU, which writes percentages instead of fractions, has more columns, and requires an x86 architecture.
  To remove it, use "Remove name=ProfileCPU". "Run Stepper=ProfileTrials" is now an error, and checkpoints with ProfileTrials cannot be restarted.
* Run::until_criteria_complete (deprecated in v0.25.5) now prints a deprecation warning. Use until=complete.
* Tune output_file now has the same names of TrialGrow as Log (e.g., TrialGrowadd instead of Trial), and nan instead of 0.1 for the value of trials with nothing to tune (e.g., TrialAdd).
* Trial[Translate,Rotate,Rigid]Cluster particle_type, group and group_index were ignored, but now the cluster is built from a random particle of that type or group.
* TrialMorph and TrialRxVB of particles with more than one site are now an error without a reference potential (e.g., add ref).
* TrialRxVB ref is now used for both particles instead of only the first.

v0.25.19 to v0.25.20
------------------------

* In particle files, [Site,Bond,Angle,Dihedral] Properties -> [Site,Bond,Angle,Dihedral] Types

v0.25.18 to v0.25.19
------------------------

* added pip installation and feasst executable in Python environment Path
* feasst-menu interactive tutorial
* pyfeasst renamed feasst

v0.25.17 to v0.25.18
------------------------

* Backmap::site[i]->sites
* Backmap::fstprt[i]->fstprts

v0.25.15 to v0.25.16
------------------------

* NeighborCriteria::site_type[0,1]_alt->site_type0 csv

v0.25.13 to v0.25.14
-----------------------

* Fixed `issue <https://github.com/usnistgov/feasst/issues/29>`_ when the order of first appearance of site types in the "Sites" section of a particle file did not match the order in "Site Properties"

v0.25.12 to v0.25.13
-----------------------

* FEASST particle (fstprt) files now use strings instead of integers to represent sites, bonds, angles and dihedrals. Previous use of integers is still backwards compatible.
* Deprecated configuration_index->config in RefPotential,Potential,Stepper,TrialSelect,Run,ZeroBackground,TrialGibbs[Particle,Volume]Transfer(csv)
* Deprecated reference_index->ref in NeighborCriteria,RefPotential,TrialStage,WriteModelParams
* Copy[Following,Next]Line::replace0/with0 deprecated. Use For.
* Configuration::[parameter][i][j] replace with site type names
* Configuration::particle_type,group csv
* Configuration::add_particles_of_type[i]->add_num_[name]_particles
* Cuboid::site_length[i]->side_lengths csv
* Domain::side_length,periodic csv
* Group::site_type,particle_type,particle_index csv
* ModelTwoBodyFactory::model[i]->models csv
* Position::x,y,z->csv
* SelectParticleAVBDivalent::site_index->site_name
* SelectParticleAVBDivalent::target_site_index->target_site_name
* Remove::name,name_contains csv
* ThermoParams::chemical_potential csv
* Trial[Add,Remove,Transfer]Multiple::particle_type csv
* TrialMorph::particle_type,particle_type_morph csv
* VisitModelInnerServer::server_site[i]->server_sites csv
* TrialSelect, Group and NeighborIndex,  also use names instead of integers

v0.25.17 to v0.25.18
-----------------------

* Backmap::site[i]->sites
* Backmap::fstprt[i]->fstprts
* pyfeasst.fstio.procs_per_node->procs_per_job
* pyfeasst.fstio.num_nodes->num_jobs
* pyfeasst.fstio.node->job

v0.25.11 to v0.25.12
-----------------------

* TablePotential `bug fix <https://github.com/usnistgov/feasst/pull/25>`_ for site types not in table.

v0.25.9 to v0.25.10
-----------------------
* AngleSquareWell::minimum->min_degrees
* AngleSquareWell::maximum->max_degrees
* Random::seed, deprecated "time" and "default" options.

v0.25.6 to v0.25.7
-----------------------
* LennardJonesAlpha::lambda fixed.

v0.25.4 to v0.25.5
-----------------------

* Criteria::num_iterations_to_complete->cycles_to_complete
* Metropolis/MayerSampling::num_trials_per_iteration->trials_per_cycle
* Stepper::stop_after_iteration->stop_after_cycle
* Stepper::start_after_iteration->start_after_cycle
* Remove[Trial,Analyze,Modify]->Remove
* Run::until_criteria_complete->until

v0.25.3 to v0.25.4
-----------------------

* PressureFromTestVolume->GhostTrialVolume

v0.24.6 to v0.25.0
----------------------

* Mie::n,m arguments replaced with mie_lambda_r,mie_lambda_a "Site Properties"
* TablePotential base class VisitModel->Model
* Trial::weight_per_number->weight_per_number_fraction

v0.23.1 to v0.24.0
----------------------

* Stepper::file_name->output_file
* WriteModelParams::file_name->output_file
* Checkpoint::file_name->checkpoint_file
* GhostTrialGrow::trial_grow_file->grow_file
* TrialGrowFile::file_name->grow_file
* ReadConfigFromFile::file_name->input_file
* ShapeFile::file_name->shape_file
* ModelTableCart3DIntegr::file_name->table_file
* ModelTableCart3DIntegr::shape_file_name->shape_file

The information available above is pruned from the :doc:`README` documentation, with only the class arguments and no member functions.
Therefore the :doc:`README` documentation represents all capabilities of FEASST, many of which are hidden from text users for various reasons (e.g., because the classes may be used only internally, in development, buggy, deprecated or debugging tools).

