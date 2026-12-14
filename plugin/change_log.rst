*************
Change log
*************

Below is a list of text interface changes that may affect older scripts.
Deprecated forms keep working, with a warning, until the next minor version (e.g., v0.26.0).
Renamed arguments are shown as Class::old_argument->new_argument.
Each version then briefly lists its new features.

v0.25.21 to v0.26.0
------------------------

* WLTM now counts cycles (sweeps) as soon as collect_flatness is reached, instead of only after the bias switches to TransitionMatrix.
* GhostTrialVolume delta_volume is deprecated, and the default is now delta_volume_fraction=1e-4 instead of delta_volume=1e-4.
* The particle files spce.txt, lj.txt, atom.txt, rpm_plus.txt and rpm_minus.txt now have names (e.g., O, H and O1, H1, H2, or RPM+ and RPM+1) instead of numbers for the types of sites, bonds and angles, and for each site, bond and angle.
  These were named [spce,lj,atom,rpm_plus,rpm_minus]_new.txt, which print a deprecation warning and use the file without "_new".
  With one particle type, the old site and site type numbers still work, with a deprecation warning (e.g., sigma0->sigmaO, oxygen_site_type=0->O, site=0->O1).
  With multiple particle types, the old numbers are an error, or refer to a site of another particle type that still uses numbers, so use the names instead.
  For example, with particle_type=lj.txt,mie.txt, sigma0 is now that of mie.txt instead of lj.txt.
* Site types share one namespace across particle types, as in other simulation codes: a site type with the same name as one in a previous particle type is that site type, and nothing is renamed.
  Previously, repeated names of site types, sites, bonds, angles and dihedrals were renamed (e.g., LJ->LJ-, or 0->1), depending on the order of particle types.
  A site type with the same name but different properties (e.g., sigma) is now an error.
  Site type names that are numbers (e.g., 0), as in older particle files, are deprecated and print a warning, because they are not shared: a repeated number in a later particle type is named [number]@[particle type name] (e.g., 0@1).
  Give site types names (e.g., the chemistry) so that they are shared.
  To give particle types from the same file different parameters (e.g., for TrialMorph), use the new Configuration argument distinct_site_types, which names their site types [type]@[particle type name].
  For example, particle_type=lj.txt,lj.txt with sigmaLJ-=2 is now particle_type=lj.txt,lj.txt distinct_site_types=1 sigmaLJ@1=2.
  Site names are now local to a particle type (e.g., site=LJ1 for both particle types above, instead of LJ1 and LJ1-).
  Output files with site type names (e.g., Movie) have the new names. Particle files in a custom directory are not changed.
* The other particle files in ``particle/`` and ``plugin/*/particle/`` that had numbers now have names for their site, bond, angle and dihedral types, and for each site, bond, angle and dihedral.
  For example, chain10.txt has site type M and sites M1-M10, co2_epm2.txt has Cepm and Oepm, janus.txt and one_patch.txt have C and P, spherocylinder.txt has C and D, and slab20x20.txt has W+ and W-.
  As above, the old numbers still work with one particle type, with a deprecation warning.
* TrialAVB[2,4], Trial[Add,Remove,Transfer]AVB and SelectParticleAVB site and target_site now default to the first site instead of the site named 0.
* Particles with more than one site and Trial[Remove,Transfer]AVBDivalent without ref are now an error, instead of an incorrect energy.
  NeighborCriteria without a different site_type0 and site_type1 is also an error, because particle_type could be removed as if it were particle_type_a.
  Particles were added in the AV of the first NeighborCriteria even if neighbor_index was not 0.
  Deprecated site_index_a and site_index_b, which had no effect.
* Trial[Add,Remove,Transfer]Multiple of more than one particle without ref are now an error, instead of an incorrect energy.
* Python feasst.cd.cd->feasst.fstio.cd
* Python feasst.fstio internal helpers are private (e.g., split->_split, write_result->_write_result) and their old names print a deprecation warning:
  all_sims_complete, claim_post_process, complete_job, deprecate_warning, original_directory, prefix_job_to_sim_id_file, read_write_params, reseed, restart_status, result_file,
  run_multiple, run_post_process, run_single, seed_param_write_run, server, sims_in_job, split, write_bond, write_if_file_DNE, write_result.
* group_index->group (name), and VisitModelCell::cell_group_index->cell_group, with a deprecation warning for the old index.
  EndToEndDistance, RadiusOfGyration, MeanSquaredDisplacement, MoviePatch and MovieSpherocylinder now accept group, instead of only group_index.
* NumParticles::group is now a group name instead of an index (default: empty for all particles).
  An index that is not the name of a group (e.g., group=1 or group=-1) is an error.
* Trial::number_fraction_exclude_type[i]->number_fraction_exclude_type, a comma-separated list of particle type names.
  The old indices print a deprecation warning.
* Window[Custom,Exponential]::min[i]->mins (comma-separated).
* Window[Custom,Exponential] and CheckNetCharge::minimum->min, maximum->max, the same as Macrostate and Histogram.
  Constraints (e.g., ConstrainNumParticles) still use minimum and maximum, because Macrostate min and max may be in the same line.
* Checkpoint no longer keeps the previous checkpoint as [checkpoint_file].bak, to save disk space, because the new checkpoint replaces the previous one only after it is written completely.
  Checkpoint::writes_per_backup=-1 (the old default, which kept only the .bak) is deprecated and now 0 (the new default, which keeps no copies).
  With writes_per_backup > 0, the numbered copies are still kept, but the checkpoints between them no longer leave a .bak.
* Checkpoint files no longer contain data that is recomputed on restart, so checkpoint files are much smaller:
  cell lists, tables (Potential table_size, ChargeScreened erfc_table_size, StillingerWeber sw_table_size), Ewald wave vectors and eik, and Accumulator block averages.
  Particles of the same type, and their sites, are stored once instead of for each particle.
* Checkpoint::num_hours->hours_per (as in CollectionMatrixSplice), num_hours_terminate->max_hours (as in WallClockLimit), with a deprecation warning for the old names.
* HenryCoefficient::write_precision->decimal_places (as in CheckEnergy), with a deprecation warning for the old name.
* Renamed arguments, with a deprecation warning for the old names:
  Rotator and TabulateTwoRigidBody3D::num_proc->num_processors, proc->processor;
  ModelTableCart3DIntegr::node->job, num_node->num_jobs;
  SelectParticleAVBDivalent::site_name->site, target_site_name->target_site;
  AEqualB and AHalfB::particle_type_A->particle_type_a, particle_type_B->particle_type_b; AEqualB::extra_A->extra;
  TrialSwapSites::site_type1->site_type0, site_type2->site_type1 (the old names are recognized when site_type2 is used);
  GibbsInitialize::frac_part_low_dens_tol->fraction_particles_low_density_tolerance.
* Python feasst.fstio.write_linear_grow_file conf->config, conf2->config2 (the old names print a deprecation warning). Gibbs transfers (gce=3) without config2 are now an error.
* Python pyfeasst (renamed feasst in v0.25.19) can be imported again, with a deprecation warning. Use feasst.
  If the old pyfeasst is installed, "pip uninstall pyfeasst" before installing feasst.
* AngleSquareWell::minimum,maximum in particle files now print a deprecation warning. Use min_degrees,max_degrees.
* Remove[Trial,Analyze,Modify] (deprecated in v0.25.5) are now converted to Remove.
  If nothing has the given name, there is now a warning instead of an error.
* ProfileTrials (deprecated in v0.25.4) is now converted to ProfileCPU, which writes percentages instead of fractions, has more columns, and requires an x86 architecture.
  To remove it, use "Remove name=ProfileCPU". "Run Stepper=ProfileTrials" is now an error.
* Run::until_criteria_complete (deprecated in v0.25.5) now prints a deprecation warning. Use until=complete.
* Tune output_file now has the same names of TrialGrow as Log (e.g., TrialGrowadd instead of Trial), and nan instead of 0.1 for the value of trials with nothing to tune (e.g., TrialAdd).
* Trial[Translate,Rotate,Rigid]Cluster particle_type, group and group_index were ignored, but now the cluster is built from a random particle of that type or group.
* TrialMorph and TrialRxVB of particles with more than one site are now an error without a reference potential (e.g., add ref).
* TrialRxVB ref is now used for both particles instead of only the first.

New features
^^^^^^^^^^^^

* feasst --help and --version; feasst-menu --doc CLASS and --search WORDS.
* Configuration::distinct_site_types.
* group in EndToEndDistance, RadiusOfGyration, MeanSquaredDisplacement, MoviePatch and MovieSpherocylinder.
* TrialStage arguments (e.g., ref) in Trial[Add,Remove,Transfer]AVBDivalent.
* TrialRxVB site_morph and target_site_morph, for site names that differ in the morphed particle types.
* Python feasst.coarse_grain_pdb.write_fstprt site_type_prefix.
* Restarts from checkpoint files continue exactly, because all values are read back exactly (e.g., -0, subnormals and long double).

v0.25.19 to v0.25.20
------------------------

* In particle files, [Site,Bond,Angle,Dihedral] Properties -> [Site,Bond,Angle,Dihedral] Types

v0.25.18 to v0.25.19
------------------------

* Added pip installation and the feasst executable in the Python environment PATH.
* feasst-menu interactive tutorial.
* pyfeasst renamed feasst.

v0.25.17 to v0.25.18
------------------------

* Backmap::site[i]->sites
* Backmap::fstprt[i]->fstprts
* pyfeasst.fstio.procs_per_node->procs_per_job
* pyfeasst.fstio.num_nodes->num_jobs
* pyfeasst.fstio.node->job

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
* TrialSelect, Group and NeighborIndex also use names instead of integers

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
Therefore, the :doc:`README` documentation represents all capabilities of FEASST, many of which are hidden from text users for various reasons (e.g., because the classes may be used only internally, in development, buggy, deprecated or debugging tools).

