"""
Flat-histogram simulation of single-site Lennard Jones particles in the grand canonical ensemble.
The default temperature is above the critical point.

This simulation parallelizes by dividing the number of particle ranges into different windows, and later combining
the results into a single macrostate distribution.

A common question is "how long does a flat histogram simulation take to finish?"
This tutorially usually finishes in less than an hour with the default parameters.
Because flat histogram is an iterative convergence process, the best way we have to measure its completion is the number of "sweeps" as defined in https://dx.doi.org/10.1063/1.4918557 .

One way to periodically check on the progress of flat histogram simulations is to see the number of sweeps in each window with the following BASH command:
grep num_sweeps lj*_crit.txt

The convergence of the macrostate distrubtion function in the ljj0_lnpi.txt files is also a way to monitor the simulations.

After the simulation is complete, the results are compared against the NIST Standard Reference Simulation Website (SRSW).
In addition, the results are extrapolated to lower temperatures.
"""

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from feasst import compare
from feasst import fstio
from feasst import macrostate_distribution

def parse(fstprt='/feasst/particle/lj_new.txt',
          beta=1./1.5,
          beta_mu=-1.568214,
          mu_init=10,
          min_sweeps=1e2,
          cubic_side_length=8,
          max_particles=370,
          window_alpha=2.25,
          hours_checkpoint=1,
          hours_terminate=5*24,
          min_window_size=5,
          num_jobs=32,
          procs_per_job=1,
          tpc=int(1e6),
          collect_flatness=20,
          min_flatness=25,
          check_energy_decimal_places=4):
    """ Parse arguments from command line or change their default values. """
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--feasst_exe', type=str, default='feasst', help='FEASST executable')
    parser.add_argument('--fstprt', type=str, default=fstprt, help='FEASST particle definition')
    parser.add_argument('--beta', type=float, default=beta, help='1/(K_Boltzmann*Temperature)')
    parser.add_argument('--beta_mu', type=float, default=beta_mu, help='chemical potential')
    parser.add_argument('--mu_init', type=float, default=mu_init, help='chemical potential to initialize number of particles')
    parser.add_argument('--max_particles', type=int, default=max_particles, help='maximum number of particles')
    parser.add_argument('--min_particles', type=int, default=0, help='minimum number of particles')
    parser.add_argument('--window_alpha', type=int, default=window_alpha, help='as window_alpha increases, window size of large N decreases')
    parser.add_argument('--min_window_size', type=int, default=min_window_size, help='minimum window size when parallelizing')
    parser.add_argument('--min_sweeps', type=int, default=min_sweeps,
                        help='Minimum number of sweeps defined in https://dx.doi.org/10.1063/1.4918557')
    parser.add_argument('--collect_flatness', type=int, default=collect_flatness, help='WL flatness to begin collection matrix')
    parser.add_argument('--min_flatness', type=int, default=min_flatness, help='WL flatness to begin transition matrix')
    parser.add_argument('--check_energy_decimal_places', type=int, default=check_energy_decimal_places)
    parser.add_argument('--cubic_side_length', type=float, default=cubic_side_length,
                        help='cubic periodic boundary length')
    parser.add_argument('--tpc', type=int, default=tpc, help='trials per cycle')
    parser.add_argument('--equilibration', type=int, default=0, help='number of cycles for equilibration')
    parser.add_argument('--hours_checkpoint', type=float, default=hours_checkpoint, help='hours per checkpoint')
    parser.add_argument('--hours_terminate', type=float, default=hours_terminate, help='hours until termination')
    parser.add_argument('--num_jobs', type=int, default=num_jobs, help='Number of jobs in queue')
    parser.add_argument('--procs_per_job', type=int, default=procs_per_job, help='number of processors')
    parser.add_argument('--run_type', '-r', type=int, default=0,
                        help='0: run, 1: submit to queue, 2: post-process')
    parser.add_argument('--seed', type=int, default=-1,
                        help='Random number generator seed. If -1, assign random seed to each sim.')
    parser.add_argument('--max_restarts', type=int, default=10, help='Number of restarts in queue')
    parser.add_argument('--scratch', type=str, default=None,
                        help='Optionally write scheduled job to scratch/logname/jobid.')
    parser.add_argument('--job', type=int, default=0, help='job ID')
    parser.add_argument('--queue_id', type=int, default=-1, help='If != -1, read args from file')
    parser.add_argument('--queue_task', type=int, default=0, help='If > 0, restart from checkpoint')

    # Convert arguments into a parameter dictionary, and add argument-dependent parameters.
    args, unknown_args = parser.parse_known_args()
    assert len(unknown_args) == 0, 'An unknown argument was included: '+str(unknown_args)
    params = vars(args)
    params['script'] = __file__
    params['prefix'] = 'lj'
    params['minutes'] = int(params['hours_terminate']*60) # minutes allocated on queue
    params['hours_terminate'] = 0.95*params['hours_terminate'] - 0.05 # terminate FEASST before SLURM
    params['procs_per_sim'] = 1
    params['num_sims'] = params['procs_per_job']*params['num_jobs']
    params['mu'] = params['beta_mu']/params['beta']
    params['system'] = """Configuration cubic_side_length={cubic_side_length} particle_type=lj:{fstprt}
Potential Model=LennardJones
Potential VisitModel=LongRangeCorrections""".format(**params)
    params['nvt_trials'] = "TrialTranslate weight=1 tunable_param=0.2"
    params['muvt_trials'] = "TrialAddRemove weight=2 particle_type=lj"
    params['init_trials'] = "TrialAdd particle_type=lj"
    params['init_remove'] = "Remove name=TrialAdd"
    params['min_particles_second_window'] = ""
    params['minimums'] = [params['min_particles']]
    params['windows'] = macrostate_distribution.window_exponential(
        alpha=params['window_alpha'], minimums=params['minimums'], maximum=params['max_particles'],
        number=params['num_sims'], overlap=1, min_size=params['min_window_size'])
    return params, args

def sim_job_dependent_params(params):
    """ Define parameters that are dependent on the sim or job. """
    params['min_particles'] = params['windows'][params['sim']][0]
    params['max_particles'] = params['windows'][params['sim']][1]
    params['sim_start'] = params['procs_per_job']*params['job']
    params['sim_end'] = params['sim_start'] + params['procs_per_job'] - 1

def write_feasst_script(params, script_file):
    """ Write fst script for a single simulation with keys of params {} enclosed. """
    with open(script_file, 'w', encoding='utf-8') as myfile:
        myfile.write("""
MonteCarlo
RandomMT19937 seed={seed}
{system}
ThermoParams beta={beta} chemical_potential={mu_init}
Metropolis
{nvt_trials}
CheckEnergy trials_per_update={tpc} decimal_places={check_energy_decimal_places}
Checkpoint checkpoint_file={prefix}{sim:03d}_checkpoint.fst num_hours={hours_checkpoint} num_hours_terminate={hours_terminate}

# gcmc initialization and nvt equilibration
{init_trials}
Let [write]=trials_per_write={tpc} output_file={prefix}j{job:03d}s{sim:03d}
Log [write]_eq.csv
Tune
Run until_num_particles={min_particles}
{init_remove}
ThermoParams beta={beta} chemical_potential={mu}
Metropolis trials_per_cycle={tpc} cycles_to_complete={equilibration}
Run until=complete
Remove name=Tune,Log

# gcmc tm production
FlatHistogram Macrostate=MacrostateNumParticles width=1 max={max_particles} min={min_particles} \
    Bias=WLTM min_sweeps={min_sweeps} min_flatness={min_flatness} collect_flatness={collect_flatness} min_collect_sweeps=1
{muvt_trials}
Log [write].csv
Tune [write]_tune.csv multistate=true stop_after_cycle=1
#To print xyz for each macrostate in separate files, add the following arguments to the "Movie" lines below: multistate true multistate_aggregate false
Movie [write]_eq.xyz stop_after_cycle=1
Movie [write].xyz start_after_cycle=1
Energy [write]_en.csv multistate=true start_after_cycle=1
ProfileCPU [write]_profile.csv
HeatCapacity [write]_cv.csv multistate=true start_after_cycle=1
CriteriaWriter [write]_crit.csv
CriteriaUpdater trials_per_update={tpc}
Run until=complete

# continue until all simulations in the job are complete
WriteFileAndCheck sim={sim} sim_start={sim_start} sim_end={sim_end} file_prefix={prefix}j{job:03d}s file_suffix=_finished.txt output_file={prefix}j{job:03d}_terminate.txt
Run until_file_exists={prefix}j{job:03d}_terminate.txt trials_per_file_check={tpc}
#WriteStepper all=true
""".format(**params))

def post_process(params):
    compare.assert_sampled(prefix=params['prefix']+'j')
    show_plot = True
    #show_plot = False
    import copy
    from feasst import multistate_accumulator
    from feasst import fstplot
    """ Skip the following checks if temperature is not the default 1.5 """
    if np.abs(params['beta'] - 1./1.5) > 1e-5:
        return
    lnpi=macrostate_distribution.splice_files(prefix=params['prefix']+'j', suffix='_crit.csv', shift=False)
    gce_av_num_particles = lnpi.average_macrostate()
    if np.abs(gce_av_num_particles - 310.4179421879679) > 2.5:
        print('gce_av_num_particles', gce_av_num_particles, 'is not within 2.5 of 310.4179421879679')
        assert False
    srsw = pd.read_csv('../../../plugin/flat_histogram/test/data/stat150.csv')
    plt.plot(srsw['N'], srsw['lnPI'], linestyle='dashed', label='SRSW')
    plt.plot(lnpi.dataframe()['state'], lnpi.dataframe()['ln_prob'], label='simulation')
    plt.xlabel('number of particles', fontsize=16)
    plt.ylabel('ln probability', fontsize=16)
    plt.legend(fontsize=16)
    if show_plot: plt.show()

    # extrapolate to lower temperatures (second order) and observe less than 2 percent difference with srsw
    temps = np.arange(1.1, 1.2001, 0.01)
    en = multistate_accumulator.splice(prefix=params['prefix']+'j', suffix='_en.csv')
    V = params['cubic_side_length']**3
    equil = pd.DataFrame(data={'temp': temps, 'rho_vap':None, 'rho_liq':None})
    color = fstplot.val2map(temps)
    for itemp,temp in enumerate(temps):
        try:
            lnpin = copy.deepcopy(lnpi)
            lnpin.extrapolate_single_component(delta_beta=1./temp-params['beta'], energy=en)
            #print(lnpin.dataframe()['ln_prob'])
            lnpin.set_minimum_smoothing(50) # before equilibrium, which requires at most one minimum
            lnpin.equilibrium()
            lnpin.plot(label=str(temp), color=color.to_rgba(temp))
            vap, liq = lnpin.split()
            equil.loc[itemp, 'rho_vap'] = vap.average_macrostate()/V
            equil.loc[itemp, 'rho_liq'] = liq.average_macrostate()/V
        except Exception as err: # the densities remain None, which fails the comparison below
            print('no equilibrium at temperature', temp, type(err).__name__, err)
    fstplot.display(temps, label='T')
    if show_plot: plt.show()
    plt.clf()
    equil.to_csv(params['prefix']+'_equil.csv')
    srsw_eq=pd.read_csv('../../../plugin/flat_histogram/test/data/lj_srsw_equil.csv', comment='#')
    srsw_eq=srsw_eq[400::10] # cut data down to the same temps
    equil['rho_vap_srsw'] = srsw_eq['rho_vap'].to_numpy()
    equil['rho_liq_srsw'] = srsw_eq['rho_liq'].to_numpy()
    for phase in ['vap', 'liq']:
        compare.assert_close('rho_'+phase, equil['rho_'+phase], equil['rho_'+phase+'_srsw'],
                             tolerance=0.02*equil['rho_'+phase+'_srsw'])
    plt.scatter(equil['rho_vap'], equil['temp'], color='red')
    plt.scatter(equil['rho_liq'], equil['temp'], color='red', label='extrapolated')
    plt.xlabel(r'$\rho$', fontsize=16)
    plt.ylabel(r'$T$', fontsize=16)
    plt.plot(srsw_eq['rho_vap'], srsw_eq['T'], color='black')
    plt.plot(srsw_eq['rho_liq'], srsw_eq['T'], color='black', label='SRSW')
    plt.legend(fontsize=16)
    if show_plot: plt.show()

if __name__ == '__main__':
    parameters, arguments = parse()
    fstio.run_simulations(params=parameters,
                          sim_job_dependent_params=sim_job_dependent_params,
                          write_feasst_script=write_feasst_script,
                          post_process=post_process,
                          queue_function=fstio.slurm_single_job,
                          args=arguments)
