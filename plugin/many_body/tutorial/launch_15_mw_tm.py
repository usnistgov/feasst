"""
Flat-histogram simulation of mW water in the grand canonical ensemble.
This tutorial uses flat histogram LJ tutorial for most of the simulation setup.
"""

import sys
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from feasst import compare
from feasst import fstio
from feasst import physical_constants
from feasst import macrostate_distribution
sys.path.append('../../flat_histogram/tutorial')
import launch_04_lj_tm_parallel

def parse(temperature=500):
    """ Parse arguments from command line or change their default values. """
    params, args = launch_04_lj_tm_parallel.parse(
          fstprt='/feasst/plugin/many_body/particle/mw.txt',
          beta=1./(temperature*physical_constants.MolarGasConstant().value()/1e3), # mol/kJ
          beta_mu=-8.14,
          min_sweeps=10,
          tpc=int(5e5),
          hours_checkpoint=1,
          hours_terminate=5*24,
          cubic_side_length=20,
          max_particles=275,
          window_alpha=1.5,
          check_energy_decimal_places=3)
    params['script'] = __file__
    params['prefix'] = 'mw_fh'
    params['sim_id_file'] = params['prefix']+ '_sim_ids.txt'
    params['system'] = """Configuration cubic_side_length={cubic_side_length} particle_type=lj:{fstprt}
Let [SW]=Potential Model=StillingerWeber sw_lambda=23.15 sw_theta_degrees=109.47
[SW]
Opt[SW] VisitModel=VisitModelCell sw_table_size=1e5""".format(**params)
    params['nvt_trials'] = """TrialTranslate weight=1 tunable_param=0.2"""
    return params, args

def post_process(params):
    """ Skip the following checks if temperature is not 400 K """
    compare.assert_sampled(prefix=params['prefix']+'j')
    if np.abs(params['beta'] - 0.24054471008545208) > 1e-5:
        return
    #lnpi = pd.read_csv(params['prefix']+'n0_lnpi.txt')
    lnpi=macrostate_distribution.splice_files(prefix=params['prefix']+'j', suffix='_crit.csv', shift=False)
    lnpi.set_minimum_smoothing(50)
    #lnpi.set_dataframe(lnpi.dataframe()[:275])
    #lnpi.reweight(delta_beta_mu=-5.9, inplace=True)
    lnpi.equilibrium(delta_beta_mu_guess=-5.8)
    for index, phase in enumerate(lnpi.split()):
        n_gce = phase.average_macrostate()
        print('phase', index, 'n', n_gce)
        if index == 0: assert np.abs(n_gce - 0.09) < 0.001
        if index == 1: assert np.abs(n_gce - 248) < 1
    lnpi=lnpi.dataframe()
    plt.plot(lnpi['state'], lnpi['ln_prob'], label='FEASST')
    plt.xlabel('number of particles', fontsize=16)
    plt.ylabel('ln probability', fontsize=16)
    plt.legend(fontsize=16)
    #plt.savefig(params['prefix']+'_lnpi.png', bbox_inches='tight', transparent='True')

if __name__ == '__main__':
    parameters, arguments = parse()
    fstio.run_simulations(params=parameters,
                          sim_job_dependent_params=launch_04_lj_tm_parallel.sim_job_dependent_params,
                          write_feasst_script=launch_04_lj_tm_parallel.write_feasst_script,
                          post_process=post_process,
                          queue_function=fstio.slurm_single_job,
                          args=arguments)
