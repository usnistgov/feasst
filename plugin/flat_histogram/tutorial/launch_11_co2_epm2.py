"""
Flat-histogram simulation of EMP2 CO2 (https://doi.org/10.1021/j100031a034) in the grand canonical ensemble.
This tutorial uses the flat histogram LJ tutorial for most of the simulation setup.
"""

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from feasst import compare
from feasst import fstio
from feasst import physical_constants
from feasst import macrostate_distribution
import launch_04_lj_tm_parallel

def parse(temperature=298):
    """ Parse arguments from command line or change their default values. """
    params, args = launch_04_lj_tm_parallel.parse(
          fstprt='/feasst/particle/co2_epm2.txt',
          beta=1./(temperature*physical_constants.MolarGasConstant().value()/1e3), # mol/kJ
          beta_mu=-6,
          min_sweeps=2,
          cubic_side_length=28,
          max_particles=300,
          window_alpha=2.15,
          collect_flatness=18,
          min_flatness=22,
          hours_checkpoint=1,
          hours_terminate=1,
          min_window_size=3)
    params['script'] = __file__
    params['prefix'] = 'co2'
    params['min_particles_second_window'] = "min1 40"
    params['cutoff'] = 12
    params['dccb_cut'] = 4.
    params['dccb_cut'] = params['cubic_side_length']/int(params['cubic_side_length']/params['dccb_cut']) # maximize inside box
    params['ewald_alpha'] = 5.6/params['cubic_side_length']
    params['mu_init']=10
    params['angle_width'] = 0.01
    params['angle_center'] = np.pi - 0.5*params['angle_width']
    params['system'] = """Configuration cubic_side_length={cubic_side_length} particle_type=fluid:{fstprt} cutoff={cutoff} sigmaCepm_Oepm=2.89170901025674 group=oxygen oxygen_site_type=Cepm
Potential VisitModel=Ewald alpha={ewald_alpha} kmax_squared=38
Potential Model=ModelTwoBodyFactory models=LennardJones,ChargeScreened erfc_table_size=2e4 VisitModel=VisitModelCutoffOuter
RefPotential VisitModel=DontVisitModel ref=noixn
#RefPotential Model=HardSphere group=oxygen cutoff={dccb_cut} VisitModel=VisitModelCell min_length={dccb_cut} cell_group=oxygen ref=dccb
Potential Model=ChargeScreenedIntra VisitModel=VisitModelBond
Potential Model=ChargeSelf
Potential VisitModel=LongRangeCorrections""".format(**params)
    params['nvt_trials'] = """TrialTranslate weight=1 tunable_param=0.2
TrialParticlePivot weight=0.25 particle_type=fluid tunable_param=0.2
TrialGrowFile grow_file={prefix}_grow_canonical.txt""".format(**params)
    params['init_trials'] = """TrialGrowFile grow_file={prefix}_grow_grand_canonical.txt""".format(**params)
    params['init_remove'] = "Remove name_contains=add,remove"
    params['muvt_trials'] = """TrialGrowFile grow_file={prefix}_grow_grand_canonical.txt
#AnalyzeBonds [write]_bonds.txt start_after_cycle=1 angle_bin_center={angle_center} angle_bin_width={angle_width} bond_bin_center=1.149 bond_bin_width=0.00001
#PairDistribution [write]_gr.csv trials_per_update=1000 start_after_cycle=1 dr=0.025 multistate=true multistate_aggregate=false""".format(**params)

    if params['queue_id'] == -1: # queued jobs would overwrite files used by others
        # write TrialGrowFile
        with open(params['prefix']+'_grow_grand_canonical.txt', 'w') as f:
            f.write("""TrialGrowFile

particle_type=fluid weight=2 transfer=true site=Cepm1 num_steps=1 ref=noixn
bond=true mobile_site=Oepm1 anchor_site=Cepm1 num_steps=1 ref=noixn
angle=true mobile_site=Oepm2 anchor_site=Cepm1 anchor_site2=Oepm1 ref=noixn
""")
        with open(params['prefix']+'_grow_canonical.txt', 'w') as f:
            f.write("""TrialGrowFile

particle_type=fluid weight=0.1 angle=true mobile_site=Oepm2 anchor_site=Cepm1 anchor_site2=Oepm1 ref=noixn

particle_type=fluid weight=0.1 angle=true mobile_site=Oepm1 anchor_site=Cepm1 anchor_site2=Oepm2 ref=noixn
""")

    return params, args

def post_process(params):
    compare.assert_sampled(prefix=params['prefix']+'j')
    lnp = macrostate_distribution.splice_files(prefix=params['prefix']+'j', suffix='_crit.csv', shift=False)
#    lnp.reweight(-0.75, inplace=True)
#    delta_beta_mu = lnp.equilibrium(delta_beta_mu_guess=0.01)
#    #print(delta_beta_mu)
#    #print(lnp.dataframe())
#    #lnp.plot()
#    #plt.savefig(params['prefix']+'.png')
#    #print(lnp.minimums())
#    vapor, liquid = lnp.split()
#    volume = params['cubic_side_length']**3
#    na = physical_constants.AvogadroConstant().value()
#    dens_conv = 1./volume/na*44.01/1e3*1e30 # convert from N/V units of molecules/A^3 to kg/m^3
#    print('vapor density(kg/m^3)', vapor.average_macrostate()*dens_conv)
#    print('liquid density(kg/m^3)', liquid.average_macrostate()*dens_conv)
#    assert np.abs(256 - vapor.average_macrostate()*dens_conv) < 10
#    assert np.abs(712 - liquid.average_macrostate()*dens_conv) < 50

if __name__ == '__main__':
    parameters, arguments = parse()
    fstio.run_simulations(params=parameters,
                          sim_job_dependent_params=launch_04_lj_tm_parallel.sim_job_dependent_params,
                          write_feasst_script=launch_04_lj_tm_parallel.write_feasst_script,
                          post_process=post_process,
                          queue_function=fstio.slurm_single_job,
                          args=arguments)
