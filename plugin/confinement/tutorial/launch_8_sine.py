"""
Simulate a fluid confined between two walls shaped as sine waves.
The interaction of a site with the wall is a Lennard-Jones potential integrated over the material in the wall,
and is tabulated before the simulation begins.
"""

import argparse
import numpy as np
import pandas as pd
from feasst import fstio

def parse():
    """ Parse arguments from command line or change their default values. """
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--fstprt', type=str, default='/feasst/particle/lj.txt',
                        help='FEASST particle definition')
    parser.add_argument('--beta', type=float, default=1./0.9, help='inverse temperature')
    parser.add_argument('--num_particles', type=int, default=500, help='number of particles')
    parser.add_argument('--amplitude', type=float, default=6.5, help='amplitude of sine wave')
    parser.add_argument('--wave_length', type=float, default=20, help='length of sine wave')
    parser.add_argument('--num_waves', type=int, default=2, help='number of waves in the x-direction')
    parser.add_argument('--half_separation', type=float, default=20, help='distance from center of sine wave to center of pbc')
    parser.add_argument('--table_num', type=int, default=201,
                        help='number of table points in both x and y (e.g., 1001 for a fine table that takes hours)')
    parser.add_argument('--num_shells', type=int, default=1000,
                        help='number of shells in the integration of the table')
    parser.add_argument('--points_per_shell', type=int, default=200,
                        help='number of points per shell in the integration of the table (e.g., 1000 for a fine table)')
    parser.add_argument('--tpc', type=int, default=int(1e4), help='trials per cycle')
    parser.add_argument('--equilibration', type=int, default=int(1e1), help='number of cycles for equilibration')
    parser.add_argument('--production', type=int, default=int(1e1), help='number of cycles for production')
    parser.add_argument('--hours_checkpoint', type=float, default=0.25, help='hours per checkpoint')
    parser.add_argument('--hours_terminate', type=float, default=1, help='hours until termination')
    parser.add_argument('--procs_per_job', type=int, default=4, help='number of processors')
    parser.add_argument('--run_type', '-r', type=int, default=0,
                        help='0: run, 1: submit to queue, 2: post-process')
    parser.add_argument('--seed', type=int, default=-1,
                        help='Random number generator seed. If -1, assign random seed to each sim.')
    parser.add_argument('--max_restarts', type=int, default=10, help='Number of restarts in queue')
    parser.add_argument('--num_jobs', type=int, default=1, help='Number of jobs in queue')
    parser.add_argument('--scratch', type=str, default=None,
                        help='Optionally write scheduled job to scratch/logname/jobid.')
    parser.add_argument('--queue_flags', type=str, default="",
                        help='extra flags for queue (e.g., for slurm, "-p queue")')
    parser.add_argument('--job', type=int, default=0, help='job ID')
    parser.add_argument('--queue_id', type=int, default=-1, help='If != -1, read args from file')
    parser.add_argument('--queue_task', type=int, default=0, help='If > 0, restart from checkpoint')

    # Convert arguments into a parameter dictionary, and add argument-dependent parameters.
    args, unknown_args = parser.parse_known_args()
    assert len(unknown_args) == 0, 'An unknown argument was included: '+str(unknown_args)
    params = vars(args)
    params['prefix'] = 'sine'
    params['script'] = __file__
    params['minutes'] = int(params['hours_terminate']*60) # minutes allocated on queue
    params['hours_terminate'] = 0.95*params['hours_terminate'] - 0.05 # terminate FEASST before SLURM
    params['procs_per_sim'] = params['procs_per_job']
    params['num_sims'] = params['num_jobs']
    params['side_length0'] = params['num_waves']*params["wave_length"]
    params['side_length1'] = 2*(params["half_separation"]+params["amplitude"])
    if params['queue_id'] == -1: # queued jobs would overwrite files used by others
        with open(params['prefix']+'_shape.txt', 'w') as file1:
            file1.write("""SlabSine amplitude={amplitude} width={wave_length} dimension=1 average_bound0=-{half_separation} average_bound1={half_separation} wave_dimension=0""".format(**params))
    return params, args

def write_feasst_script(params, script_file):
    """ Write fst script for a single simulation with keys of params {} enclosed. """
    with open(script_file, 'w', encoding='utf-8') as myfile:
        myfile.write("""
MonteCarlo
RandomMT19937 seed={seed}
Configuration side_length={side_length0},{side_length1},{side_length0} periodic=true,false,true particle_type=lj:{fstprt}
Potential Model=LennardJones VisitModel=VisitModelCell
#Potential Model=IdealGas
Potential Model=ModelHardShape shape_file={prefix}_shape.txt
# To read a table that was already generated, remove all arguments except table_file and scale.
Potential Model=ModelTableCart3DIntegr table_file=table_{prefix}{sim:03d}.txt scale=100 shape_file={prefix}_shape.txt \
    wall_alpha0=6 wall_epsilon0=-1 wall_alpha1=12 wall_epsilon1=1 max_radius=50 num_shells={num_shells} points_per_shell={points_per_shell} \
    use_omp=true num0={table_num} num1={table_num} num2=1 default_value=0 \
    side_length={side_length0},{side_length1},{side_length0}
ThermoParams beta={beta} chemical_potential=-1
Metropolis
TrialTranslate weight=1 tunable_param=2
Checkpoint checkpoint_file={prefix}{sim:03d}_checkpoint.fst hours_per={hours_checkpoint} max_hours={hours_terminate}

# grand canonical ensemble initialization
TrialAdd particle_type=lj
Run until_num_particles={num_particles}
Remove name=TrialAdd

# canonical ensemble equilibration
Metropolis trials_per_cycle={tpc} cycles_to_complete={equilibration}
Tune
CheckEnergy trials_per_update={tpc} decimal_places=8
Let [write]=trials_per_write={tpc} output_file={prefix}{sim:03d}
Log [write]_eq.csv
Run until=complete
Remove name=Tune,Log

# canonical ensemble production
Metropolis trials_per_cycle={tpc} cycles_to_complete={production}
Log [write].csv
#Movie [write].xyz
Energy [write]_en.csv
ProfileCPU [write]_profile.csv
Run until=complete
""".format(**params))

def post_process(params):
    import matplotlib.pyplot as plt
    import feasst as fst
    from feasst import fstplot

    # remove the first line from the table file assuming 1 site so Table3D can load as a checkpoint
    with open('table_'+params['prefix']+'000.txt', 'r') as file1:
        lines = file1.readlines()
    with open('table_'+params['prefix']+'_2.txt', 'w') as file1:
        file1.write(lines[1])
    TABLE = fst.Table3D().deserialize(fstio.read_checkpoint('table_'+params['prefix']+'_2.txt'))
    print("minimum", TABLE.minimum())
    print("maximum", TABLE.maximum())
    data = fstio.vector3d_to_list(TABLE.data())
    npdat = np.array(data)
    npdat = np.where(np.abs(npdat)<1e-15, np.nan, npdat)
    U_slab_min = np.pi/9*np.sqrt(5/2)
    print('U_slab_min', -U_slab_min)
    npdat /= U_slab_min
    if params['amplitude'] == 6.5 and params['wave_length'] == 20 and params['half_separation'] == 20:
        # Compare the minimum energy along y with that of a table with 401 points per side.
        # The tolerance is larger than the difference between 201 and 401 points (0.04).
        for xval, expected in [(0, -1.49), (5, -0.98), (10, -0.71)]:
            well = np.nanmin(npdat[TABLE.value_to_nearest_bin(0, xval/(0.5*params['side_length0'])), :, 0])
            print('x', xval, 'minimum', well, 'expected', expected)
            assert np.abs(well - expected) < 0.06
        assert np.abs(npdat[0, 0, 0]) < 1e-3 # the center is far from the walls
    df = pd.read_csv(params['prefix']+'000.csv')
    assert (df['num_particles_lj'] == params['num_particles']).all()
    y_slice = list()
    for bn in range(TABLE.num(1)): y_slice.append(TABLE.bin_to_value(1, bn)*0.5*params['side_length1'])
    #xvals = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    xvals = np.arange(0, params['side_length0']/2., 1.3)
    scalar_map = fstplot.val2map(xvals, cmname='viridis')
    for xval in xvals:
        bn=TABLE.value_to_nearest_bin(0, xval/(0.5*params['side_length0']))
        Vy = npdat[bn, :, 0]
        plt.plot(y_slice, Vy, label='x='+str(xval),
                 color=scalar_map.to_rgba(xval),
                 linestyle='solid', marker=None)
    plt.xlabel(r'$y$', fontsize=16)
    plt.ylabel(r'$U/|U_{slab,min}|$', fontsize=16)
    plt.title('z=0')
    #plt.ylim(ymin=-11.75, ymax=0.1)
    plt.ylim([-1.7, 0.1])
    plt.xlim([10, 28])
    #plt.yscale('log')
    #plt.xscale('log')
    #plt.legend(bbox_to_anchor=(1.04,0.5), loc=\"center left\", borderaxespad=0)
    fstplot.display(xvals, r'$x$')
    plt.savefig(params['prefix']+'.png', bbox_inches='tight', transparent=True)

    plt.clf()
    #xvals = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    #xvals = [0, 1]
    for xval in xvals:
        bn=TABLE.value_to_nearest_bin(0, xval/(0.5*params['side_length0']))
        Vy = -npdat[bn, :, 0]
        Vy = [float('NaN') if v < 0 else v for v in Vy]
        plt.plot(y_slice, Vy, label='x='+str(xval),
                 color=scalar_map.to_rgba(xval),
                 linestyle='solid', marker=None)
    # def f(x, power, shift, a):
    #     return a*np.power(x, power)-shift
    # plt.plot(y_slice, f(y_slice, power=6, shift=0, a = 1e-10))
    plt.xlabel(r'$y$', fontsize=16)
    plt.ylabel(r'$-U/|U_{slab,min}|$', fontsize=16)
    plt.title('z=0')
    #plt.ylim(ymin=-11.75, ymax=0.1)
    #plt.ylim(ymin=-1.7, ymax=0.1)
    #plt.ylim([1e-9, 2])
    plt.xlim([1, 28])
    plt.yscale('log')
    plt.xscale('log')
    #plt.legend(bbox_to_anchor=(1.04,0.5), loc=\"center left\", borderaxespad=0)
    fstplot.display(xvals, r'$x$')
    plt.savefig(params['prefix']+'_2.png', bbox_inches='tight', transparent=True)

    plt.clf()
    # contour plot where anything above 0 is yellow
    plt.imshow(npdat[:, :, 0], vmax=0.)
    plt.xlabel(r'$y$', fontsize=16)
    plt.ylabel(r'$x$', fontsize=16)
    plt.colorbar(label=r'$U/|U_{slab,min}|$')
    plt.savefig(params['prefix']+'_3.png', bbox_inches='tight', transparent=True)

    plt.clf()
    # contour plot where anything above -0.85 is yellow
    plt.imshow(npdat[:, :, 0], vmax=-0.85)
    plt.xlabel(r'$y$', fontsize=16)
    plt.ylabel(r'$x$', fontsize=16)
    plt.colorbar(label=r'$U/|U_{slab,min}|$')
    plt.savefig(params['prefix']+'_4.png', bbox_inches='tight', transparent=True)

if __name__ == '__main__':
    parameters, arguments = parse()
    fstio.run_simulations(params=parameters,
                          sim_job_dependent_params=None,
                          write_feasst_script=write_feasst_script,
                          post_process=post_process,
                          queue_function=fstio.slurm_single_job,
                          args=arguments)
