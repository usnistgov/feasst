"""
Generate an energy table of a protein, by default described by the provided 4lyt.pdb file.
Each atom is modeled as a hard sphere with an LJ and screened charge interation computed over a number of orientations.
"""

import copy
import sys
import os.path
import subprocess
import numpy as np
from feasst import fstio
from feasst import physical_constants
from launch_1_cg_protein import parse
from launch_1_cg_protein import generate_domain_pairs
from after_1_1_contact import tables_exist

def generate_domain_pair(params):
    params['orientation_file'] = 'orientations' + str(params['num_orientations_per_pi']) + '.txt'
    tabsuffix = '_' + params['domain1'] + '_' + params['domain2'] + '_table.txt'
    params['contact_file'] = 'contact' + tabsuffix
    if params['domain1'] != params['domain2']:
        params['particles'] = """particle_type=pt1:{domain1}j{job}.txt,pt2:{domain2}j{job}.txt add_num_pt1_particles=1 add_num_pt2_particles=1""".format(**params)
    else:
        params['particles'] = """particle_type=pt1:{domain1}j{job}.txt add_num_pt1_particles=2""".format(**params)
    return """MonteCarlo
Configuration cubic_side_length={initial_box} {particles} cutoff={cutoff} \
  group=fixed,mobile fixed_particle_index=0 mobile_particle_index=1
Potential Model=ModelTwoBodyFactory models=HardSphere,LennardJones,DebyeHuckel kappa={kappa} dielectric={dielectric_water} smoothing_distance={smoothing_distance} \
  VisitModel=VisitModelCell energy_cutoff=1e100
TabulateTwoRigidBody3D processor={sim} num_processors={num_sims} input_orientation_file={orientation_file} num_z={num_z} smoothing_distance={smoothing_distance} input_table_file={contact_file} output_table_file={prefix}{sim}_{domain1}_{domain2}_table.txt gamma={gamma}
""".format(**params)

def write_feasst_script(params, script_file):
    """ Write fst script for a single simulation with keys of params {} enclosed. """
    with open(script_file, 'w', encoding='utf-8') as myfile:
        for domain_pair in params['domain_pairs']:
            #print('domain_pair', domain_pair)
            params['domain1'] = domain_pair[0]
            params['domain2'] = domain_pair[1]
            myfile.write(generate_domain_pair(params))

def post_process(params):
    """ Combine tables, check their length and launch the next step """
    subprocess.check_call(['sleep', '15']) # without this command, combine doesn't read all tables?
    for domain_pair in params['domain_pairs']:
        #print('domain_pair', domain_pair)
        params['domain1'] = domain_pair[0]
        params['domain2'] = domain_pair[1]
        tabsuffix = '_' + params['domain1'] + '_' + params['domain2'] + '_table.txt'
        if not os.path.isfile(params['prefix'] + tabsuffix):
            fstio.combine_tables_two_rigid_body(prefix=params['prefix'], suffix=tabsuffix,
                                                num_procs=params['num_sims'])
            if params['num_orientations_per_pi'] == 4 and params['domain1'] == '4lyt' and \
               params['domain2'] == params['domain1']:
                with open("""{prefix}_table.txt""".format(**params), 'r', encoding="utf-8") as file1:
                    lines = file1.readlines()
                #print(len(lines))
                assert len(lines) == 1125 + 6
                assert lines[0] == 'site_types 1 0\n'
                assert lines[6] == '3.762260e+01 -4.069026e+00 -7.593451e-04\n'
                assert lines[-1] == '-1 160\n'
    print('launching after_1_3_b2.py')
    subprocess.check_call('python after_1_3_b2.py '+fstio.dict_to_argparse(params['original_args']),
                          shell=True, executable='/bin/bash')

if __name__ == '__main__':
    parser = parse()
    args, unknown_args = parser.parse_known_args()
    assert len(unknown_args) == 0, 'An unknown argument was included: '+str(unknown_args)
    prms = vars(args)
    prms['original_args'] = copy.deepcopy(prms)
    prms['script'] = __file__
    prms['prefix'] = 'energy'
    prms['minutes'] = int(prms['hours_terminate']*60) # minutes allocated on queue
    prms['hours_terminate'] = 0.99*prms['hours_terminate'] - 0.0333 # terminate before queue
    prms['procs_per_sim'] = prms['procs_per_job']
    prms['num_jobs'] = prms['num_jobs_table']
    prms['num_sims'] = prms['num_jobs']*prms['procs_per_job']
    generate_domain_pairs(prms)
    if tables_exist(prms):
        print('Using existing table(s)')
        post_process(prms)
        sys.exit()
    temp_cel = prms['temperature'] - 273.15
    prms['dielectric_water'] = 87.74 - 0.40008*temp_cel + 9.398e-4*temp_cel**2 - 1.4e-6*temp_cel**3
    eps_0 = physical_constants.VacuumElectricPermittivity().value()
    elem_q = physical_constants.ElementaryCharge().value()
    na = physical_constants.AvogadroConstant().value()
    kb = physical_constants.BoltzmannConstant().value()
    prms['kappa'] = np.sqrt(2*(elem_q**2)*prms['ionic_strength']*(1e3)*na/(prms['dielectric_water']*eps_0*kb*prms['temperature']*1e20))
    prms['cutoff'] = 5/prms['kappa']
    prms['initial_box'] = 4*prms['cutoff'] # initial box adjusted by TabulateTwoRigidBody3D

    fstio.run_simulations(params=prms,
                          sim_job_dependent_params=None,
                          #sim_job_dependent_params=sim_job_dependent_params,
                          write_feasst_script=write_feasst_script,
                          post_process=post_process,
                          queue_function=fstio.slurm_single_job,
                          args=args)
