# -*- coding: utf-8 -*-
"""
K. Trevlopoulos
May 2023

This file runs simulations of the response of a reinforced concrete building
model under a set of excitations.

The simulations are run in parallel. The number of parallel processes may be
given as a command-line argument, e.g.:
    python multi_part_simulations.py 8
Without an argument, all the CPUs except one are used.

"""

import os
import sys
import glob
import multiprocessing as mp
import pandas as pd
import numpy as np
import CR_LFINF_CDM_11_HEX_2

# All the paths below are relative to the folder containing this script
os.chdir(os.path.dirname(os.path.abspath(__file__)))

# %% Input

# Enter the path to the multi-part loadings created by multi_part_time_hist.py:
# comp_thist_<n>.parquet (ground displacement, one row per time-step),
# comp_flood_loads_<n>.parquet and flood_loads_coordinates.csv.
# The time-step must be constant.
ground_motions_path = './data_store/multi_part_gm/'
time_step = 0.005
# Enter the folder where the results will be written
path_2_results = './data_store/output_multi_part/'
# Enter the hysteretic parameters
h_param=pd.read_csv('CR_LFINF_CDM_11_HEX_2_hysteretic_parameters.csv')
h_param_diag=pd.read_csv('CR_LFINF_CDM_11_HEX_2_hyst_par_diag.csv')
# Enter the filename for the elements for the flood loads
elements_4_flood_f = pd.read_csv('./elements_for_flood_loads.csv')
# The coordinates of the flood loads
flood_forces_coord = pd.read_csv(
    ground_motions_path + 'flood_loads_coordinates.csv')


# %% The simulations

def run_simulation(j):
    '''
    This function runs the j-th simulation, writes its results to disk, and
    returns the index of the time-step where the analysis did not converge
    (-1 if it converged at all the time-steps).
    '''

    # Read the ground motion
    gm_path = ground_motions_path + 'comp_thist_'+str(j)+'.parquet'
    gm_input=pd.read_parquet( gm_path )

    # Read the flood forces
    flood_f_path = ground_motions_path + 'comp_flood_loads_'+str(j)+'.parquet'
    flood_forces = pd.read_parquet( flood_f_path )

    d_x, d_y, a_x, a_y, f_sec, d_sec, reac_x, failed_step =\
        CR_LFINF_CDM_11_HEX_2.nl_thist_sim( gm_input, time_step,
                               h_param, h_param_diag,\
                                   flood_forces, flood_forces_coord,\
                                       elements_4_flood_f)

    # Write to file a subset of d_x to save space.
    # This subset contains the displacements of nodes 1-5.
    d_x_subset = d_x.iloc[:,:5]
    d_x_subset.to_parquet(path_2_results+'gm_'+str(j)+'_disp_x.parquet',
                          engine='fastparquet', compression='gzip')

    reac_x.to_parquet(path_2_results+'gm_'+str(j)+'_reac_x.parquet',
                          engine='fastparquet', compression='gzip')

    return failed_step


if __name__ == '__main__':
    mp.freeze_support()

    # The number of parallel processes
    if len(sys.argv) > 1:
        n_cpu = int(sys.argv[1])
    else:
        # Do not use all the CPUs, e.g., when running on a PC
        n_cpu = max(1, mp.cpu_count() - 1)

    os.makedirs(path_2_results, exist_ok=True)

    # The number of ground motions
    n_ground_motions = len(
        glob.glob(ground_motions_path+'comp_thist_*.parquet') )

    print('Running', n_ground_motions, 'simulations with', n_cpu,
          'parallel processes ...')

    with mp.Pool(processes = n_cpu) as pool:
        failed_steps = pool.map(run_simulation, np.arange(n_ground_motions))

    # Register the time-step where each analysis did not converge
    # (-1 if it converged at all the time-steps)
    convergence = pd.DataFrame({'simulation': np.arange(n_ground_motions),
                                'failed_step': failed_steps})
    convergence.to_csv(path_2_results + 'convergence.csv', index=False)

    print('Simulations complete.', int((convergence['failed_step'] >= 0).sum()),
          'of', n_ground_motions, 'did not converge (see convergence.csv).')
