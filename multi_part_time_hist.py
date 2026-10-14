# -*- coding: utf-8 -*-
"""
K. Trevlopoulos
May 2023

This script creates multi-part excitation time-histories, which are
subsequently used in simulations of the response of building models.

The excitations consist of 4 parts:
    - Parts 1 & 3: a strong ground motion chosen at random from a pool of
      records, or a flood loading
    - Parts 2 & 4: a weak ground motion
Parts 2 & 4 use a weak ground motion which does not cause inelastic
structural response. This should allow the identification of the first
eigenperiod of the structure.

"""

import os
import sys
import pandas as pd
import numpy as np
import h5py
import glob
import scipy
import flood_forces

# All the paths below are relative to the folder containing this script
os.chdir(os.path.dirname(os.path.abspath(__file__)))


def find_dis_trace(f, component, gm_path):
    '''
    This function returns the path, in an open hdf file f downloaded from
    https://esm-db.eu, of the displacement waveform trace of a component,
    e.g., component = 'HNE'.
    There should be one record per hdf file containing multiple waveform
    traces, and one displacement trace per component.
    '''
    # The station of the record
    station = list( f['Waveforms'].keys() )[0]
    # The displacement traces of the component
    keys = [ m for m in f['Waveforms/' + station].keys()
             if m.find(component) >=0 and m.find('dis') >=0 ]
    if len(keys) != 1:
        raise KeyError(str(len(keys)) + ' displacement traces for component '
                       + component + ' in ' + gm_path + ' (expected 1)')
    return 'Waveforms/' + station + '/' + keys[0]


# %% Input

# Enter the folder with the files containing the strong ground motions.
# Put in the following folder only the files for the strong ground motions.
# This is the pool of files from which the strong ground motions are randomly
# chosen.
# They should be hdf5 files downloaded from https://esm-db.eu.
ground_motions_path = './data_store/gm_data_ACC_VEL_DIS_SA_SD/'

# The numbers of the records that have been downloaded (record_<n>.hdf, where
# n is the row of the record in the flatfile). Records that could not be
# downloaded are not included in the pool.
available_gm = sorted(
    int( os.path.basename(m)[len('record_'):-len('.hdf')] )
    for m in glob.glob(ground_motions_path+'record_*.hdf') )
# The number of ground motions in the pool
n_original_gm = len(available_gm)
if n_original_gm == 0:
    raise FileNotFoundError('No ground motion records in ' +
        ground_motions_path + '. Download them with esm_gm_download.py.')

# Enter the path of the weak ground motion
weak_gm_path = './data_store/weak_gm/weak_gm_1.h5'
# Enter the component of the weak ground motion (instrument and channel code)
weak_gm_component = 'HNE'
if not os.path.exists(weak_gm_path):
    raise FileNotFoundError(weak_gm_path + ' not found. Download it with '
                            'esm_gm_download.py.')


# Enter the name of the flatfile of the selected ground motions
flat_file = pd.read_csv('./flatFile.csv')
# This file was created on 10.05.2023 with the following criteria:
# Magnitude > 6
# PGA [cm/s^2] > 1
# Epicentral distance <= 30

# The time-step in the database is fixed
dt = 0.005

# Enter the number of simulations/ground motions to be created.
# It may be given as an argument, e.g., for a quick test with 10:
#     python multi_part_time_hist.py 10
# Without an argument, 10,000 are created, as for the dataset [2].
if len(sys.argv) > 1:
    n_simulations = int( sys.argv[1] )
else:
    n_simulations = int(1e4)
# The folder where the files for the multi-part time histories will be written
multi_part_gm_path = './data_store/multi_part_gm/'
os.makedirs(multi_part_gm_path, exist_ok=True)
# The file registering the assembly of the composite time-histories
thist_assembly_path = './data_store/composite_time_history_assembly.csv'
# Do not overwrite the assembly of the time-histories in the Cupidon
# dataset [2], which is distributed with this repository
if os.path.exists(thist_assembly_path):
    raise FileExistsError(thist_assembly_path + ' exists. Move or rename it '
                          'before generating new time-histories.')


# Minimum and maximum inundation depth (m)
inund_depth_min = 0
inund_depth_max = 20
# Minimum and maximum flow velocity (m/s)
flow_vel_min = 0
flow_vel_max = 10

# The heights of the storeys used to calculate the flood loads
floor_heights = np.array([4.5, 3.0])


# The types of loading
load_types = ['strong_gm', 'flood']

# The number of parts for each composite-time history.
# Here it is fixed (2).
n_parts_per_thist = pd.DataFrame(range(n_simulations), columns=['simulation_n'])
# Multiply by 2 the number of parts. After each loading there is a weak ground
# motion in order to obtain the period elongation
n_parts_per_thist['n_parts'] = int(2) * 2


# A dataframe registering the ground motion combinations
thist_assembly = pd.DataFrame(
    [int(-1)] * int(sum(n_parts_per_thist['n_parts'])),
                               columns=['simulation'])
thist_assembly['part_number'] = int(-1)
thist_assembly['load_type'] = 'to_be_defined'
thist_assembly['n_of_gm'] = int(-1)
thist_assembly['file_name'] = 'none'
thist_assembly['gm_component'] = 'none'
thist_assembly['gm_time_step'] = float(-1)
thist_assembly['time_steps'] = int(-1)
thist_assembly['step_start'] = int(-1)
thist_assembly['step_end'] = int(-1)
thist_assembly['duration'] = float(-1)
thist_assembly['time_start'] = float(-1)
thist_assembly['time_end'] = float(-1)
thist_assembly['flag'] = 'none'

thist_assembly['inundation_depth_m'] = float(-1)
thist_assembly['flow_velocity_mps'] = float(-1)

# The generator for all the random sampling in this script. The seed makes
# the generated time-histories reproducible.
# Note: the time-histories in the Cupidon dataset [2] were generated without
# a seed, so they cannot be reproduced exactly with this script.
random_seed = 20230803
rng1 = np.random.default_rng(random_seed)

# Column names for the dataframe for the flood loads
# Calculate some dummy flood forces just to get the number of the forces
rho_water = 10
f_coord, f_flood = flood_forces.coord_plus_f(5.0, 1.0, rho_water, floor_heights)
# The number of forces
n_flood_f = f_coord.shape[0]
flood_loads_col_names = []
for j in range(n_flood_f):
    flood_loads_col_names.append('Force_'+str(j))



# %% Assembly of the time-history

counter = 0
# j: counter for the composite time history/simulation
for j in range(n_simulations):
    # k: counter for the part of the composite time history
    for k in range( n_parts_per_thist.loc[j,'n_parts'] ):
        
        thist_assembly.loc[ counter,'simulation'] = j
        thist_assembly.loc[ counter,'part_number'] = k

        
        # Define the type of load during this part
        # Pick randomly one of the load types in "load_types"
        thist_assembly.loc[ counter,'load_type'] =\
            load_types[rng1.integers(0, len(load_types))]
        # At odd time history parts (1,3 etc., counting from 0) there is
        # a weak ground motion  
        if k%2 != 0: thist_assembly.loc[ counter,'load_type'] = 'weak_gm'    


            
        if thist_assembly.loc[ counter,'load_type'] == 'weak_gm':
            # Flag/number of ground motion in case of the weak ground motion
            thist_assembly.loc[ counter,'n_of_gm'] = -2
            thist_assembly.loc[ counter, 'load_type'] = 'weak_gm'
            thist_assembly.loc[ counter, 'gm_component' ] = weak_gm_component
            gm_path = weak_gm_path
            
        elif thist_assembly.loc[ counter,'load_type'] == 'strong_gm':
            n_gm = available_gm[ rng1.integers(0, n_original_gm) ]
            thist_assembly.loc[ counter,'n_of_gm'] = n_gm
            # Read the ground motion file
            gm_path = ground_motions_path + 'record_' + str(n_gm) + '.hdf'



        if thist_assembly.loc[ counter,'load_type'] == 'strong_gm' or\
            thist_assembly.loc[ counter,'load_type'] == 'weak_gm':
            
            thist_assembly.loc[counter, 'file_name'] = gm_path
            
            # Read the file containing the ground motion data
            with h5py.File(gm_path, "r") as f:

                if thist_assembly.loc[ counter,'load_type'] == 'strong_gm':
                    # Pick randomly one of the two horizontal components
                    if rng1.integers(0, 2) == 0:
                        hor_comp = flat_file.loc[n_gm, 'U_channel_code']
                    else:
                        hor_comp = flat_file.loc[n_gm, 'V_channel_code']

                    # Look for this string in the keys of the datasets in the hdf file
                    hor_comp_str = flat_file.loc[n_gm, 'instrument_type_code'] + hor_comp
                    thist_assembly.loc[ counter, 'gm_component' ] = hor_comp_str

                # The displacement trace of the selected component
                trace_path = find_dis_trace( f,
                    thist_assembly.loc[ counter, 'gm_component' ], gm_path )

                time_hist = f[ trace_path ][:]
                
                # The time-step of the selected waveform trace. See
                # https://asdf-definition.readthedocs.io/en/latest/waveforms.html
                time_step = 1 / f[ trace_path ].attrs['sampling_rate']
            
            # The composite time-history has a fixed time-step
            if abs(time_step - dt) > 1e-9:
                raise ValueError('The time-step of ' + trace_path + ' in ' +
                                 gm_path + ' is ' + str(time_step) +
                                 ' s instead of ' + str(dt) + ' s.')
            thist_assembly.loc[ counter, 'gm_time_step' ] = round(time_step,3)
            
            # Number of time-steps in this part
            thist_assembly.loc[counter, 'time_steps'] = time_hist.size
            # Duration of this part
            thist_assembly.loc[counter, 'duration'] = (time_hist.size-1) * dt
            
            
        # The part for a flood loading has a duration of 20 s during which
        # loads are applied and removed with a triangular ramp
        elif thist_assembly.loc[ counter,'load_type'] == 'flood':
            # There is a ground motion time-step,
            # because during flood loading there is
            # a ground motion excitation, which is a constant flat zero.
            thist_assembly.loc[ counter, 'gm_time_step' ] = dt
            thist_assembly.loc[counter, 'duration'] = 20.0
            thist_assembly.loc[counter, 'time_steps'] =\
                int( thist_assembly.loc[counter, 'duration'] / dt )
        
            thist_assembly.loc[ counter,'inundation_depth_m'] = rng1.random()*\
                (inund_depth_max-inund_depth_min) + inund_depth_min
            thist_assembly.loc[ counter,'flow_velocity_mps'] = rng1.random()*\
                (flow_vel_max-flow_vel_min) + flow_vel_min



        # Start and end time, and duration of each part
        # For the first part
        if k == 0:
            thist_assembly.loc[counter, 'step_start'] = int(0)
            thist_assembly.loc[counter, 'step_end'] =\
                thist_assembly.loc[counter, 'time_steps']
            thist_assembly.loc[counter, 'time_start'] = float(0)
        # For the following parts
        else:
            thist_assembly.loc[counter, 'step_start'] =\
                thist_assembly.loc[counter-1, 'step_end']
            thist_assembly.loc[counter, 'step_end'] =\
                thist_assembly.loc[counter, 'step_start'] +\
                    thist_assembly.loc[counter, 'time_steps']
            thist_assembly.loc[counter, 'time_start'] =\
                thist_assembly.loc[counter-1, 'time_end']
        
        thist_assembly.loc[counter, 'time_end'] =\
            thist_assembly.loc[counter, 'time_start'] +\
                thist_assembly.loc[counter, 'duration']      
        
        counter+=1
        # End of the for loop


# Write to file the dataframe for the assembly of the composite time history
thist_assembly.to_csv(thist_assembly_path)



# %% Creation of the files containing the time-histories

# j: counter for the composite time history/simulation
for j in range(n_simulations):
    # The corresponding subset of thist_assembly
    thist_assembly_subset = thist_assembly[ thist_assembly['simulation']==j ]
    thist_assembly_subset.reset_index(inplace=True)
    # The vector for the composite time history     
    # The number of time-steps
    n_steps = thist_assembly_subset.loc[:, 'step_end'].iloc[-1]
    
    # The dataframe for the displacement time-history (m)
    comp_thist = pd.DataFrame( data=np.zeros([n_steps,1]),
                     columns=['displacement_m'] )
    
    # The dataframe for the composite time-histories of the flood loads
    comp_flood_loads = pd.DataFrame( data=np.zeros([n_steps,n_flood_f]),
                     columns=flood_loads_col_names )



    # Number of parts in the composite time-history
    n_parts = thist_assembly_subset.shape[0]
    
    # k: counter for the part of the composite time history
    for k in range( n_parts ):
        
        
        if thist_assembly_subset.loc[k,'load_type'] == 'strong_gm' or\
            thist_assembly_subset.loc[k,'load_type'] == 'weak_gm':
                
            gm_path = thist_assembly_subset.loc[k, 'file_name']
                    
            # Read the file containing the ground motion data
            with h5py.File(gm_path, "r") as f:
                # The displacement trace of the selected component
                trace_path = find_dis_trace( f,
                    thist_assembly_subset.loc[k, 'gm_component'], gm_path )
                time_hist = f[ trace_path ][:]
            
            flood_loads = np.zeros([time_hist.shape[0],\
                                    comp_flood_loads.shape[1]])
                    
            # Convert from cm to m
            time_hist *= 0.01
        
        elif thist_assembly_subset.loc[k,'load_type'] == 'flood':
            time_hist = np.zeros( thist_assembly_subset.loc[k,'time_steps'] )
            flood_loads = np.zeros([time_hist.shape[0],\
                                    comp_flood_loads.shape[1]])
            # The flood loads
            f_coord, f_flood = flood_forces.coord_plus_f(\
                 thist_assembly_subset.loc[k,'inundation_depth_m'],\
                     thist_assembly_subset.loc[k,'flow_velocity_mps'],\
                         rho_water, floor_heights)
            # The time-histories of the flood loads in this part
            for m in range(n_flood_f):
                flood_loads[:,m] = f_flood[m] *\
                    scipy.signal.windows.triang(time_hist.shape[0])
        
        
        
        step_start = thist_assembly_subset.loc[k, 'step_start']
        step_end = thist_assembly_subset.loc[k, 'step_end']
        # Apply a Tukey window to make sure all parts start and end with zero
        comp_thist.loc[step_start:(step_end-1), 'displacement_m'] =\
            time_hist * scipy.signal.windows.tukey(
                    time_hist.shape[0], alpha=0.02, sym=True )
        
        comp_flood_loads.iloc[step_start:(step_end), :] = flood_loads
    
    
    # Write the composite time-history of the ground motion to disk
    comp_thist.to_parquet(
        multi_part_gm_path + 'comp_thist_' + str(j) + '.parquet' )
    # Write to disk the composite time-history of the flood loads
    comp_flood_loads.to_parquet(
        multi_part_gm_path + 'comp_flood_loads_' + str(j) + '.parquet' )


# Export the coordinates of the flood loads (distance from the base of the
# building)
f_coord = pd.DataFrame(f_coord, columns=['y_m'])
f_coord.to_csv(multi_part_gm_path+'flood_loads_coordinates.csv', index=False)



# %% Checks

thist_assembly = pd.read_csv(thist_assembly_path,
                             index_col=0)

error_counter = 0
for j in range(n_simulations):
    comp_thist = pd.read_parquet(multi_part_gm_path + 'comp_thist_' + str(j) + '.parquet')
    length_thist = comp_thist.shape[0]
    
    # The corresponding subset of thist_assembly
    thist_assembly_subset = thist_assembly[ thist_assembly['simulation']==j ]
    steps_assembly = thist_assembly_subset.loc[:,'step_end'].iloc[-1]
    
    if length_thist != steps_assembly:
        print(j)
        error_counter += 1

print('Number of time-histories whose length does not match the assembly:', error_counter)

