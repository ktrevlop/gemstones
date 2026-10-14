# -*- coding: utf-8 -*-
"""
K. Trevlopoulos
May 2023

This script downloads HDF5 / pyasdf files (.hdf) from the Engineering Strong
Motion Database (https://esm-db.eu) which contain records at stations based on
a flatfile created using the following web page:
https://esm-db.eu/#/waveform/search

It also downloads the weak ground motion used in the multi-part loadings.

"""

import os
import pandas as pd
import requests

# All the paths below are relative to the folder containing this script
os.chdir(os.path.dirname(os.path.abspath(__file__)))



# Enter the name of the flatfile of the selected ground motions
flat_file = pd.read_csv('./flatFile.csv',
                        dtype = {'station_code': str})
# This file was created on 10.05.2023 with the following criteria:
# Magnitude > 6
# PGA [cm/s^2] > 1
# Epicentral distance <= 30

# Enter the directory where the ground motion data will be downloaded
gm_data_dir = "./data_store/gm_data_ACC_VEL_DIS_SA_SD/"
os.makedirs(gm_data_dir, exist_ok=True)

# The weak ground motion (station IV.MDAR, event INT-20211018_0000182)
weak_gm_path = "./data_store/weak_gm/weak_gm_1.h5"
weak_gm_url = "https://esm-db.eu/esmws/eventdata/1/query?" +\
    "eventid=INT-20211018_0000182&network=IV&station=MDAR" +\
    "&data-type=ACC,VEL,DIS,SA,SD&add-auxiliary-data=True&add-xml=True"


def download(url_request, file_name):
    '''
    Downloads the file for url_request and writes it to file_name.
    Returns True if the file was downloaded.
    '''
    get_response = requests.get(url_request)
    # Do not write a file if the record is not available, e.g., HTTP 204
    # (no content) when the requested processing is no longer distributed
    if get_response.status_code != 200 or len(get_response.content) == 0:
        print('Not downloaded: HTTP', get_response.status_code, url_request)
        return False
    with open(file_name, 'wb') as fd:
        fd.write(get_response.content)
    return True



# The number of the (3D) ground motion records
n_rec = flat_file.shape[0]
# The number of records that could not be downloaded
n_failed = 0

for j in range(n_rec):
    
    # Url request examples:
    # url = "https://esm-db.eu/esmws/eventdata/1/query?eventid=INT-20230206_0000008&station=2703"
    # url = https://esm-db.eu/esmws/eventdata/1/query?eventid=IT-2012-0008,IT-2012-0009&station=M??&processing-type=CV,MP&data-type=ACC,DIS,SA,SD&add-xml=True&add-auxiliary-data=True
    # For more see:
    # https://esm-db.eu/esmws/eventdata/1/query-options.html
    
    # Parts of the url request
    part_1 = "https://esm-db.eu/esmws/eventdata/1/query?"
    part_2 = 'eventid=' + flat_file.loc[j,'event_id']
    part_3 = '&station=' + flat_file.loc[j,'station_code']
    part_4 = '&data-type=ACC,VEL,DIS,SA,SD'
    part_5 = '&add-auxiliary-data=True'
    part_6 = '&add-xml=True'
    
    # The url request
    url_request = part_1 + part_2 + part_3 + part_4 + part_5 + part_6

    # The file name for the j-th record
    rec_file_name = gm_data_dir + 'record_' + str(j) + '.hdf'

    # Do not download again the records that have already been downloaded
    if os.path.exists(rec_file_name):
        continue

    if not download(url_request, rec_file_name):
        print('Record', j, 'was not downloaded.')
        n_failed += 1

print('Data download complete.', n_failed, 'of', n_rec,
      'records could not be downloaded.')

# The weak ground motion
if not os.path.exists(weak_gm_path):
    os.makedirs(os.path.dirname(weak_gm_path), exist_ok=True)
    if download(weak_gm_url, weak_gm_path):
        print('Weak ground motion downloaded.')
    else:
        print('The weak ground motion could not be downloaded.')
