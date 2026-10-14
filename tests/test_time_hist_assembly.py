# -*- coding: utf-8 -*-
"""
Tests of the assembly of the multi-part time-histories by
multi_part_time_hist.py

The script is run twice for 3 sequences, in two temporary copies of the
repository (so nothing is written in data_store/ of the repository), and:
    - the length of each time-history equals the last step_end of its
      sequence in the assembly table, and each part has time_steps steps;
    - the displacement is zero at the first and the last step of each part;
    - the two runs give identical time-histories and assembly tables (the
      random sampling uses a fixed seed).
The ground-motion records must have been downloaded with esm_gm_download.py;
otherwise the tests are skipped.

Run from the repository folder:
    python -m unittest discover -s tests
"""

import os
import sys
import shutil
import tempfile
import subprocess
import unittest
import numpy as np
import pandas as pd

# The repository folder
repo_path = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
records_path = os.path.join(repo_path, 'data_store', 'gm_data_ACC_VEL_DIS_SA_SD')
weak_gm_path = os.path.join(repo_path, 'data_store', 'weak_gm', 'weak_gm_1.h5')
records_available = os.path.isdir(records_path) and\
    len( [m for m in os.listdir(records_path) if m.endswith('.hdf')] ) > 0 and\
    os.path.exists(weak_gm_path)

# The number of sequences generated in the test
n_sequences = 3


def run_in_copy(work_dir):
    '''
    Copies the scripts, the flatfile and the downloaded records to work_dir,
    runs multi_part_time_hist.py there for n_sequences sequences, and returns
    the path of the copy.
    '''
    copy_path = os.path.join(work_dir, 'repository')
    os.makedirs(os.path.join(copy_path, 'data_store'))
    for f in ['multi_part_time_hist.py', 'flood_forces.py', 'flatFile.csv']:
        shutil.copy(os.path.join(repo_path, f), copy_path)
    shutil.copytree(records_path, os.path.join(copy_path, 'data_store',
                                               'gm_data_ACC_VEL_DIS_SA_SD'))
    shutil.copytree(os.path.dirname(weak_gm_path),
                    os.path.join(copy_path, 'data_store', 'weak_gm'))
    subprocess.run([sys.executable,
                    os.path.join(copy_path, 'multi_part_time_hist.py'),
                    str(n_sequences)], check=True, capture_output=True)
    return copy_path


@unittest.skipUnless(records_available, 'the ground-motion records have not '
                     'been downloaded (run esm_gm_download.py)')
class TestTimeHistAssembly(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.run_1 = run_in_copy(os.path.join(cls.tmp, 'run_1'))
        cls.run_2 = run_in_copy(os.path.join(cls.tmp, 'run_2'))
        cls.assembly = pd.read_csv(os.path.join(cls.run_1, 'data_store',
            'composite_time_history_assembly.csv'), index_col=0)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def read_thist(self, copy_path, j):
        return pd.read_parquet( os.path.join(copy_path, 'data_store',
            'multi_part_gm', 'comp_thist_' + str(j) + '.parquet') )

    def test_number_of_sequences(self):
        self.assertEqual( self.assembly['simulation'].nunique(), n_sequences )
        # 4 parts per sequence; parts 2 and 4 are the weak ground motion
        self.assertTrue( (self.assembly.groupby('simulation').size() == 4)
                        .all() )
        self.assertTrue( (self.assembly.loc[
            self.assembly['part_number'] % 2 == 1, 'load_type'] == 'weak_gm')
            .all() )

    def test_lengths(self):
        for j in range(n_sequences):
            parts = self.assembly[ self.assembly['simulation'] == j ]
            thist = self.read_thist(self.run_1, j)
            self.assertEqual( thist.shape[0], parts['step_end'].iloc[-1] )
            np.testing.assert_array_equal(
                parts['step_end'] - parts['step_start'], parts['time_steps'] )

    def test_zero_displacement_at_the_ends_of_the_parts(self):
        for j in range(n_sequences):
            parts = self.assembly[ self.assembly['simulation'] == j ]
            disp = self.read_thist(self.run_1, j)['displacement_m'].values
            for _, part in parts.iterrows():
                self.assertEqual( disp[ part['step_start'] ], 0.0 )
                self.assertEqual( disp[ part['step_end'] - 1 ], 0.0 )

    def test_seed_reproducibility(self):
        assembly_2 = pd.read_csv(os.path.join(self.run_2, 'data_store',
            'composite_time_history_assembly.csv'), index_col=0)
        # The file names are relative paths, so they are identical too
        pd.testing.assert_frame_equal(self.assembly, assembly_2)
        for j in range(n_sequences):
            for name in ['comp_thist_', 'comp_flood_loads_']:
                f1 = pd.read_parquet( os.path.join(self.run_1, 'data_store',
                    'multi_part_gm', name + str(j) + '.parquet') )
                f2 = pd.read_parquet( os.path.join(self.run_2, 'data_store',
                    'multi_part_gm', name + str(j) + '.parquet') )
                pd.testing.assert_frame_equal(f1, f2)


if __name__ == '__main__':
    unittest.main()
