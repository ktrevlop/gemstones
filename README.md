# gemstones
GEnerative Multihazard Simulation for Time-histories Of Nonlinear Earthquake-flood Sequences

This repository contains the code and data associated with our paper:

Trevlopoulos K, Gehl P, Negulescu C. Interpretable damage state-dependent fragility models for multi-hazard interactions based on Bayesian modeling and causal inference. Structural Safety 2026:102713. https://doi.org/10.1016/j.strusafe.2026.102713.

Please cite it if you use anything in this repository.

The protocol implemented here is described in the article: <<DOI of the MethodsX article, added at publication>>.

The ground-motion records are not included. They are downloaded from the Engineering Strong Motion Database (ESM) [1, 5] with `esm_gm_download.py` (see Usage). Each waveform is distributed under the licence assigned to it by its data provider (the `data_license` attribute of each downloaded file). When using the records, cite ESM [5] and acknowledge the networks that provided the data, following the FDSN citation policy (https://www.fdsn.org/networks/citation/); each record carries the citation of its network.

The files in the folders *multi_part_gm* and *output_multi_part* are not included and may be downloaded from the Cupidon repositories [2] and [3], respectively.


## Requirements

Python 3.12 with the packages listed in `requirements.txt` (the versions the scripts were tested with, on Windows):

```
pip install -r requirements.txt
```

- OpenSeesPy 3.7.0.4 is the version used for the results in [4]. Results may differ with other versions of OpenSeesPy.
- `requirements.txt` also pins the package that contains the OpenSees library for Windows (`openseespywin`) and Linux (`openseespylinux`). OpenSeesPy 3.7.0.4 is not available for macOS.

## Usage

All scripts are run from any folder; paths are resolved relative to the repository folder.

1. `esm_gm_download.py`: downloads from the Engineering Strong Motion Database the ground-motion records listed in `flatFile.csv` into `data_store/gm_data_ACC_VEL_DIS_SA_SD/` (`record_<n>.hdf`, where `n` is the row of the record in `flatFile.csv`, counting from 0), and the weak ground motion (station IV.MDAR, event INT-20211018_0000182) into `data_store/weak_gm/weak_gm_1.h5`. Files that already exist are not downloaded again, and records that the database does not provide are reported and skipped.
   - In October 2026, the records in rows 0, 3, 13, 18, 19, 23, 39 and 41 of `flatFile.csv` were not provided by the database with the processing used here. `multi_part_time_hist.py` uses the records that have been downloaded, so new time-histories can be generated without them; the time-histories in [2] were generated with all 294 records.
   - The database may update the processing of its records. The records downloaded in October 2026 differ slightly from those downloaded in May 2023 and used for [2] (e.g., in length or by small amounts in amplitude), so time-histories generated with newly downloaded records differ from those in [2].
2. `multi_part_time_hist.py`: assembles the multi-part earthquake/flood loading time-histories in `data_store/multi_part_gm/` and registers them in `data_store/composite_time_history_assembly.csv`. The number of sequences may be given as an argument, e.g., `python multi_part_time_hist.py 10`; without an argument, 10,000 sequences are generated. Flood loads are computed with `flood_forces.py`. The random sampling uses a fixed seed (`random_seed`), so the generated time-histories are reproducible. The time-histories in the Cupidon dataset [2] were generated without a seed and cannot be reproduced exactly; their assembly is registered in the file `data_store/composite_time_history_assembly.csv` distributed with this repository, which the script does not overwrite (move or rename it before generating new time-histories).
3. `multi_part_simulations.py`: runs the nonlinear time-history simulations with the building model in `CR_LFINF_CDM_11_HEX_2.py` and writes the results to `data_store/output_multi_part/`. It requires the hysteretic parameters `CR_LFINF_CDM_11_HEX_2_hysteretic_parameters.csv` and `CR_LFINF_CDM_11_HEX_2_hyst_par_diag.csv`, and the elements for the flood loads `elements_for_flood_loads.csv`, in the repository folder.
   - The simulations are run in parallel. The number of parallel processes may be given as an argument, e.g., `python multi_part_simulations.py 8`. Without an argument, all the CPUs except one are used.
   - The convergence of each simulation is registered in `convergence.csv` in the results folder: `failed_step` is the time-step where the analysis did not converge, or -1 if it converged at all the time-steps. The response after a failed time-step is set to NaN.
   - `run_multi_part_simulations.cmd` is an example job script for a cluster with the SLURM workload manager; it passes the number of CPUs of the job (`$SLURM_CPUS_PER_TASK`) to `multi_part_simulations.py`. Adapt the module, environment, folder and e-mail lines to your cluster.

## Quick start

The following runs 10 loading sequences end to end, from the repository folder:

```
pip install -r requirements.txt
python esm_gm_download.py
mv data_store/composite_time_history_assembly.csv data_store/composite_time_history_assembly_dataset_2.csv
python multi_part_time_hist.py 10
python multi_part_simulations.py 8
```

- `esm_gm_download.py` downloads about 290 MB of records; in October 2026 this took about 12 minutes. Files that already exist are not downloaded again.
- The distributed assembly table of the dataset [2] is renamed first, because `multi_part_time_hist.py` does not overwrite it (on Windows, use `ren` or move the file by hand).
- On a workstation with 8 cores (16 threads), with 8 parallel processes, generating the 10 sequences took about 3 s and the 10 simulations about 35 s. The loadings take about 6 MB in `data_store/multi_part_gm/` and the results about 30 MB in `data_store/output_multi_part/`. The 10,000 sequences of the dataset [2] take about 4 GB of loadings, and their simulations took about 6 h.

## Tests

The unit tests use the `unittest` module of the Python standard library. Run them from the repository folder:

```
python -m unittest discover -s tests
```

- `tests/test_flood_forces.py` compares the forces of `flood_forces.coord_plus_f` with hand calculations: the hydrostatic resultant ½·γ·k·h², the resultant for an inundation depth above the roof, and the drag resultant for known ratios B/h.
- `tests/test_time_hist_assembly.py` runs `multi_part_time_hist.py` twice for 3 sequences in temporary folders and checks the lengths of the time-histories against the assembly table, the zero displacement at the start and the end of each part, and that the two runs give identical files. These tests need the downloaded records and are skipped without them. They do not write in `data_store/`.

## Flood loads

`flood_forces.coord_plus_f` computes the horizontal flood forces at 5 points per storey along a column, following Baiguera et al. (2022) (https://doi.org/10.1061/(ASCE)ST.1943-541X.0003256):

- Hydrostatic force: the hydrostatic stress γ·(h − y), with γ the specific weight of the fluid (`rho_w` times the factor `k_s` = 1.1 for suspended solids), integrated over the wetted part of the tributary height of each point. The sum of the forces is ½·γ·h² up to the height of the building.
- Hydrodynamic drag: the stress ½·(γ/g)·C_d·C_cx·v², uniform over the inundation depth, times the wetted part of the tributary height of each point. C_d depends on the ratio of the building width `B` to the inundation depth.

`flood_forces_parab.coord_plus_f` computes the same forces with a parabolic profile of the flow velocity over the inundation depth, v·(2·y/h − (y/h)²), following Jalayer et al. (2016) (https://doi.org/10.1016/j.engstruct.2015.10.007); to use it, replace `import flood_forces` with `import flood_forces_parab as flood_forces` in `multi_part_time_hist.py`.

The forces are per metre of building width (kN/m). In `CR_LFINF_CDM_11_HEX_2.nl_thist_sim` they are multiplied by the width of influence of the column (`width_of_influence_m` in `elements_for_flood_loads.csv`) and applied as point loads on the elements of the column listed in that file. With the elements listed in `elements_for_flood_loads.csv` (the column at x = 0), the flood loads act on that column only and in the positive x direction.

## Versions

The version of the code described in the MethodsX article is the release v1.0 of https://github.com/ktrevlop/gemstones.

The datasets [2] and [3] and the results in [4] were produced with an earlier version of the code; with OpenSeesPy 3.7.0.4, the current version produces different flood loads, which do not affect the conclusions of [4].

## Use of AI

Most of the code has been written by a human. AI tools have been used to debug and edit the code, and to generate parts of it.

## References

1. L. Luzi, R. Puglia, E. Russo, M. D’Amico, C. Felicetta, F. Pacor, G. Lanzano, U. Çeken, J. Clinton, G. Costa, L. Duni, E. Farzanegan, P. Gueguen, C. Ionescu, I. Kalogeras, H. Özener, D. Pesaresi, R. Sleeman, A. Strollo, M. Zare, The Engineering Strong‐Motion Database: A Platform to Access Pan‐European Accelerometric Data, Seismological Research Letters 87 (2016) 987–997. https://doi.org/10.1785/0220150278.

2. K. Trevlopoulos, P. Gehl, C. Negulescu, Multi-part loadings (earthquake/flood) as part of the Horizon Europe project MEDiate (2026). Dataset. BRGM - French Geological Survey, F-45060 Orléans, France. https://doi.org/10.18144/2c035cba-3cb4-42bb-bf7f-a0f04826bbc2.

3. K. Trevlopoulos, P. Gehl, C. Negulescu, Node displacements and base reactions produced as part of the Mediate project(2026).  Dataset. BRGM - French Geological Survey, F-45060 Orléans, France. https://doi.org/10.18144/a1594c56-4b71-416a-8e00-9fc457ddd8f6.

4. K. Trevlopoulos, P. Gehl, C. Negulescu, Interpretable damage state-dependent fragility models for multi-hazard interactions based on Bayesian modeling and causal inference, Structural Safety (2026) 102713. https://doi.org/10.1016/j.strusafe.2026.102713.

5. L. Luzi, G. Lanzano, C. Felicetta, M.C. D'Amico, E. Russo, S. Sgobba, F. Pacor, ORFEUS Working Group 5, Engineering Strong Motion Database (ESM) (Version 2.0), Istituto Nazionale di Geofisica e Vulcanologia (INGV) (2020). https://doi.org/10.13127/ESM.2.