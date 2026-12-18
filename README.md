# Mutations of the BDNF prodomain

This repository contains scripts for trajectory post-processing, analysis, and plotting scripts for the figures in the BDNF prodomain paper. Raw trajectory files can be found in [this Zenodo](https://zenodo.org/records/22710682). The user does not need to download any trajectories from this Zenodo repository, as this step is done automatically when ./generate_figs.sh is called. See workflow below.

## Requirements

Install separately:

- Conda or Miniconda
- VMD, available from the command line
- Blobulator v1.1.0, following the clone instructions below

Installed through [`environment.yml`](environment.yml):

- Python 3.11
- GROMACS
- NumPy, pandas, Matplotlib, and SciPy
- `zenodo_get`
- `unzip`

## Workflow

### 1. Clone this repository

```bash
git clone git@github.com:BranniganLab/mutations_BDNF_prodomain.git
cd mutations_BDNF_prodomain
```

## Repository organization

```text
analysis/
    VMD and Tcl analysis scripts

plotting/
    Python scripts for generating figures

post_processing/
    Trajectory processing and minimum-distance calculations

environment.yml
    Conda environment specification

workflow_config.sh
    Shared directory paths, analysis parameters, and comparison conditions

generate_figs.sh
    Main script that runs the trajectory processing, analysis, and plotting
```

### 2. Create and activate the Conda environment

```bash
conda env create -f environment.yml
conda activate mutations-bdnf-prodomain
```

### 3. Clone the Blobulator repository

The Blobulator is maintained in a separate repository and is required for the analysis workflow. This workflow uses Blobulator v1.1.0. Clone the [Blobulator](https://github.com/BranniganLab/blobulator) repository separately:

```bash
cd ..
git clone --branch v1.1.0 --single-branch git@github.com:BranniganLab/blobulator.git blobulator-v1.1.0
```

The recommended directory structure is:

```text
GitHub/
├── mutations_BDNF_prodomain/
└── blobulator-v1.1.0/
```

The analysis scripts expect the blobulation script for VMD to be located at:

```text
blobulator-v1.1.0/VMD_scripts/
```

### 4. Generate figures

Generate the figures for the paper:

```bash
cd mutations_BDNF_prodomain/
./generate_figs.sh
```

Note: Downloading and extraction are skipped when all required raw `.gro`, `.tpr`, and `.xtc` files are present and nonempty for the replicas and sequences selected in `workflow_config.sh`. Otherwise, the trajectory archives are downloaded from Zenodo into the repository directory and each ZIP is extracted there. Existing extracted files are kept without overwrite prompts.

Once the trajectories are downloaded and unzipped, process_trajectory.sh is called, which performs trajectory preprocessing, periodic-boundary handling, minimum-distance analysis, periodic image frame filtering, and equilibration-frame removal. The processed trajectories are placed in `trajectories/replica_<replica>/post_processed/` for each selected replica.

Then, run_analysis.sh is called, which performs the VMD/Tcl calculations, including:
- Radius of gyration
- Radius of gyration of blobs
- Blob midpoint calculations
- Blob contact calculations
- Residue side-chain contacts
- State classification
- Odds-ratio calculations

Lastly, run_plotting.sh is called, which reads the generated data files and saves figures in the configured output directory.

## Configuration

`workflow_config.sh` defines the shared directory paths, main analysis parameters, replica and sequence selections, and comparison conditions. It is loaded by `generate_figs.sh` and the processing, analysis, and plotting shell scripts.

Shared settings are defined in `workflow_config.sh`, including:

- Input and output directories
- Sequence names for processing and analysis
- Equilibration time
- Blobulation arguments
- Contact cutoffs
- State names

Plotting scripts use their default sequence selections; `SEQUENCES` in `workflow_config.sh` controls processing and analysis.

Blob indices are resolved from the reference blob assignments during analysis. Residue ranges for individual figures are specified in their plotting commands or scripts. The comparison Python scripts retain the paper's fixed parameter folders and blob mappings; changing the scientific comparison selections requires updating those definitions as well.
