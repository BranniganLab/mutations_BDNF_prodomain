#!/bin/bash
# Shared configuration loaded by generate_figs.sh and each stage script.
# Paths are based on this file's location, independent of the working directory.
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TRAJECTORY_ROOT="$ROOT_DIR/trajectories"
DATA_ROOT="$ROOT_DIR/data"
FIGURE_ROOT="$ROOT_DIR/figures"
ZENODO_DOI="10.5281/zenodo.22710682"
BLOBULATOR_DIR="${BLOBULATOR_DIR:-$ROOT_DIR/../blobulator-v1.1.0}"
BLOB_GUI_DIR="$BLOBULATOR_DIR/VMD_scripts"

# Process trajectories once per replica. V66 must be analyzed first.
REPLICAS="${REPLICAS:-0 9}"
SEQUENCES="${SEQUENCES:-V66 F66 M66 L66 A66 Y66 I66}"
REF_SEQ="V66"
EQUILIBRATION_TIME=8000 # Frames removed after periodic-image filtering
MAX_DIST_BETWEEN_PROTEIN_AND_IMAGE=2.0 # nm

# Main paper figures use only this replica and parameter combination.
MAIN_REPLICA=0
MAIN_L_MIN=4
MAIN_H_STAR=0.37
MAIN_CUTOFF=5.5 # Angstroms
MAIN_BLOBULATION_PARAMETERS="$MAIN_L_MIN $MAIN_H_STAR"
MAIN_PARAMETER_DIR="Lmin${MAIN_L_MIN}_Hstar${MAIN_H_STAR}_original_params"
MAIN_CUTOFF_DIR="cutoff_${MAIN_CUTOFF}A_original_params"
MAIN_PARAMETER_PATH="$MAIN_PARAMETER_DIR/$MAIN_CUTOFF_DIR"

HYDROPHOBICITY_SCALE="Kyte-Doolittle"
MUTATION_RESIDUE=66
MEDIATOR_RESIDUE=95
RESIDUE_CONTACT_CUTOFF=6 # Angstroms
STATE1="VM_MN"
STATE2="MN_NC"
STATE3="VM_NC"

# Only replica 0 runs these comparisons. Other replicas use parameters Lmin=4, H*=0.37, cutoff=5.5A.
# Lmin 5 / Hstar 0.40 is intentionally excluded.
BLOBULATION_PARAMETERS=("$MAIN_BLOBULATION_PARAMETERS" "3 0.33" "3 0.37" "3 0.40" "4 0.33" "4 0.40" "5 0.33" "5 0.37")
BLOB_CONTACT_CUTOFFS=("$MAIN_CUTOFF" 5 6)
