#!/bin/bash
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

source "$SCRIPT_DIR/../workflow_config.sh"

for replica in $REPLICAS; do
  TRAJ_DIR="$TRAJECTORY_ROOT/replica_$replica/raw"
  PROCESSED_TRAJ_DIR="$TRAJECTORY_ROOT/replica_$replica/post_processed"

  for blobulation_parameters in "${BLOBULATION_PARAMETERS[@]}"; do
    read -r l_min h_star <<< "$blobulation_parameters"

    # Replica 9 uses only the main analysis parameters.
    if [[ "$replica" != "$MAIN_REPLICA" && "$blobulation_parameters" != "$MAIN_BLOBULATION_PARAMETERS" ]]; then
      continue
    fi

    blob_contact_cutoffs=("$MAIN_CUTOFF")
    if [[ "$replica" == "$MAIN_REPLICA" && "$blobulation_parameters" == "$MAIN_BLOBULATION_PARAMETERS" ]]; then
      blob_contact_cutoffs=("${BLOB_CONTACT_CUTOFFS[@]}")
    fi

    for blob_contact_cutoff in "${blob_contact_cutoffs[@]}"; do
      if [[ "$blobulation_parameters" == "$MAIN_BLOBULATION_PARAMETERS" ]]; then
        data_dir="$DATA_ROOT/replica_$replica/${MAIN_PARAMETER_DIR}/cutoff_${blob_contact_cutoff}A"
        if [[ "$blob_contact_cutoff" == "$MAIN_CUTOFF" ]]; then
          data_dir="$DATA_ROOT/replica_$replica/$MAIN_PARAMETER_PATH"
        fi
      else
        data_dir="$DATA_ROOT/replica_$replica/Lmin${l_min}_Hstar${h_star}"
      fi

      mkdir -p "$data_dir"

      for SEQ in $SEQUENCES; do
        vmd -dispdev none \
            -e run_analysis.tcl \
            -eofexit \
            -args \
            "$TRAJ_DIR/${SEQ}/${SEQ}.gro" \
            "$PROCESSED_TRAJ_DIR/${SEQ}_wrapped_centered_PIF_del.xtc" \
            "$PROCESSED_TRAJ_DIR/${SEQ}_wrapped_centered_PIF_equil_del.xtc" \
            "$data_dir" \
            "$BLOB_GUI_DIR" \
            "$l_min" \
            "$h_star" \
            "$HYDROPHOBICITY_SCALE" \
            "$MUTATION_RESIDUE" \
            "$MEDIATOR_RESIDUE" \
            "$blob_contact_cutoff" \
            "$STATE1" \
            "$STATE2" \
            "$STATE3" \
            "$RESIDUE_CONTACT_CUTOFF" \
            "$SEQ" \
            "$REF_SEQ"
      done
    done
  done
done
