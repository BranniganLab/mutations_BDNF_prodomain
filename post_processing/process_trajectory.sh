#!/bin/bash
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

source "$SCRIPT_DIR/../workflow_config.sh"

for replica in $REPLICAS; do
  TRAJ_DIR="$TRAJECTORY_ROOT/replica_$replica/raw"
  PROCESSED_TRAJ_DIR="$TRAJECTORY_ROOT/replica_$replica/post_processed"
  data_dir="$DATA_ROOT/replica_$replica/$MAIN_PARAMETER_PATH"

  mkdir -p "$PROCESSED_TRAJ_DIR"
  mkdir -p "$data_dir"

  # Make protein whole, wrap, and center
  python3 manipulate_pbc.py \
    --raw_traj_path "$TRAJ_DIR" \
    --processed_traj_path "$PROCESSED_TRAJ_DIR" \
    --sequences "$SEQUENCES"

  # Calculate the minimum distance between the protein and its periodic image. Write frame numbers to a list where distance is < cutoff
  python3 calc_mindist.py \
    --raw_traj_path "$TRAJ_DIR" \
    --input_traj_path "$PROCESSED_TRAJ_DIR" \
    --output_data_path "$data_dir" \
    --sequences "$SEQUENCES" \
    --max_distance "$MAX_DIST_BETWEEN_PROTEIN_AND_IMAGE"

  # Remove periodic image frames from trajectory
  for seq in $SEQUENCES; do
    # Some existing deletion lists are stored in the workflow subdirectory.
    PIF_DATA_PATH="$data_dir"
    if [[ ! -f "$PIF_DATA_PATH/${seq}_mindist_frames_to_delete.txt" && -f "$data_dir/new_blob_reassignment_workflow/${seq}_mindist_frames_to_delete.txt" ]]; then
      PIF_DATA_PATH="$data_dir/new_blob_reassignment_workflow"
    fi
    PIF_OUTPUT_PATH="${PROCESSED_TRAJ_DIR}/${seq}_wrapped_centered_PIF_del.gro"
    PIF_XTC_PATH="${PROCESSED_TRAJ_DIR}/${seq}_wrapped_centered_PIF_del.xtc"
    PIF_LOG_PATH="${PROCESSED_TRAJ_DIR}/${seq}_wrapped_centered_PIF_del.log"
    vmd -dispdev none \
        -e run_PIF_script.tcl \
        -eofexit \
        -args \
        "$TRAJ_DIR/${seq}/${seq}.gro" \
        "$PROCESSED_TRAJ_DIR/${seq}_wrapped_centered.xtc" \
        "$PIF_DATA_PATH" \
        "$PIF_OUTPUT_PATH" \
        &> "$PIF_LOG_PATH"
      gmx trjconv -f "$PIF_OUTPUT_PATH" -o "$PIF_XTC_PATH"
  done

  # Remove equilibration time 
  for seq in $SEQUENCES; do
    PIF_XTC_PATH="${PROCESSED_TRAJ_DIR}/${seq}_wrapped_centered_PIF_del.xtc"
    EQUIL_OUTPUT_PATH="${PROCESSED_TRAJ_DIR}/${seq}_wrapped_centered_PIF_equil_del.gro"
    EQUIL_XTC_PATH="${PROCESSED_TRAJ_DIR}/${seq}_wrapped_centered_PIF_equil_del.xtc"
    EQUIL_LOG_PATH="${PROCESSED_TRAJ_DIR}/${seq}_wrapped_centered_PIF_equil_del.log"
    vmd -dispdev none \
        -e run_equil_script.tcl \
        -eofexit \
        -args \
        "$EQUILIBRATION_TIME" \
        "$TRAJ_DIR/${seq}/${seq}.gro" \
        "$PIF_XTC_PATH" \
        "$EQUIL_OUTPUT_PATH" \
        &> "$EQUIL_LOG_PATH" 
    gmx trjconv \
    -f "$EQUIL_OUTPUT_PATH" \
    -o "$EQUIL_XTC_PATH"
  done
done
