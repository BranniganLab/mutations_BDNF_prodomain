#!/bin/bash
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/workflow_config.sh"

# # Check every raw input needed by the configured replicas and sequences.
# check_raw_trajectory_files() {
#   local replica sequence extension input_path
#   for replica in $REPLICAS; do
#     for sequence in $SEQUENCES; do
#       for extension in gro tpr xtc; do
#         input_path="$TRAJECTORY_ROOT/replica_$replica/raw/$sequence/$sequence.$extension"
#         if [[ ! -s "$input_path" ]]; then

#           return 1
#         fi
#       done
#     done
#   done

#   return 0
# }

# if check_raw_trajectory_files; then
#   echo "All required raw trajectories are present. Skipping download and extraction."
# else
#   # Download files into the repository directory.
#   cd "$ROOT_DIR"
#   zenodo_get "$ZENODO_DOI"

#   # Extract each archive separately. Keep existing files without overwrite prompts.
#   for archive_path in "$ROOT_DIR"/*.zip; do
#     if [[ ! -f "$archive_path" ]]; then
#       echo "ERROR: No ZIP archives found in $ROOT_DIR"
#       exit 1
#     fi
#     unzip -n "$archive_path" -d "$ROOT_DIR"
#   done

#   if ! check_raw_trajectory_files; then
#     echo "ERROR: Required raw GRO, TPR, or XTC files are missing or empty under $TRAJECTORY_ROOT."
#     exit 1
#   fi
# fi

# echo "Processing trajectories..."
# bash "$SCRIPT_DIR/post_processing/process_trajectory.sh"

# echo "Running analysis..."
# bash "$SCRIPT_DIR/analysis/run_analysis.sh"

echo "Generating figures..."
bash "$SCRIPT_DIR/plotting/run_plotting.sh"

echo "Done."
