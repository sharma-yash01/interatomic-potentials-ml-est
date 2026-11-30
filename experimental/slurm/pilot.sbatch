#!/bin/bash
#SBATCH --job-name=physics-es
#SBATCH --partition=gpu
#SBATCH --gpus-per-task=l40s:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --array=0-2%3
set -euo pipefail
: "${EXPERIMENT_ROOT:?Set the absolute experimental directory}"
: "${RUN_ROOT:?Set a unique scratch directory}"
: "${CONFIG_ROOT:?Set the directory with frozen seed-0.yaml through seed-2.yaml}"
case "$RUN_ROOT" in /scratch/*|/project/*) ;; *) echo 'Use scratch storage'; exit 2;; esac
export OMP_NUM_THREADS=4
export PYTHONPATH="$EXPERIMENT_ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
run="$RUN_ROOT/seed-$SLURM_ARRAY_TASK_ID"
mkdir -p "$RUN_ROOT/logs"
exec >"$RUN_ROOT/logs/$SLURM_ARRAY_JOB_ID-$SLURM_ARRAY_TASK_ID.log" 2>&1
cd "$EXPERIMENT_ROOT"
nvidia-smi --query-gpu=timestamp,name,utilization.gpu,memory.used --format=csv -l 10 >"$RUN_ROOT/logs/gpu-$SLURM_JOB_ID.csv" &
monitor=$!
trap 'kill "$monitor" 2>/dev/null || true' EXIT
args=()
if test -d "$run/optimizer"; then args+=(--restart_latest); fi
srun python -m physics_es.cli run --config "$CONFIG_ROOT/seed-$SLURM_ARRAY_TASK_ID.yaml" --output "$run" "${args[@]}"
