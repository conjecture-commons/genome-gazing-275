#!/bin/bash
#SBATCH --account=${CONJ_ACCOUNT}
#SBATCH --partition=general-cpu
#SBATCH --job-name=conj275-screen
#SBATCH --array=0-11
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=${CONJ_SCRATCH}/logs/screen_%A_%a.out
#SBATCH --error=${CONJ_SCRATCH}/logs/screen_%A_%a.err
: "${CONJ_SCRATCH:?set CONJ_SCRATCH}"; : "${CONJ_ACCOUNT:?set CONJ_ACCOUNT}"
D=${CONJ_SCRATCH}
exec "$D/env/venv/bin/python" "$D/scripts/screen_shard.py" "$SLURM_ARRAY_TASK_ID" 12
