#!/bin/bash
#SBATCH --account=compute2-alexander.s.bradley
#SBATCH --partition=general-gpu
#SBATCH --job-name=conj275-fold3
#SBATCH --gres=gpu:h100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=8:00:00
#SBATCH --output=/scratch2/fs1/alexander.s.bradley/conj275/logs/fold3_%j.out
#SBATCH --error=/scratch2/fs1/alexander.s.bradley/conj275/logs/fold3_%j.err
set -uo pipefail
D=/scratch2/fs1/alexander.s.bradley/conj275
ml load ris >/dev/null 2>&1 || true
ml load cuda/12.4.1 >/dev/null 2>&1 || true
export HF_HOME="$D/env/hf" TORCH_HOME="$D/env/torch" XDG_CACHE_HOME="$D/env/xdg"
export BOLTZ_CACHE="$D/env/boltz_cache"
mkdir -p "$D/env/boltz_cache" "$D/out/fold"
nvidia-smi -L
# the trunk wants cuEquivariance kernels; install, else fall back to --no_kernels
"$D/env/boltz/bin/python" -m pip install --quiet cuequivariance-torch cuequivariance-ops-torch-cu12 2>&1 | tail -2 || true
if "$D/env/boltz/bin/python" -c "import cuequivariance_torch" 2>/dev/null; then
  KFLAG=""
  echo "cuequivariance_torch: available"
else
  KFLAG="--no_kernels"
  echo "cuequivariance_torch: MISSING -> using --no_kernels"
fi
for y in "$D"/in/yaml/*.yaml; do
  n=$(basename "$y" .yaml)
  echo "=== $n ==="
  "$D/env/boltz/bin/boltz" predict "$y" --cache "$D/env/boltz_cache" \
      --out_dir "$D/out/fold/$n" --use_msa_server --output_format pdb \
      --diffusion_samples 3 --override $KFLAG 2>&1 | tail -4
  if ! find "$D/out/fold/$n" -name "*.pdb" | grep -q .; then
    echo "  retrying $n with --no_kernels"
    "$D/env/boltz/bin/boltz" predict "$y" --cache "$D/env/boltz_cache" \
        --out_dir "$D/out/fold/$n" --use_msa_server --output_format pdb \
        --diffusion_samples 3 --override --no_kernels 2>&1 | tail -4
  fi
  echo "  models: $(find "$D/out/fold/$n" -name '*.pdb' 2>/dev/null | wc -l)"
done
echo FOLD_BATCH_DONE
