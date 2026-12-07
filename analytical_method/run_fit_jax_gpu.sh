#!/bin/bash
# GPU runs of fit_jax.py (branch jax-fit) on the G3_8 round-2 data: 10-parameter (untied) check against the numpy
# reference from dev box 28723509 (/scratch/dhuruva/jaxfit/out/ref_untied.npz), then DE 80 generations at population
# 96, 160, 960 at the fastest setting that kept every pass mark in the grid of job 28724095 (chunk 128, float32).
# Measured: job 28722961 (8G): 5:04 wall, MaxRSS 7.97 GB, CPU eff 22.7 % of 2.
#           job 28724095 (12G, grid at pop 96/160/960, failed after the grid on a repack bug, fixed): 12:35 wall,
#           MaxRSS 11.69 GB (99.7 % of 12G), CPU eff 74.6 % of 2 -> 16G here.
# Time: 4 processes x ~30 s load + compile (first pop-960 call ~73 s) + DE ~30 s -> ~6 min, +50 % -> 0:15:00.
# seff of this job: (fill in after it ends).
#SBATCH --job-name=jaxfit_gpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=0:15:00
#SBATCH --output=/scratch/dhuruva/jaxfit/logs/%x_%j.out
set -euo pipefail
source /home/dhuruva/ws/plastyfire/.venv/bin/activate     # read only; nothing is installed into it
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
F=/scratch/dhuruva/sab_g38/out/fit/fit_results
OUT=/scratch/dhuruva/jaxfit/out; mkdir -p $OUT
CH=${CH:-128}; DT=${DT:-float32}
cd /scratch/dhuruva/jaxfit/plastyfire/analytical_method
git log --oneline -1
nvidia-smi --query-gpu=name,memory.total --format=csv
COMMON="--fit-gamma --targets mrk97_01,mrk97_02,mrk97_07,mrk97_08,sjh06_02 --proto-map $F/proto_map_G38jfp_r2.json --gd-lo 20 --gd-hi 250 --gp-lo 100 --gp-hi 600 --x0 $F/r2_point.json"
python -u fit_jax.py --eval-only $COMMON --untie-apical --apical-syns /scratch/dhuruva/ogk_kb2/apical_syns_joint.txt \
    --chunk $CH --dtype $DT --refcheck $OUT/ref_untied.npz --refcheck $OUT/ref_tied.npz
for POP in 96 160 960; do
  T0=$SECONDS
  python -u fit_jax.py --de --pop $POP --maxiter 80 --tol 0 --seed 4 --chunk $CH --dtype $DT $COMMON \
      --save-json $OUT/de80_p${POP}_s4_${SLURM_JOB_ID}.json | grep -v "^differential_evolution step"
  echo "POP $POP process wall $((SECONDS-T0)) s (load + compile + DE)"
done
echo "elapsed ${SECONDS}s"
