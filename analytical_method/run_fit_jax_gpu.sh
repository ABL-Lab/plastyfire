#!/bin/bash
# GPU speed grid of fit_jax.py (branch jax-fit) on the G3_8 round-2 data, then DE 80 generations at population 96, 160, 960.
# Each grid config (chunk:unroll:dtype) is checked against the numpy references made in dev box 28723509
# (/scratch/dhuruva/jaxfit/out/ref_{tied,untied}.npz: r2_point + 20 random valid points, numpy error and rho per synapse).
# Measured: job 28722961 (old layout, 8G): 5:04 wall, MaxRSS 7.97 GB (at the cap), CPU eff 22.7 % of 2 -> 12G here.
# Time: grid ~6 configs x ~1 min + 3 DE runs (<= 81 calls x few s) -> estimate 15 min, +50 % -> 0:30:00.
# seff of this job: (fill in after it ends).
#SBATCH --job-name=jaxfit_gpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=0:30:00
#SBATCH --output=/scratch/dhuruva/jaxfit/logs/%x_%j.out
set -euo pipefail
source /home/dhuruva/ws/plastyfire/.venv/bin/activate     # read only; nothing is installed into it
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
F=/scratch/dhuruva/sab_g38/out/fit/fit_results
OUT=/scratch/dhuruva/jaxfit/out; mkdir -p $OUT
CH=${CH:-64}; DT=${DT:-float64}
cd /scratch/dhuruva/jaxfit/plastyfire/analytical_method
git log --oneline -1
nvidia-smi --query-gpu=name,memory.total --format=csv
COMMON="--fit-gamma --targets mrk97_01,mrk97_02,mrk97_07,mrk97_08,sjh06_02 --proto-map $F/proto_map_G38jfp_r2.json --gd-lo 20 --gd-hi 250 --gp-lo 100 --gp-hi 600 --x0 $F/r2_point.json"
python -u fit_jax.py --eval-only $COMMON --bench 3 --bench-pops 96,160,960 \
    --bench-grid 32:1:float64,64:1:float64,128:1:float64,64:4:float64,64:1:float32,128:1:float32 \
    --refcheck $OUT/ref_tied.npz
python -u fit_jax.py --eval-only $COMMON --untie-apical --apical-syns /scratch/dhuruva/ogk_kb2/apical_syns_joint.txt \
    --chunk $CH --dtype $DT --refcheck $OUT/ref_untied.npz
for POP in 96 160 960; do
  python -u fit_jax.py --de --pop $POP --maxiter 80 --tol 0 --seed 4 --chunk $CH --dtype $DT $COMMON \
      --save-json $OUT/de80_p${POP}_s4_${SLURM_JOB_ID}.json | grep -v "^differential_evolution step"
done
echo "elapsed ${SECONDS}s"
