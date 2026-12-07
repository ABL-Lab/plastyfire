#!/bin/bash
# GPU test of fit_jax.py (branch jax-fit) on the G3_8 round-2 data: r2_point check against the numpy self-check,
# population benches (96 = 6 params x popsize 16; 162 ~ 10 params x 16), then DE 80 gens x 96 with tol 0 (timing).
# Sizing: host MaxRSS 3.65 GB measured in dev box 28722071 (eval-only, CPU) -> 8G with the CUDA context; 2 CPUs (host
# drives the GPU only); time: first test 0:15:00. seff of this job: (fill in after it ends).
#SBATCH --job-name=jaxfit_gpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=0:15:00
#SBATCH --output=/scratch/dhuruva/jaxfit/logs/%x_%j.out
set -euo pipefail
source /home/dhuruva/ws/plastyfire/.venv/bin/activate     # read only; nothing is installed into it
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
F=/scratch/dhuruva/sab_g38/out/fit/fit_results
OUT=/scratch/dhuruva/jaxfit/out; mkdir -p $OUT
cd /scratch/dhuruva/jaxfit/plastyfire/analytical_method
git log --oneline -1
nvidia-smi --query-gpu=name,memory.total --format=csv
COMMON="--fit-gamma --targets mrk97_01,mrk97_02,mrk97_07,mrk97_08,sjh06_02 --proto-map $F/proto_map_G38jfp_r2.json --gd-lo 20 --gd-hi 250 --gp-lo 100 --gp-hi 600"
python -u fit_jax.py --eval-only --x0 $F/r2_point.json --popsize 16 --bench 3 $COMMON
python -u fit_jax.py --eval-only --x0 $F/r2_point.json --popsize 27 --bench 3 $COMMON
python -u fit_jax.py --de --popsize 16 --maxiter 80 --tol 0 --seed 4 --x0 $F/r2_point.json $COMMON --save-json $OUT/de80_s4_${SLURM_JOB_ID}.json
echo "elapsed ${SECONDS}s"
