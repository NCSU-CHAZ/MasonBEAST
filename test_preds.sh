#!/bin/bash
#SBATCH --job-name=PRED_TEST_CPU
#SBATCH --mail-user=bagaenzl@ncsu.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/PRED_TEST_CPU_%j.out
#SBATCH --error=logs/PRED_TEST_CPU_%j.err

mkdir -p logs

module load conda
eval "$(conda shell.bash hook)"
conda activate /share/kanarde/$USER/conda_envs/masonbeast_env

export LD_LIBRARY_PATH=/share/kanarde/$USER/conda_envs/masonbeast_env/lib:$LD_LIBRARY_PATH

# Force CPU execution & match thread count to --cpus-per-task
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTRAOP_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTEROP_THREADS=2
export MPLCONFIGDIR=/tmp/$USER/mpl_cache
mkdir -p $MPLCONFIGDIR

echo "CPU Job $SLURM_JOB_ID started on $(hostname) at $(date)"
python -u predict_test_10pct.py
conda deactivate
echo "CPU Job finished at $(date)"