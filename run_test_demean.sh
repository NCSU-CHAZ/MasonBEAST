#!/bin/bash
#SBATCH --job-name=test_demean_CPU
#SBATCH --mail-user=bagaenzl@ncsu.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --time=04:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/test_demean_%j.out
#SBATCH --error=logs/test_demean_%j.err

module load conda
eval "$(conda shell.bash hook)"
conda activate /share/kanarde/$USER/conda_envs/masonbeast_env
export LD_LIBRARY_PATH=/share/kanarde/$USER/conda_envs/masonbeast_env/lib:$LD_LIBRARY_PATH

export CUDA_VISIBLE_DEVICES=""          # CPU only
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTRAOP_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTEROP_THREADS=2
export MPLCONFIGDIR=/tmp/$USER/mpl_cache
mkdir -p $MPLCONFIGDIR

echo "Job $SLURM_JOB_ID started on $(hostname) at $(date)"
python -u test_recon_demean.py
conda deactivate
echo "Job finished at $(date)"
