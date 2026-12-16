#!/bin/bash
# Usage:  sbatch run_demean_dir_cpu.sh L2R     (or R2L, or ALT)
#SBATCH --job-name=MAE_demean_dir
#SBATCH --mail-user=bagaenzl@ncsu.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=logs/MAE_demean_%x_%j.out
#SBATCH --error=logs/MAE_demean_%x_%j.err

DIR=${1:?give a direction: L2R, R2L or ALT}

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

echo "Job $SLURM_JOB_ID ($DIR) started on $(hostname) at $(date)"
python -u MAE_HPC_demean_${DIR}.py
conda deactivate
echo "Job finished at $(date)"
