
#!/bin/bash
#SBATCH --job-name=L2R_MAE_1820_GPU
#SBATCH --account=kanarde_gpu
#SBATCH --partition=gpu_partners
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/L2R_MAE_%j.out
#SBATCH --error=logs/L2R_MAE_%j.err

mkdir -p logs

module load conda
eval "$(conda shell.bash hook)"
conda activate /share/kanarde/$USER/conda_envs/masonbeast_env

# Match CPU worker threads to --cpus-per-task & keep caches off /home
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTRAOP_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTEROP_THREADS=2
export MPLCONFIGDIR=/tmp/$USER/mpl_cache
mkdir -p $MPLCONFIGDIR

echo "Job $SLURM_JOB_ID started on $(hostname) at $(date)"
nvidia-smi
python -u MAE_HPC_L2R.py
conda deactivate
echo "Job finished at $(date)"
