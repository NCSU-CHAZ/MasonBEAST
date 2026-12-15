cat > run_demean_cpu.sh <<'EOF'
#!/bin/bash
#SBATCH --job-name=L2R_MAE_demean_CPU
#SBATCH --mail-user=bagaenzl@ncsu.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=logs/L2R_MAE_demean_%j.out
#SBATCH --error=logs/L2R_MAE_demean_%j.err

module load conda
eval "$(conda shell.bash hook)"
conda activate /share/kanarde/$USER/conda_envs/masonbeast_env

# Ensure Conda's newer libstdc++.so.6 overrides /lib64/libstdc++.so.6
export LD_LIBRARY_PATH=/share/kanarde/$USER/conda_envs/masonbeast_env/lib:$LD_LIBRARY_PATH

# CPU only: hide any GPU from TensorFlow
export CUDA_VISIBLE_DEVICES=""

# Match CPU threads to --cpus-per-task & keep caches out of /home quota
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTRAOP_THREADS=$SLURM_CPUS_PER_TASK
export TF_NUM_INTEROP_THREADS=2
export MPLCONFIGDIR=/tmp/$USER/mpl_cache
mkdir -p $MPLCONFIGDIR

echo "Job $SLURM_JOB_ID started on $(hostname) at $(date)"
python -u MAE_HPC_L2R_demean.py
conda deactivate
echo "Job finished at $(date)"
EOF
mkdir -p logs
sbatch run_demean_cpu.sh