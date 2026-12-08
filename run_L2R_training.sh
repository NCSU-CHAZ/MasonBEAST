#!/bin/bash
#BSUB -J L2R_MAE_1820                 # Job name
#BSUB -W 240                          # Wall clock time limit in MINUTES (240 = 4 hours)
#BSUB -n 8                            # Request 8 CPU cores for TensorFlow & pandas
#BSUB -R "span[hosts=1]"              # Keep all cores on one node
#BSUB -R "rusage[mem=32GB]"           # Request 32GB total memory
#BSUB -q ccee                         # Your CCEE queue
#BSUB -o logs/L2R_MAE_%J.out          # Standard output log (%J = Job ID)
#BSUB -e logs/L2R_MAE_%J.err          # Standard error log

mkdir -p logs

module load conda
eval "$(conda shell.bash hook)"

echo "Activating conda environment..."
conda activate /share/kanarde/$USER/conda_envs/masonbeast_env

# lock tensor flow to cores 
export OMP_NUM_THREADS=8
export MKL_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=8
export TF_NUM_INTRAOP_THREADS=8
export TF_NUM_INTEROP_THREADS=2

# Keep Matplotlib/Keras caches out of /home quota
export MPLCONFIGDIR=/tmp/$USER/mpl_cache
mkdir -p $MPLCONFIGDIR

echo "Job started on $(hostname) at $(date)"

# Ensure the filename below matches your actual .py script in this directory
python -u MAE_HPC_L2R.py

conda deactivate
echo "Job finished at $(date)"
