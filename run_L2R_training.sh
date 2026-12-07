cat << 'EOF' > run_L2R_training.sh
#!/bin/bash
#BSUB -J L2R_MAE_1820                 # Job name
#BSUB -W 240                          # Wall clock time limit in MINUTES (240 = 4 hours)
#BSUB -n 8                            # Request 8 CPU cores for TensorFlow & pandas
#BSUB -R "span[hosts=1]"              # Keep all cores on one node
#BSUB -R "rusage[mem=32GB]"           # Request 32GB total memory
#BSUB -q ccee                         # Your CCEE queue
#BSUB -o logs/L2R_MAE_%J.out          # Standard output log (%J = Job ID)
#BSUB -e logs/L2R_MAE_%J.err          # Standard error log

# Create logs directory if missing
mkdir -p logs

# Load conda module and initialize shell hook so 'conda activate' works in batch jobs
module load conda
eval "$(conda shell.bash hook)"

echo "Activating conda environment..."
conda activate /share/kanarde/$USER/conda_envs/masonbeast_env

echo "Job started on $(hostname) at $(date)"

# -u forces unbuffered output so epoch progress writes to the log in real time
python -u MAE_HPC_L2R.py

conda deactivate
echo "Job finished at $(date)"
EOF