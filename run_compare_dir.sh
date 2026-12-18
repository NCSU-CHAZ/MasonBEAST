#!/bin/bash
#SBATCH --job-name=compare_directions
#SBATCH --mail-user=bagaenzl@ncsu.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/compare_%j.out
#SBATCH --error=logs/compare_%j.err

module load conda
eval "$(conda shell.bash hook)"
conda activate /share/kanarde/$USER/conda_envs/masonbeast_env
export MPLCONFIGDIR=/tmp/$USER/mpl_cache
mkdir -p $MPLCONFIGDIR

python -u compare_directions.py "$@"
