#!/bin/bash
#SBATCH --job-name=phase2-alfak-inference
#SBATCH --cpus-per-task=1
#SBATCH --time=1-00:00:00
#SBATCH --mem=4G
#SBATCH --qos=large

exec bash "$PROJECT_DIR/hpc/run_alfak_inference_array.sh" phase2
