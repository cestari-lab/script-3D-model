#!/bin/bash
#SBATCH --account=def-icestari
#SBATCH --job-name=3D_halpoid_run
#SBATCH --time=05:00:00
#SBATCH --mem-per-cpu=20G
#SBATCH --cpus-per-task=2

module load python/3.11


module load chrom3d

#run 3D model 

Chrom3D -l 3000 -y 0.15  --printmodels -r 2.5 -n 3000000 \
     LmxM379c_all_chr_cis200000.gtrack \
    > model_full_fdr_cis200000_wighted.cmm \
    2> model_fdr_halploid_cis200000_wighted.err

echo "Exit code: $?"
wc -l model_full_fdr_cis200000_wighted.cmm