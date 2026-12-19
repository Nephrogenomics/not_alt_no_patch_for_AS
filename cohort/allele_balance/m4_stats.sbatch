#!/bin/bash
#SBATCH --job-name=noalt_m4
#SBATCH --cpus-per-task=2 --mem=16G --time=04:00:00
#SBATCH --output=m4_stats.%j.log
cd "${WORKDIR:?folder that holds these scripts and receives the output}"
python3 m4_analyse.py stats > m4_summary_loo.txt 2> m4_analyse_loo.err; echo DONE
