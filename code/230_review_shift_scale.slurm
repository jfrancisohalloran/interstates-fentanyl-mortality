#!/bin/bash
# The same four commands, under the network folder's environment (scipy 1.13). Run from $WORK/run. Every output holds
# statistics by group, no counts.
#SBATCH --job-name=1a_rev_shift
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --mem=32g
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/1a_rev_shift_%j.out
cd $WORK/run
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ARRIVAL_CLOCK=halfyear
mkdir -p out/halfyear logs
PY=$WORK/run/venv/bin/python
echo "== Q4b 223 without WI and KY"; $PY -I code/223_shift_scale_review.py drop out/halfyear/unsup_shift_scale_no_wi_ky.csv 499 199
echo "== Q4a 223 correlation, 2023"; $PY -I code/223_shift_scale_review.py corr out/halfyear/shift_scale_corr_2023.csv 199 2023
echo "== Q4a 103 ending 2019"; $PY -I code/103_unsup_shift_scale.py real out/halfyear/unsup_shift_scale_2019.csv 499 199 2019
echo "== Q4a 223 correlation, 2019"; $PY -I code/223_shift_scale_review.py corr out/halfyear/shift_scale_corr_2019.csv 199 2019
echo all done
