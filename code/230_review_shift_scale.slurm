#!/bin/bash
# Four checks of 103's shift-and-scale fits, in a Python environment with scipy 1.8 or later, which 103 needs. Run from
# $WORK/run. Every output holds statistics by group, no counts.
#SBATCH --job-name=shift_checks
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --mem=32g
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/shift_checks_%j.out
cd $WORK/run
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ARRIVAL_CLOCK=halfyear
mkdir -p out/halfyear logs
PY=$WORK/run/venv/bin/python
echo "== 223 without WI and KY"; $PY -I code/223_shift_scale_review.py drop out/halfyear/unsup_shift_scale_no_wi_ky.csv 499 199
echo "== 223 correlation, 2023"; $PY -I code/223_shift_scale_review.py corr out/halfyear/shift_scale_corr_2023.csv 199 2023
echo "== 103 ending 2019"; $PY -I code/103_unsup_shift_scale.py real out/halfyear/unsup_shift_scale_2019.csv 499 199 2019
echo "== 223 correlation, 2019"; $PY -I code/223_shift_scale_review.py corr out/halfyear/shift_scale_corr_2019.csv 199 2019
echo all done
