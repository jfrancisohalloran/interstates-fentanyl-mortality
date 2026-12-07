#!/bin/bash
#SBATCH --job-name=t1sim_mi
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --mem=24g
#SBATCH --cpus-per-task=8
#SBATCH --array=0-1
#SBATCH --output=logs/t1sim_mi_%A_%a.out
# The imputed estimator's own no-effect worlds: 80_validate_table1.R with model mi (84_table1_mi.R on each replicate, 10
# imputations after 3 rounds) beside table1 (77), in the paper's null worlds (take-off two and three years after the date), in
# deep2 for power, and in nullurb2 and nullurb3, the null worlds with a true urban gradient from 220_urban_gradient.R. Stage
# 220, 77, 80 and 84 (this branch's versions) into $WORK/run first, and never overwrite a script while this runs. Submit from
# $WORK/run: step 1 (minutes, login node not needed: run inside the job): the urban gradient is written by the first lines
# below test: sbatch --array=0 --time=01:00:00 --export=ALL,NT=1,REPS=1,OUTD=sim_mi_test 221_sim_imputed.slurm full: sbatch
# 221_sim_imputed.slurm (500 replicates of each of 5 worlds, split over 2 tasks; expect several hours) Summarise with: python3
# -I 81_table1_sim_summary.py on ${OUTD:-sim_mi}/res, or 162_window_sim_summary.py's pattern, reading model table1_mi, stat ip:
# the null mean, the 95th percentile and p_sim (share of replicates at or above +0.0534).
cd $WORK/run
module load R/4.5
export R_LIBS_USER=$WORK/Rlib45 OPENBLAS_NUM_THREADS=1 T1SIM_PAR=4 ARRIVAL_CLOCK=halfyear
mkdir -p logs checks
[ -s checks/urban_gradient.csv ] || Rscript 220_urban_gradient.R mech checks/urban_gradient.csv 5
export T1SIM_URB=$WORK/run/checks/urban_gradient.csv T1SIM_MODELS=table1,mi T1SIM_MI_M=10 T1SIM_MI_BURN=3
export T1SIM_SCEN=null2,null3,deep2,nullurb2,nullurb3
Rscript 80_validate_table1.R mech . ${OUTD:-sim_mi} heroin_market_state.csv $SLURM_ARRAY_TASK_ID ${NT:-2} ${REPS:-500}
