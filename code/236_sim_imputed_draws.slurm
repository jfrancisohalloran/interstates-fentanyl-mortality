#!/bin/bash
#SBATCH --job-name=t1sim_mi2
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --mem=24g
#SBATCH --cpus-per-task=8
#SBATCH --array=0-3
#SBATCH --output=logs/t1sim_mi2_%A_%a.out
# 221's worlds and replicates again, for the imputed estimator with a draw of the parameters before each round's imputation
# (84_table1_mi.R, MI_DRAW=beta, pboot and pbootw). 221 showed the estimator without such a draw unbiased under no effect but
# with a standard error about two-fifths too small. The question here is which draw, if any, makes the combined standard error
# match the estimate's spread across no-effect replicates, and what each does to the mean. Copy 80 and 84 into $WORK/run first,
# and never overwrite a script while this runs. Submit from $WORK/run:
#   test:  sbatch --array=0 --time=01:00:00 --export=ALL,NT=1,REPS=1,OUTD=sim_mi2_test 236_sim_imputed_draws.slurm
#   full:  sbatch 236_sim_imputed_draws.slurm      (500 replicates of each of 5 worlds over 4 tasks)
#   full after the test, with no watching:  sbatch --dependency=afterok:TESTJOB --export=ALL,PRECHECK=sim_mi2_test 236_sim_imputed_draws.slurm
# Summarise with 231_sim_mi_summary.py on ${OUTD:-sim_mi2}/res.
cd $WORK/run
module load R/4.5
export R_LIBS_USER=$WORK/Rlib45 OPENBLAS_NUM_THREADS=1 T1SIM_PAR=4 ARRIVAL_CLOCK=halfyear
mkdir -p logs checks
# PRECHECK names a finished test run's folder: the full job starts only if that test wrote each draw's interstate row
# and no redraw failed.
if [ -n "$PRECHECK" ]; then for k in beta pboot pbootw; do
  grep -q "^table1_mi_$k,ip," $PRECHECK/res/*.csv || { echo "the test run in $PRECHECK has no $k row; not starting"; exit 1; }; done
  grep -l "redraw failed" $PRECHECK/res/*.csv && { echo "a redraw failed in the test; not starting"; exit 1; }; fi
[ -s checks/urban_gradient.csv ] || { echo "checks/urban_gradient.csv is missing: run 221 first"; exit 1; }
export T1SIM_URB=$WORK/run/checks/urban_gradient.csv T1SIM_MODELS=mi_beta,mi_pboot,mi_pbootw T1SIM_MI_M=10 T1SIM_MI_BURN=3
export T1SIM_SCEN=null2,null3,deep2,nullurb2,nullurb3
Rscript 80_validate_table1.R mech . ${OUTD:-sim_mi2} heroin_market_state.csv $SLURM_ARRAY_TASK_ID ${NT:-4} ${REPS:-500}
