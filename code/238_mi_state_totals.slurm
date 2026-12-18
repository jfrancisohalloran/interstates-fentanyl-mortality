#!/bin/bash
#SBATCH --job-name=t1mi_tot
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --mem=24g
#SBATCH --cpus-per-task=8
#SBATCH --array=0-1
#SBATCH --output=logs/t1mi_tot_%A_%a.out
# The imputation with each round's draws tied to WONDER's state totals
# (84_table1_mi.R with MI_TOTALS). Copy 80 and 84 into $WORK/run first, with state_totals_t404.csv (st, year,
# lo, hi; built from a CDC WONDER extract of synthetic-opioid deaths by state and year, which the archive leaves out), and never overwrite a script while this runs.
# Submit from $WORK/run:
#   real:  sbatch --array=0 --time=01:00:00 --export=ALL,MODE=real 238_mi_state_totals.slurm
#          the real estimate (20 imputations after 5 rounds), the binned and step forms, and one simulated replicate as a test
#   sims:  sbatch 238_mi_state_totals.slurm
#          500 replicates in each of the five worlds of 221, the same seeds, so replicate for replicate the same synthetic files
# Summarise with 231_sim_mi_summary.py on sim_mic/res (model table1_mi_totals).
cd $WORK/run
module load R/4.5
export R_LIBS_USER=$WORK/Rlib45 OPENBLAS_NUM_THREADS=1 T1SIM_PAR=4 ARRIVAL_CLOCK=halfyear
mkdir -p logs checks/mi_totals
export T1SIM_URB=$WORK/run/checks/urban_gradient.csv T1SIM_MI_M=10 T1SIM_MI_BURN=3
export T1SIM_SCEN=null2,null3,deep2,nullurb2,nullurb3
if [ "$MODE" = "real" ]; then
  T=$WORK/run/state_totals_t404.csv
  MI_TOTALS=$T MI_CELLS=checks/mi_totals/mi_totals_cells.csv Rscript 84_table1_mi.R mech checks/mi_totals/table1_mi_totals.csv 20 5
  MI_TOTALS=$T MI_SPEC=binned Rscript 84_table1_mi.R mech checks/mi_totals/table1_mi_totals_binned.csv 20 5
  MI_TOTALS=$T MI_SPEC=steps Rscript 84_table1_mi.R mech checks/mi_totals/table1_mi_totals_steps.csv 20 5
  MI_TOTALS=$T ARRIVAL_DROP_SD=1 Rscript 84_table1_mi.R mech checks/mi_totals/table1_mi_totals_dropsd.csv 20 5
  T1SIM_MODELS=mi,mic T1SIM_KEEP=1 Rscript 80_validate_table1.R mech . sim_mic_test heroin_market_state.csv 0 1 1
else
  T1SIM_MODELS=mic Rscript 80_validate_table1.R mech . sim_mic heroin_market_state.csv $SLURM_ARRAY_TASK_ID ${NT:-2} ${REPS:-500}
fi
echo all done
