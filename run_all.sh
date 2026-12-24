#!/bin/sh
# Reproduces the statistics, tables and figures of the article from the per-run data in data/.
# Run from the repository root. Stage 1 (read sampling and assignment from SRA) is not run here; see README.
set -e
mkdir -p results/figures
B=data/between_study_per_run.csv
S=scripts/02_statistics

# --- within-study cohort (exome, targeted and WGS studies with at least 2 sample types)
# sensitivity: target threshold of 2, 5 and 20 times the median density, then the main analysis (10 times)
for K in 2 5 20 10; do
  python3 $S/exome_offtarget.py $K        > results/exome_offtarget_K$K.log
  python3 $S/exome_levels.py              > results/exome_levels_K$K.log
  python3 $S/within_study_table.py        > results/within_study_table_K$K.log
  python3 $S/within_study_meta.py         > results/within_study_meta_K$K.log
done
cp results/within_study_meta_K10.log results/within_study_meta.log
python3 $S/within_study_secondary.py     > results/within_study_secondary.log

# --- between-study cohort (506 short-read WGS samples, 18 studies)
python3 $S/within_donor.py                > results/within_donor.log
python3 $S/stats_main.py $B               > results/stats.log
python3 $S/contrasts_loo.py $B            > results/contrasts_loo.log
python3 $S/per_run_table.py               > results/per_run_table.log

# --- validation of the WGS estimate
python3 $S/fastmitocalc_agreement.py      > results/fastmitocalc_agreement.log
python3 $S/read_depth.py                  > results/read_depth.log
python3 $S/numt_counts.py                 > results/numt.log
python3 $S/numt_regression.py results/numt.csv $B > results/numt_regression.log

# --- sample-type check
python3 $S/qc_simulation.py $B            > results/qc_sim.log
python3 $S/qc_real_batches.py $B          > results/qc_real_batches.log

# --- figures
python3 scripts/03_figures/figure_flows.py
python3 scripts/03_figures/figure_forest.py en
python3 scripts/03_figures/figure_forest.py pt
python3 scripts/03_figures/figures_main.py $B > results/figures_main.log
echo "done: see results/"
