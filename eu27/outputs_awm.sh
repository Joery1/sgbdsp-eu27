#!/bin/bash
# Tables, numbers and figures of the applied EU27 paper from the model runs. Run after run_all_2030.sh (hierarchical
# runs and Supplementary tables, including table_natq_crosseval.csv) and run_awm.sh (single-level runs).
# The manuscript and Supplementary Material are then built with manuscript/build_awm.py and manuscript/build_si_awm.py.
cd "$(dirname "$0")"
PY=${PY:-python}
L=results/logs_awm; mkdir -p $L
step() { "$PY" -W ignore "$@" > "$L/out_${1%.py}.txt" 2>&1; local rc=$?; echo "$(date +%H:%M:%S) exit $rc $*"; [ $rc = 0 ] || exit $rc; }
step helper_tables_awm.py
step summarise_costeff.py
step summarise_targeting.py
step summarise_review2.py
step summarise_carbon.py
step summarise_targeting_robust.py
step summarise_natr.py
step facts_awm.py
step figures_awm.py
step graphical_abstract_awm.py
