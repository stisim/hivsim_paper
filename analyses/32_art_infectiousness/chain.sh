#!/bin/bash
# Analysis 32 after analysis 31's runs: both directions, then the tables
cd "$(dirname "$0")"
while kill -0 4029843 2>/dev/null; do sleep 60; done # analysis 31's run
export PYTHONNOUSERSITE=1 PYTHONPATH=/tmp/ss-nov16:/tmp/sti-pr
PY=~/miniconda/envs/hp_rc3/bin/python
$PY run.py emod 10 > logs/emod.log 2>&1
$PY run.py optima 10 > logs/optima.log 2>&1
$PY run.py tables > logs/tables.log 2>&1
touch logs/ALLDONE
