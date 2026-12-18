#!/bin/bash
# Runs the experiments, then the rejection, detached: setsid nohup bash go.sh &
cd "$(dirname "$0")"
PY="${PYTHON:-$HOME/miniconda/envs/hp_v4/bin/python}"
mkdir -p logs outputs
$PY run.py exp --workers 16 > logs/exp.log 2>&1
$PY run.py rej --workers 16 > logs/rej.log 2>&1
touch logs/done
