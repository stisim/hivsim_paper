#!/bin/bash
# Analysis 30: both arms in turn, then each reduced
cd "$(dirname "$0")"
PY=~/miniconda/envs/emod/bin/python
for arm in pub mort; do
  $PY launch.py $arm --cores 150 > logs/launch_$arm.log 2>&1
  $PY run.py $arm --cores 32 > logs/run_$arm.log 2>&1
done
touch logs/ALLDONE
