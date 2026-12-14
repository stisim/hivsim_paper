#!/bin/bash
# Analysis 37's runs in order of priority, one after another on 24 cores (see README.md). Detach:
#   setsid nohup bash pipeline.sh > logs/pipeline.log 2>&1 < /dev/null & disown
# The uncalibrated runs went first (runs emod 24; runs optima 24 with every new arm). Then the refits: into EMOD′ every
# arm; into Optima′ the arms without T first (their fits are expected inside the knobs' bounds), then those with T at
# 2 seeds per design point (EMOD's T on one-off contacts needs beta far below 1, likely at the bound of 1/4).
cd "$(dirname "$0")"
P="env PYTHONNOUSERSITE=1 $HOME/miniconda/envs/hp_v4/bin/python run.py"
NOT=S,CHS,NS,CHNS
WITHT=T,ST,CHT,CHST,NT,NST,CHNT,CHNST
set -x
while pgrep -f "run.py runs optima" > /dev/null; do sleep 30; done # The uncalibrated runs, if still going
$P refit emod 24
$P comp emod 24
$P refit optima 24 $NOT
$P comp optima 24 $NOT
$P refit optima 24 $WITHT 2
$P comp optima 24 $WITHT
$P tables
