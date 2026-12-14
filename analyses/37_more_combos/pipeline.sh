#!/bin/bash
# Analysis 37's runs in order of priority, one after another on 24 cores (see README.md). Detach:
#   setsid nohup bash pipeline.sh > logs/pipeline.log 2>&1 < /dev/null & disown
cd "$(dirname "$0")"
P="env PYTHONNOUSERSITE=1 $HOME/miniconda/envs/hp_v4/bin/python run.py"
A1=S,T,ST,CHS,CHT,CHST
A2=NS,NT,NST,CHNS,CHNT,CHNST
set -x
$P runs emod 24
$P runs optima 24 $A1,$A2
$P refit emod 24
$P comp emod 24
$P refit optima 24 $A1
$P comp optima 24 $A1
$P refit optima 24 $A2
$P comp optima 24 $A2
$P tables
