#!/usr/bin/env bash
# Full toy study: 3 selection scenarios x 20 replicates, CS scale estimated.
cd /workspace
ulimit -s unlimited
Rscript src_mee/toy/run_toy.R preferential ps_pref,fusion_pref 1 20 3 estimated
Rscript src_mee/toy/run_toy.R covariate old_naive_ps,old_ps,ps_cond,ps_pref,cs,fusion_nopref,fusion_pref 1 20 3 estimated
Rscript src_mee/toy/run_toy.R random ps_cond,ps_pref,cs,fusion_nopref,fusion_pref 1 20 3 estimated
echo "ALL DONE $(date)" >> src_mee/toy/results_v1/overnight_done.txt
