#!/bin/bash
set -x -e
bin=04_libs/diffuse-like-an-egyptian/cmake-build-release/dCOOL
printf "Running on $(hostname) at $(date)\n"

printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev1/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev2/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev3/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev1_aligned/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev2_aligned/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev3_aligned/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
printf "Ending maxicircle batch on $(hostname) at $(date)\n"


bin=/data/guglielmo/kdna-maxirings/src/diffuse-like-an-egyptian/cmake-build-release/dCOOL_mini
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev1_aligned_minirings/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev2_aligned_minirings/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev3_aligned_minirings/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev1_minirings/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev2_minirings/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
$bin /data/guglielmo/kdna-maxirings/Rebutal/dMSD/LB_rev3_minirings/dMSDconfig.toml
printf "\n--------------------------------------------------------\n"
printf "Ending miniring batch on $(hostname) at $(date)\n"