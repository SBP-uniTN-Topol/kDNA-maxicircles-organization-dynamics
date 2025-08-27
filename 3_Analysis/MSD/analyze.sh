#!/bin/bash
set -x -e
bin=libs/diffuse-like-an-egyptian/cmake-build-release/BANGLES


printf "Running on $(hostname) at $(date)\n"

$bin MSD/LB_rev1/config.toml
$bin MSD/LB_rev1_aligned/config.toml
$bin MSD/LB_rev1_aligned_minirings/config.toml
$bin MSD/LB_rev1_minirings/config.toml


$bin MSD/LB_rev2/config.toml
$bin MSD/LB_rev2_aligned/config.toml
$bin MSD/LB_rev2_aligned_minirings/config.toml
$bin MSD/LB_rev2_minirings/config.toml


$bin MSD/LB_rev3/config.toml
$bin MSD/LB_rev3_aligned/config.toml
$bin MSD/LB_rev3_aligned_minirings/config.toml
$bin MSD/LB_rev3_minirings/config.toml
