#!/bin/bash

# =============================================================
# ==[ PARAMETER CONTROL ]======================================
# =============================================================

# --[ GENERAL ]------------------------------------------------
export OMP_NUM_THREADS=16

# --[ OPS ]----------------------------------------------------
saddle_idx=1
method=0 						# LJ -> 0, HF -> 1

# --[ PSO ]----------------------------------------------------
swarm_size=40
eliten=$(( swarm_size / 2 ))
max_iter=1500
seed=9876
x_pert_scalar=0.50
v_pert_scalar=0.20
g_conv_thresh=1E-3
keep_guess=0
dimensionless=0
graph_top=0 					# DRING -> 0, RING -> 1
neigh_count=1

# --[ PATHING ]------------------------------------------------
outfile=
guess_path=(
	./../input/M1_LJ7.xyz
	./../input/M2_LJ7.xyz
	# ./../input/guess_LJ6.xyz
)

# =============================================================
# =============================================================
# =============================================================

outfile=${outfile:-"outfile.out"}

argv=(
	$saddle_idx $method $swarm_size $eliten $max_iter $seed $x_pert_scalar
	$v_pert_scalar $g_conv_thresh $keep_guess $dimensionless $graph_top
	$neigh_count $outfile "${guess_path[@]}"
)

make && ./../build/executablename "${argv[@]}"
	
