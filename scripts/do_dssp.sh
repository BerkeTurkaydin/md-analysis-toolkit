#!/bin/bash
# ============================================================
# Fast DSSP Analysis Script for GROMACS Trajectories
# ============================================================
#
#
# Description:
#   Performs DSSP secondary structure analysis using GROMACS
#   for multiple replicate folders (1–5).
#
#   - Runs DSSP separately for Chain A and Chain B
#   - Prevents overwriting outputs
#   - Converts XPM output files to EPS format
#
# Requirements:
#   - GROMACS installed (tested with gmx do_dssp -ver 4)
#   - DSSP installed and accessible in PATH
#   - Pre-generated index file: dssp_v+prot.ndx
#
# NOTE:
#   Index group numbers (26 and 27) correspond to Chain A and Chain B.
#   Modify them if your index file differs.
# ============================================================

set -e

for i in {1..5}
do
    echo "Processing replicate folder: $i"
    cd $i

    echo 26 | gmx do_dssp -ver 4         -s topolextend.tpr         -f v+center.xtc         -o dssp_ss_chainA_$i.xpm         -sc dssp_sc_chainA_$i.xvg         -n ../dssp_v+prot.ndx

    echo 27 | gmx do_dssp -ver 4         -s topolextend.tpr         -f v+center.xtc         -o dssp_ss_chainB_$i.xpm         -sc dssp_sc_chainB_$i.xvg         -n ../dssp_v+prot.ndx

    gmx xpm2ps -f dssp_ss_chainA_$i.xpm -o dssp_ss_chainA_$i.eps
    gmx xpm2ps -f dssp_ss_chainB_$i.xpm -o dssp_ss_chainB_$i.eps

    cd ..
done

echo "All DSSP analyses completed successfully."
