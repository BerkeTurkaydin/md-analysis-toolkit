#!/usr/bin/env python3
"""
Compute residue-residue contact frequency matrices from two MD simulations
and generate a difference contact map (state1 - state2).

Example
-------
mdtk-contact-map \\
    --topology-up   up/system.pdb   --trajectory-up   up/traj.xtc \\
    --topology-down down/system.pdb --trajectory-down down/traj.xtc \\
    --cutoff 5.0 --first-residue 7 --output residue_interactions.txt

"""

import argparse
import numpy as np
import MDAnalysis
import MDAnalysis.analysis.distances
from scipy.spatial import distance

_DEFAULT_SELECTION = (
    "(index 0:9733) and ("
    "(resname ACE and name CH3) or (resname NME and name CH3) or "
    "(resname ARG and name CZ) or (resname HIS and name CG) or "
    "(resname LYS and name NZ) or (resname ASP and name CG) or "
    "(resname GLU and name CD) or (resname SER and name OG) or "
    "(resname THR and name CB) or (resname ASN and name CG) or "
    "(resname GLN and name CD) or (resname CYS and name SG) or "
    "(resname GLY and name CA) or (resname PRO and name CG) or "
    "(resname ALA and name CB) or (resname VAL and name CB) or "
    "(resname ILE and name CB) or (resname LEU and name CG) or "
    "(resname MET and name CE) or (resname PHE and name CZ) or "
    "(resname TYR and name OH) or (resname TRP and name CE2)"
    ")"
)


def compute_contact_ratio(universe, selection_string, cutoff, start=1, timestep=1):
    ag1 = universe.select_atoms(selection_string)
    ag2 = universe.select_atoms(selection_string)
    dim = len(ag1)
    contact_sum = np.zeros((dim, dim))
    n_frames = len(universe.trajectory) - start

    for ts in universe.trajectory[start::timestep]:
        ts_dist = distance.cdist(ag1.positions, ag2.positions, "euclidean")
        ts_dist[ts_dist < cutoff] = 1
        ts_dist[ts_dist > cutoff] = 0
        contact_sum += ts_dist

    return contact_sum / n_frames


def main():
    parser = argparse.ArgumentParser(
        description="Compute difference contact map between two MD states.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--topology-up", required=True, help="Topology for state 1 (PDB)")
    parser.add_argument("--trajectory-up", required=True, help="Trajectory for state 1 (XTC)")
    parser.add_argument("--topology-down", required=True, help="Topology for state 2 (PDB)")
    parser.add_argument("--trajectory-down", required=True, help="Trajectory for state 2 (XTC)")
    parser.add_argument("--cutoff", type=float, default=5.0, help="Contact distance cutoff (Angstrom)")
    parser.add_argument("--selection", default=_DEFAULT_SELECTION, help="MDAnalysis atom selection string")
    parser.add_argument("--first-residue", type=int, default=7, help="Index of first residue (for output labels)")
    parser.add_argument("--output", default="residue_interactions.txt", help="Output file for interaction data")
    parser.add_argument("--no-plot", action="store_true", help="Skip generating the contact map plot")
    args = parser.parse_args()

    u_up = MDAnalysis.Universe(args.topology_up, args.trajectory_up)
    u_down = MDAnalysis.Universe(args.topology_down, args.trajectory_down)

    print("Computing contact ratio for state 1...")
    ratio_up = compute_contact_ratio(u_up, args.selection, args.cutoff)

    print("Computing contact ratio for state 2...")
    ratio_down = compute_contact_ratio(u_down, args.selection, args.cutoff)

    contact_ratio = ratio_up - ratio_down
    dim = contact_ratio.shape[0]
    r0 = args.first_residue

    with open(args.output, "w") as f:
        for i in range(dim):
            for j in range(dim):
                f.write(f"Residue {i+r0}-{j+r0}: {contact_ratio[i, j]}\n")
    print(f"Wrote {args.output}")

    if not args.no_plot:
        import matplotlib.pyplot as plt

        class Formatter:
            def __init__(self, im):
                self.im = im
            def __call__(self, x, y):
                z = self.im.get_array()[int(y), int(x)]
                return f"x={x:.1f}, y={y:.1f}, z={z:.1f}"

        x_min, y_min = r0, r0
        x_max = x_min + dim
        y_max = y_min + dim

        im = plt.imshow(contact_ratio, vmin=-1, vmax=1, aspect="equal",
                        origin="lower", extent=[x_min, x_max, y_min, y_max])
        im.set_cmap("bwr")
        plt.grid(color="#737373")
        im.set_interpolation("nearest")
        plt.format_coord = Formatter(im)
        plt.xticks(fontsize=20)
        plt.yticks(fontsize=20)
        plt.colorbar(im)
        plt.show()


if __name__ == "__main__":
    main()
