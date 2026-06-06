#!/usr/bin/env python3
"""
Compute and plot protein backbone psi dihedral angles for specified residue
ranges and chains from a GROMACS trajectory, using MDAnalysis.

For each chain and residue range, computes psi angles (N-CA-C-N(i+1)) and
produces one PDF plot per residue pair.

Example
-------
mdtk-psi-dihedral \\
    --topology trjcenter.pdb \\
    --trajectory trjcenter.xtc \\
    --chains A B \\
    --residue-ranges 141:146 250:255 \\
    --output-prefix psi

"""

import argparse
import MDAnalysis as mda
from MDAnalysis.analysis.dihedrals import Dihedral
import numpy as np
import matplotlib.pyplot as plt


def psi_groups_for_chain(universe, chain_id, start_res, end_res):
    chain = universe.select_atoms(f"chainID {chain_id} and protein")
    groups = []
    keys = []

    resid_to_res = {res.resid: res for res in chain.residues}

    for resid in range(start_res, end_res + 1):
        res = resid_to_res.get(resid)
        if res is None:
            continue
        res_next = resid_to_res.get(resid + 1)
        if res_next is None:
            continue
        try:
            n_i   = res.atoms.select_atoms("name N")[0]
            ca_i  = res.atoms.select_atoms("name CA")[0]
            c_i   = res.atoms.select_atoms("name C")[0]
            n_ip1 = res_next.atoms.select_atoms("name N")[0]
        except IndexError:
            continue

        ag = mda.core.groups.AtomGroup([n_i, ca_i, c_i, n_ip1])
        groups.append(ag)
        keys.append((chain_id, res.resname, resid))

    return groups, keys


def parse_range(s):
    """Parse 'start:end' string into (int, int) tuple."""
    parts = s.split(":")
    if len(parts) != 2:
        raise argparse.ArgumentTypeError(f"Residue range must be 'start:end', got '{s}'")
    return (int(parts[0]), int(parts[1]))


def main():
    parser = argparse.ArgumentParser(
        description="Compute and plot psi dihedral angles from a GROMACS trajectory.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--topology", required=True, help="Topology file (PDB)")
    parser.add_argument("--trajectory", required=True, help="Trajectory file (XTC)")
    parser.add_argument("--chains", nargs="+", default=["A", "B"], help="Chain IDs to process")
    parser.add_argument("--residue-ranges", nargs="+", type=parse_range, required=True,
                        help="Residue ranges as 'start:end' pairs (e.g. 141:146 250:255)")
    parser.add_argument("--output-prefix", default="psi", help="Output PDF filename prefix")
    parser.add_argument("--dt-ps", type=float, default=None,
                        help="Timestep in ps (uses trajectory dt if not set)")
    args = parser.parse_args()

    u = mda.Universe(args.topology, args.trajectory)

    all_groups = []
    index_info = []

    for chain_id in args.chains:
        for start_res, end_res in args.residue_ranges:
            groups, keys = psi_groups_for_chain(u, chain_id, start_res, end_res)
            all_groups.extend(groups)
            index_info.extend(keys)

    if not all_groups:
        raise ValueError("No psi dihedrals found. Check chain IDs and residue ranges.")

    idx_map = {(chain, resid): i for i, (chain, resname, resid) in enumerate(index_info)}

    psi = Dihedral(all_groups).run()
    psi_deg = psi.angles
    n_frames = psi_deg.shape[0]

    dt_ps = args.dt_ps if args.dt_ps is not None else getattr(u.trajectory, "dt", 1.0)
    times_ns = np.arange(n_frames) * dt_ps / 1000.0

    # Determine residue pairs: pair residues across ranges at matching offsets
    ranges = args.residue_ranges
    if len(ranges) < 2:
        print("Warning: need at least 2 residue ranges to generate paired plots.")
        return

    range1_start, range1_end = ranges[0]
    range2_start, range2_end = ranges[1]
    n_pairs = min(range1_end - range1_start + 1, range2_end - range2_start + 1)

    for k in range(n_pairs):
        resid1 = range1_start + k
        resid2 = range2_start + k

        plt.figure(figsize=(8, 5))

        for chain_id in args.chains:
            for resid in (resid1, resid2):
                key = (chain_id, resid)
                if key not in idx_map:
                    continue
                idx = idx_map[key]
                chain, resname, res = index_info[idx]
                label = f"{chain}-{resname}{res}"
                plt.plot(times_ns, psi_deg[:, idx], label=label, linewidth=0.8)

        plt.xlabel("Time (ns)")
        plt.ylabel("ψ angle (degrees)")
        plt.title(f"Ψ angles: residues {resid1} & {resid2}")
        plt.ylim(-180, 180)
        plt.legend(fontsize=8)
        plt.tight_layout()

        pdf_name = f"{args.output_prefix}_res{resid1}_{resid2}.pdf"
        plt.savefig(pdf_name)
        plt.close()
        print(f"Saved {pdf_name}")


if __name__ == "__main__":
    main()
