#!/usr/bin/env python3
"""
Convert an XTC trajectory file to DCD format using MDAnalysis.

Useful for PSNTools compatibility.

Example
-------
mdtk-xtc-to-dcd --input traj.xtc --output traj.dcd

"""

import argparse
import MDAnalysis as mda


def main():
    parser = argparse.ArgumentParser(
        description="Convert XTC trajectory to DCD format."
    )
    parser.add_argument("--input", required=True, help="Input XTC trajectory file")
    parser.add_argument("--output", required=True, help="Output DCD trajectory file")
    args = parser.parse_args()

    u = mda.Universe(args.input)
    ag = u.select_atoms("all")

    with mda.Writer(args.output, ag.n_atoms) as writer:
        for ts in u.trajectory:
            writer.write(ag)

    print(f"Conversion complete. DCD trajectory saved to {args.output}")


if __name__ == "__main__":
    main()
