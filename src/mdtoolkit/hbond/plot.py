#!/usr/bin/env python3
"""
Matplotlib-based plotting utility for hydrogen bond analysis results.

Plots time vs hydrogen bond metric from GROMACS .xvg output.
Comment lines starting with '@' or '#' are ignored.

Example
-------
mdtk-hbond-plot --input hbnum.xvg --ylabel "Number of H-bonds" --ps-to-ns

"""

import argparse
import numpy as np
import matplotlib.pyplot as plt


def load_xvg(path):
    return np.loadtxt(path, comments=("@", "#"))


def main():
    parser = argparse.ArgumentParser(
        description="Plot hydrogen bond analysis results."
    )
    parser.add_argument("--input", required=True, help="Input XVG data file")
    parser.add_argument("--ylabel", default="H-bond value", help="Y-axis label")
    parser.add_argument("--output", default="hbond_plot.pdf", help="Output PDF filename")
    parser.add_argument("--ps-to-ns", action="store_true",
                        help="Convert time column from ps to ns")
    args = parser.parse_args()

    data = load_xvg(args.input)
    time = data[:, 0]
    values = data[:, 1]

    if args.ps_to_ns:
        time = time / 1000.0

    plt.figure(figsize=(4, 3))
    plt.plot(time, values, linewidth=1.0)
    plt.xlabel("Time (ns)" if args.ps_to_ns else "Time")
    plt.ylabel(args.ylabel)
    plt.tight_layout()
    plt.savefig(args.output, dpi=300)
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
