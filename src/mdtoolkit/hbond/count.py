#!/usr/bin/env python3
"""
Counts non-zero entries per column in hydrogen bond matrix-style data.

Given a numeric matrix (frames x bonds) where 0 = bond absent and non-zero =
bond present, reports how many frames each hydrogen bond exists in.

Example
-------
mdtk-hbond-count --input hbond_matrix.xvg --percentage

"""

import argparse
import numpy as np


def load_data(path):
    return np.loadtxt(path, comments=("@", "#"))


def main():
    parser = argparse.ArgumentParser(
        description="Count non-zero entries per column in hbond data."
    )
    parser.add_argument("--input", required=True, help="Input numeric data file")
    parser.add_argument("--percentage", action="store_true",
                        help="Also print percentage occupancy per column")
    args = parser.parse_args()

    data = load_data(args.input)
    total_frames = data.shape[0]
    counts = np.count_nonzero(data, axis=0)

    for i, count in enumerate(counts):
        if args.percentage:
            percent = (count / total_frames) * 100.0
            print(f"Column {i+1}: {count} frames ({percent:.2f}%)")
        else:
            print(f"Column {i+1}: {count} frames")


if __name__ == "__main__":
    main()
