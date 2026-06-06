#!/usr/bin/env python3
"""
Sort residue interaction differences numerically by value.

Example
-------
mdtk-sort-interactions --input residue_interactions.txt --output residue_interactions_sorted.txt

"""

import argparse


def main():
    parser = argparse.ArgumentParser(
        description="Sort residue interaction file by interaction value."
    )
    parser.add_argument("--input", required=True, help="Input interactions file")
    parser.add_argument("--output", required=True, help="Output sorted file")
    args = parser.parse_args()

    with open(args.input) as f:
        rows = f.readlines()

    sorted_rows = sorted(rows, key=lambda row: float(row.split(":")[-1]))

    with open(args.output, "w") as f:
        f.writelines(sorted_rows)

    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
