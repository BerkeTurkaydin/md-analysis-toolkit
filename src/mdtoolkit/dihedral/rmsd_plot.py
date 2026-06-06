#!/usr/bin/env python3
"""
Plot RMSD time series from GROMACS .xvg files across multiple replicas.

Expected folder structure
-------------------------
rep1/prot_rmsd.xvg
rep2/prot_rmsd.xvg
...
rep5/prot_rmsd.xvg

Available modes
---------------
  prot        -> repX/prot_rmsd.xvg        -> prot_rmsd_all_reps.pdf
  prot_cin1   -> repX/prot_cin1_rmsd.xvg   -> prot_cin1_rmsd_all_reps.pdf
  prot_cin2   -> repX/prot_cin2_rmsd.xvg   -> prot_cin2_rmsd_all_reps.pdf
  cin1        -> repX/cin1_rmsd.xvg        -> cin1_rmsd_all_reps.pdf

Example
-------
mdtk-rmsd-plot --mode prot --replicas 1 2 3 4 5

"""

from __future__ import annotations

import argparse
import numpy as np
import matplotlib.pyplot as plt


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 7,
        "axes.titlesize": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
    })


MODE_CONFIG = {
    "prot": {
        "filename": "prot_rmsd.xvg",
        "ylabel": "Protein RMSD (nm)",
        "ylim": (0.0, 1.0),
        "linewidth": 0.3,
        "output": "prot_rmsd_all_reps.pdf",
        "show_legend": True,
    },
    "prot_cin1": {
        "filename": "prot_cin1_rmsd.xvg",
        "ylabel": "Protein-Cin1 RMSD (nm)",
        "ylim": (0.0, 2.0),
        "linewidth": 0.1,
        "output": "prot_cin1_rmsd_all_reps.pdf",
        "show_legend": False,
    },
    "prot_cin2": {
        "filename": "prot_cin2_rmsd.xvg",
        "ylabel": "Protein-Cin2 RMSD (nm)",
        "ylim": (0.0, 2.0),
        "linewidth": 0.1,
        "output": "prot_cin2_rmsd_all_reps.pdf",
        "show_legend": False,
    },
    "cin1": {
        "filename": "cin1_rmsd.xvg",
        "ylabel": "Cinacalcet1 RMSD (nm)",
        "ylim": (0.0, 0.3),
        "linewidth": 0.1,
        "output": "cin1_rmsd_all_reps.pdf",
        "show_legend": False,
    },
}


def load_xvg(path: str) -> np.ndarray:
    return np.loadtxt(path, comments=("@", "#"))


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Plot RMSD time series across replicas from GROMACS .xvg files.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--mode", choices=MODE_CONFIG.keys(), default="prot")
    parser.add_argument("--replicas", nargs="+", type=int, default=[1, 2, 3, 4, 5])
    parser.add_argument("--rep-prefix", default="rep")
    parser.add_argument("--time-scale", default="ps_to_ns", choices=["ps_to_ns", "none"])
    args = parser.parse_args()

    configure_style()
    cfg = MODE_CONFIG[args.mode]
    colors = ["goldenrod", "steelblue", "darkred", "darkgreen", "purple", "gray"]

    plt.figure(figsize=(2.61, 1.99))

    for i, rep in enumerate(args.replicas):
        filepath = f"{args.rep_prefix}{rep}/{cfg['filename']}"
        data = load_xvg(filepath)
        time = data[:, 0]
        if args.time_scale == "ps_to_ns":
            time = time / 1000.0
        rmsd = data[:, 1]
        plt.plot(time, rmsd, linewidth=cfg["linewidth"],
                 label=f"{args.rep_prefix}{rep}",
                 color=colors[i] if i < len(colors) else None)

    plt.xlabel("Time (ns)" if args.time_scale == "ps_to_ns" else "Time")
    plt.ylabel(cfg["ylabel"], labelpad=2)
    plt.tick_params(axis="both", which="major", length=2, pad=2)
    plt.ylim(*cfg["ylim"])

    if cfg["show_legend"]:
        plt.legend(ncol=2, frameon=False)

    plt.tight_layout()
    plt.savefig(cfg["output"], format="pdf", dpi=300)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
