#!/usr/bin/env python3
"""
End-to-end pipeline to compute, combine, and plot angle time series.

Steps:
  1) Compute angles.xvg for each replicate using MDAnalysis
  2) Concatenate into angles_all.xvg
  3) Plot timewise traces + histogram/KDE

Angle definition:
  - Build a reference vector from the reference structure:
        vector_ref = COG(CA atoms in range) - position(ref_point_index)
  - For each trajectory frame:
        vector_t = COG(CA atoms in range) - position(ref_point_index)
  - Angle is the angle between vector_ref and vector_t (degrees).

Example
-------
mdtk-angle all --replicas 1 2 3 4 5 --dt-ns 0.04

"""

from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from typing import List, Sequence, Tuple

import numpy as np


@dataclass(frozen=True)
class AngleDef:
    ref_point_index: int = 4187
    ca_range: str = "4185:4540"


def _load_angles_xvg(path: str) -> np.ndarray:
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "@")):
                continue
            parts = line.split()
            if len(parts) >= 2:
                rows.append((float(parts[0]), float(parts[1])))
    if not rows:
        raise ValueError(f"No data read from {path}")
    return np.array(rows, dtype=float)


def compute_angles_for_replica(
    replica_dir: str,
    out_name: str = "angles.xvg",
    ref_top: str = "reseqalignedtov+centerilk.pdb",
    traj_top: str = "v+centerilk.pdb",
    traj_xtc: str = "v+center.xtc",
    angle_def: AngleDef = AngleDef(),
) -> str:
    import MDAnalysis as mda

    ref_path = os.path.join(replica_dir, ref_top)
    top_path = os.path.join(replica_dir, traj_top)
    xtc_path = os.path.join(replica_dir, traj_xtc)
    out_path = os.path.join(replica_dir, out_name)

    if not os.path.exists(ref_path):
        raise FileNotFoundError(ref_path)
    if not os.path.exists(top_path):
        raise FileNotFoundError(top_path)
    if not os.path.exists(xtc_path):
        raise FileNotFoundError(xtc_path)

    u_ref = mda.Universe(ref_path)
    ref_point = u_ref.select_atoms(f"index {angle_def.ref_point_index}")
    ref_ca = u_ref.select_atoms(f"name CA and (index {angle_def.ca_range})")

    if len(ref_point) != 1:
        raise ValueError(f"Reference point selection returned {len(ref_point)} atoms; expected 1.")
    if len(ref_ca) == 0:
        raise ValueError("Reference CA selection returned 0 atoms.")

    ref_cog = ref_ca.center_of_geometry()
    v_ref = ref_cog - ref_point.positions[0]

    u = mda.Universe(top_path, xtc_path)
    point = u.select_atoms(f"index {angle_def.ref_point_index}")
    ca = u.select_atoms(f"name CA and (index {angle_def.ca_range})")

    if len(point) != 1:
        raise ValueError(f"Trajectory point selection returned {len(point)} atoms; expected 1.")
    if len(ca) == 0:
        raise ValueError("Trajectory CA selection returned 0 atoms.")

    def angle_deg(v1: np.ndarray, v2: np.ndarray) -> float:
        denom = (np.linalg.norm(v1) * np.linalg.norm(v2))
        if denom == 0:
            return float("nan")
        c = np.dot(v1, v2) / denom
        c = max(-1.0, min(1.0, float(c)))
        return float(np.degrees(np.arccos(c)))

    with open(out_path, "w", encoding="utf-8") as f:
        f.write("# time(ps)\tangle(deg)\n")
        for ts in u.trajectory:
            cog = ca.center_of_geometry()
            v_t = cog - point.positions[0]
            ang = angle_deg(v_ref, v_t)
            f.write(f"{ts.time:.3f}\t{ang:.6f}\n")

    return out_path


def combine_replicates(
    replica_dirs: Sequence[str],
    per_replica_file: str = "angles.xvg",
    out_all: str = "angles_all.xvg",
    dt_ns: float = 0.04,
) -> str:
    all_angles: List[float] = []
    lens: List[int] = []

    for d in replica_dirs:
        p = os.path.join(d, per_replica_file)
        arr = _load_angles_xvg(p)
        angles = arr[:, 1].tolist()
        all_angles.extend(angles)
        lens.append(len(angles))

    total = len(all_angles)
    t_ns = np.arange(total, dtype=float) * dt_ns

    with open(out_all, "w", encoding="utf-8") as f:
        f.write("# time(ns)\tangle(deg)\n")
        for t, a in zip(t_ns, all_angles):
            f.write(f"{t:.6f}\t{a:.6f}\n")

    return out_all


def plot_timewise(
    angles_all_xvg: str,
    out_prefix: str = "angles",
    dt_ns: float = 0.04,
    segment_lengths: Sequence[int] | None = None,
) -> Tuple[str, str]:
    import matplotlib.pyplot as plt

    arr = _load_angles_xvg(angles_all_xvg)
    t = arr[:, 0]
    a = arr[:, 1]

    plt.figure(figsize=(8, 5))

    if segment_lengths:
        start = 0
        for i, L in enumerate(segment_lengths):
            end = start + int(L)
            if end > len(a):
                end = len(a)
            plt.plot(t[start:end], a[start:end], linewidth=1.5, label=f"Rep {i+1}")
            start = end
            if start >= len(a):
                break
        plt.legend()
    else:
        plt.plot(t, a, linewidth=1.5)

    plt.xlabel("Time (ns)")
    plt.ylabel("Angle (deg)")
    plt.ylim(0, 40)
    plt.tight_layout()

    png = f"{out_prefix}_timewise.png"
    pdf = f"{out_prefix}_timewise.pdf"
    plt.savefig(png, dpi=300)
    plt.savefig(pdf)
    plt.close()
    return png, pdf


def plot_histogram(
    angles_all_xvg: str,
    out_prefix: str = "angles",
    bins: int = 50,
    x_min: float = 0.0,
    x_max: float = 40.0,
) -> Tuple[str, str]:
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde

    arr = _load_angles_xvg(angles_all_xvg)
    angles = arr[:, 1]

    plt.figure(figsize=(6, 5))
    plt.hist(angles, bins=bins, density=True, alpha=0.5)

    kde = gaussian_kde(angles)
    x = np.linspace(x_min, x_max, 500)
    plt.plot(x, kde(x), linewidth=2)

    plt.xlabel("Angle (deg)")
    plt.ylabel("Density")
    plt.xlim(x_min, x_max)
    plt.tight_layout()

    png = f"{out_prefix}_histogram.png"
    pdf = f"{out_prefix}_histogram.pdf"
    plt.savefig(png, dpi=300)
    plt.savefig(pdf)
    plt.close()
    return png, pdf


def main() -> int:
    p = argparse.ArgumentParser(
        description="Compute + combine + plot angle time series (MDAnalysis + matplotlib).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    p_compute = sub.add_parser("compute", help="Compute per-replicate angles.xvg using MDAnalysis")
    p_compute.add_argument("--replica-dir", required=True, help="Replicate folder (e.g., 1)")
    p_compute.add_argument("--ref-top", default="reseqalignedtov+centerilk.pdb")
    p_compute.add_argument("--traj-top", default="v+centerilk.pdb")
    p_compute.add_argument("--traj-xtc", default="v+center.xtc")
    p_compute.add_argument("--out", default="angles.xvg")
    p_compute.add_argument("--ref-point-index", type=int, default=4187)
    p_compute.add_argument("--ca-range", default="4185:4540")

    p_combine = sub.add_parser("combine", help="Combine replicate angles.xvg into angles_all.xvg")
    p_combine.add_argument("--replicas", nargs="+", required=True)
    p_combine.add_argument("--per-replica-file", default="angles.xvg")
    p_combine.add_argument("--out-all", default="angles_all.xvg")
    p_combine.add_argument("--dt-ns", type=float, default=0.04)

    p_plot = sub.add_parser("plot", help="Plot angles_all.xvg (timewise + histogram/KDE)")
    p_plot.add_argument("--angles-all", default="angles_all.xvg")
    p_plot.add_argument("--out-prefix", default="angles")
    p_plot.add_argument("--segment-lengths", nargs="*", type=int)
    p_plot.add_argument("--bins", type=int, default=50)

    p_all = sub.add_parser("all", help="Compute per-replica, combine, then plot")
    p_all.add_argument("--replicas", nargs="+", required=True)
    p_all.add_argument("--ref-top", default="reseqalignedtov+centerilk.pdb")
    p_all.add_argument("--traj-top", default="v+centerilk.pdb")
    p_all.add_argument("--traj-xtc", default="v+center.xtc")
    p_all.add_argument("--per-replica-out", default="angles.xvg")
    p_all.add_argument("--out-all", default="angles_all.xvg")
    p_all.add_argument("--dt-ns", type=float, default=0.04)
    p_all.add_argument("--out-prefix", default="angles")
    p_all.add_argument("--ref-point-index", type=int, default=4187)
    p_all.add_argument("--ca-range", default="4185:4540")
    p_all.add_argument("--bins", type=int, default=50)

    args = p.parse_args()

    if args.cmd == "compute":
        angle_def = AngleDef(ref_point_index=args.ref_point_index, ca_range=args.ca_range)
        out = compute_angles_for_replica(
            replica_dir=args.replica_dir,
            out_name=args.out,
            ref_top=args.ref_top,
            traj_top=args.traj_top,
            traj_xtc=args.traj_xtc,
            angle_def=angle_def,
        )
        print(f"Wrote {out}")
        return 0

    if args.cmd == "combine":
        out = combine_replicates(
            replica_dirs=args.replicas,
            per_replica_file=args.per_replica_file,
            out_all=args.out_all,
            dt_ns=args.dt_ns,
        )
        print(f"Wrote {out}")
        return 0

    if args.cmd == "plot":
        plot_timewise(angles_all_xvg=args.angles_all, out_prefix=args.out_prefix,
                      segment_lengths=args.segment_lengths)
        plot_histogram(angles_all_xvg=args.angles_all, out_prefix=args.out_prefix,
                       bins=args.bins)
        print("Wrote plots.")
        return 0

    if args.cmd == "all":
        angle_def = AngleDef(ref_point_index=args.ref_point_index, ca_range=args.ca_range)
        seg_lengths: List[int] = []
        for rep in args.replicas:
            out = compute_angles_for_replica(
                replica_dir=rep,
                out_name=args.per_replica_out,
                ref_top=args.ref_top,
                traj_top=args.traj_top,
                traj_xtc=args.traj_xtc,
                angle_def=angle_def,
            )
            seg_lengths.append(int(_load_angles_xvg(out).shape[0]))

        out_all = combine_replicates(
            replica_dirs=args.replicas,
            per_replica_file=args.per_replica_out,
            out_all=args.out_all,
            dt_ns=args.dt_ns,
        )
        plot_timewise(out_all, out_prefix=args.out_prefix, segment_lengths=seg_lengths)
        plot_histogram(out_all, out_prefix=args.out_prefix, bins=args.bins)
        print(f"Wrote {out_all} and plots.")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
