# md-analysis-toolkit

A collection of post-processing and analysis tools for GROMACS/MDAnalysis workflows, packaged as an installable Python CLI.

## Installation

```bash
pip install -e .
```

Requires Python ≥ 3.9 and external tools where noted (GROMACS, DSSP).

## Tools

### H-bond analysis

**`mdtk-hbond-count`** — Count per-bond occupancy from a GROMACS hbond matrix

```bash
mdtk-hbond-count --input hbond_matrix.xvg --percentage
```

**`mdtk-hbond-plot`** — Plot H-bond time series from a GROMACS `.xvg` file

```bash
mdtk-hbond-plot --input hbnum.xvg --ylabel "Number of H-bonds" --ps-to-ns
```

---

### Contact map analysis

**`mdtk-contact-map`** — Compute residue-residue contact frequency matrices and difference map between two MD states

```bash
mdtk-contact-map \
    --topology-up   up/system.pdb   --trajectory-up   up/traj.xtc \
    --topology-down down/system.pdb --trajectory-down down/traj.xtc \
    --cutoff 5.0 --first-residue 7 --output residue_interactions.txt
```

**`mdtk-xtc-to-dcd`** — Convert XTC trajectory to DCD format (PSNTools compatibility)

```bash
mdtk-xtc-to-dcd --input traj.xtc --output traj.dcd
```

**`mdtk-sort-interactions`** — Sort residue interaction output by value

```bash
mdtk-sort-interactions --input residue_interactions.txt --output residue_interactions_sorted.txt
```

---

### Angle analysis

**`mdtk-angle`** — Compute, combine, and plot angle time series across replicates

```bash
# Full pipeline: compute per-replica, concatenate, plot
mdtk-angle all --replicas 1 2 3 4 5 --dt-ns 0.04

# Individual steps
mdtk-angle compute --replica-dir 1 --ref-point-index 4187 --ca-range 4185:4540
mdtk-angle combine --replicas 1 2 3 4 5 --dt-ns 0.04
mdtk-angle plot --angles-all angles_all.xvg
```

---

### Dihedral and RMSD analysis

**`mdtk-psi-dihedral`** — Compute and plot backbone ψ dihedral angles for specified residue ranges and chains

```bash
mdtk-psi-dihedral \
    --topology trjcenter.pdb \
    --trajectory trjcenter.xtc \
    --chains A B \
    --residue-ranges 141:146 250:255 \
    --output-prefix psi
```

**`mdtk-rmsd-plot`** — Plot RMSD time series across replicas from GROMACS `.xvg` files

```bash
mdtk-rmsd-plot --mode prot --replicas 1 2 3 4 5
```

Available modes: `prot`, `prot_cin1`, `prot_cin2`, `cin1`

---

### DSSP secondary structure (GROMACS wrapper)

The `scripts/do_dssp.sh` script runs DSSP analysis across replicate folders using GROMACS.

**Requirements:** GROMACS installed, DSSP in PATH, pre-generated index file `dssp_v+prot.ndx`

```bash
bash scripts/do_dssp.sh
```

Processes replicate folders `1`–`5`, runs `gmx do_dssp` for Chain A and Chain B separately, and converts XPM output to EPS.

---

## Dependencies

- [MDAnalysis](https://www.mdanalysis.org/) ≥ 2.0
- NumPy
- Matplotlib
- SciPy

## License

MIT — see [LICENSE](LICENSE)
