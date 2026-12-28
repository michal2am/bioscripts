# Universal GROMACS Membrane-Protein MD QC Pipeline

Modular Python pipeline for **universal quality control (Tier 1 + Tier 2)** of multi-replica GROMACS membrane-protein MD simulations (`sys1..sysN`, equilibration + production) using **MDAnalysis**, **pyedr**, **SciPy**, **Matplotlib** (300-DPI `.jpg`), and **Plotly** (interactive `.html`).

For compact descriptions and equations of every metric, see [METRICS.md](METRICS.md).

## Registered QC Metrics (Tier 1 & Tier 2)

### Tier 1 — Universal Core QC (`--metrics tier1`)

| Metric | Data Source | What It Checks |
|---|---|---|
| `edr_audit` | `.edr` + `.log` *(no `.xtc` required)* | Minimization `F_max`, LINCS/SETTLE/fatal counts, `ns/day`, per-group temperatures (`T-*`), pressure, `#Surf*SurfTen`, restraint energy, `Box-X/Y/Z` across equilibration (`step6.*`) and production (`step7*`) |
| `rmsd` | centered `.xtc` | Whole-protein & per-chain RMSD (`self` or `whole` fit), stratified **TM-core vs. loops** RMSD, and **2D pairwise RMSD** heatmaps |
| `rmsf` | centered `.xtc` | Post-burn-in per-residue Cα RMSF (two-pass mean-aligned) with shaded TM regions and homooligomer symmetry check |
| `pbc_mindist` | centered `.xtc` | Exact 26-cell minimum periodic image distance (all, XY, Z) + oligomer inter-chain PBC jump detector |
| `membrane_qc` | centered `.xtc` | Circular-mean bilayer thickness (`D_PP`), box area / apparent APL, protein TM Z-offset, rigid-body TM tilt angle, inter-leaflet lateral COM sliding, and water slab Z-buffer (supports AA `P` and Martini `PO4`) |
| `dssp` | centered `.xtc` | Vectorized Kabsch–Sander secondary structure timeline (`Helix`/`Sheet`/`Coil` %) and per-residue occupancy |

### Tier 2 — Extended Membrane & Convergence QC (`--metrics tier2`)

| Metric | Data Source | What It Checks |
|---|---|---|
| `density_z` | centered `.xtc` | Post-burn-in 1D mass-density profiles along Z (`Water`, `Lipid tails`, `Lipid headgroups`, `Protein`), ion molarity (`Cations`/`Anions` mM), bulk water density, and protein-excluded hydrophobic-core water-leak QC |
| `order_params` | centered `.xtc` | Vectorized lipid acyl-chain deuterium order parameters (`|S_CD|` for all-atom CHARMM36m `sn-1`/`sn-2`/sphingomyelin, or `P_2` for Martini 3 CG) and fluid vs. gel-phase check |
| `lipid_equil` | centered `.xtc` | Annular first-shell lipid counts, per-species composition & enrichment ratio vs. time (lateral mixing convergence detector), and hysteresis-filtered phospholipid & sterol flip-flop counting |
| `oligomer_geom` | centered `.xtc` | Anisotropic radius of gyration (`Rg_total`, `Rg_xy`, `Rg_z`) and pairwise inter-chain COM distance timelines & stationary matrix |

### System-Specific Metrics (Opt-In — Excluded from `--metrics all`)

| Metric | System Preset | Data Source | What It Checks |
|---|---|---|---|
| `aqp4_pore` | `--metrics aqp4` *(AQP4-specific)* | centered `.xtc` | Pure-Python HOLE-equivalent pore radius profiles $R(z)$ across all 4 monomeric water channels (plus optional `--pore-include-central` 4-fold plug), ar/R (`F77/H201/A210/R216`), NPA (`N97/N213`, $z=0$), and cytoplasmic pH-gate (`H95/I174`) bottlenecks, single-file pore hydration profiles, pore-lining residue occupancies, and homotetramer pore symmetry QC (optional `--pore-backend hole` for external HOLE binary) |

### Executive Dashboard (Automatic & Incremental)
- `qc_report` — aggregates every metric present in `analysis/` (both universal Tier 1/2 and system-specific metrics such as `aqp4_pore`) into `qc_report/qc_report.html`, `qc_report.md`, `qc_checks.csv`, and `qc_report.json`. Re-running a subset of metrics (e.g., `--metrics aqp4_pore` or `--metrics rmsd`) **preserves all other metrics already saved in `analysis/`** and overwrites only the recalculated metric(s). Use `--report-only` to rebuild `qc_report/` immediately from existing folders without loading trajectories, or `--fresh-report` to include only metrics from the current invocation.

## Expected Directory Layout & Naming Convention

Follows the `<pdbcode>_<details>_<description>_sys<N>` scheme, with CHARMM-GUI / GROMACS equilibration and production outputs inside each `sys<N>/`:

```text
<system_top_dir>/                                      # e.g., 8V8S_POPC100/
├── sys1/
│   ├── step6.0_minimization.{edr,log,tpr,gro}
│   ├── step6.1_equilibration.{edr,log,xtc,tpr,gro}
│   ├── ...
│   ├── step6.6_equilibration.{edr,log,xtc,tpr,gro}
│   ├── step7_production.{edr,log,xtc,tpr,gro}
│   ├── 8V8S_POPC100_concat_sys1.xtc                   # concatenated equil + prod
│   ├── 8V8S_POPC100_center_sys1.xtc                   # auto-selected centered trajectory
│   ├── 8V8S_POPC100_center_sys1.tpr                   # auto-selected topology
│   └── 8V8S_POPC100_center_sys1.gro                   # auto-selected coordinates
├── sys2/
│   └── ...
└── analysis/                                          # run script from here (or pass --root)
    ├── edr_audit/
    ├── rmsd/
    ├── rmsf/
    ├── pbc_mindist/
    ├── membrane_qc/
    ├── dssp/
    └── qc_report/
        ├── qc_report.html                             # open this first!
        ├── qc_report.md
        ├── qc_checks.csv
        └── qc_report.json
```

When multiple `.xtc`/`.tpr`/`.gro` files exist in `sys<N>/`, the pipeline automatically selects `*_center_sys<N>.{xtc,tpr,gro}` without requiring `--xtc-pattern` overrides.

## Quick Start

### Zero-setup run with `uv` (recommended)

`run_analysis.py` embeds PEP 723 dependency metadata (`MDAnalysis`, `pyedr`, `scipy`, `numpy`, `pandas`, `matplotlib`, `plotly`, `Pillow`):

```bash
cd /path/to/8V8S_POPC100/analysis

# 1. Right after equilibration (fast .edr + .log audit; no centered .xtc required):
uv run ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --metrics edr_audit --target-temp 310

# 2. Tier 1 universal core QC on production:
uv run ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --metrics tier1 --burn-in-ns 100 --target-temp 310

# 3. Tier 2 extended membrane & convergence QC (density_z, order_params, lipid_equil, oligomer_geom):
uv run ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --metrics tier2 --burn-in-ns 100

# 4. Run ALL universal Tier 1 + Tier 2 QC metrics together (default --metrics all):
uv run ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --burn-in-ns 100 --target-temp 310

# 5. Run AQP4-specific water-channel pore profile analysis (automatically merges into existing qc_report/)
uv run ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --metrics aqp4_pore --burn-in-ns 100 --pore-stride 10
uv run ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --metrics all aqp4 --burn-in-ns 100 --target-temp 310

# 6. Rebuild qc_report/ from all metric folders already present in analysis/ (fast, no trajectories needed):
uv run ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --report-only
```

### Existing conda / virtualenv

```bash
pip install -r ~/repos/bioscripts/silico_lab_PWR/md_analysis/requirements.txt
cd /path/to/8V8S_POPC100/analysis
python ~/repos/bioscripts/silico_lab_PWR/md_analysis/run_analysis.py --burn-in-ns 100
```

## Common CLI Options

```bash
# List all registered metrics and whether they require a trajectory
python run_analysis.py --list-metrics

# Explicit TM-core selection + striding for fast inspection of long trajectories
# (canonical per-chain resids are restored automatically from paired *_center_sysN.gro when loaded via .tpr)
python run_analysis.py --burn-in-ns 150 --step 5 --tm-selection "protein and backbone and resid 35:250"

# Separate production .edr burn-in if your centered .xtc includes equilibration time while step7.edr starts at t=0
python run_analysis.py --burn-in-ns 150 --edr-burn-in-ns 50 --target-temp 310

# Run a targeted subset of metrics
python run_analysis.py --metrics rmsd rmsf pbc_mindist --burn-in-ns 100

# Override trajectory/topology globs (e.g. non-standard filenames)
python run_analysis.py --xtc-pattern "*center*.xtc" --tpr-pattern "step7*.tpr"

# Compare RMSD against an experimental cryo-EM/PDB structure
python run_analysis.py --metrics rmsd --rmsd-ref-mode file --rmsd-ref-file ../../structures/8v8s.pdb

# Martini 3 coarse-grained run (auto-detects PO4 headgroups; skip all-atom DSSP)
python run_analysis.py --metrics edr_audit rmsd rmsf pbc_mindist membrane_qc \
    --rmsd-selection "name BB" --rmsf-selection "name BB" --pbc-selection "name BB"
```

## Extending With Tier 2 or System-Specific Metrics

1. Subclass `BaseMetric` in `md_analysis/metrics/<my_metric>.py` (`requires_trajectory = True/False`, optional `system_specific = "AQP4"` to keep it opt-in outside `--metrics all`, optional `add_cli_arguments` and `evaluate_qc` hooks).
2. Reuse `md_analysis.plotting.common` for multi-panel series, multi-observable grids, or heatmaps.
3. Register it in `md_analysis/metrics/__init__.py` via `register_metric(...)`.

## Running Tests

```bash
# Pure-Python unit tests (zero third-party packages required)
python3 -m unittest discover -s tests -v

# Full integration suite (synthetic 4-chain α-helical membrane protein + bilayer + logs)
uv run --python 3.12 --with MDAnalysis --with pyedr --with scipy --with numpy --with pandas \
    --with matplotlib --with plotly --with Pillow \
    python -m unittest discover -s tests -v
```
