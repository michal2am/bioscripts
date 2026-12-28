# MD QC Metrics Reference

Compact guide to all Tier 1 and Tier 2 metrics implemented in `md_analysis/`, including core equations and what each metric validates.

---

## Global Diagnostics (Applied Across Metrics)

- **Stationary Window & Linear Drift:** Equilibrium summaries and drift checks use all frames with $t \ge t_{\text{burn-in}}$ (or the second half of the trajectory when `--burn-in-ns 0`). Secular drift over a stationary window $[t_0, t_1]$ is quantified by ordinary least-squares linear regression:
  $$\Delta y = m\,(t_1 - t_0), \qquad m = \frac{\sum_k (t_k - \bar{t})(y_k - \bar{y})}{\sum_k (t_k - \bar{t})^2}$$
- **Trajectory Time-Axis Audit (`trajectory`):** Checks that timestamps `ts.time` increase strictly monotonically (flagging backwards jumps from `trjcat` resets or duplicate frames) and verifies that `--burn-in-ns` does not exceed the trajectory length.

---

## Tier 1 — Universal Core QC (`--metrics tier1`)

### 1. `edr_audit` — Thermodynamics, Box & Log Health
Parses GROMACS `.log` and `.edr` files across minimization (`step6.0`), staged equilibration (`step6.1–6.6`, cumulative time), and multi-part production (`step7*`, continuous deduplicated time) without requiring a trajectory. Verifies minimization convergence ($F_{\max}$), zero LINCS/SETTLE/fatal errors in production, thermostat stability across all coupling groups ($T$, `T-SOLU`, `T-MEMB`, `T-SOLV`), smooth restraint release (`Position Rest.`), lateral box stability ($L_x, L_y, L_z$), and tensionless bilayer balance ($\gamma L_z = \text{\#Surf*SurfTen} \approx 0$):
$$\gamma L_z = \frac{L_z}{2}\left[P_{zz} - \frac{1}{2}(P_{xx} + P_{yy})\right]$$

### 2. `rmsd` — Protein Structural Stability & 2D Pairwise RMSD
Measures backbone/Cα deviation from a reference structure after optimal Kabsch rigid-body superposition (translation + rotation) for the whole protein, each chain (`self`-aligned internal stability or `whole`-aligned quaternary motion), and stratified **TM core vs. extramembrane loops**:
$$\mathrm{RMSD}(t) = \sqrt{\frac{1}{N}\sum_{i=1}^{N} \left\|\mathbf{R}(t)\,\mathbf{r}_i(t) - \mathbf{r}_i^{\text{ref}}\right\|^2}$$
Also computes a symmetric **2D pairwise RMSD matrix**, $M_{ab} = \mathrm{RMSD}(\mathbf{X}(t_a), \mathbf{X}(t_b))$, on subsampled frames; a uniform low-RMSD square block along the upper-right diagonal confirms stationary sampling rather than slow continuous drift.

### 3. `rmsf` — Per-Residue Flexibility
Quantifies local atomic fluctuations per residue (typically Cα) strictly over the post-burn-in window after two-pass Kabsch alignment onto the time-averaged structure $\langle\mathbf{r}_i\rangle$:
$$\mathrm{RMSF}_i = \sqrt{\left\langle \left\|\mathbf{r}_i(t) - \langle\mathbf{r}_i\rangle\right\|^2 \right\rangle}$$
Confirms rigid transmembrane helices (low valleys, ~0.5–1.5 Å), expected loop flexibility, and subunit symmetry across identical chains in homooligomers.

### 4. `pbc_mindist` — Periodic Image Distance & Oligomer Integrity
Computes the exact minimum Euclidean distance between the protein and its own periodic images across all 26 neighboring unit cells (reported overall, laterally in XY, and vertically along Z) for orthorhombic or triclinic boxes:
$$d_{\min}(t) = \min_{\mathbf{n} \in \{-1,0,1\}^3 \setminus \{\mathbf{0}\}} \min_{i,j} \left\|\mathbf{r}_i(t) - \left(\mathbf{r}_j(t) + \mathbf{H}\mathbf{n}\right)\right\|$$
Must stay well above the nonbonded cutoff (`> 12 Å`, recommended `≥ 25 Å`) to prevent periodic self-interaction. Also flags broken PBC centering by checking both frame-to-frame inter-chain COM jumps and frame-0/per-frame raw vs. minimum-image subunit splits.

### 5. `membrane_qc` — Bilayer Geometry & Protein Embedding
Tracks bilayer health and protein–membrane orientation using a PBC-safe circular-mean midplane $z_{\text{mid}}$ computed from phospholipid headgroups (`P`/`P31` in all-atom, `PO4` in Martini):
$$z_{\text{mid}} = \frac{L_z}{2\pi}\,\mathrm{atan2}\!\left(\left\langle \sin\frac{2\pi z_i}{L_z}\right\rangle,\, \left\langle \cos\frac{2\pi z_i}{L_z}\right\rangle\right)$$
From wrapped coordinates $\Delta z_i = z_i - z_{\text{mid}}$, it measures:
- **Bilayer thickness:** $D_{PP} = \langle \Delta z\rangle_{\text{upper}} - \langle \Delta z\rangle_{\text{lower}}$ and **water slab buffer** $L_z - D_{PP}$.
- **Box area & apparent APL:** $A_{\text{box}} = \|\mathbf{a} \times \mathbf{b}\|$ and $\mathrm{APL}_{\text{app}} = A_{\text{box}} / (N_{\text{lipids}}/2)$.
- **Protein Z-offset & TM tilt:** Vertical embedding $\Delta z_{\text{prot}} = \langle z_{\text{TM}}\rangle - z_{\text{mid}}$ and rigid-body tilt angle $\theta(t) = \arccos(|\mathbf{R}(t)_{zz}|)$ from the Kabsch rotation $\mathbf{R}(t)$ mapping frame-0 TM coordinates to frame $t$.
- **Inter-leaflet sliding:** Cumulative unwrapped lateral drift $|\Delta\mathbf{r}_{xy}^{\text{upper}}(t) - \Delta\mathbf{r}_{xy}^{\text{lower}}(t)|$, distinguishing normal thermal Brownian diffusion from ballistic GROMACS COM-removal artifacts.

### 6. `dssp` — Secondary Structure Retention
Assigns 3-state secondary structure (Helix `H`, β-Sheet `E`, Coil `C`) per residue via Kabsch–Sander electrostatic backbone H-bond energies using virtual amide hydrogens:
$$E_{\text{HB}} = 0.084 \times 332 \left(\frac{1}{r_{\text{ON}}} + \frac{1}{r_{\text{CH}}} - \frac{1}{r_{\text{OH}}} - \frac{1}{r_{\text{CN}}}\right)\ \text{kcal/mol} \quad (\text{H-bond if } E_{\text{HB}} < -0.5)$$
Tracks Helix/Sheet/Coil percentages over time and per-residue occupancy, verifying that transmembrane helices and β-strands do not unravel relative to frame 0.

---

## Tier 2 — Extended Membrane & Convergence QC (`--metrics tier2`)

### 7. `density_z` — 1D Z-Density & Water-Leak Profiles
Histograms post-burn-in mass density (water, lipid tails, lipid headgroups, protein) and ion molarity (cations, anions) into bins of width $\Delta z$ centered at $z_{\text{mid}} = 0$:
$$\rho(z_k) = \frac{\sum_{i \in k} m_i}{A_{\text{box}}\,\Delta z}\times 1660.54\ \text{kg/m}^3, \qquad c(z_k) = \frac{N_k}{A_{\text{box}}\,\Delta z}\times 1.6605\times 10^6\ \text{mM}$$
Checks bimodal headgroup peaks, bulk water density on protein-free solvent slabs (~990–1000 kg/m³ for TIP3P), and **bulk-lipid hydrophobic core water leaks** ($|z| \le 8\ \text{Å}$, excluding waters within 6 Å of protein so legitimate channel pores do not false-alarm).

### 8. `order_params` — Lipid Acyl-Chain Order Parameters ($|S_{\text{CD}}|$ / $P_2$)
Computes the orientational order of lipid acyl C–H bond vectors relative to the bilayer normal $\hat{z}$ (or consecutive tail bead vectors $P_2$ in Martini CG) over post-burn-in frames:
$$S_{\text{CD}} = \frac{1}{2}\left\langle 3\cos^2\theta_{\text{C–H}} - 1\right\rangle$$
Verifies that the bilayer remains in a physiological fluid phase (e.g., $|S_{\text{CD}}| \approx 0.20$ for fluid POPC `sn-1`, rising to `~0.30–0.40` with cholesterol) and has not undergone artificial gel-phase freezing ($|S_{\text{CD}}| > 0.46$).

### 9. `lipid_equil` — Annular Shell Convergence & Leaflet Flip-Flops
Identifies all lipids within a heavy-atom contact cutoff (default `5 Å`) of the protein at each frame to track total annular lipid count, per-species annular fraction $f_s^{\text{annular}}(t)$, and local enrichment ratio:
$$E_s(t) = \frac{f_s^{\text{annular}}(t)}{f_s^{\text{bulk}}}$$
Provides an objective lateral-mixing convergence test for cholesterol/multi-component membranes. Also tracks upper/lower leaflet lipid counts and confirmed flip-flops using a $\pm 5\ \text{Å}$ hysteresis buffer around $z_{\text{mid}}$ (phospholipid flip-flops should be 0; sterol flip-flops serve as a leaflet-asymmetry diagnostic).

### 10. `oligomer_geom` — Anisotropic Radius of Gyration & Subunit Packing
Decomposes mass-weighted global protein compactness into lateral (membrane-plane) and normal (bilayer-axis) components:
$$R_{g,xy} = \sqrt{\frac{\sum_i m_i\left[(x_i-x_{\text{cm}})^2+(y_i-y_{\text{cm}})^2\right]}{\sum_i m_i}}, \quad R_{g,z} = \sqrt{\frac{\sum_i m_i(z_i-z_{\text{cm}})^2}{\sum_i m_i}}, \quad R_g = \sqrt{R_{g,xy}^2 + R_{g,z}^2}$$
For multi-chain complexes, also tracks all pairwise inter-chain COM distances $d_{ab}(t) = \|\mathbf{r}_{\text{cm}}^{(a)}(t) - \mathbf{r}_{\text{cm}}^{(b)}(t)\|$ to detect subunit splaying, dissociation, or asymmetric quaternary collapse.

---

## System-Specific Metrics (Opt-In — Excluded from `--metrics all`)

### 11. `aqp4_pore` — AQP4 Water Channel Pore Profiles, Hydration & Gating (`--metrics aqp4` / `--metrics aqp4_pore`)
**Scope:** Strictly **AQP4-specific** (auto-detects chains containing canonical human AQP4-M1 `P55087` landmarks and automatically skips non-AQP4 partner chains such as Fab domains; supports `--aqp4-resid-offset -22` for legacy M23 numbering).

Computes frame-by-frame and post-burn-in averaged pore radius profiles $R(z)$ across all 4 monomeric water channels (plus optionally the central 4-fold hydrophobic pore via `--pore-include-central`) using a deterministic, pure-Python HOLE-equivalent spherical-probe solver (Smart et al., *J. Mol. Graph.* 1996; optional external HOLE binary via `--pore-backend hole`):
$$R(z) = \max_{(x,y)\in\Omega(z)} \min_{i \in \mathcal{A}_{\text{protein}}} \left(\sqrt{(x - x_i)^2 + (y - y_i)^2 + (z - z_i)^2} - r_{\text{vdW},i}\right)$$
- **Canonical Orientation & Landmarks:** Each monomer's axial coordinate $z$ is centered at its NPA motif Cα midpoint (`Asn97`, `Asn213`, $z = 0$) and auto-oriented so $z < 0$ is **Cytoplasmic** (`His95` / CE pH gate, `[-10.0, -4.5] Å`) and $z > 0$ is **Extracellular** (`ar/R` selectivity filter `Phe77/His201/Ala210/Arg216`, `[+4.5, +10.5] Å`).
- **van der Waals Radii:** Defaults to HOLE `simple2.rad` (`--pore-vdw-set hole_simple`: C=1.85, O=1.65, N=1.75, S=2.00, H=1.00, P=2.10 Å; optional `bondi` or `--pore-heavy-only`).
- **Companion Biophysical Observables:** Tracks per-frame bottleneck radii ($R_{\min,\text{core}}$, $R_{\min,\text{ar/R}}$, $R_{\min,\text{NPA}}$, $R_{\min,\text{CE}}$), per-gate open fractions (`arR_open_fraction`, `CE_open_fraction`, `dual_open_fraction` at `--pore-open-threshold`, default `0.80 Å` all-atom / `0.90 Å` heavy-only), canonical sidechain gating distances (`Arg216–His201`, `His95–Ile174`), top pore-lining wall atoms per $z$-bin, and CHAP-inspired single-file water linear density along each monomer's curved centerline ($N_{\text{waters}}$ inside $z \in [-10, +10]\ \text{Å}$).
- **AQP4 QC Checks:** Validates steady-state `ar/R` radius (`0.60–1.85 Å`, WARN `0.45–2.30 Å`), single-file core non-collapse (`≥ 0.50 Å`, WARN `≥ 0.35 Å`), homotetramer subunit symmetry (`Δr_arR ≤ 0.45 Å`, WARN `≤ 0.70 Å`), single-file hydration (`4.5–10.5` waters/pore), and (when enabled) central 4-fold hydrophobic plug integrity (`≤ 1.30 Å`).
