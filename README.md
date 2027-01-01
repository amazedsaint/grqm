# Reflective Holonomy: GR-QM Interface

**Simulation and reproducibility package**

The [Ramsey fit](code/figures.py) uses five synthetic measurements. Its CHSH prediction is a comparison within the assumed noise model. The separate [CHSH simulation](out/tables/fig3_chsh_mc_check.csv) returns zero at all five noise levels, including zero noise, where the formula predicts 2.828. This discrepancy needs to be resolved before the simulation can support the formula.

This repository contains the computational validation suite for the paper:

**"Reflective Holonomy as an Operational Interface Between General Relativity and Quantum Measurement"**

**Author:** Anoop Madhusudanan
**Affiliation:** Independent Researcher, Antifold.com
**Email:** amazedsaint@gmail.com
**ORCID:** 0009-0004-0660-9199

---

## Overview

The code explores how unobserved rotations could affect quantum measurements. It covers the following calculations.

1. **Random-unitary channel verification**: Monte-Carlo vs analytic dephasing
2. **Lindblad master equation**: Rate γ(t) = ¼dσ²/dt from holonomy variance
3. **Ramsey interferometry**: Visibility V(t) = e^(-σ²/2)
4. **Bell-CHSH anomaly**: S = √2(1 + e^(-σ²))
5. **Curvature scaling**: dσ²/dτ = λ√K
6. **Operational Unification Test (OUT)**: One-parameter fit on Ramsey, predict CHSH

## Repository Structure

```
grqm/
├── code/
│   ├── run_all.py              # Main entry point
│   ├── figures.py              # Generate all 6 figures
│   ├── holonomy_utils.py       # Quantum channel calculations
│   └── kernel_models.py        # Curvature scaling models
├── out/
│   ├── figures/                # Generated PNG figures
│   └── tables/                 # Generated CSV/JSON validation data
└── README.md
```

## Quick Start

### Requirements

- Python 3.7+
- NumPy
- Pandas
- Matplotlib

Install dependencies:

```bash
pip install numpy pandas matplotlib
```

### Running the Full Validation Suite

```bash
cd code
python run_all.py
```

This generates:
- **6 figures** in `out/figures/`
- **7 data tables** in `out/tables/`

## Generated Outputs

### Figures

1. **fig1_channel.png**: Random R_z(θ) channel vs analytic η = e^(-σ²/2)
2. **fig2a_sigma_gamma.png**: σ²(t) and Lindblad rate γ(t)
3. **fig2b_ramsey_visibility.png**: Ramsey visibility V(t)
4. **fig3_chsh_vs_sigma.png**: CHSH S vs holonomy jitter σ
5. **fig4_curvature_visibility.png**: Earth surface curvature bounds
6. **fig5_out_fit.png**: OUT demonstration (fit λ, predict CHSH)

### Data Tables

These files record the calculations and allow comparisons with the proposed formulas.

- `fig1_channel_verification.csv`: 21 σ points, MC vs analytic
- `fig2_sigma_gamma_ramsey.csv` gives the analytic rate and visibility at 2,001 times
- `fig3_chsh_theory.csv`: 201 σ values, CHSH theory
- `fig3_chsh_mc_check.csv` compares the simulation and formula at five points
- `fig4_curvature_bounds.csv`: 7 interrogation times, V bounds
- `fig5_out_fit_data.csv`: 5 Ramsey points for λ fitting
- `fig5_out_summary.json`: OUT results (λ_fit, S_pred vs S_true)

## Key Results

### Random-Unitary Channel (Figure 1)

Validates that averaging over unlogged holonomy R_z(θ) with θ ~ N(0, σ²) produces pure dephasing with attenuation η = e^(-σ²/2).

The largest absolute difference in the [21 sampled points](out/tables/fig1_channel_verification.csv) is 0.01778 at σ = 1.9 radians. Each point uses 5,000 draws.

### CHSH Anomaly Pattern (Figure 3)

Theory: **S = √2(1 + e^(-σ²))**

In [the current implementation](code/holonomy_utils.py), the chosen detector axes and signs make the first two correlations cancel in the sum, while the last two cancel in the difference. The experiment therefore cannot establish a cause for reduced CHSH scores in Bell data.

### OUT Demonstration (Figure 5)

Synthetic Earth-scale run:
- λ_true = 5.0 × 10^18 m²/s
- λ_fit = 6.135 × 10^18 m²/s (fitted on Ramsey data)
- S_pred = 2.79085 vs S_true = 2.79308 (0.08% error)

**One parameter fit, zero-parameter prediction.**

### Curvature Bounds (Figure 4)

Earth surface: λ ≲ 1.7 × 10^19 m²/s (from V ≥ 0.98 at T = 20 s)

The [curvature bound](code/figures.py) assumes a minimum visibility of 0.98. It is conditional on that input and the proposed scaling law.

## Physical Constants

All calculations use SI units:
- G = 6.67430 × 10^(-11) m³/(kg·s²)
- c = 299,792,458 m/s
- M_Earth = 5.9722 × 10^24 kg
- R_Earth = 6,371,000 m

Earth surface Kretschmann scalar:
- √K_⊕ ≈ 1.19 × 10^(-22) m^(-2)

## Code Architecture

### holonomy_utils.py

Core quantum channel operations:
- `rz(theta)`: SU(2) rotation about z-axis
- `random_rz_channel_on_rho()`: Monte-Carlo average over R_z(θ)
- `chsh_S_axis_locked_sigma()`: Analytic CHSH formula
- `chsh_S_axis_locked_sigma_mc()`: Monte-Carlo verification
- `lindblad_step_dephasing_z()`: Pure dephasing Lindblad integrator

### kernel_models.py

Curvature scaling and variance kernels:
- `sqrtK_earth_surface()`: √K at Earth surface
- `sqrtK_at_radius(r)`: √K at arbitrary radius
- `sigma2_from_kernel()`: Integrate dσ²/dτ = λ√K + PSD(t)
- `psd_saturating_A_T()`: Engineering PSD model

### figures.py

Six figure-generation functions, each:
1. Computes results from first principles
2. Saves validation data to CSV/JSON
3. Generates publication-quality PNG

## Validation Philosophy

The tables preserve the numerical outputs, including discrepancies between predictions and simulations.

This follows the "validation-first" workflow:
1. Write verification code
2. Run validation, save results
3. Reference data files in paper text
4. Never state a claim without computational evidence

## Reproducibility

The simulations use fixed seeds. Compare numeric columns with the saved tables. File checksums can vary with library versions and formatting.

```bash
python code/run_all.py
md5sum out/tables/*.csv out/tables/*.json
```

Compare checksums with published data.

## Citation

If you use this code, please cite:

```
Anoop Madhusudanan (2025).
Reflective Holonomy as an Operational Interface Between
General Relativity and Quantum Measurement.
Code: https://github.com/amazedsaint/grqm
```

## License

MIT License - see code for details.

## Contact

**Anoop Madhusudanan**
Independent Researcher, Antifold.com
amazedsaint@gmail.com
ORCID: 0009-0004-0660-9199

---

The proposed experiment would record and invert the rotation on each shot. Interpreting any remaining loss of visibility would require separate controls for instrument noise and calibration error.
