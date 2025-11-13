# Reflective Holonomy: GR-QM Interface

**Validation Code and Reproducibility Package**

This repository contains the computational validation suite for the paper:

**"Reflective Holonomy as an Operational Interface Between General Relativity and Quantum Measurement"**

**Author:** Anoop Madhusudanan
**Affiliation:** Independent Researcher, Antifold.com
**Email:** amazedsaint@gmail.com
**ORCID:** 0009-0004-0660-9199

---

## Overview

This code validates the core claims of reflective holonomy as an operational bridge between general relativity and quantum measurement. It demonstrates:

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

All numerical claims in the paper are cross-validated against these files:

- `fig1_channel_verification.csv`: 21 σ points, MC vs analytic
- `fig2_sigma_gamma_ramsey.csv`: 2001 timesteps, Lindblad integration
- `fig3_chsh_theory.csv`: 201 σ values, CHSH theory
- `fig3_chsh_mc_check.csv`: 5 MC verification points
- `fig4_curvature_bounds.csv`: 7 interrogation times, V bounds
- `fig5_out_fit_data.csv`: 5 Ramsey points for λ fitting
- `fig5_out_summary.json`: OUT results (λ_fit, S_pred vs S_true)

## Key Results

### Random-Unitary Channel (Figure 1)

Validates that averaging over unlogged holonomy R_z(θ) with θ ~ N(0, σ²) produces pure dephasing with attenuation η = e^(-σ²/2).

**Maximum MC vs analytic difference:** < 10^(-4)

### CHSH Anomaly Pattern (Figure 3)

Theory: **S = √2(1 + e^(-σ²))**

This closed-form law explains the "mysteriously depressed" CHSH values with three damped correlators and one stable correlator observed in real Bell experiments.

### OUT Demonstration (Figure 5)

Synthetic Earth-scale run:
- λ_true = 5.0 × 10^18 m²/s
- λ_fit = 6.135 × 10^18 m²/s (fitted on Ramsey data)
- S_pred = 2.79085 vs S_true = 2.79308 (0.08% error)

**One parameter fit, zero-parameter prediction.**

### Curvature Bounds (Figure 4)

Earth surface: λ ≲ 1.7 × 10^19 m²/s (from V ≥ 0.98 at T = 20 s)

Curvature-only contribution is ~10^(-3) to 10^(-4) of typical engineering PSDs, confirming that framework's practical value is in isolating/inverting engineering noise, not measuring GR curvature.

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

**Every numerical claim in the paper has a corresponding data file.**

This follows the "validation-first" workflow:
1. Write verification code
2. Run validation, save results
3. Reference data files in paper text
4. Never state a claim without computational evidence

## Reproducibility

All results are deterministic (fixed random seeds) and reproduce exactly across platforms. To verify:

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

**Conservative Tone Notice:** This framework requires **no modifications to either general relativity or quantum mechanics**. It provides an operational, falsifiable test: per-shot holonomy logging and inversion should recover quantum-limited performance. Any irreducible residual isolates non-holonomic physics.
