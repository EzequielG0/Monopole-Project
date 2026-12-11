# The Charge-Monopole System: Field Angular Momentum, Numerical Referee, and LLM Evaluation

**Course:** FIS 4601E — Electromagnetic Theory, Universidad San Francisco de Quito (USFQ)  
**Author:** Martin Ezequiel Guerrero (ID: `00335767`, N = 67)  
**Date:** December 2026

## Overview

This repository contains the compiled final report, Python numerical referee scripts, generated figures, validation logs, and AI disclosure documentation for the individual Electromagnetic Theory project on the static and dynamical charge-monopole system:

1. **Part 1 — Theory:** Derivation of the static electromagnetic field angular momentum $`\vec{L}_{\text{field}} = -g\hat{d}`$ (independent of separation $`d`$), the exact finite-sphere cutoff difference $`+\frac{2}{3}g(d/R)\hat{z}`$, Dirac's quantization condition, Poincaré cone dynamics, and the optional extension proving vanishing field linear momentum ($`\vec{P}_{\text{field}} = \vec{0}`$) and origin-shift invariance.
2. **Part 2 — Numerical Referee:** Two self-contained Python scripts validating every theoretical prediction through conservation checks, analytic limiting cases, and multi-parameter convergence studies.
3. **Part 3 — LLM Evaluation:** Adversarial testing of two freely available LLMs (`Claude Haiku 5.5 Low Effort` and `ChatGPT Free GPT-6`) across 30 independent runs (two physics traps and one sycophancy test), audited quantitatively against Parts 1 and 2.

## Assigned Student Parameters (N = 67)

In dimensionless units ($m = r_0 = v_0 = 1$):
- Dimensionless coupling: $\kappa = 0.5 + N / 100 = 1.17$
- Initial launch angle: $\theta_0 = 30^\circ + N / 2 = 63.5^\circ$

## Repository Structure

```text
.
├── README.md                    # Project overview and reproduction instructions
├── AI_LOG.md                    # Full disclosure of AI assistance and conversation links
├── requirements.txt             # Python dependencies
├── Final_Report_FIS4601E.pdf    # Compiled final report (Parts 1–3, reflection, and appendix)
├── sim_a_trajectory.py          # Part 2 — Simulation A (Poincaré cone ODE & validation)
├── sim_b_field_integral.py      # Part 2 — Simulation B (2D/3D field integral & bonus)
├── sim_a_3d_cone.png            # Simulation A figure: 3D trajectory on the Poincaré cone
├── sim_a_conservation.png       # Simulation A figure: L(t) precession vs. conserved invariants
├── sim_a_convergence.png        # Simulation A figure: RK45 vs. DOP853 tolerance convergence
├── sim_b_d_independence.png     # Simulation B figure: d-independence and integrand density map
├── sim_b_convergence.png        # Simulation B figure: N, outer cutoff R, and excision delta studies
├── results-sim_a.txt            # Saved terminal validation report for Simulation A
├── results-sim_b.txt            # Saved terminal validation report for Simulation B
└── llm_test_notes.txt           # Part 3 prompts, 30-run logs, reference proofs, and failure analysis
```

## Reproducing All Figures and Numerical Validation Logs

### 1. Environment Setup

Python 3.10+ is recommended. Clone the repository and install the required packages:

```bash
git clone https://github.com/EzequielG0/Monopole-Project.git
cd Monopole-Project
pip install -r requirements.txt
```

### 2. Run Simulation A (Trajectory in a Fixed Monopole Field)

```bash
python sim_a_trajectory.py
```

This script integrates the dimensionless equations of motion with `scipy.integrate.solve_ivp` (`RK45` and `DOP853`), prints the analytic predictions, conservation diagnostics, three limiting-case checks ($\kappa = 0$, $\theta_0 = 0$, and incoming $\theta_0 = 120^\circ$), and the tolerance convergence table (`rtol` from $10^{-4}$ to $10^{-12}$), and automatically writes regenerated 300 dpi figures into a local `figures/` directory (`sim_a_3d_cone.png`, `sim_a_conservation.png`, and `sim_a_convergence.png`; pre-generated copies are included at the repository root).

To also save the full terminal output:

```bash
python sim_a_trajectory.py > results-sim_a.txt
```

### 3. Run Simulation B (Static Field Angular Momentum Integral & Optional Bonus)

```bash
python sim_b_field_integral.py
```

This script performs the full 3D cylindrical verification (confirming $L_x = L_y = 0$, $L_z/g = -1$, $\vec{P}_{\text{field}} = \vec{0}$, and origin-shift invariance), sweeps the separation $d \in [0.1, 10]$ using fixed-scale trigonometric compactification, runs convergence studies over Gauss-Legendre panel resolution $N$, outer spherical cutoff $R$ (matching the exact $\frac{2}{3}d/R$ law), and axial core excision $\delta$ (matching $`O((\delta/d)^2)`$), and automatically writes regenerated 300 dpi figures into a local `figures/` directory (`sim_b_d_independence.png` and `sim_b_convergence.png`; pre-generated copies are included at the repository root).

To also save the full terminal output:

```bash
python sim_b_field_integral.py > results-sim_b.txt
```

## Key Figures

### Simulation A — Trajectory in a Fixed Monopole Field

![3D trajectory on the Poincaré cone](sim_a_3d_cone.png)

![Angular momentum precession vs. conserved invariants](sim_a_conservation.png)

![RK45 vs. DOP853 tolerance convergence](sim_a_convergence.png)

### Simulation B — Static Field Angular Momentum Integral

![Separation d-independence and integrand density map](sim_b_d_independence.png)

![Convergence over N, outer cutoff R, and axial core excision delta](sim_b_convergence.png)

## Final Report & AI Usage Disclosure

- The compiled report is available in [`Final_Report_FIS4601E.pdf`](Final_Report_FIS4601E.pdf).
- All AI-assisted conversations used during the project (theory verification, simulation development, LLM run auditing, and report formatting) are documented with public links in [`AI_LOG.md`](AI_LOG.md).
- All 30 independent Part 3 evaluation runs and their public links are documented in the Appendix of the report and in [`llm_test_notes.txt`](llm_test_notes.txt).
