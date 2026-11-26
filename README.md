# Anisotropic Dendritic Solidification via Second-Order Original-Energy-Dissipative CSRK and 2:1-Balanced *hp* Spectral Elements

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Official MATLAB reproducibility repository for the manuscript:

> **A Second-Order Original-Energy-Dissipative Convex Splitting and Balanced-Tree $hp$ Spectral-Element Method for Thermodynamically Consistent Anisotropic Dendritic Solidification**  
> **Minghui Li**<sup>\*</sup>, **Zixian Liu**, and **Shipeng Xu**  
> *School of Mathematical Sciences, Jiangxi Science and Technology Normal University, Nanchang 330038, China*  
> <sup>\*</sup>Corresponding author: `minghuili_xmu@163.com`

## Highlights

- **Exact enthalpy-conserving gradient-flow formulation** under homogeneous Neumann (insulated) boundary conditions in 2D and 3D.
- **Unconditional dissipation of the *original* discrete free energy** via a global convex splitting (sextic latent-heat majorizer + explicit anisotropy Hessian stabilization $\mu_A$) paired with a midpoint-metric five-stage second-order convex-splitting Runge–Kutta (**CSRK**) scheme.
- **Explicit $O(N)$ conforming trace injection $J$** on fully **$2{:}1$-balanced nonmatching quadtrees (2D) and octrees (3D)** with machine-precision $H^1$-conformity ($\sim 10^{-16}$).
- **Moving-interface $[-0.98, 0.98]$ $hp$-adaptivity** with $Q_3$ interfacial enrichment, one-ring $Q_2$ thermal halo, $Q_1$ bulk coarsening, exact common-subdivision $L^2$ transfer, and energy-safe radial thermal projection.
- **Exact Schur-complement thermal elimination** and **matrix-free 3D sum-factorized Newton–PCG** solver.

---

## Repository Structure

```text
anisotropic-dendrite-csrk-hp/
├── setup_paths.m                                    # Adds core/, experiments/, and figures/ to MATLAB path
├── core/                                            # Reusable 2D/3D hp-SEM & CSRK solver library
│   ├── csrk_tableau.m                               # Exact 5-stage 2nd-order CSRK weights & pivots (Table 1)
│   ├── gll_gauss_tables.m                           # GLL nodes, Gauss–Legendre rules, barycentric interpolation
│   ├── li2d_anisotropy.m                            # 2D m-fold anisotropy A(g) & stabilization constant mu_A
│   ├── li2d_eval_operators.m                        # 2D original discrete energy, gradients & Hessians
│   ├── li2d_csrk_step.m                             # 2D midpoint-metric predictor + 5-stage Schur-Newton CSRK step
│   ├── quadtree_build_space.m                       # 2D 2:1-balanced quadtree trace injection J & operators
│   ├── quadtree_adapt_hp.m                          # 2D moving-interface hp adaptivity & radial thermal transfer
│   ├── exp2_dendrite_2d.m                           # Reusable 2D adaptive dendritic trajectory driver
│   ├── li3d_anisotropy.m                            # 3D cubic anisotropy A(g) & stabilization constant mu_A
│   ├── li3d_eval_operators.m                        # 3D matrix-free sum-factorized operators
│   ├── li3d_csrk_step.m                             # 3D midpoint-metric predictor + 5-stage Newton–PCG CSRK step
│   ├── octree_build_space.m                         # 3D 2:1-balanced octree trace injection J & operators
│   ├── octree_adapt_hp.m                            # 3D moving-interface hp adaptivity & radial thermal transfer
│   ├── exp3_dendrite_3d.m                           # Reusable 3D adaptive dendritic trajectory driver
│   └── tests/
│       ├── test_2d_solver.m                         # Fast 2D conformity & CSRK verification test
│       └── test_3d_solver.m                         # Fast 3D conformity & CSRK verification test
├── experiments/                                     # Paper experiments named 1-to-1 with Section 6
│   ├── exp1_1_convergence_2d.m                      # Example 1: 2D temporal & spatial h/p convergence
│   ├── exp1_2_csrk_vs_sav_bdf2.m                    # Example 1: Direct CSRK vs. SAV–BDF2 comparison
│   ├── exp2_1_fourfold_dendrite_2d.m                # Example 2: 2D fourfold dendrite (m=4, K=0.8, 1.0, 1.2)
│   ├── exp2_2_sixfold_snowflake_2d.m                # Example 2: 2D sixfold branching snowflake (m=6, K=0.90)
│   ├── exp2_3_asymmetric_rotated_multinuclei_2d.m   # Example 2: Full-domain rotated & 3-nuclei asymmetric growth
│   ├── exp2_4_ablation_2d.m                         # Example 2: 2D independent L6 Q4 spatial ablation
│   ├── exp3_1_cubic_dendrite_3d.m                   # Example 3: 3D cubic-anisotropy dendrite (delta=0.10, K=0.90)
│   └── exp3_2_ablation_3d.m                         # Example 3: 3D independent L5 Q4 spatial ablation
├── figures/                                         # Publication figure generators
│   ├── fig01_hp_schematic.m                         # Figure 1: 2:1 trace injection & nested zones schematic
│   ├── fig02_exp1_convergence.m                     # Figure 2: Example 1 convergence plots
│   ├── fig04_to_08_exp2_dendrites.m                 # Figures 4–8: Example 2 symmetric 2D dendrites
│   ├── fig10_to_11_exp3_3d.m                        # Figures 10–11: Example 3 3D isosurfaces & diagnostics
│   ├── fig12_ablation_pareto.m                      # Figure 12: Unified 2D/3D accuracy–cost Pareto frontiers
│   └── plot_helpers/                                # Shared plotting routines
└── results/                                         # Archived lightweight JSON/MAT benchmark summaries (all Tables 2–8)
    ├── exp1_accuracy_2d.json                        # Example 1: Tables 2–3
    ├── exp1_accuracy_2d.mat                         # Example 1: instant Figure 2 regeneration
    ├── csrk_vs_sav_2d.json                          # Example 1: Table 4 & Figure 3
    ├── exp2_symmetric_dendrite_summary.json         # Example 2: Table 5 (rows 1–4)
    ├── asymmetric_2d_summary.json                   # Example 2: Table 5 (rows 5–6)
    ├── equal_condition_accuracy_L6Q4ref.json        # Example 2: Table 6 & Figure 12(a)–(b)
    ├── exp3_3d_dendrite_summary.json                # Example 3: Table 7
    └── equal_condition_3d_ablation.json             # Example 3: Table 8 & Figure 12(c)–(d)
```

---

## Paper-to-Code Mapping

| Paper Section | Benchmark / Content | Tables & Figures | Experiment Script | Figure Script |
| :--- | :--- | :--- | :--- | :--- |
| Section 5.2 | $2{:}1$ trace injection & nested $hp$ zones schematic | Fig. 1 | — | `figures/fig01_hp_schematic.m` |
| Section 6.1 | Example 1: 2D temporal ($k$) & spatial ($h, p$) convergence | Tables 2–3, Fig. 2 | `experiments/exp1_1_convergence_2d.m` | `figures/fig02_exp1_convergence.m` |
| Section 6.1 | Example 1: Direct CSRK vs. SAV–BDF2 same-mesh benchmark | Table 4, Fig. 3 | `experiments/exp1_2_csrk_vs_sav_bdf2.m` | *(generated directly by script)* |
| Section 6.2 | Example 2: 2D fourfold dendrite ($m=4, K\in\{0.8, 1.0, 1.2\}$) | Table 5 (rows 1–3), Figs. 4–6 | `experiments/exp2_1_fourfold_dendrite_2d.m` | `figures/fig04_to_08_exp2_dendrites.m` |
| Section 6.2 | Example 2: 2D sixfold snowflake ($m=6, K=0.90$) | Table 5 (row 4), Figs. 7–8 | `experiments/exp2_2_sixfold_snowflake_2d.m` | `figures/fig04_to_08_exp2_dendrites.m` |
| Section 6.2 | Example 2: Full-domain rotated ($\theta_0=\pi/8$) & 3-nuclei growth | Table 5 (rows 5–6), Fig. 9 | `experiments/exp2_3_asymmetric_rotated_multinuclei_2d.m` | *(generated directly by script)* |
| Section 6.2 | Example 2: 2D equal-condition independent $L_6\,Q_4$ ablation | Table 6, Fig. 12(a)–(b) | `experiments/exp2_4_ablation_2d.m` | `figures/fig12_ablation_pareto.m` |
| Section 6.3 | Example 3: 3D cubic-anisotropy dendrite ($\delta=0.10, K=0.90$) | Table 7, Figs. 10–11 | `experiments/exp3_1_cubic_dendrite_3d.m` | `figures/fig10_to_11_exp3_3d.m` |
| Section 6.3 | Example 3: 3D equal-condition independent $L_5\,Q_4$ ablation | Table 8, Fig. 12(c)–(d) | `experiments/exp3_2_ablation_3d.m` | `figures/fig12_ablation_pareto.m` |

---

## Requirements & Quick Start

- **Software**: MATLAB R2022b or newer (verified on MATLAB R2025b, IEEE double precision, no external toolboxes required).
- **Hardware**: Standard multi-core CPU workstation (paper benchmarks executed on Intel Core i9-12900K, 128 GB RAM).

### 1. Setup and Fast Verification (< 1 minute)

```matlab
% From the repository root:
setup_paths;
test_2d_solver();   % Verifies 2D 2:1 trace injection conformity & 5-stage CSRK step
test_3d_solver();   % Verifies 3D 2:1 octree conformity & sum-factorized CSRK step
```

### 2. Instant Figure Generation from Archived JSONs (< 5 seconds)

```matlab
fig01_hp_schematic();      % Generates Figure 1 in figures/output/
fig12_ablation_pareto();   % Generates Figure 12 directly from archived results/*.json
```

### 3. Reproducing Paper Benchmarks

```matlab
% Example 1: Convergence + CSRK vs. SAV-BDF2
exp1_1_convergence_2d();
fig02_exp1_convergence();
exp1_2_csrk_vs_sav_bdf2();

% Example 2: 2D Symmetric, Asymmetric, and Ablation Benchmarks
exp2_1_fourfold_dendrite_2d();
exp2_2_sixfold_snowflake_2d();
fig04_to_08_exp2_dendrites();
exp2_3_asymmetric_rotated_multinuclei_2d();
exp2_4_ablation_2d();

% Example 3: 3D Cubic Dendrite and 3D Ablation
exp3_1_cubic_dendrite_3d();
fig10_to_11_exp3_3d();
exp3_2_ablation_3d();
```

---

## Citation

If you use any part of this code, the archived benchmark datasets, or the numerical methodology (enthalpy-conserving gradient-flow splitting, five-stage CSRK scheme, $2{:}1$-balanced conforming trace injection, or energy-safe radial thermal transfer) in your research or publications, **please cite our accompanying paper**:

```bibtex
@article{LiLiuXu2026DendriteCSRKhp,
  author  = {Minghui Li and Zixian Liu and Shipeng Xu},
  title   = {A Second-Order Original-Energy-Dissipative Convex Splitting and Balanced-Tree $hp$ Spectral-Element Method for Thermodynamically Consistent Anisotropic Dendritic Solidification},
  year    = {2026},
  note    = {Manuscript; code available at \url{https://github.com/minghuili123456789/anisotropic-dendrite-csrk-hp}}
}
```

You can also use GitHub's **"Cite this repository"** button (powered by [`CITATION.cff`](CITATION.cff)) in the sidebar.

---

## Copyright and License

Copyright © 2026 **Minghui Li**, **Zixian Liu**, and **Shipeng Xu** (School of Mathematical Sciences, Jiangxi Science and Technology Normal University, Nanchang 330038, China).

This software is distributed under the [MIT License](LICENSE). Academic and research use is warmly welcomed with proper attribution and citation of the manuscript above. For questions or collaboration inquiries, please contact the corresponding author at `minghuili_xmu@163.com`.
