# Exact $\mathbb{Q}(\sqrt{5})$ Continuum Persistence Solver and Datasets

This directory contains the standalone, floating-point-free verification code and complete exact datasets for **"Anomalous persistence of diatonic scales on the Penrose tiling"** by Yusuke Imai.

## Files

- `exact_qsqrt5_persistence.py`: Pure-integer algebraic solver over $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$ using Helly's theorem for open convex decagons in perpendicular (phason) space $\mathbb{E}_\perp = \mathbb{R}^2$. Computes the exact continuum supremum $L_{\sup}$ over all real (including irrational) seeds across $\bigsqcup_{S=0}^3 W_S$ with zero floating-point arithmetic and zero grid discretization.
- `all_2036_scales_exact.csv`: Exact continuum suprema $L_{\sup}$ (in ascending steps and octaves $L_{\sup}/N$) for all $2,036$ twelve-tone scales ($3 \le N \le 12$) on $\mathbf{a} = (1, 2, 10, 10, 10)$.
- `all_139_configs_exact.csv`: Exact continuum suprema $L_{\sup}$ for the Ionian mode across all $56$ valid equivalence classes in $\mathbb{Z}_{12}^5$.

## Quick Verification

```bash
python3 exact_qsqrt5_persistence.py
```

