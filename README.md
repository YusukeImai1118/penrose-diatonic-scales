# Anomalous Persistence of Diatonic Scales on the Penrose Tiling

[![GitHub](https://img.shields.io/badge/GitHub-YusukeImai1118%2Fpenrose--diatonic--scales-181717.svg?logo=github)](https://github.com/YusukeImai1118/penrose-diatonic-scales)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

Exact floating-point-free algebraic solvers over $\mathbb{Q}(\sqrt{5})$ (in both dependency-free **Python 3** and independent **C++17**), certified 485-step rational witness trajectory, canonical lattice-grid $\langle L \rangle$ verifier, and complete datasets for **"Anomalous persistence of diatonic scales on the Penrose tiling"** by **Yusuke Imai** (*Department of Electrical and Computer Engineering, Aarhus University*).

## Overview

Assigning twelve-tone pitch-class intervals $\mathbf{a} \in \mathbb{Z}_{12}^5$ to the five basis vectors of the P3 Penrose rhombus tiling via de Bruijn's cut-and-project construction defines a globally path-independent twelve-tone pitch field across the infinite non-periodic plane.

Because all four open pentagonal acceptance windows $W_0, W_1, W_2, W_3 \subset \mathbb{E}_\perp$ share the same five edge normals $\mathbf{e}_k^\perp = (\cos\frac{4\pi k}{5}, \sin\frac{4\pi k}{5})$ with inner products and apothems in $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$, Helly's theorem for open convex decagons in $\mathbb{R}^2$ determines the **exact continuum supremum $L_{\sup}$** of ascending steps across all real (including irrational) phason seeds whenever the open-decagon frontier terminates (empty frontier), using **pure integer arithmetic over $\mathbb{Z}[\sqrt{5}]$** (zero grid discretization, zero floating-point rounding):

- **Spontaneous isolation of the seven diatonic church modes on $\mathbf{a}_* = (1, 2, 10, 10, 10)$:** Scanning all $2,036$ twelve-tone scales ($3 \le N \le 12$) without assuming $N = 7$ establishes an exact consecutive one-step staircase for the seven diatonic church modes:
  - **Ionian** (`2-2-1-2-2-2-1`): $L_{\sup} = \mathbf{485}$ steps ($69.29$ scale-cycle equivalents; $\langle L \rangle = 86.2$)
  - **Dorian** (`2-1-2-2-2-1-2`): $L_{\sup} = \mathbf{484}$ steps ($69.14$ scale-cycle equivalents; $\langle L \rangle = 70.1$)
  - **Phrygian** (`1-2-2-2-1-2-2`): $L_{\sup} = \mathbf{483}$ steps ($69.00$ scale-cycle equivalents; $\langle L \rangle = 42.3$)
  - **Lydian** (`2-2-2-1-2-2-1`): $L_{\sup} = \mathbf{482}$ steps ($68.86$ scale-cycle equivalents; $\langle L \rangle = 74.6$)
  - **Mixolydian** (`2-2-1-2-2-1-2`): $L_{\sup} = \mathbf{481}$ steps ($68.71$ scale-cycle equivalents; $\langle L \rangle = 84.8$)
  - **Aeolian** (`2-1-2-2-1-2-2`): $L_{\sup} = \mathbf{480}$ steps ($68.57$ scale-cycle equivalents; $\langle L \rangle = 62.6$)
  - **Locrian** (`1-2-2-1-2-2-2`): $L_{\sup} = \mathbf{479}$ steps ($68.43$ scale-cycle equivalents; $\langle L \rangle = 40.0$)
- **16.5-fold persistence cliff:** Every one of the remaining $2,029$ scales terminates strictly at $L_{\sup} \le 29$ steps ($\le 4.14$ scale cycles), including the seven melodic minor / acoustic modes ($L_{\sup} = 23\text{--}29$ steps, $\langle L \rangle = 3.2\text{--}10.4$) sharing the identical $N = 7$ cardinality and $5:2$ whole-to-semitone ratio.
- **Global uniqueness across $\mathbb{Z}_{12}^5$:** Across all $12^5 = 248,832$ assignments ($12,950$ $D_5 \times \mathbb{Z}_2$ orbits), only $139$ orbits complete one octave of all seven diatonic modes, with $\mathbf{a}_* = (1, 2, 10, 10, 10)$ ($L_{\sup} = 485$) exceeding the runner-up $(1, 2, 2, 11, 10)$ ($L_{\sup} = 64$, $\langle L \rangle = 11.7$) by $7.6$-fold and all remaining $137$ orbits ($L_{\sup} \le 29$) by $\ge 16.7$-fold. Across all $68$ stepwise orbits and all $233$ stepwise scales, and across all $12,950$ orbits and all $65$ non-tritone heptatonic necklaces ($455$ scales), $\mathbf{a}_*$ is the unique selective assignment sustaining $\ge 5$ cycles across all rotational modes of a single non-constant family (the degenerate self-inverse tritone necklace `1-1-1-1-1-1-6` reaches $\ge 36$ steps via trivial $a_k = 6 \equiv -6$ edge reversal).
- **Certified 485-step rational witness & analytical mechanism:** Bounded multi-cycle phason motion imposes the necessary step-ratio threshold $q/a \ge \sqrt{5}$ ($5/2 = 2.5 > \sqrt{5} \approx 2.236$). An explicit interior rational seed in $W_0$, $x_0 = \frac{39397}{80000}$, $y_0 = -\frac{10444919}{10000000}\sin 36^\circ$ (chamber inradius $\approx 2.15 \times 10^{-3}$), is certified in exact $\mathbb{Q}(\sqrt{5})$ arithmetic to ascend $485$ Ionian steps, locking across cycles $24\text{--}68$ ($11$ consecutive four-cycle blocks) to one auxiliary move ($E = 1$) and $\Delta S = 0$ per four cycles, where the Pell relation $9^2 - 5\cdot 4^2 = 1$ yields $\Delta e = -\varphi^{-6}/4 \approx -0.01393$ and $\Delta x_\perp(12\text{ cycles}) = -\frac{3\sqrt{5}}{2}\varphi^{-6} \approx -0.1869$.

## Repository Contents

| File | Description |
| :--- | :--- |
| `exact_qsqrt5_persistence.py` | Dependency-free Python 3 exact $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$ Helly solver (`SearchCapReached`-safe), exact `Fraction` 485-step rational witness verifier, and canonical $h = 0.08$ lattice-grid $\langle L \rangle$ calculator |
| `audit_solver.cpp` | Independent C++17 exact $\mathbb{Z}[\sqrt{5}]$ solver & threshold verifier reproducing all censuses, witness chamber, tritone lower bound, and canonical grid $\langle L \rangle$ |
| `check_results.py` | Automated cross-verification suite checking all exact CSVs, certified 485-step witness, canonical grid $\langle L \rangle$ sums, and C++17 recomputation outputs |
| `ionian_witness.csv` | Exact 485-step signed move sequence and terminal open-decagon bounds in $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$ |
| `ionian_witness_seed.txt` | Explicit rational interior seed $(39397/80000, (-10444919/10000000)\sin 36^\circ)$ in $W_0$ and chamber LP inradius |
| `ionian_witness_trace.csv` | Step-by-step vertex coordinates $(S_t, \mathbf{n}_t, x_\perp, y_\perp)$ and cumulative auxiliary count for all $486$ vertices of the certified path |
| `tritone_lower_bound.txt` | Certified depth-36 feasibility log for all seven rotations of `1-1-1-1-1-1-6` on $(1, 1, 6, 11, 11)$ |
| `verification_log.txt` | Summary log of the independent C++17 & Python cross-verification |
| `all_2036_scales_exact.csv` | Exact continuum suprema $L_{\sup}$ and $L_{\sup}/N$ (scale-cycle equivalents) for all $2,036$ scales ($N = 3\text{--}12$) on $\mathbf{a}_* = (1, 2, 10, 10, 10)$ |
| `all_139_configs_exact.csv` | Exact Ionian continuum suprema $L_{\sup}$ across all $139$ eligible equivalence classes in $\mathbb{Z}_{12}^5 / (D_5 \times \mathbb{Z}_2)$ |
| `all_66_heptatonic_necklaces_exact.csv` | Exact global statistics across all $66$ seven-note scale necklaces ($462$ heptatonic scales) over all $12^5$ assignments (exact finite maxima for all $65$ non-tritone families; certified lower bound $\ge 36$ for the degenerate tritone family) |

## Quick Start

### 1. Python 3 Verification (standard library only, zero external packages)

```bash
python3 exact_qsqrt5_persistence.py
python3 check_results.py
```

### 2. Full C++17 Census Reproduction

```bash
g++ -O3 -std=c++17 audit_solver.cpp -o audit_solver
./audit_solver core > recomputed_2036.csv
./audit_solver diatonic > recomputed_diatonic.csv
./audit_solver stepwise > threshold_stepwise.csv
./audit_solver heptatonic_threshold > threshold_heptatonic.csv
./audit_solver heptatonic_exact > recomputed_heptatonic_nontritone.csv
./audit_solver witness > ionian_witness.csv
./audit_solver tritone > tritone_lower_bound.txt
./audit_solver grid_mean
python3 check_results.py
```

## Citation

```bibtex
@article{Imai2026Penrose,
  author  = {Imai, Yusuke},
  title   = {Anomalous persistence of diatonic scales on the Penrose tiling},
  year    = {2026}
}
```
