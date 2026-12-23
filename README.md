# Anomalous Persistence of Diatonic Scales on the Penrose Tiling

[![GitHub](https://img.shields.io/badge/GitHub-YusukeImai1118%2Fpenrose--diatonic--scales-181717.svg?logo=github)](https://github.com/YusukeImai1118/penrose-diatonic-scales)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

Exact integer-arithmetic solvers over $\mathbb{Q}(\sqrt{5})$ (in dependency-free **Python 3** and independent **C++17**), 485-step rational witness trajectory, uniform Cartesian grid $\langle L \rangle$ estimator, and datasets for **"Anomalous persistence of diatonic scales on the Penrose tiling"** by **Yusuke Imai** (*Department of Electrical and Computer Engineering, Aarhus University*).

## Overview

Assigning twelve-tone pitch intervals $\mathbf{a} \in \mathbb{Z}_{12}^5$ to the five basis vectors of the P3 Penrose rhombus tiling via de Bruijn's cut-and-project construction defines a path-independent twelve-tone pitch class at each tiling vertex.

Because the four open pentagonal acceptance windows $W_0, W_1, W_2, W_3 \subset \mathbb{E}_\perp$ share the five edge normals $\mathbf{e}_k^\perp = (\cos\frac{4\pi k}{5}, \sin\frac{4\pi k}{5})$ with inner products and apothems in $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$, the feasible seed chamber for any finite walk is an open convex polygon with at most ten sides. Helly's theorem in $\mathbb{R}^2$ tests chamber feasibility using exact integer arithmetic over $\mathbb{Z}[\sqrt{5}]$, certifying the maximum ascending path length $L_{\sup}$ whenever the chamber frontier becomes empty:

- **Persistence of the seven diatonic modes on $\mathbf{a}_* = (1, 2, 10, 10, 10)$:** Evaluating all $2,036$ ordered twelve-tone scales ($3 \le N \le 12$) yields a one-step staircase across the seven diatonic modes:
  - **Ionian** (`2-2-1-2-2-2-1`): $L_{\sup} = \mathbf{485}$ steps ($69.3$ scale-cycle equivalents; $\langle L \rangle = 86.2$)
  - **Dorian** (`2-1-2-2-2-1-2`): $L_{\sup} = \mathbf{484}$ steps ($69.1$ scale-cycle equivalents; $\langle L \rangle = 70.1$)
  - **Phrygian** (`1-2-2-2-1-2-2`): $L_{\sup} = \mathbf{483}$ steps ($69.0$ scale-cycle equivalents; $\langle L \rangle = 42.3$)
  - **Lydian** (`2-2-2-1-2-2-1`): $L_{\sup} = \mathbf{482}$ steps ($68.9$ scale-cycle equivalents; $\langle L \rangle = 74.6$)
  - **Mixolydian** (`2-2-1-2-2-1-2`): $L_{\sup} = \mathbf{481}$ steps ($68.7$ scale-cycle equivalents; $\langle L \rangle = 84.8$)
  - **Aeolian** (`2-1-2-2-1-2-2`): $L_{\sup} = \mathbf{480}$ steps ($68.6$ scale-cycle equivalents; $\langle L \rangle = 62.6$)
  - **Locrian** (`1-2-2-1-2-2-2`): $L_{\sup} = \mathbf{479}$ steps ($68.4$ scale-cycle equivalents; $\langle L \rangle = 40.0$)
- **Separation from non-diatonic scales:** All other $2,029$ ordered scales terminate within $29$ steps, at least $479/29 \approx 16.5$ times shorter than any diatonic mode, including melodic minor ($23\text{--}29$ steps, $\langle L \rangle = 3.2\text{--}10.4$) and Neapolitan major ($15\text{--}21$ steps), which share the same two-semitone, five-whole-tone composition.
- **Comparison across interval assignments:** Across the $12,950$ $D_5 \times \mathbb{Z}_2$ orbits of $\mathbb{Z}_{12}^5$, $139$ orbits allow all seven diatonic modes to complete at least one cycle, led by $\mathbf{a}_* = (1, 2, 10, 10, 10)$ ($485$ Ionian steps), followed by $(1, 2, 2, 11, 10)$ ($64$ steps), and at most $29$ steps on the remaining $137$ orbits. At a five-cycle threshold ($L_{\sup} \ge 5N$), $\mathbf{a}_*$ is the only orbit among the $68$ stepwise orbits ($233$ stepwise scales) and among the $12,950$ $\mathbb{Z}_{12}^5$ orbits across the $65$ non-tritone seven-note necklaces ($455$ scales) that passes all modes of a single nonconstant family (the tritone-containing necklace `1-1-1-1-1-1-6` reaches $\ge 36$ steps on $(1, 1, 6, 11, 11)$ via self-inverse $6 \equiv -6$ edge steps).
- **Phason balance and 485-step rational witness:** For mixed whole-tone and semitone scales on $\mathbf{a}_*$, arbitrarily long paths require $q/a \ge \sqrt{5}$ ($5/2 = 2.5 > \sqrt{5}$). An explicit rational witness in $W_0$, $x_0 = \frac{39397}{80000}$, $y_0 = -\frac{10444919}{10000000}\sin 36^\circ$ (chamber inradius $\approx 2.15 \times 10^{-3}$), is verified in exact $\mathbb{Q}(\sqrt{5})$ arithmetic to persist for $485$ Ionian steps; across cycles $24\text{--}68$ ($11$ successive four-cycle blocks), each block uses one auxiliary move with $\Delta S = 0$ ($e = 1/4$), leaving a drift residual governed by the Pell identity $9^2 - 5\cdot 4^2 = 1$ ($\Delta e = -\varphi^{-6}/4 \approx -0.01393$, $\Delta x_\perp(12\text{ cycles}) = -\frac{3\sqrt{5}}{2}\varphi^{-6} \approx -0.1869$).

## Repository Contents

| File | Description |
| :-- | :-- |
| `exact_qsqrt5_persistence.py` | Dependency-free Python 3 $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$ Helly solver (`SearchCapReached`-safe), `Fraction` 485-step rational witness verifier, and uniform $h = 0.08$ Cartesian grid $\langle L \rangle$ calculator |
| `audit_solver.cpp` | Independent C++17 $\mathbb{Z}[\sqrt{5}]$ solver and threshold verifier reproducing the enumerations, witness chamber, tritone lower bound, and uniform Cartesian grid $\langle L \rangle$ |
| `check_results.py` | Cross-verification script checking the CSV datasets, 485-step witness, uniform grid $\langle L \rangle$ sums, and C++17 outputs |
| `ionian_witness.csv` | 485-step signed move sequence and terminal polygon bounds in $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$ |
| `ionian_witness_seed.txt` | Interior seed $(39397/80000, (-10444919/10000000)\sin 36^\circ)$ in $W_0$ and chamber LP inradius |
| `ionian_witness_trace.csv` | Step-by-step vertex coordinates $(S_t, \mathbf{n}_t, x_\perp, y_\perp)$ and cumulative auxiliary count for all $486$ vertices of the witness path |
| `tritone_lower_bound.txt` | Depth-36 feasibility log for all seven rotations of `1-1-1-1-1-1-6` on $(1, 1, 6, 11, 11)$ |
| `verification_log.txt` | Summary log of the independent C++17 and Python cross-verification |
| `all_2036_scales_exact.csv` | Maximum ascending path lengths $L_{\sup}$ and $L_{\sup}/N$ (scale-cycle equivalents) for all $2,036$ scales ($N = 3\text{--}12$) on $\mathbf{a}_* = (1, 2, 10, 10, 10)$ |
| `all_139_configs_exact.csv` | Ionian $L_{\sup}$ across all $139$ eligible equivalence classes in $\mathbb{Z}_{12}^5 / (D_5 \times \mathbb{Z}_2)$ |
| `all_66_heptatonic_necklaces_exact.csv` | Global maxima $M(C)$ across all $66$ seven-note scale necklaces ($462$ heptatonic scales) over all $12^5$ assignments (finite maxima for all $65$ non-tritone necklaces; lower bound $\ge 36$ for the tritone-containing necklace) |

## Quick Start

### 1. Python 3 Verification (standard library only)

```bash
python3 exact_qsqrt5_persistence.py
python3 check_results.py
```

### 2. Full C++17 Enumeration Reproduction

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
