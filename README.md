# Anomalous Persistence of Diatonic Scales on the Penrose Tiling

[![arXiv](https://img.shields.io/badge/arXiv-preprint-b31b1b.svg)](https://arxiv.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

Exact floating-point-free algebraic solver over $\mathbb{Q}(\sqrt{5})$ and complete datasets for **"Anomalous persistence of diatonic scales on the Penrose tiling"** by **Yusuke Imai** (*The University of Tokyo*).

## Overview

Assigning twelve-tone pitch-class intervals $\mathbf{a} \in \mathbb{Z}_{12}^5$ to the five basis vectors of the P3 Penrose rhombus tiling via de Bruijn's cut-and-project construction defines a globally path-independent twelve-tone pitch field across the infinite non-periodic plane.

Because all four open pentagonal acceptance windows $W_0, W_1, W_2, W_3 \subset \mathbb{E}_\perp$ share the same five edge normals $\mathbf{e}_k^\perp = (\cos\frac{4\pi k}{5}, \sin\frac{4\pi k}{5})$ with inner products and apothems in $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$, Helly's theorem for open convex decagons in $\mathbb{R}^2$ determines the **exact continuum supremum $L_{\sup}$** of ascending steps across all real (including irrational) phason seeds using **pure 64-bit integer arithmetic** (zero grid discretization, zero floating-point rounding):

- **Global uniqueness in $\mathbb{Z}_{12}^5$:** Scanning all $12^5 = 248,832$ assignments isolates $\mathbf{a} = (1, 2, 10, 10, 10)$ ($L_{\sup} = 485$ steps, $69.3$ octaves) over the runner-up $(1, 2, 2, 11, 10)$ ($L_{\sup} = 64$ steps, $9.1$ octaves) and all other $137$ continuum-valid equivalence classes ($L_{\sup} \le 29$ steps). Moreover, across all $12^5$ assignments ($12,950$ $D_5 \times \mathbb{Z}_2$ orbits) and all $462$ seven-note scales ($66$ heptatonic necklaces), $\mathbf{a} = (1, 2, 10, 10, 10)$ is the unique non-tritone orbit that sustains $\ge 5$ octaves across all rotational modes of a single heptatonic family (with harmonic minor and harmonic major peaking globally at $18$ steps, melodic minor at $47$ steps, and double harmonic at $107$ steps only on non-selective bidirectional semitone-zigzag orbits).
- **Spontaneous isolation of the seven diatonic church modes:** Scanning all $2,036$ twelve-tone scales ($3 \le N \le 12$) on $\mathbf{a} = (1, 2, 10, 10, 10)$ without assuming $N = 7$ reveals an exact consecutive one-step staircase for the seven diatonic church modes:
  - **Ionian** (`2-2-1-2-2-2-1`): $L_{\sup} = \mathbf{485}$ steps ($69.29$ octaves)
  - **Dorian** (`2-1-2-2-2-1-2`): $L_{\sup} = \mathbf{484}$ steps ($69.14$ octaves)
  - **Phrygian** (`1-2-2-2-1-2-2`): $L_{\sup} = \mathbf{483}$ steps ($69.00$ octaves)
  - **Lydian** (`2-2-2-1-2-2-1`): $L_{\sup} = \mathbf{482}$ steps ($68.86$ octaves)
  - **Mixolydian** (`2-2-1-2-2-1-2`): $L_{\sup} = \mathbf{481}$ steps ($68.71$ octaves)
  - **Aeolian** (`2-1-2-2-1-2-2`): $L_{\sup} = \mathbf{480}$ steps ($68.57$ octaves)
  - **Locrian** (`1-2-2-1-2-2-2`): $L_{\sup} = \mathbf{479}$ steps ($68.43$ octaves)
- **16.5-fold persistence cliff:** Every one of the remaining $2,029$ scales terminates strictly at $L_{\sup} \le 29$ steps ($\le 4.1$ octaves), including the seven melodic minor / acoustic modes ($L_{\sup} = 23\text{--}29$ steps) sharing the identical $N = 7$ cardinality and $5:2$ whole-to-semitone ratio.
- **Analytical mechanism:** Bounded phason motion imposes the step-ratio threshold $q/a \ge \sqrt{5}$, while four-octave phase locking ($e = 1/4$) leverages the fundamental Pell equation $9^2 - 5\cdot 4^2 = 1$ to suppress phason drift by $\Delta e = -\varphi^{-6}/4 \approx -0.01393$.

## Repository Contents

| File | Description |
| :--- | :--- |
| `exact_qsqrt5_persistence.py` | Dependency-free Python 3 implementation of the exact $\frac{1}{4}\mathbb{Z}[\sqrt{5}]$ + Helly open-decagon solver |
| `all_2036_scales_exact.csv` | Exact continuum suprema $L_{\sup}$ and $L_{\sup}/N$ for all $2,036$ twelve-tone scales ($N = 3\text{--}12$) on $\mathbf{a} = (1, 2, 10, 10, 10)$ |
| `all_139_configs_exact.csv` | Exact Ionian continuum suprema $L_{\sup}$ across all $139$ valid equivalence classes in $\mathbb{Z}_{12}^5 / (D_5 \times \mathbb{Z}_2)$ |
| `all_66_heptatonic_necklaces_exact.csv` | Exact global maximum $\max_{\mathbf{a} \in \mathbb{Z}_{12}^5} L_{\sup}$ across all $66$ seven-note scale necklaces ($462$ heptatonic scales) over all $12^5$ assignments |

## Quick Start

Requires only Python 3.9+ (standard library only, zero external packages):

```bash
python3 exact_qsqrt5_persistence.py
```

## Citation

```bibtex
@article{Imai2026Penrose,
  author  = {Imai, Yusuke},
  title   = {Anomalous persistence of diatonic scales on the Penrose tiling},
  year    = {2026}
}
```
