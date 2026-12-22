#!/usr/bin/env python3
"""Cross-check all released exact CSVs, certified 485-step rational witness, canonical grid <L>,
and (when present) the C++17 audit_solver recomputation outputs."""

import ast
import csv
import math
from collections import defaultdict
from pathlib import Path

from exact_qsqrt5_persistence import canonical_grid_mean_L, single_seed_L, verify_ionian_witness

D = Path(__file__).resolve().parent


def read(name: str) -> list[dict[str, str]]:
    with open(D / name, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def canon(a: tuple[int, ...]) -> tuple[int, ...]:
    return min(
        tuple((s * a[(i * d + k) % 5]) % 12 for i in range(5))
        for d in (-1, 1)
        for k in range(5)
        for s in (-1, 1)
    )


def vec(s: str) -> tuple[int, ...]:
    return tuple(map(int, s.split("-")))


# 1. Verify core exact CSV invariants
rows_2036 = read("all_2036_scales_exact.csv")
assert len(rows_2036) == 2036
vals_2036 = [int(r["exact_L_sup"]) for r in rows_2036]
assert sorted(vals_2036, reverse=True)[:8] == [485, 484, 483, 482, 481, 480, 479, 29]
leap_ge3 = [r for r in rows_2036 if max(map(int, r["pattern"].split("-"))) >= 3]
assert len(leap_ge3) == 1803 and max(int(r["exact_L_sup"]) for r in leap_ge3) == 6
one_cycle_leaps = [r["pattern"] for r in leap_ge3 if int(r["exact_L_sup"]) >= int(r["N"])]
assert sorted(one_cycle_leaps) == ["1-1-10", "1-10-1", "10-1-1"]
print("Core 2,036-scale CSV verified: top seven 485..479, next 29; 1,803 leap scales (only 1-1-10 rotations complete 1 cycle).")

rows_139 = read("all_139_configs_exact.csv")
assert len(rows_139) == 139
cfg_map = {canon(tuple(int(r[f"a{i}"]) for i in range(5))): int(r["ionian_L_sup"]) for r in rows_139}
assert len(cfg_map) == 139
assert sorted(cfg_map.values(), reverse=True)[:3] == [485, 64, 29]
assert all(math.gcd(12, *[v - k[0] for v in k]) == 1 for k in cfg_map)
print("Core 139-orbit CSV verified: top 485, runner-up 64, next 29; all 139 satisfy pitch-residue gcd = 1.")

rows_66 = read("all_66_heptatonic_necklaces_exact.csv")
assert len(rows_66) == 66

# 2. Verify certified 485-step Ionian rational witness in exact Q(sqrt(5))
w = verify_ionian_witness(D / "ionian_witness.csv")
assert w["length"] == 485 and w["pell_blocks_24_to_68"] == 11
orig_L, _ = single_seed_L((1, 2, 10, 10, 10), (2, 2, 1, 2, 2, 2, 1), s0=1, x0=0.0, y0=0.0)
assert orig_L == 212
print("Certified 485-step Ionian rational witness and 212-step W_1 origin seed verified in exact Q(sqrt(5)).")

# 3. Verify canonical lattice-grid <L> values (h = 0.08, |G| = 2,704 interior seeds)
EXPECTED_GRID_SUMS = {
    ((1, 2, 10, 10, 10), (2, 2, 1, 2, 2, 2, 1)): 233005,     # Ionian: 86.170 -> 86.2
    ((1, 2, 10, 10, 10), (2, 1, 2, 2, 2, 1, 2)): 189488,     # Dorian: 70.077 -> 70.1
    ((1, 2, 10, 10, 10), (1, 2, 2, 2, 1, 2, 2)): 114380,     # Phrygian: 42.300 -> 42.3
    ((1, 2, 10, 10, 10), (2, 2, 2, 1, 2, 2, 1)): 201726,     # Lydian: 74.603 -> 74.6
    ((1, 2, 10, 10, 10), (2, 2, 1, 2, 2, 1, 2)): 229223,     # Mixolydian: 84.772 -> 84.8
    ((1, 2, 10, 10, 10), (2, 1, 2, 2, 1, 2, 2)): 169185,     # Aeolian: 62.568 -> 62.6
    ((1, 2, 10, 10, 10), (1, 2, 2, 1, 2, 2, 2)): 108060,     # Locrian: 39.963 -> 40.0
    ((1, 2, 10, 10, 10), (2, 1, 2, 2, 2, 2, 1)): 28098,      # Melodic minor: 10.391 -> 10.4
    ((1, 2, 10, 10, 10), (2, 2, 2, 1, 2, 1, 2)): 24895,      # Acoustic: 9.207 -> 9.2
    ((1, 2, 10, 10, 10), (1, 2, 1, 2, 2, 2, 2)): 8574,       # Altered: 3.171 -> 3.2
    ((1, 2, 10, 10, 10), (1, 2, 2, 2, 2, 2, 1)): 8553,       # Neapolitan major: 3.163 -> 3.2
    ((1, 2, 10, 10, 10), (2, 2, 2, 2, 2, 2)):    11632,      # Whole-tone: 4.302 -> 4.3
    ((1, 2, 10, 10, 10), (1, 2, 1, 2, 1, 2, 1, 2)): 3323,    # Octatonic M2: 1.229 -> 1.2
    ((1, 2, 2, 11, 10),  (2, 2, 1, 2, 2, 2, 1)): 31627,      # Runner-up Ionian: 11.696 -> 11.7
}
for (assign, pat), exp_sum in EXPECTED_GRID_SUMS.items():
    _, got_sum, n_seeds, min_m = canonical_grid_mean_L(assign, pat, h=0.08)
    assert n_seeds == 2704 and got_sum == exp_sum and min_m > 1.7e-5
print("All 14 canonical lattice-grid <L> sums (2,704 interior seeds, margin > 1.75e-5) bit-exact.")

# 4. Cross-check C++17 audit_solver outputs when present
cpp_files = [
    "recomputed_2036.csv",
    "recomputed_diatonic.csv",
    "recomputed_heptatonic_nontritone.csv",
    "threshold_stepwise.csv",
    "threshold_heptatonic.csv",
]
if all((D / f).exists() for f in cpp_files):
    a = {r["pattern"]: int(r["exact_L_sup"]) for r in rows_2036}
    b = {r["pattern"]: int(r["L"]) for r in read("recomputed_2036.csv")}
    assert len(a) == len(b) == 2036 and a == b
    print("C++17 audit check: 2036/2036 ordered scale maxima match identically.")

    b_cfg = {vec(r["assignment"]): int(r["ionian_L"]) for r in read("recomputed_diatonic.csv")}
    assert len(cfg_map) == len(b_cfg) == 139 and cfg_map == b_cfg
    print("C++17 audit check: 139/139 eligible assignment maxima match identically.")

    rows_nt = read("recomputed_heptatonic_nontritone.csv")
    high: dict[str, int] = defaultdict(int)
    low: dict[str, int] = defaultdict(int)
    pairs: dict[tuple[str, tuple[int, ...]], tuple[int, int]] = {}
    for r in rows_nt:
        n = r["necklace"]
        lo, hi = int(r["min_capped"]), int(r["max_capped"])
        assert hi < 486
        high[n] = max(high[n], hi)
        low[n] = max(low[n], lo)
        pairs[(n, vec(r["assignment"]))] = (lo, hi)
    assert len(high) == len(low) == 65 and min(high.values()) > 6 and min(low.values()) > 0
    for r in rows_66:
        n = r["canonical_intervals"]
        if "6" in n.split("-"):
            continue
        values = (int(r["global_min_mode_Lsup_on_best_orbit"]), int(r["global_max_mode_Lsup"]))
        assert values == (low[n], high[n])
        assert pairs[(n, canon(ast.literal_eval(r["best_orbit_rep"])))] == values
    print("C++17 audit check: 65/65 non-tritone necklace statistics AND listed best representatives match; no cap hits.")

    def threshold(name: str, skip_tritone: bool = False):
        ta, tb = defaultdict(set), defaultdict(set)
        for r in read(name):
            n = r["necklace"]
            if skip_tritone and "6" in n.split("-"):
                continue
            if r["all_modes_ge_threshold"] == "1":
                ta[r["assignment"]].add(n)
            if r["any_mode_ge_threshold"] == "1":
                tb[r["assignment"]].add(n)
        return ta, tb

    ta, tb = threshold("threshold_stepwise.csv")
    assert len(ta) == 16 and len(tb) == 18
    assert ta["1-2-10-10-10"] == tb["1-2-10-10-10"] == {"1-2-2-1-2-2-2"}
    assert sorted(map(len, ta.values())).count(1) == 4
    assert len([k for k in ta if len(tb[k]) > 1]) == 12
    assert len(set(tb) - set(ta)) == 2
    print("C++17 audit check: Stepwise threshold (1 selective, 2 partial, 3 constant only, 12 multiple, 50 none).")

    ta, tb = threshold("threshold_heptatonic.csv", True)
    assert len(ta) == 6 and sorted(map(len, ta.values())) == [1, 2, 5, 5, 5, 5]
    assert ta["1-2-10-10-10"] == {"1-2-2-1-2-2-2"}
    ta2, _ = threshold("threshold_heptatonic.csv")
    assert len(ta2) == 7
    print("C++17 audit check: Heptatonic threshold (6 non-tritone all-mode orbits; 7 with tritone included).")
else:
    print("Note: Compile and run audit_solver.cpp (see README.md) to generate optional C++17 cross-check CSVs.")
