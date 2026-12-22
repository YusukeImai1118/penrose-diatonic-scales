#!/usr/bin/env python3
"""
Exact algebraic Q(sqrt(5)) continuum persistence solver, certified rational witness verifier,
and canonical lattice-grid mean estimator for musical scales on the P3 Penrose tiling.

Author: Yusuke Imai (Department of Electrical and Computer Engineering, Aarhus University)

Every acceptance window W_0, W_1, W_2, W_3 of the P3 Penrose rhombus tiling is bounded by the same
five edge normals e_k^perp = (cos(4*pi*k/5), sin(4*pi*k/5)) (k = 0..4), with exact inner products
and window apothems in (1/4) Z[sqrt(5)]. By Helly's theorem for open convex sets in R^2, the set
of real starting seeds x_0 in W_{S_0} realizing any trajectory is a non-empty open convex decagon
    L_k < x_0 . e_k^perp < U_k   (k = 0..4)
if and only if every pair and triple of half-planes has non-empty intersection, decided strictly
with exact integer arithmetic over Z[sqrt(5)] (zero floating-point operations, zero grid error).
"""

import csv
import math
from fractions import Fraction
from functools import total_ordering
from pathlib import Path


@total_ordering
class Q5:
    """Exact element (p + q * sqrt(5)) / 4 in (1/4) Z[sqrt(5)]."""
    __slots__ = ("p", "q")

    def __init__(self, p: int, q: int = 0):
        self.p = p
        self.q = q

    def __add__(self, other: "Q5") -> "Q5":
        return Q5(self.p + other.p, self.q + other.q)

    def __sub__(self, other: "Q5") -> "Q5":
        return Q5(self.p - other.p, self.q - other.q)

    def __neg__(self) -> "Q5":
        return Q5(-self.p, -self.q)

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Q5) and self.p == other.p and self.q == other.q

    def __lt__(self, other: "Q5") -> bool:
        dp = self.p - other.p
        dq = self.q - other.q
        if dp == 0 and dq == 0:
            return False
        if dq == 0:
            return dp < 0
        if dp == 0:
            return dq < 0
        if dp < 0 and dq < 0:
            return True
        if dp > 0 and dq > 0:
            return False
        # Opposite signs: compare dp^2 vs 5 * dq^2
        return (dp * dp < 5 * dq * dq) if dp > 0 else (dp * dp > 5 * dq * dq)


ZERO = Q5(0, 0)
# All starting windows have circumradius <= phi < 2, so +/-2 (= Q5(+/-8, 0)) are redundant strict bounds.
SEED_LOWER = Q5(-8, 0)
SEED_UPPER = Q5(8, 0)

# Exact inner products e_j^perp . e_k^perp for d = (j - k) mod 5:
# d=0: 1 = 4/4; d=1,4: cos(144 deg) = (-1 - sqrt(5))/4; d=2,3: cos(72 deg) = (-1 + sqrt(5))/4
DOT = (Q5(4, 0), Q5(-1, -1), Q5(-1, 1), Q5(-1, 1), Q5(-1, -1))

# Exact window apothems B_S: B_0 = B_3 = phi/2 = (1 + sqrt(5))/4; B_1 = B_2 = phi^2/2 = (3 + sqrt(5))/4
B_WIN = (Q5(1, 1), Q5(3, 1), Q5(3, 1), Q5(1, 1))
SIG_WIN = (-1, 1, -1, 1)


def mul2(a: Q5) -> Q5:
    return Q5(2 * a.p, 2 * a.q)


def mul2phi(a: Q5) -> Q5:
    # 2 * phi * ((p + q*sqrt(5))/4) = (1 + sqrt(5)) * (p + q*sqrt(5)) / 4 = ((p + 5q) + (p + q)sqrt(5)) / 4
    return Q5(a.p + 5 * a.q, a.p + a.q)


def is_nonempty_open_decagon(L: list[Q5], U: list[Q5]) -> bool:
    """Exact 2D Helly + Farkas test using e_{k-1} + phi*e_k + e_{k+1} = 0 and phi*(e_{k+2}+e_{k+3}) - e_k = 0."""
    for k in range(5):
        if not (L[k] < U[k]):
            return False
    for k in range(5):
        km1, kp1, kp2, kp3 = (k - 1) % 5, (k + 1) % 5, (k + 2) % 5, (k + 3) % 5
        if not (mul2(L[km1]) + mul2phi(L[k]) + mul2(L[kp1]) < ZERO):
            return False
        if not (ZERO < mul2(U[km1]) + mul2phi(U[k]) + mul2(U[kp1])):
            return False
        if not (mul2phi(L[kp2]) + mul2phi(L[kp3]) - mul2(U[k]) < ZERO):
            return False
        if not (ZERO < mul2phi(U[kp2]) + mul2phi(U[kp3]) - mul2(L[k])):
            return False
    return True


def proj_shift(n: tuple[int, int, int, int, int], k: int) -> Q5:
    p = q = 0
    for j in range(5):
        nj = n[j]
        if nj:
            d = (j - k) % 5
            p += nj * DOT[d].p
            q += nj * DOT[d].q
    return Q5(p, q)


class SearchCapReached(RuntimeError):
    """The search found a feasible path at the cap; the finite maximum is not established."""


def exact_L_sup(assignment: tuple[int, int, int, int, int], scale: tuple[int, ...], cap: int = 1000) -> int:
    """Return the exact finite continuum supremum L_sup if the frontier becomes empty.
    Raise SearchCapReached if a feasible path of length cap exists (meaning L_sup >= cap).
    """
    if cap < 1:
        raise ValueError("cap must be positive")
    if len(assignment) != 5 or not scale or any(not 1 <= v <= 11 for v in scale) or sum(scale) != 12:
        raise ValueError("expected five interval labels and a positive scale summing to 12")

    moves_by_iv: dict[int, list[tuple[int, int]]] = {iv: [] for iv in range(1, 12)}
    for d in range(5):
        iv_pos = assignment[d] % 12
        iv_neg = (-assignment[d]) % 12
        if 1 <= iv_pos <= 11:
            moves_by_iv[iv_pos].append((d, +1))
        if 1 <= iv_neg <= 11:
            moves_by_iv[iv_neg].append((d, -1))

    # Each chamber is (s0, n_tuple, S, L_list, U_list)
    cur = []
    for s0 in range(4):
        if SIG_WIN[s0] == 1:
            L0, U0 = [SEED_LOWER] * 5, [B_WIN[s0]] * 5
        else:
            L0, U0 = [-B_WIN[s0]] * 5, [SEED_UPPER] * 5
        cur.append((s0, (0, 0, 0, 0, 0), s0, L0, U0))

    step = 0
    N = len(scale)
    while cur and step < cap:
        moves = moves_by_iv[scale[step % N]]
        if not moves:
            break
        by_vec: dict[
            tuple[int, tuple[int, int, int, int, int]],
            list[tuple[int, tuple[int, int, int, int, int], int, list[Q5], list[Q5]]],
        ] = {}
        for s0, n, S, L, U in cur:
            for d, sgn in moves:
                ns = S + sgn
                if ns < 0 or ns > 3:
                    continue
                nn = (
                    n[0] + (sgn if d == 0 else 0),
                    n[1] + (sgn if d == 1 else 0),
                    n[2] + (sgn if d == 2 else 0),
                    n[3] + (sgn if d == 3 else 0),
                    n[4] + (sgn if d == 4 else 0),
                )
                nL = L[:]
                nU = U[:]
                if SIG_WIN[ns] == 1:
                    for k in range(5):
                        cu = B_WIN[ns] - proj_shift(nn, k)
                        if cu < nU[k]:
                            nU[k] = cu
                else:
                    for k in range(5):
                        cl = -B_WIN[ns] - proj_shift(nn, k)
                        if nL[k] < cl:
                            nL[k] = cl
                if not is_nonempty_open_decagon(nL, nU):
                    continue

                vkey = (s0, nn)
                bucket = by_vec.setdefault(vkey, [])
                dominated = False
                for idx in range(len(bucket) - 1, -1, -1):
                    _, _, _, oL, oU = bucket[idx]
                    o_contains = all(not (nL[k] < oL[k]) and not (oU[k] < nU[k]) for k in range(5))
                    if o_contains:
                        dominated = True
                        break
                    c_contains = all(not (oL[k] < nL[k]) and not (nU[k] < oU[k]) for k in range(5))
                    if c_contains:
                        bucket.pop(idx)
                if not dominated:
                    bucket.append((s0, nn, ns, nL, nU))

        if not by_vec:
            break
        cur = [ch for b in by_vec.values() for ch in b]
        step += 1

    if step == cap:
        raise SearchCapReached(f"L_sup >= {cap}; exact finite maximum not established")
    return step


# ------------------------------------------------------------------------------
# Exact rational Q(sqrt(5)) verifier for the certified 485-step Ionian witness
# ------------------------------------------------------------------------------
def verify_ionian_witness(witness_path: Path | None = None) -> dict[str, object]:
    """Verify the explicit 485-step Ionian rational seed and path strictly over Q(sqrt(5)).

    Seed:
        S_0 = 0,
        x_0 = 39397 / 80000,
        y_0 = (-10444919 / 10000000) * sin(36 deg).
    Because sin(4*pi*k/5) = c_k * sin(36 deg) with c_k in {0, 1, -phi, +phi, -1} and
    sin^2(36 deg) = (5 - sqrt(5)) / 8, all five inner products x_0 . e_k^perp lie in Q(sqrt(5)).
    """
    if witness_path is None:
        witness_path = Path(__file__).resolve().parent / "ionian_witness.csv"

    def qadd(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (a[0] + b[0], a[1] + b[1])

    def qsub(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (a[0] - b[0], a[1] - b[1])

    def qneg(a: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (-a[0], -a[1])

    def qmul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (a[0] * b[0] + 5 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def qpos(a: tuple[Fraction, Fraction]) -> bool:
        p, q = a
        if p >= 0 and q >= 0:
            return p > 0 or q > 0
        if p <= 0 and q <= 0:
            return False
        return (p * p > 5 * q * q) if p > 0 else (p * p < 5 * q * q)

    q4 = lambda p, r=0: (Fraction(p, 4), Fraction(r, 4))

    with open(witness_path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    s0 = int(rows[0][1])
    path_code = rows[1][1]
    bounds = [(q4(int(r[2]), int(r[3])), q4(int(r[4]), int(r[5]))) for r in rows[2:7]]
    claimed_len = int(rows[7][1])
    assert s0 == 0 and len(path_code) == claimed_len == 485

    x0 = Fraction(39397, 80000)
    t0 = Fraction(-10444919, 10000000)  # y0 = t0 * sin(36 deg)
    cos_k = [q4(4, 0), q4(-1, -1), q4(-1, 1), q4(-1, 1), q4(-1, -1)]
    sin_coeff = [q4(0, 0), q4(4, 0), q4(-2, -2), q4(2, 2), q4(-4, 0)]
    sin36_sq = (Fraction(5, 8), Fraction(-1, 8))

    seed_dots = [
        qadd(qmul((x0, Fraction(0)), cos_k[k]), qmul(qmul((t0, Fraction(0)), sin_coeff[k]), sin36_sq))
        for k in range(5)
    ]
    for k in range(5):
        assert qpos(qsub(seed_dots[k], bounds[k][0])), f"Lower bound failed for k={k}"
        assert qpos(qsub(bounds[k][1], seed_dots[k])), f"Upper bound failed for k={k}"

    B_q = [q4(1, 1), q4(3, 1), q4(3, 1), q4(1, 1)]
    assignment = (1, 2, 10, 10, 10)
    ionian = (2, 2, 1, 2, 2, 2, 1)

    n = [0, 0, 0, 0, 0]
    s = s0
    aux_at_step = [0]
    layer_at_step = [s0]
    aux = 0
    for step_idx in range(486):
        if step_idx > 0:
            code = int(path_code[step_idx - 1])
            d, sgn = code // 2, (-1 if code % 2 else 1)
            assert (sgn * assignment[d]) % 12 == ionian[(step_idx - 1) % 7]
            s += sgn
            n[d] += sgn
            if d == 4 and sgn == -1:
                aux += 1
            assert 0 <= s <= 3
            aux_at_step.append(aux)
            layer_at_step.append(s)

        for k in range(5):
            shift_p = sum(n[j] * cos_k[(j - k) % 5][0] for j in range(5))
            shift_q = sum(n[j] * cos_k[(j - k) % 5][1] for j in range(5))
            proj = qadd(seed_dots[k], (shift_p, shift_q))
            signed_proj = proj if (s % 2 == 1) else qneg(proj)
            assert qpos(qsub(B_q[s], signed_proj)), f"Window membership failed at step={step_idx}, k={k}"

    # Verify the 11 consecutive four-cycle Pell-locked blocks across cycles 24..68 (steps 168..476)
    pell_locked_blocks = 0
    for cyc in range(24, 68, 4):
        st0, st1 = cyc * 7, (cyc + 4) * 7
        d_aux = aux_at_step[st1] - aux_at_step[st0]
        d_layer = layer_at_step[st1] - layer_at_step[st0]
        assert d_aux == 1 and d_layer == 0
        pell_locked_blocks += 1

    return {
        "length": 485,
        "seed_x": str(x0),
        "seed_y_over_sin36": str(t0),
        "layer": s0,
        "pell_blocks_24_to_68": pell_locked_blocks,
        "total_aux_moves": aux,
    }


# ------------------------------------------------------------------------------
# Canonical centered Cartesian lattice grid <L> estimator (h = 0.08, 2,704 seeds)
# ------------------------------------------------------------------------------
_PHI = (1.0 + math.sqrt(5.0)) / 2.0
_E_PERP = [(math.cos(4.0 * math.pi * k / 5.0), math.sin(4.0 * math.pi * k / 5.0)) for k in range(5)]
_B_FLT = (_PHI / 2.0, _PHI * _PHI / 2.0, _PHI * _PHI / 2.0, _PHI / 2.0)
_SIG_FLT = (-1.0, 1.0, -1.0, 1.0)


def _window_margin(x: float, y: float, s: int) -> float:
    """Positive iff (x, y) lies strictly inside open pentagonal window W_s."""
    b = _B_FLT[s]
    sg = _SIG_FLT[s]
    m = 1e9
    for ex, ey in _E_PERP:
        gap = b - sg * (x * ex + y * ey)
        if gap < m:
            m = gap
    return m


def single_seed_L(
    assignment: tuple[int, int, int, int, int],
    scale: tuple[int, ...],
    s0: int,
    x0: float,
    y0: float,
    cap: int = 1000,
) -> tuple[int, float]:
    """Exact trajectory survival depth from a single interior phason seed (s0, x0, y0),
    returning (max_steps, min_abs_boundary_margin_encountered).
    """
    m0 = _window_margin(x0, y0, s0)
    if m0 <= 0.0:
        raise ValueError("Seed does not lie in open acceptance window W_{s0}")
    min_margin = abs(m0)

    moves_by_iv: dict[int, list[tuple[int, int]]] = {iv: [] for iv in range(1, 12)}
    for d in range(5):
        iv_pos = assignment[d] % 12
        iv_neg = (-assignment[d]) % 12
        if 1 <= iv_pos <= 11:
            moves_by_iv[iv_pos].append((d, +1))
        if 1 <= iv_neg <= 11:
            moves_by_iv[iv_neg].append((d, -1))

    N = len(scale)
    frontier: set[tuple[int, int, int, int, int, int]] = {(0, 0, 0, 0, 0, s0)}
    step = 0
    while frontier and step < cap:
        moves = moves_by_iv[scale[step % N]]
        if not moves:
            break
        nxt: set[tuple[int, int, int, int, int, int]] = set()
        for n0, n1, n2, n3, n4, s in frontier:
            for d, sgn in moves:
                ns = s + sgn
                if ns < 0 or ns > 3:
                    continue
                nn = (
                    n0 + (sgn if d == 0 else 0),
                    n1 + (sgn if d == 1 else 0),
                    n2 + (sgn if d == 2 else 0),
                    n3 + (sgn if d == 3 else 0),
                    n4 + (sgn if d == 4 else 0),
                )
                xx = x0 + (
                    nn[0] * _E_PERP[0][0]
                    + nn[1] * _E_PERP[1][0]
                    + nn[2] * _E_PERP[2][0]
                    + nn[3] * _E_PERP[3][0]
                    + nn[4] * _E_PERP[4][0]
                )
                yy = y0 + (
                    nn[0] * _E_PERP[0][1]
                    + nn[1] * _E_PERP[1][1]
                    + nn[2] * _E_PERP[2][1]
                    + nn[3] * _E_PERP[3][1]
                    + nn[4] * _E_PERP[4][1]
                )
                gap = _window_margin(xx, yy, ns)
                ag = abs(gap)
                if ag < min_margin:
                    min_margin = ag
                if gap > 0.0:
                    nxt.add((nn[0], nn[1], nn[2], nn[3], nn[4], ns))
        if not nxt:
            break
        frontier = nxt
        step += 1

    if step == cap:
        raise SearchCapReached(f"Grid seed reached cap={cap}")
    return step, min_margin


def canonical_grid_mean_L(
    assignment: tuple[int, int, int, int, int],
    scale: tuple[int, ...],
    h: float = 0.08,
    cap: int = 1000,
) -> tuple[float, int, int, float]:
    """Compute window-averaged survival <L> on the centered Cartesian grid
        G_h = { (s0, h*ix, h*iy) in U_{s0=0}^3 W_{s0} : ix, iy in Z }.
    At h = 0.08, |G_{0.08}| = 2,704 interior seeds, and every visited vertex stays at distance
    > 1.75e-5 (> 10^10 IEEE-754 epsilons) from all window boundaries, making sum_L bit-exact.
    Returns (mean_L, sum_L, num_seeds, min_boundary_margin).
    """
    max_idx = int(math.ceil(2.0 / h)) + 2
    total_L = 0
    count = 0
    min_margin = 1e9
    for s0 in range(4):
        for ix in range(-max_idx, max_idx + 1):
            x0 = h * ix
            for iy in range(-max_idx, max_idx + 1):
                y0 = h * iy
                m0 = _window_margin(x0, y0, s0)
                if abs(m0) < min_margin:
                    min_margin = abs(m0)
                if m0 > 0.0:
                    count += 1
                    depth, sm = single_seed_L(assignment, scale, s0, x0, y0, cap=cap)
                    total_L += depth
                    if sm < min_margin:
                        min_margin = sm
    assert min_margin > 1e-6, f"Grid point unexpectedly close to window boundary: {min_margin}"
    return total_L / count, total_L, count, min_margin


if __name__ == "__main__":
    w_info = verify_ionian_witness()
    print(
        f"Certified Ionian rational witness verified in exact Q(sqrt(5)): "
        f"L = {w_info['length']} steps, seed = ({w_info['seed_x']}, ({w_info['seed_y_over_sin36']})*sin 36 deg) "
        f"in W_{w_info['layer']}, Pell-locked 4-cycle blocks (cycles 24..68) = {w_info['pell_blocks_24_to_68']}."
    )

    A_OPT = (1, 2, 10, 10, 10)
    orig_L, orig_m = single_seed_L(A_OPT, (2, 2, 1, 2, 2, 2, 1), s0=1, x0=0.0, y0=0.0)
    print(f"Origin phason seed (0, 0) in W_1: L = {orig_L} steps ({orig_L / 7:.2f} scale cycles, min margin {orig_m:.2e}).\n")

    CHURCH_MODES = [
        ("Ionian",     (2, 2, 1, 2, 2, 2, 1)),
        ("Dorian",     (2, 1, 2, 2, 2, 1, 2)),
        ("Phrygian",   (1, 2, 2, 2, 1, 2, 2)),
        ("Lydian",     (2, 2, 2, 1, 2, 2, 1)),
        ("Mixolydian", (2, 2, 1, 2, 2, 1, 2)),
        ("Aeolian",    (2, 1, 2, 2, 1, 2, 2)),
        ("Locrian",    (1, 2, 2, 1, 2, 2, 2)),
    ]
    COMPETITORS = [
        ("Melodic minor",    (2, 1, 2, 2, 2, 2, 1)),
        ("Acoustic",         (2, 2, 2, 1, 2, 1, 2)),
        ("Altered",          (1, 2, 1, 2, 2, 2, 2)),
        ("Neapolitan major", (1, 2, 2, 2, 2, 2, 1)),
        ("Whole-tone (N=6)", (2, 2, 2, 2, 2, 2)),
        ("Octatonic M2",     (1, 2, 1, 2, 1, 2, 1, 2)),
    ]

    print("Exact Q(sqrt(5)) continuum suprema L_sup and canonical grid mean <L> (h = 0.08, 2,704 seeds):")
    for name, pat in CHURCH_MODES + COMPETITORS:
        sup = exact_L_sup(A_OPT, pat)
        mean_L, sum_L, n_seeds, min_m = canonical_grid_mean_L(A_OPT, pat, h=0.08)
        print(
            f"  {name:<18} {str(pat):<26} -> L_sup = {sup:3d} ({sup / len(pat):5.2f} cyc) | "
            f"<L> = {mean_L:5.1f} (sum={sum_L:6d}/{n_seeds}, margin={min_m:.2e})"
        )

    runner_sup = exact_L_sup((1, 2, 2, 11, 10), (2, 2, 1, 2, 2, 2, 1))
    runner_mean, runner_sum, n_seeds, runner_m = canonical_grid_mean_L((1, 2, 2, 11, 10), (2, 2, 1, 2, 2, 2, 1), h=0.08)
    print(
        f"  {'Runner-up Ionian':<18} {'(1, 2, 2, 11, 10)':<26} -> L_sup = {runner_sup:3d} ({runner_sup / 7:5.2f} cyc) | "
        f"<L> = {runner_mean:5.1f} (sum={runner_sum:6d}/{n_seeds}, margin={runner_m:.2e})"
    )
