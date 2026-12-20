#!/usr/bin/env python3
"""
Exact algebraic Q(sqrt(5)) continuum persistence solver for musical scales on the P3 Penrose tiling.
Author: Yusuke Imai (The University of Tokyo)

Every acceptance window W_0, W_1, W_2, W_3 of the P3 Penrose rhombus tiling is bounded by the same
five edge normals e_k^perp = (cos(4*pi*k/5), sin(4*pi*k/5)) (k = 0..4), with exact inner products
and window apothems in (1/4) Z[sqrt(5)]. By Helly's theorem for open convex sets in R^2, the set
of real starting seeds x_0 in W_{S_0} realizing any trajectory is a non-empty open convex decagon
    L_k < x_0 . e_k^perp < U_k   (k = 0..4)
if and only if every pair and triple of half-planes has non-empty intersection, decided strictly
with exact integer arithmetic over Z[sqrt(5)] (zero floating-point operations, zero grid error).
"""

from functools import total_ordering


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
NEG_INF = Q5(-40000, 0)
POS_INF = Q5(40000, 0)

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


def exact_L_sup(assignment: tuple[int, int, int, int, int], scale: tuple[int, ...], cap: int = 1000) -> int:
    """Compute exact continuum supremum L_sup over all real seeds in W_0 U W_1 U W_2 U W_3."""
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
            L0, U0 = [NEG_INF] * 5, [B_WIN[s0]] * 5
        else:
            L0, U0 = [-B_WIN[s0]] * 5, [POS_INF] * 5
        cur.append((s0, (0, 0, 0, 0, 0), s0, L0, U0))

    step = 0
    N = len(scale)
    while cur and step < cap:
        moves = moves_by_iv[scale[step % N]]
        if not moves:
            break
        by_vec: dict[tuple[int, tuple[int, int, int, int, int]], list[tuple[int, tuple[int, int, int, int, int], int, list[Q5], list[Q5]]]] = {}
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
    return step


if __name__ == "__main__":
    A_OPT = (1, 2, 10, 10, 10)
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
    print("Exact Q(sqrt(5)) continuum suprema L_sup on a = (1, 2, 10, 10, 10):")
    for name, pat in CHURCH_MODES + COMPETITORS:
        sup = exact_L_sup(A_OPT, pat)
        print(f"  {name:<18} {str(pat):<26} -> L_sup = {sup:3d} steps ({sup / len(pat):.2f} octaves)")
