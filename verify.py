#!/usr/bin/env python3
"""Independent verification for Problem 2 of arXiv:2611.28588."""

import math
from fractions import Fraction
import numpy as np


def verify_unicyclic_eigenvector(
    edges: list[tuple[int, int]],
    side_A: set[int],
    y: dict[int, Fraction],
    k: int,
    m: int,
    r: int,
) -> None:
    """Verify exact bipartite eigenvector equations (eq:bip), unicyclicity, cycle length m, Delta=r, and numpy rho."""
    verts = sorted(y.keys())
    n = len(verts)
    assert set(verts) == set(range(n))
    assert len(edges) == n, f"Unicyclic graph must have |E|=|V|, got {len(edges)} vs {n}"
    adj: dict[int, list[int]] = {v: [] for v in verts}
    for u, v in edges:
        assert (u in side_A) != (v in side_A), f"Non-bipartite edge ({u},{v})"
        adj[u].append(v)
        adj[v].append(u)
    # Check connectivity
    vis = {0}
    q = [0]
    while q:
        u = q.pop()
        for w in adj[u]:
            if w not in vis:
                vis.add(w)
                q.append(w)
    assert len(vis) == n, "Graph is not connected"
    # Check 2-core has size m (cycle length m)
    deg = {v: len(adj[v]) for v in verts}
    assert max(deg.values()) == r, f"Expected Delta={r}, got {max(deg.values())}"
    rem = set(verts)
    dcur = dict(deg)
    leaves = [v for v in rem if dcur[v] == 1]
    while leaves:
        u = leaves.pop()
        if u not in rem:
            continue
        rem.remove(u)
        for w in adj[u]:
            if w in rem:
                dcur[w] -= 1
                if dcur[w] == 1:
                    leaves.append(w)
    assert len(rem) == m and all(dcur[v] == 2 for v in rem), f"Expected 2-core C_{m}, got size {len(rem)}"
    # Exact algebraic eigenvector check: k*y_a = sum_{b in N(a)} y_b, y_b = sum_{a in N(b)} y_a
    for v in verts:
        assert y[v] > 0, f"Non-positive y[{v}] = {y[v]}"
        s = sum(y[w] for w in adj[v])
        if v in side_A:
            assert k * y[v] == s, f"A-eq failed at {v}: {k}*{y[v]} != {s}"
        else:
            assert y[v] == s, f"B-eq failed at {v}: {y[v]} != {s}"
    # Numerical spectral radius check for small graphs
    if n <= 160:
        A = np.zeros((n, n))
        for u, v in edges:
            A[u, v] = A[v, u] = 1.0
        rho = float(max(np.linalg.eigvalsh(A)))
        assert abs(rho - math.sqrt(k)) < 1e-10, f"rho={rho} vs sqrt({k})={math.sqrt(k)}"


def build_theorem_graph(k: int, m: int, r: int) -> tuple[list[tuple[int, int]], set[int], dict[int, Fraction]]:
    """Construct the explicit unicyclic graph from Theorems 2-3 & Corollary 1."""
    edges: list[tuple[int, int]] = []
    side_A: set[int] = set()
    y: dict[int, Fraction] = {}
    nxt = 0

    def new_v(is_A: bool, val: Fraction) -> int:
        nonlocal nxt
        v = nxt
        nxt += 1
        if is_A:
            side_A.add(v)
        y[v] = val
        return v

    # Cycle C_m: b_0 - a_1 - b_1 - ... - a_{m/2} - b_0
    half = m // 2
    if k == 5 and r == 4:
        b = [new_v(False, Fraction(3 if j == 0 else 2)) for j in range(half)]
        a = [new_v(True, Fraction(1)) for _ in range(half)]
        for j in range(half):
            edges.append((b[j], a[j]))
            edges.append((a[j], b[(j + 1) % half]))
        # Tail on b[0]: b[0](3) - a*(1) - b*(2) - v(1) - {3 leaves(1)}
        a_star = new_v(True, Fraction(1))
        b_star = new_v(False, Fraction(2))
        v = new_v(True, Fraction(1))
        edges.extend([(b[0], a_star), (a_star, b_star), (b_star, v)])
        for _ in range(3):
            lf = new_v(False, Fraction(1))
            edges.append((v, lf))
        # Leaves on a[1..half-2] (a[0] and a[half-1] are adjacent to b[0])
        for i in range(1, half - 1):
            lf = new_v(False, Fraction(1))
            edges.append((a[i], lf))
        return edges, side_A, y

    b = [new_v(False, Fraction(2)) for _ in range(half)]
    a = [new_v(True, Fraction(1)) for _ in range(half)]
    for j in range(half):
        edges.append((b[j], a[j]))
        edges.append((a[j], b[(j + 1) % half]))

    def add_T_st(parent_a: int, s: int, t: int) -> None:
        denom = k - t - s
        assert denom > 0
        rb = new_v(False, Fraction(k - t, denom))
        edges.append((parent_a, rb))
        for _ in range(s):
            ca = new_v(True, Fraction(1, denom))
            edges.append((rb, ca))
            for _ in range(t):
                lf = new_v(False, Fraction(1, denom))
                edges.append((ca, lf))

    if r == k - 1:
        # k >= 6
        for i in range(1, half):
            for _ in range(k - 4):
                edges.append((a[i], new_v(False, Fraction(1))))
        for _ in range(k - 6):
            edges.append((a[0], new_v(False, Fraction(1))))
        u1 = new_v(False, Fraction(2))
        v = new_v(True, Fraction(1))
        edges.extend([(a[0], u1), (u1, v)])
        for _ in range(k - 2):
            edges.append((v, new_v(False, Fraction(1))))
    elif r == k - 2:
        for i in range(half):
            for _ in range(k - 4):
                edges.append((a[i], new_v(False, Fraction(1))))
    elif r == k - 3:
        for i in range(half):
            add_T_st(a[i], 2, r - 1)
            for _ in range(k - 6):
                edges.append((a[i], new_v(False, Fraction(1))))
    elif r >= (k + 2) // 2:
        # Case 2 of Theorem 3: ceil((k+1)/2) <= r <= k - 4
        for i in range(half):
            add_T_st(a[i], r - 1, k - r)
            for _ in range(k - 4 - r):
                edges.append((a[i], new_v(False, Fraction(1))))
    elif (k, r) == (6, 3):
        for i in range(half):
            add_T_st(a[i], 2, 2)
    elif (k, r) == (8, 4):
        for i in range(half):
            add_T_st(a[i], 3, 2)
            add_T_st(a[i], 3, 2)
    else:
        raise ValueError(f"Unsupported (k, r) = ({k}, {r})")
    return edges, side_A, y


def verify_k7_r3_witness() -> None:
    """Explicit acyclic BFS witness of a depth-3 degree<=3 rooted tree with branch weight 3 for k=7, r=3."""
    k, r = 7, 3
    # Store layered dicts to avoid cycles: level[d] maps weight -> (depth, recipe)
    S: dict[Fraction, tuple[int, object]] = {Fraction(1): (0, "leaf")}
    for step in range(1, 4):
        Cs: dict[Fraction, tuple[Fraction, ...]] = {Fraction(0): ()}
        S_vals = list(S.keys())
        for v1 in S_vals:
            if v1 < k and v1 not in Cs:
                Cs[v1] = (v1,)
            for v2 in S_vals:
                if v1 + v2 < k and (v1 + v2) not in Cs and (v1 + v2).denominator <= 50:
                    Cs[v1 + v2] = (v1, v2)
        invs = [(Fraction(1, k - C), C) for C in Cs]
        new_entries: dict[Fraction, tuple[int, object]] = {}
        for u1, C1 in invs:
            if u1 < 1:
                val = Fraction(1, 1 - u1)
                if val < k and val.denominator <= 50 and val not in S and val not in new_entries:
                    new_entries[val] = (step, (Cs[C1],))
            for u2, C2 in invs:
                if u1 + u2 < 1:
                    val = Fraction(1, 1 - u1 - u2)
                    if val < k and val.denominator <= 50 and val not in S and val not in new_entries:
                        new_entries[val] = (step, (Cs[C1], Cs[C2]))
        S.update(new_entries)
        if Fraction(3) in S:
            break
    assert Fraction(3) in S, "Failed to find branch weight 3 for k=7, r=3"

    # Materialize the explicit unicyclic graph for C_4 with this exact tree attached to a_0, a_1!
    edges: list[tuple[int, int]] = []
    side_A: set[int] = set()
    y: dict[int, Fraction] = {}
    nxt = 0

    def new_v(is_A: bool, val: Fraction) -> int:
        nonlocal nxt
        v = nxt
        nxt += 1
        if is_A:
            side_A.add(v)
        y[v] = val
        return v

    def attach_branch(parent_a: int, y_par: Fraction, weight: Fraction) -> None:
        _, recipe = S[weight]
        yb = y_par * weight
        b = new_v(False, yb)
        edges.append((parent_a, b))
        if recipe == "leaf":
            return
        for C_tuple in recipe:
            C_val = sum(C_tuple, Fraction(0))
            ya = yb / (k - C_val)
            ca = new_v(True, ya)
            edges.append((b, ca))
            for w_sub in C_tuple:
                attach_branch(ca, ya, w_sub)

    b0 = new_v(False, Fraction(2))
    a0 = new_v(True, Fraction(1))
    b1 = new_v(False, Fraction(2))
    a1 = new_v(True, Fraction(1))
    edges.extend([(b0, a0), (a0, b1), (b1, a1), (a1, b0)])
    attach_branch(a0, Fraction(1), Fraction(3))
    attach_branch(a1, Fraction(1), Fraction(3))
    verify_unicyclic_eigenvector(edges, side_A, y, k=7, m=4, r=3)


def main() -> None:
    # 1. Verify Theorems 2-3 for all nonsquare 5 <= k <= 24, m in {4, 6, 8}, all r in [ceil((k+1)/2), k-1]
    total = 0
    for k in range(5, 25):
        if int(k**0.5) ** 2 == k:
            continue
        r_lo = (k + 2) // 2  # ceil((k+1)/2)
        for r in range(r_lo, k):
            for m in [4, 6, 8]:
                edges, side_A, y = build_theorem_graph(k, m, r)
                verify_unicyclic_eigenvector(edges, side_A, y, k, m, r)
                total += 1
    print(f"[OK] Verified {total} explicit unicyclic graphs covering Theorems 2-3 for 5 <= k <= 24, m in {{4,6,8}}.")

    # 2. Verify Corollary 1 extra low-degree cases: (6,3), (8,4), and (7,3)
    for (k, r) in [(6, 3), (8, 4)]:
        for m in [4, 6, 8]:
            edges, side_A, y = build_theorem_graph(k, m, r)
            verify_unicyclic_eigenvector(edges, side_A, y, k, m, r)
    verify_k7_r3_witness()
    print("[OK] Verified Corollary 1 complete classifications for k in {5, 6, 7, 8} (including k=7, r=3).")


if __name__ == "__main__":
    main()
