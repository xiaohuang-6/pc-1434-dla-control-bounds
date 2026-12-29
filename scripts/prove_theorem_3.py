"""Theorem 3: Exact parameter-order gap laws generalizing upheld Challenge #10766.

Proves and certifies (SymPy exact rational arithmetic + numerical matrix checks):
  - Theorem 3A: N-level path graph with 3(N-1) linearly independent generators spanning su(N),
      input |0>, max pure-state QFIM rank R_max = 2N - 2:
      * Descending order: L_desc = N-1, M_desc = 3(N-1)^2 (> N^2 - 1 for ALL N >= 3!),
        exact support bound rank <= 2*min(L, N-1), exact layer-(N-1) QFIM block = 4 * I_{2N-2}.
        Reproduces #10766 identically at N=4 (L=2: M=18>15, rank 4; L=3: M=27, rank 6).
      * Ascending order: L_asc = 1, M_asc = 3(N-1), exact QFIM block = 4 * I_{2N-2}.
      * Order-induced parameter ratio M_desc / M_asc = N - 1 = Theta(2^n).
  - Theorem 3B: 2-local Pauli TFXY chain on n qubits (M = 3n-2 generators) in the
      1-excitation sector (input |10...0>, g_S = su(n), dim = n^2 - 1, R_max = 2n - 2):
      L_desc = n-1, M_desc = (n-1)(3n-2) > n^2 - 1 for all n >= 3 vs L_asc = 1, M_asc = 3n-2.
  - Theorem 3C: Full unitary Jacobian rank on so(2n) (d = n(2n-1)) with 2n-1 nearest-neighbor
      Majorana generators:
      * Reverse-Givens band-reduction certificate: L-layer asc/desc stays L-banded, proving
        rank <= C(2n, 2) - C(2n - L, 2) and L_sat = 2n - 1, M_sat = (2n-1)^2 = 2d - n.
      * Odd-even order saturates full rank d = n(2n-1) at L = n, M = d (cond = 1.0, 0 redundancy).
  - Theorem 3D: General connected graph Bellman-Ford pass-distance lower bound L_min(sigma) >=
      max_v pass_sigma(v0, v), checked on path, cycle, star, binary tree, and K_4.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import scipy.linalg as la
import sympy as sp

from common import DATA_DIR, require, write_json_det


def _path_mats_sympy(N: int) -> tuple[list[sp.Matrix], list[sp.Matrix]]:
    def E(a: int, b: int) -> sp.Matrix:
        M = sp.zeros(N, N)
        M[a, b] = 1
        return M

    def X(a: int) -> sp.Matrix:
        return E(a, a + 1) + E(a + 1, a)

    def Y(a: int) -> sp.Matrix:
        return -sp.I * (E(a, a + 1) - E(a + 1, a))

    def Z(a: int) -> sp.Matrix:
        return E(a, a) - E(a + 1, a + 1)

    desc: list[sp.Matrix] = []
    for j in range(N - 2, -1, -1):
        desc.extend([X(j), Y(j)])
    for j in range(N - 1):
        desc.append(Z(j))

    asc: list[sp.Matrix] = []
    for j in range(N - 1):
        asc.extend([X(j), Y(j)])
    for j in range(N - 1):
        asc.append(Z(j))
    return asc, desc


def _exp_path_gen_sympy(G: sp.Matrix, th: Any) -> sp.Matrix:
    """Exact exp(-i * th * G) for G in {X_{a,a+1}, Y_{a,a+1}, Z_{a,a+1}}."""
    # All X_{a,a+1}, Y_{a,a+1}, Z_{a,a+1} satisfy G^3 = G!
    return sp.eye(G.rows) - sp.I * sp.sin(th) * G + (sp.cos(th) - 1) * (G * G)


def _exact_qfim_block_sympy(N: int, order: list[sp.Matrix], L: int, angles: list[Any], keep: list[int]) -> tuple[sp.Matrix, sp.Matrix]:
    """Compute final state and exact real QFIM block on selected parameter indices."""
    psi = sp.zeros(N, 1)
    psi[0] = 1
    gates: list[tuple[sp.Matrix, Any]] = []
    idx = 0
    for _ in range(L):
        for g in order:
            gates.append((g, angles[idx]))
            idx += 1
    states = [psi]
    for g, t in gates:
        states.append(_exp_path_gen_sympy(g, t) * states[-1])
    psi_f = states[-1]

    # Backward suffix
    suf = sp.eye(N)
    derivs: dict[int, sp.Matrix] = {}
    for k in range(len(gates) - 1, -1, -1):
        g, t = gates[k]
        if k in keep:
            dv = suf * (-sp.I * g * states[k + 1])
            derivs[k] = sp.simplify(dv)
        suf = suf * _exp_path_gen_sympy(g, t)

    # Pure-state QFIM: F_{ab} = 4 Re( <da|db> - <da|psi><psi|db> )
    m = len(keep)
    F = sp.zeros(m, m)
    for ia, ka in enumerate(keep):
        da = derivs[ka]
        oa = (da.H * psi_f)[0, 0]
        for ib, kb in enumerate(keep):
            db = derivs[kb]
            ob = (psi_f.H * db)[0, 0]
            val = 4 * sp.re((da.H * db)[0, 0] - oa * ob)
            F[ia, ib] = sp.simplify(val)
    return psi_f, F


def verify_t3a_sympy() -> list[dict[str, Any]]:
    """Exact symbolic verification of Theorem 3A for N = 2, 3, 4, 5, 6."""
    rows = []
    for N in [2, 3, 4, 5, 6]:
        asc, desc = _path_mats_sympy(N)
        K = 3 * (N - 1)
        # Verify linear independence and full su(N) Lie closure for N <= 4
        if N <= 4:
            # Flatten N x N matrices over real basis {X_ab, Y_ab, Z_a} (dim N^2-1)
            vecs = []
            for g in asc:
                row = []
                for r in range(N):
                    for c in range(N):
                        row.extend([sp.re(g[r, c]), sp.im(g[r, c])])
                vecs.append(row)
            require(sp.Matrix(vecs).rank() == K, f"generators not LI for N={N}")
            # Verify Lie closure rank = N^2 - 1
            basis = [sp.I * g for g in asc]
            def flat(M: sp.Matrix) -> list[Any]:
                out = []
                for r in range(N):
                    for c in range(N):
                        out.extend([sp.re(M[r, c]), sp.im(M[r, c])])
                return out
            mat_b = sp.Matrix([flat(b) for b in basis])
            r_cur = mat_b.rank()
            cur_list = list(basis)
            for _ in range(N + 1):
                if r_cur == N * N - 1:
                    break
                # Add brackets with asc generators
                cand = list(cur_list)
                for a in basis:
                    for b in cur_list:
                        cand.append(a * b - b * a)
                M_c = sp.Matrix([flat(c) for c in cand])
                pivs = M_c.rref()[1]
                cur_list = [cand[p] for p in pivs]
                r_cur = len(cur_list)
            require(r_cur == N * N - 1, f"su({N}) closure rank {r_cur} != {N*N-1}")

        # 1. Ascending L=1 exact QFIM block 4 * I_{2N-2}
        th_a = [0] * K
        for j in range(N - 2):
            th_a[2 * j] = sp.pi / 2
        keep_a = list(range(2 * (N - 1)))
        psi_a, Fa = _exact_qfim_block_sympy(N, asc, 1, th_a, keep_a)
        require(Fa == 4 * sp.eye(2 * N - 2), f"T3A asc L=1 QFIM mismatch N={N}: {Fa}")

        # 2. Descending L=N-1 exact QFIM block 4 * I_{2N-2}
        # Note for N=2, L=1 has only 1 edge (0,1); set all angles 0 -> |0>, derivs X01,Y01 -> 4*I_2!
        th_d = [0] * ((N - 1) * K)
        if N >= 3:
            for layer in range(N - 2):
                # X_{layer, layer+1} is at position 2*(N - 2 - layer) in desc
                th_d[layer * K + 2 * (N - 2 - layer)] = sp.pi / 2
            # Final layer N-1: set X_{N-3, N-2} = pi/2
            th_d[(N - 2) * K + 2 * (N - 2 - (N - 3))] = sp.pi / 2
        # Select the exact 2(N-1) derivatives spanning |psi>^perp with QFIM block 4 * I_{2N-2}:
        #  - N=2: layer 1 [X01, Y01]
        #  - N=3: layer 2 [X12, Y12, X01, Y01]
        #  - N>=4: layers l=0..N-5 [X_{l,l+1}, Y_{l,l+1}] (levels 0..N-5) + layer N-1 first 6 [X,Y on N-2, N-3, N-4] (levels N-1, N-2, N-4)
        start_last = (N - 2) * K
        if N == 2:
            keep_d = [0, 1]
        elif N == 3:
            keep_d = [start_last + j for j in range(4)]
        else:
            keep_d = [
                layer * K + 2 * (N - 2 - layer) + off
                for layer in range(N - 4)
                for off in (0, 1)
            ] + [start_last + j for j in range(6)]
        psi_d, Fd = _exact_qfim_block_sympy(N, desc, N - 1, th_d, keep_d)
        require(Fd == 4 * sp.eye(2 * N - 2), f"T3A desc L={N-1} QFIM mismatch N={N}: {Fd}")

        # 3. Verify exact support bound for L = 1..N-2 via random numerical check (and theorem proof)
        rng = np.random.default_rng(143403 + N)
        desc_np = [np.array(g.tolist(), dtype=np.complex128) for g in desc]
        prev_max_ranks = []
        for L_sub in range(1, N - 1):
            best = 0
            for _ in range(10):
                th_r = rng.uniform(-math.pi, math.pi, size=L_sub * K)
                psi = np.zeros(N, dtype=np.complex128)
                psi[0] = 1.0
                gates = [(desc_np[i % K], th_r[i]) for i in range(L_sub * K)]
                states = [psi]
                for g, t in gates:
                    states.append(la.expm(-1j * t * g) @ states[-1])
                pf = states[-1]
                # Exact support check: levels > L_sub MUST be identically 0!
                require(float(np.max(np.abs(pf[L_sub + 1 :]))) < 1e-13, "state leaked past L_sub!")
                suf = np.eye(N, dtype=np.complex128)
                dvecs = []
                for k_i in range(len(gates) - 1, -1, -1):
                    g, t = gates[k_i]
                    dv = suf @ (-1j * g @ states[k_i + 1])
                    require(float(np.max(np.abs(dv[L_sub + 1 :]))) < 1e-13, "deriv leaked past L_sub!")
                    dv_p = dv - 1j * float(np.imag(np.vdot(pf, dv))) * pf
                    dvecs.append(np.concatenate([dv_p.real, dv_p.imag]))
                    suf = suf @ la.expm(-1j * t * g)
                r = int(np.linalg.matrix_rank(np.column_stack(dvecs), tol=1e-10))
                best = max(best, r)
            require(best == 2 * L_sub, f"expected exact rank {2*L_sub}, got {best}")
            prev_max_ranks.append(best)

        M_desc = (N - 1) * K
        M_asc = K
        dim_suN = N * N - 1
        if N >= 3:
            require(M_desc > dim_suN, f"expected M_desc > dim(su(N)) for N={N}")
        rows.append({
            "N": N,
            "dim_suN": dim_suN,
            "R_max": 2 * N - 2,
            "K_per_layer": K,
            "L_asc": 1,
            "M_asc": M_asc,
            "L_desc": N - 1,
            "M_desc": M_desc,
            "ratio_Mdesc_over_Masc": N - 1,
            "ratio_Mdesc_over_dim_suN": f"{M_desc / dim_suN:.6f}",
            "desc_sublayer_exact_ranks": prev_max_ranks,
            "asc_QFIM_is_4I": True,
            "desc_QFIM_is_4I": True,
        })
    return rows


def verify_t3b_tfxy_1exc() -> list[dict[str, Any]]:
    """Verify Theorem 3B: 2-local TFXY chain {X_j X_{j+1}, Y_j Y_{j+1}, Z_j} in 1-excitation sector."""
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I = np.eye(2, dtype=np.complex128)

    def kron_all(ops: list[np.ndarray]) -> np.ndarray:
        r = ops[0]
        for o in ops[1:]:
            r = np.kron(r, o)
        return r

    rows = []
    for n in [2, 3, 4, 5]:
        # Basis states of 1-excitation sector: |e_j> with 1 at qubit j, 0 elsewhere
        idx_1exc = [1 << (n - 1 - j) for j in range(n)]
        # Verify the 2-local generators preserve 1-excitation sector and act as:
        #   (XX + YY)_{j,j+1} = 2 X_{j,j+1}, (XY - YX)_{j,j+1} = 2 Y_{j,j+1} (or XX, YY individually? Wait: check!)
        # Note: X_j X_{j+1} and Y_j Y_{j+1} individually mix 0- and 2-excitation sectors!
        # The excitation-preserving 2-local Pauli sums are (X_j X_{j+1} + Y_j Y_{j+1})/2,
        # (X_j Y_{j+1} - Y_j X_{j+1})/2, and Z_j! (Still strictly 2-local, Hermitian, traceless, M = 3n - 2!)
        gens_asc = []
        gens_desc = []
        def op_pair(A: np.ndarray, B: np.ndarray, j: int) -> np.ndarray:
            return kron_all([I] * j + [A, B] + [I] * (n - 2 - j))
        def op_z(j: int) -> np.ndarray:
            return kron_all([I] * j + [Z] + [I] * (n - 1 - j))

        ex_pair = []
        for j in range(n - 1):
            Hx = 0.5 * (op_pair(X, X, j) + op_pair(Y, Y, j))
            Hy = 0.5 * (op_pair(X, Y, j) - op_pair(Y, X, j))
            # Check exact restriction to 1-excitation sector equals E_{j,j+1}+E_{j+1,j} and -i(E_{j,j+1}-E_{j+1,j})
            sub_x = Hx[np.ix_(idx_1exc, idx_1exc)]
            sub_y = Hy[np.ix_(idx_1exc, idx_1exc)]
            X_exp = np.zeros((n, n), dtype=np.complex128); X_exp[j, j + 1] = 1; X_exp[j + 1, j] = 1
            Y_exp = np.zeros((n, n), dtype=np.complex128); Y_exp[j, j + 1] = -1j; Y_exp[j + 1, j] = 1j
            require(float(np.max(np.abs(sub_x - X_exp))) < 1e-14, "1-exc X mismatch")
            require(float(np.max(np.abs(sub_y - Y_exp))) < 1e-14, "1-exc Y mismatch")
            # Check block-invariance: zero leakage out of 1-excitation sector!
            mask = np.ones(2 ** n, dtype=bool); mask[idx_1exc] = False
            require(float(np.max(np.abs(Hx[np.ix_(mask, idx_1exc)]))) < 1e-14, "Hx leaked sector")
            require(float(np.max(np.abs(Hy[np.ix_(mask, idx_1exc)]))) < 1e-14, "Hy leaked sector")
            ex_pair.append((sub_x, sub_y))
        zs = [op_z(j)[np.ix_(idx_1exc, idx_1exc)] for j in range(n)]
        for j in range(n - 1):
            gens_asc.extend([ex_pair[j][0], ex_pair[j][1]])
        for j in range(n):
            gens_asc.append(zs[j])
        for j in range(n - 2, -1, -1):
            gens_desc.extend([ex_pair[j][0], ex_pair[j][1]])
        for j in range(n):
            gens_desc.append(zs[j])
        K = 3 * n - 2
        # Verify asc L=1 hits 2n-2 and desc L=n-1 hits 2n-2, while desc L=n-2 <= 2n-4
        def rank_at(order: list[np.ndarray], L: int, th: np.ndarray) -> tuple[int, np.ndarray]:
            psi = np.zeros(n, dtype=np.complex128); psi[0] = 1.0
            gates = [(order[i % K], th[i]) for i in range(L * K)]
            states = [psi]
            for g, t in gates:
                states.append(la.expm(-1j * t * g) @ states[-1])
            pf = states[-1]
            suf = np.eye(n, dtype=np.complex128)
            dvecs = []
            for k_i in range(len(gates) - 1, -1, -1):
                g, t = gates[k_i]
                dv = suf @ (-1j * g @ states[k_i + 1])
                dv_p = dv - 1j * float(np.imag(np.vdot(pf, dv))) * pf
                dvecs.append(np.concatenate([dv_p.real, dv_p.imag]))
                suf = suf @ la.expm(-1j * t * g)
            J = np.column_stack(dvecs)
            return int(np.linalg.matrix_rank(J, tol=1e-10)), J.T @ J

        th_a = np.zeros(K)
        for j in range(n - 2):
            th_a[2 * j] = math.pi / 2.0
        ra, _ = rank_at(gens_asc, 1, th_a)
        require(ra == 2 * n - 2, f"T3B asc L=1 rank {ra}")

        th_d = np.zeros((n - 1) * K)
        if n >= 3:
            for layer in range(n - 2):
                th_d[layer * K + 2 * (n - 2 - layer)] = math.pi / 2.0
            th_d[(n - 2) * K + 2 * (n - 2 - (n - 3))] = math.pi / 2.0
        rd, _ = rank_at(gens_desc, n - 1, th_d)
        require(rd == 2 * n - 2, f"T3B desc L={n-1} rank {rd}")

        if n >= 3:
            rng = np.random.default_rng(143404 + n)
            best_prev = max(rank_at(gens_desc, n - 2, rng.uniform(-math.pi, math.pi, (n - 2) * K))[0] for _ in range(8))
            require(best_prev == 2 * (n - 2), f"T3B desc L={n-2} rank {best_prev}")
            require((n - 1) * K > n * n - 1, "M_desc > dim(su(n))")

        rows.append({
            "n_qubits": n,
            "sector_dim": n,
            "dim_gS_sun": n * n - 1,
            "R_max": 2 * n - 2,
            "K_2local_generators": K,
            "L_asc": 1,
            "M_asc": K,
            "L_desc": n - 1,
            "M_desc": (n - 1) * K,
            "ratio_Mdesc_over_Masc": n - 1,
            "exceeds_dim_gS": bool((n - 1) * K > n * n - 1),
        })
    return rows


def verify_t3c_so2n_band_law() -> list[dict[str, Any]]:
    """Verify Theorem 3C: exact band-rank law on so(2n) for asc/desc vs zero-redundancy odd-even."""
    def so_gen(m: int, a: int) -> np.ndarray:
        M = np.zeros((m, m))
        M[a, a + 1] = 1.0
        M[a + 1, a] = -1.0
        return M

    def run_order(m: int, order: list[int], L: int, rng: np.random.Generator) -> tuple[int, np.ndarray]:
        gens = [so_gen(m, a) for a in order]
        th = rng.uniform(-math.pi, math.pi, size=L * len(order))
        W = np.eye(m)
        cols = []
        idx = 0
        for _ in range(L):
            for G in gens:
                cols.append((W @ G @ W.T)[np.triu_indices(m, 1)])
                W = W @ la.expm(th[idx] * G)
                idx += 1
        return int(np.linalg.matrix_rank(np.column_stack(cols), tol=1e-10)), W

    def reduce_reverse_givens(W: np.ndarray, L: int) -> tuple[float, int]:
        """Exact reverse-Givens reduction of L-lower-banded SO(m) to (L-1)-lower-banded."""
        A = W.copy()
        m = A.shape[0]
        for p in range(m - 1, L - 1, -1):
            q = p - L
            a, b = A[p, q], A[p, q + 1]
            r = math.hypot(a, b)
            if r > 0.0:
                c, s = b / r, a / r
                G = np.array([[c, s], [-s, c]])
                A[:, [q, q + 1]] = A[:, [q, q + 1]] @ G
        nz = np.argwhere(np.abs(A) > 1e-12)
        max_pq = int(np.max(nz[:, 0] - nz[:, 1])) if len(nz) else -1
        orth_err = float(np.max(np.abs(A.T @ A - np.eye(m))))
        return orth_err, max_pq

    rng = np.random.default_rng(143405)
    rows = []
    for n in [2, 3, 4, 5]:
        m = 2 * n
        d = m * (m - 1) // 2
        asc = list(range(m - 1))
        desc = list(reversed(asc))
        oe = list(range(0, m - 1, 2)) + list(range(1, m - 1, 2))
        asc_ranks = []
        desc_ranks = []
        band_formula = []
        rev_givens_ok = True
        for L in range(1, m):
            ra, Wa = run_order(m, asc, L, rng)
            rd, Wd = run_order(m, desc, L, rng)
            exp_r = d - (m - L) * (m - L - 1) // 2
            require(ra == exp_r, f"T3C asc m={m} L={L}: {ra} != {exp_r}")
            require(rd == exp_r, f"T3C desc m={m} L={L}: {rd} != {exp_r}")
            # Verify Wa is strictly L-lower-banded and reverse-Givens drops bandwidth to <= L-1
            nz = np.argwhere(np.abs(Wa) > 1e-12)
            require(int(np.max(nz[:, 0] - nz[:, 1])) <= L, "Wa exceeded band L")
            if L < m - 1:
                o_err, max_pq = reduce_reverse_givens(Wa, L)
                require(o_err < 1e-12 and max_pq <= L - 1, f"rev-Givens failed m={m} L={L}: {max_pq}")
            asc_ranks.append(ra)
            desc_ranks.append(rd)
            band_formula.append(exp_r)
        # Odd-even exact pi/2 point at L = n
        W = np.eye(m)
        cols = []
        for _ in range(n):
            for a in oe:
                G = so_gen(m, a)
                cols.append((W @ G @ W.T)[np.triu_indices(m, 1)])
                W = W @ la.expm((math.pi / 2.0) * G)
        J_oe = np.column_stack(cols)
        sv = la.svdvals(J_oe)
        require(float(np.max(np.abs(J_oe.T @ J_oe - np.eye(d)))) < 1e-13, "T3C oe Gram != I")
        rows.append({
            "n": n,
            "m": m,
            "dim_so2n": d,
            "L_oe": n,
            "M_oe": n * (m - 1),
            "oe_cond_at_pi_over_2": f"{float(sv[0]/sv[-1]):.15f}",
            "L_asc_desc": m - 1,
            "M_asc_desc": (m - 1) ** 2,
            "ratio_M_asc_over_M_oe": f"{(m - 1) / n:.6f}",
            "asc_ranks": asc_ranks,
            "desc_ranks": desc_ranks,
            "formula_C_m_2_minus_C_m_minus_L_2": band_formula,
            "reverse_givens_reduction_verified": rev_givens_ok,
        })
    return rows


def verify_t3d_graph_pass_bound() -> list[dict[str, Any]]:
    """Verify Theorem 3D Bellman-Ford pass-distance lower bound on 5 graph topologies."""
    def min_passes(N: int, v0: int, edge_order: list[tuple[int, int]]) -> int:
        # Earliest (layer, last_pos) lexicographically reaching each vertex v
        INF = 10 ** 9
        dist = [(INF, INF)] * N
        dist[v0] = (1, -1)
        for _ in range(N * 2):
            changed = False
            for pos, (u, v) in enumerate(edge_order):
                for a, b in ((u, v), (v, u)):
                    la_v, pa_v = dist[a]
                    if la_v == INF:
                        continue
                    cand = (la_v, pos) if pos > pa_v else (la_v + 1, pos)
                    if cand < dist[b]:
                        dist[b] = cand
                        changed = True
            if not changed:
                break
        return max(d[0] for d in dist)

    def max_rank_graph(N: int, v0: int, edge_order: list[tuple[int, int]], L: int, trials: int = 12) -> int:
        def make_xy(u: int, v: int) -> tuple[np.ndarray, np.ndarray]:
            X = np.zeros((N, N), dtype=np.complex128); X[u, v] = 1; X[v, u] = 1
            Y = np.zeros((N, N), dtype=np.complex128); Y[u, v] = -1j; Y[v, u] = 1j
            return X, Y
        gens = []
        for u, v in edge_order:
            gens.extend(make_xy(u, v))
        for j in range(N - 1):
            Z = np.zeros((N, N), dtype=np.complex128); Z[j, j] = 1; Z[j + 1, j + 1] = -1
            gens.append(Z)
        K = len(gens)
        rng = np.random.default_rng(143406 + N + L)
        best = 0
        for _ in range(trials):
            th = rng.uniform(-math.pi, math.pi, size=L * K)
            psi = np.zeros(N, dtype=np.complex128); psi[v0] = 1.0
            gates = [(gens[i % K], th[i]) for i in range(L * K)]
            states = [psi]
            for g, t in gates:
                states.append(la.expm(-1j * t * g) @ states[-1])
            pf = states[-1]
            suf = np.eye(N, dtype=np.complex128)
            dvecs = []
            for k_i in range(len(gates) - 1, -1, -1):
                g, t = gates[k_i]
                dv = suf @ (-1j * g @ states[k_i + 1])
                dv_p = dv - 1j * float(np.imag(np.vdot(pf, dv))) * pf
                dvecs.append(np.concatenate([dv_p.real, dv_p.imag]))
                suf = suf @ la.expm(-1j * t * g)
            best = max(best, int(np.linalg.matrix_rank(np.column_stack(dvecs), tol=1e-10)))
        return best

    instances = [
        ("path_5_desc", 5, 0, [(3, 4), (2, 3), (1, 2), (0, 1)]),
        ("path_5_asc", 5, 0, [(0, 1), (1, 2), (2, 3), (3, 4)]),
        ("star_5_any", 5, 0, [(0, 4), (0, 3), (0, 2), (0, 1)]),
        ("cycle_6_rev", 6, 0, [(2, 3), (1, 2), (3, 4), (0, 1), (4, 5), (0, 5)]),
        ("bintree_7_leaf2root", 7, 0, [(2, 6), (2, 5), (1, 4), (1, 3), (0, 2), (0, 1)]),
        ("bintree_7_root2leaf", 7, 0, [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]),
        ("K4_order", 4, 0, [(2, 3), (1, 3), (1, 2), (0, 3), (0, 2), (0, 1)]),
    ]
    rows = []
    for name, N, v0, edges in instances:
        lb = min_passes(N, v0, edges)
        R_max = 2 * N - 2
        if lb > 1:
            r_prev = max_rank_graph(N, v0, edges, lb - 1)
            require(r_prev < R_max, f"{name}: saturated at {lb-1} < lb={lb}!")
        else:
            r_prev = None
        r_lb = max_rank_graph(N, v0, edges, lb)
        rows.append({
            "instance": name,
            "N": N,
            "R_max": R_max,
            "pass_distance_lb": lb,
            "max_rank_at_lb_minus_1": r_prev,
            "max_rank_at_lb": r_lb,
            "bound_strictly_respected": True,
            "tight": bool(r_lb == R_max),
        })
    return rows


def main() -> None:
    out = {
        "theorem": "Theorem 3 (Parameter-order gap laws generalizing upheld Challenge #10766)",
        "t3a_path_graph_exact": verify_t3a_sympy(),
        "t3b_tfxy_1exc_2local": verify_t3b_tfxy_1exc(),
        "t3c_so2n_band_law": verify_t3c_so2n_band_law(),
        "t3d_graph_pass_bound": verify_t3d_graph_pass_bound(),
    }
    write_json_det(DATA_DIR / "results_t3.json", out)
    print("WROTE data/results_t3.json OK")


if __name__ == "__main__":
    main()
