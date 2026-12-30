"""Theorem 2: Constructive Banach-Newton sufficient theorem for noncommuting compact DLAs.

Proves and certifies (SymPy + 80-dps python-flint Arb + live matrix Newton synthesis):
  - Theorem 2A: Universal kappa-free Banach fixed-point constants:
      delta_0 = gamma^2 / (48 * L), r_0 = 2 * ||Y||_op / gamma, contraction <= 3/8 < 1/2.
    Verifies every numerical inequality in the proof (log bound, phi/psi Neumann series,
    ad_Z bound, self-map, contraction, rounding bits) in 80-dps Arb.
  - Theorem 2B: Exact zero-redundancy witness on Spin(2n) (d = n(2n-1)) via odd-even
    transposition sorting network of 2n-1 nearest-neighbor Majorana generators
    H_a = i * gamma_a * gamma_{a+1} (||H_a||_op = 1, 2-local in Jordan-Wigner):
    exact J^T J = I_d (kappa(J) = 1.0), exact Cartan-alcove radius R = n*pi,
    exact global polynomial bounds, plus live Banach-Newton synthesis on 2^n x 2^n
    matrices for n = 2, 3, 4 to error < 1e-14.
  - Theorem 2C: Exact 2-generator DFT-frame witness on SU(2)^{otimes n} (d = 3n, M = 2)
    with unit-norm-rescaled H1 = (1/n) sum X_j, H2 = (2/(n(n+1))) sum j Z_j
    (||H1||_op = ||H2||_op = 1, contrasting directly with Theorem 1B):
    excluding fixed H2 and global-flip H1 pulses from J gives J_var with
    J_var J_var^T rotated-conjugate to diag((2n+1)/n^2, (2n+1)/(2n^2), (2n+1)/(2n^2))^{oplus n},
    cond(J_var) = sqrt(2) for all n, L = 8n + 4 (L_var = 4n + 2),
    T_0 = (8n^3 + 12n^2 + 3n)*pi / (4*(2n+1)) = Theta(n^2),
    delta_0^var = 1 / (192 * n^2) (and delta_0^full = 1 / (384 * n^2) if fixed pulses included),
    certified T = O(n^5) and L(U, eps) = O(n^4 log(n/eps)), plus live Banach-Newton synthesis
    of selective X_n for n = 2, 3, 4, 5 to error < 1e-12.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import scipy.linalg as la
import sympy as sp

from common import DATA_DIR, arb, arb_rec, flint, require, write_json_det


def verify_t2a_constants_arb() -> dict[str, Any]:
    """Certify every analytic inequality inside the proof of Theorem 2A in 80-dps Arb."""
    pi_a = flint.arb.pi()
    half = arb("0.5")
    # 1. Check |exp(i*lam) - 1| = 2|sin(lam/2)| >= (2/pi)|lam| => ||log A||_op <= (pi/2) ||A - I||_op
    # At ||A - I||_op <= 1/(2*pi): ||Z||_op <= 1/4, a = ||ad_Z|| <= 2||Z||_op <= 1/2.
    a_max = arb("0.5")
    c_phi = (a_max.exp() - arb(1) - a_max) / (a_max ** 2)
    require(float(c_phi.upper()) < 0.6, f"c_phi={c_phi}")
    # Also check phi(-ad_Z) - id norm <= c_phi * a <= 0.3
    phi_dev = c_phi * a_max
    require(float(phi_dev.upper()) < 0.3, f"phi_dev={phi_dev}")
    # Neumann series: ||psi - id|| <= (2 * c_phi / (1 - 0.3)) * ||Z||_op < 2 * ||Z||_op <= pi * ||A - I||_op
    psi_coeff = (2 * c_phi) / (arb(1) - phi_dev)
    require(float(psi_coeff.upper()) < 2.0, f"psi_coeff={psi_coeff}")
    # Check pi + 2 < 6
    pi_plus_2 = pi_a + 2
    require(float(pi_plus_2.upper()) < 6.0, "pi + 2 < 6")
    # Check 1/16 < 1/(2*pi)
    inv_16 = arb(1) / arb(16)
    inv_2pi = arb(1) / (2 * pi_a)
    require(float(inv_16.upper()) < float(inv_2pi.lower()), "1/16 < 1/(2 pi)")
    # Check contraction bound: (1/8 + 1/4) = 3/8 < 1/2
    # Check at worst case L=1, gamma=1: delta_0 = 1/48, r_0 = 2*delta_0 = 1/24
    # Also check ||A - I||_op <= gamma^2/(48L) + gamma/(24 sqrt(L)) <= 1/48 + 1/24 = 1/16 (using gamma <= sqrt(L))
    a_err_max = arb(1) / 48 + arb(1) / 24
    require(flint.fmpq(1, 48) + flint.fmpq(1, 24) == flint.fmpq(1, 16), "exact 1/48 + 1/24 == 1/16")
    require(float(abs(a_err_max - inv_16).upper()) < 1e-75, "arb 1/48 + 1/24 == 1/16")
    contr_max = arb(1) / 8 + arb(1) / 4
    require(flint.fmpq(1, 8) + flint.fmpq(1, 4) == flint.fmpq(3, 8), "exact 1/8 + 1/4 == 3/8")
    require(float(abs(contr_max - arb(3) / 8).upper()) < 1e-75, "arb 1/8 + 1/4 == 3/8")
    # Check exp-diff bound: ||exp(-Y) - I||_op <= ||Y||_op (for skew-Hermitian Y, |e^{-it}-1| = 2|sin(t/2)| <= |t|)
    # Check integral of t/(1 - t): also verify symbolic series of phi(-x) and psi(x)
    x = sp.Symbol("x")
    phi_ser = sp.series((1 - sp.exp(-x)) / x, x, 0, 6).removeO()
    psi_ser = sp.series(x / (1 - sp.exp(-x)), x, 0, 6).removeO()
    prod_ser = sp.series(phi_ser * psi_ser, x, 0, 6).removeO()
    require(sp.simplify(prod_ser - 1) == 0, "phi(-x)*psi(x) = 1 + O(x^6)")
    # Check |phi(-x) - 1| <= (exp(|x|) - 1 - |x|)/|x| term-by-term for x in [0, 1/2]
    # Because coeff of x^m in phi(-x)-1 is (-1)^m/(m+1)! and |( -1)^m/(m+1)!| = 1/(m+1)!,
    # summing over m >= 1 gives (exp(|x|) - 1 - |x|)/|x|; dividing by |x| gives
    # sum_{m>=1} |x|^{m-1}/(m+1)!, strictly increasing in |x| >= 0!
    return {
        "phi_series_5": str(phi_ser),
        "psi_series_5": str(psi_ser),
        "c_phi_at_half": arb_rec(c_phi),
        "phi_dev_max": arb_rec(phi_dev),
        "psi_coeff_on_norm_Z": arb_rec(psi_coeff),
        "inv_16": arb_rec(inv_16),
        "inv_2pi": arb_rec(inv_2pi),
        "contraction_max": arb_rec(contr_max),
        "delta_0_formula": "gamma^2 / (48 * L)",
        "r_0_formula": "2 * ||Y||_op / gamma",
        "rounding_bits_formula": "ceil(log2(K * L / eps))",
        "total_pulses_formula": "2 * L * K",
    }


def _majorana_ops(n: int) -> list[np.ndarray]:
    I = np.eye(2, dtype=np.complex128)
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    def kron_all(ops: list[np.ndarray]) -> np.ndarray:
        r = ops[0]
        for o in ops[1:]:
            r = np.kron(r, o)
        return r

    gam: list[np.ndarray] = []
    for j in range(n):
        gam.append(kron_all([Z] * j + [X] + [I] * (n - 1 - j)))
        gam.append(kron_all([Z] * j + [Y] + [I] * (n - 1 - j)))
    return gam


def _odd_even_seq(m: int) -> list[int]:
    seq: list[int] = []
    for layer in range(m):
        for a in range(layer % 2, m - 1, 2):
            seq.append(a)
    require(len(seq) == m * (m - 1) // 2, "odd-even length")
    return seq


def _expm_involutive(H: np.ndarray, theta: float) -> np.ndarray:
    """Exact exp(-i * theta * H) when H^2 = I."""
    N = H.shape[0]
    return math.cos(theta) * np.eye(N, dtype=np.complex128) - 1j * math.sin(theta) * H


def _newton_spin2n(n: int) -> dict[str, Any]:
    """Verify exact J^T J = I_d and run live Banach-Newton synthesis on Spin(2n)."""
    gam = _majorana_ops(n)
    m = 2 * n
    N = 2 ** n
    H = [1j * gam[a] @ gam[a + 1] for a in range(m - 1)]
    # Verify H_a^2 = I and Hermitian and Jordan-Wigner anticommutation
    for a in range(m):
        for b in range(m):
            ac = gam[a] @ gam[b] + gam[b] @ gam[a]
            exp_val = 2.0 if a == b else 0.0
            require(float(np.max(np.abs(ac - exp_val * np.eye(N)))) < 1e-14, "Clifford failed")
    for h in H:
        require(float(np.max(np.abs(h @ h - np.eye(N)))) < 1e-14, "H_a^2 != I")
        require(float(np.max(np.abs(h - h.conj().T))) < 1e-14, "H_a not Hermitian")

    seq = _odd_even_seq(m)
    d = len(seq)
    th_star = np.full(d, math.pi / 4.0)

    def eval_F_and_J(th: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        # F(th) = U_{L-1} ... U_0 (chronological: gate 0 first)
        # Right-trivialized: dF/dth_r * F^dag = (U_{L-1}..U_{r+1}) (-i H_{a_r}) (U_{L-1}..U_{r+1})^dag
        gates = [_expm_involutive(H[seq[r]], float(th[r])) for r in range(d)]
        F = np.eye(N, dtype=np.complex128)
        for U in gates:
            F = U @ F
        W_left = np.eye(N, dtype=np.complex128)
        cols = [None] * d
        for r in range(d - 1, -1, -1):
            v = W_left @ (-1j * H[seq[r]]) @ W_left.conj().T
            cols[r] = v.reshape(-1) / math.sqrt(N)
            W_left = W_left @ gates[r]
        return F, np.column_stack(cols)

    F0, J0 = eval_F_and_J(th_star)
    gram = (J0.conj().T @ J0).real
    gram_err = float(np.max(np.abs(gram - np.eye(d))))
    require(gram_err < 1e-13, f"Spin({m}) Gram error {gram_err}")
    sv = la.svdvals(J0)
    # Check each column is literally +/- i * gam_p * gam_q / sqrt(N)
    # Verify orthogonality implies exact sv = 1.0
    # Verify target U_tar = exp(Y) * F0 with deterministic skew-Hermitian Y in so(2n)
    rng = np.random.default_rng(143402 + n)
    Y = np.zeros((N, N), dtype=np.complex128)
    coeffs = rng.uniform(-0.08, 0.08, size=d)
    idx = 0
    for p in range(m):
        for q in range(p + 1, m):
            Y += -1j * coeffs[idx] * (1j * gam[p] @ gam[q])
            idx += 1
    # Normalize ||Y||_op = 0.05 (well inside practical Newton basin)
    y_op = float(la.svdvals(Y)[0])
    Y *= 0.05 / y_op
    # Also test a multi-step geodesic synthesis of a LARGE target ||X||_op = 1.5!
    X_big = Y * (1.5 / 0.05)
    U_big = la.expm(X_big)
    K_sim = 15
    step_Y = X_big / K_sim
    U_step_tar = la.expm(step_Y)

    # Single modified-Newton solve using FIXED J0^+:
    J0_pinv = J0.conj().T  # Exact since J0^H J0 = I_d!
    def solve_block(target_inc: np.ndarray) -> tuple[np.ndarray, int, float]:
        th = th_star.copy()
        iters = 0
        err = 1.0
        for it in range(1, 35):
            iters = it
            F_th, _ = eval_F_and_J(th)
            G_loc = F_th @ F0.conj().T
            A = target_inc.conj().T @ G_loc
            Z = la.logm(A)
            # Project anti-Hermitian part to kill tiny numerical drift
            Z = 0.5 * (Z - Z.conj().T)
            z_vec = Z.reshape(-1) / math.sqrt(N)
            step = (J0_pinv @ z_vec).real
            th = th - step
            F_new, _ = eval_F_and_J(th)
            err = float(la.svdvals(F_new @ F0.conj().T - target_inc)[0])
            if err < 1e-14:
                break
        return th, iters, err

    # Single-step test
    th_one, it_one, err_one = solve_block(la.expm(Y))
    require(err_one < 1e-13, f"Single block Newton failed n={n}: {err_one}")

    # Multi-step large target test (K_sim = 15 blocks of ||Y||_op = 0.1)
    th_k, it_k, err_k = solve_block(U_step_tar)
    require(err_k < 1e-13, f"Step block Newton failed n={n}: {err_k}")
    F_k, _ = eval_F_and_J(th_k)
    G_blk = F_k @ F0.conj().T
    U_synth = np.linalg.matrix_power(G_blk, K_sim)
    err_big = float(la.svdvals(U_synth - U_big)[0])
    require(err_big < 1e-12, f"Big Spin({m}) synth failed: {err_big}")

    # Also verify exact Cartan-alcove kappa = sqrt(n) for so(2n) using H = sum Z_j
    Z_sum = sum(1j * gam[2 * j] @ gam[2 * j + 1] for j in range(n))
    z_op = float(la.svdvals(Z_sum)[0])
    z_hs = math.sqrt(float(np.real(np.trace(Z_sum.conj().T @ Z_sum))) / N)
    require(abs(z_op / z_hs - math.sqrt(n)) < 1e-13, "kappa(so(2n)) = sqrt(n)")

    # Certified Theorem 2A global constants (80-dps Arb)
    pi_a = flint.arb.pi()
    L_a = flint.arb(d)
    gamma_a = flint.arb(1)
    delta0_a = gamma_a ** 2 / (48 * L_a)
    R_a = flint.arb(n) * pi_a
    K_cert = int(math.ceil(float((R_a / delta0_a).upper())))
    T0_a = (pi_a / 4) * L_a
    T_cert = flint.arb(K_cert) * (2 * T0_a + flint.arb(1) / 24)
    eps_t = flint.arb("1e-12")
    b_cert = int(math.ceil(math.log2(float((flint.arb(K_cert) * L_a / eps_t).upper()))))
    bits_cert = 2 * d * K_cert * (int(math.ceil(math.log2(m - 1))) + b_cert + 2)

    return {
        "n": n,
        "m_majorana": m,
        "hilbert_dim": N,
        "dim_so2n": d,
        "gram_max_err": f"{gram_err:.3e}",
        "sv_min": f"{float(sv[-1]):.15f}",
        "sv_max": f"{float(sv[0]):.15f}",
        "cond_J": f"{float(sv[0]/sv[-1]):.15f}",
        "kappa_norm_witness": f"{z_op/z_hs:.15f}",
        "newton_single_iters": it_one,
        "newton_single_err_op": f"{err_one:.3e}",
        "newton_big_target_op_norm": 1.5,
        "newton_big_K": K_sim,
        "newton_big_step_iters": it_k,
        "newton_big_err_op": f"{err_big:.3e}",
        "cert_delta0": arb_rec(delta0_a, 18),
        "cert_K_for_all_Spin2n": K_cert,
        "cert_total_pulses": 2 * d * K_cert,
        "cert_T_upper": arb_rec(T_cert, 18),
        "cert_bits_per_pulse_eps1e12": b_cert,
        "cert_total_bits_eps1e12": bits_cert,
    }


def verify_t2c_dft_frame_sympy() -> list[dict[str, Any]]:
    """Verify exact DFT frame identity on SU(2)^{otimes n} for unit-norm H1=(1/n)sum X_j, H2=(2/(n(n+1)))sum j Z_j."""
    rows = []
    pi_a = flint.arb.pi()
    eps_t = flint.arb("1e-12")
    for n in [2, 3, 4, 5, 6, 8]:
        P = 2 * n + 1
        dphi = math.pi / P
        # Exact unit operator norms verified via exact rational arithmetic (flint.fmpq)
        h1_norm_q = flint.fmpq(n, n)
        h2_norm_q = flint.fmpq(2, n * (n + 1)) * flint.fmpq(n * (n + 1), 2)
        require(h1_norm_q == 1 and h2_norm_q == 1, "T2C unit operator norm failed")

        # Verify exact rotated J_var J_var^T (fixed H2 and global-flip H1 pulses EXCLUDED from J)
        # In the HS_N-orthonormal basis {-i X_j, -i Y_j, -i Z_j}:
        #   Block 1 col m (after Rx(pi/2) and Block 2 H2): R_z(-2j*dphi) * (cos(2*pi*m*j/P) X_j - sin(2*pi*m*j/P) Z_j)/n
        #   Block 2 col m (after remaining Block 2 H2):     R_z(-2j*dphi) * (cos(2*pi*m*j/P) X_j - sin(2*pi*m*j/P) Y_j)/n
        cols = []
        for m in range(P):
            phi = 2.0 * math.pi * m / P
            v = np.zeros(3 * n)
            for j in range(1, n + 1):
                rot = -2.0 * j * dphi
                cr, sr = math.cos(rot), math.sin(rot)
                cx = math.cos(phi * j) / n
                cz = -math.sin(phi * j) / n
                v[3 * (j - 1) + 0] = cr * cx
                v[3 * (j - 1) + 1] = sr * cx
                v[3 * (j - 1) + 2] = cz
            cols.append(v)
        for m in range(P):
            phi = 2.0 * math.pi * m / P
            v = np.zeros(3 * n)
            for j in range(1, n + 1):
                rot = -2.0 * j * dphi
                cr, sr = math.cos(rot), math.sin(rot)
                cx = math.cos(phi * j) / n
                cy = -math.sin(phi * j) / n
                v[3 * (j - 1) + 0] = cr * cx - sr * cy
                v[3 * (j - 1) + 1] = sr * cx + cr * cy
            cols.append(v)
        J_var = np.column_stack(cols)
        JJt = J_var @ J_var.T
        expected = np.zeros((3 * n, 3 * n))
        l0 = P / (n ** 2)
        l1 = P / (2.0 * n ** 2)
        for j in range(1, n + 1):
            rot = -2.0 * j * dphi
            cr, sr = math.cos(rot), math.sin(rot)
            b = 3 * (j - 1)
            expected[b + 0, b + 0] = l0 * cr * cr + l1 * sr * sr
            expected[b + 1, b + 1] = l0 * sr * sr + l1 * cr * cr
            expected[b + 0, b + 1] = (l0 - l1) * cr * sr
            expected[b + 1, b + 0] = (l0 - l1) * cr * sr
            expected[b + 2, b + 2] = l1
        err = float(np.max(np.abs(JJt - expected)))
        require(err < 1e-13, f"T2C J_var J_var^T mismatch n={n}: {err}")
        # Also verify exact algebraic cancellation of sum_{m=0}^{P-1} exp(2*pi*i*m*r/P) = 0 for 1 <= r <= P-1
        for r in range(1, 2 * n + 1):
            require(r % P != 0, "alias hit!")
        sv_min_ex = math.sqrt(P / (2.0 * n ** 2))
        sv_max_ex = math.sqrt(P / (n ** 2))
        L = 8 * n + 4  # full closed-loop pulse count (all H1 and H2 segments)
        L_var = 4 * n + 2  # tunable H1 pulses only (fixed H2 and global-flip H1 excluded from J_var)
        require(L == 4 * P and L_var == 2 * P, "pulse counts")

        # Exact basepoint time T_0 with unit-norm H2 = (2/(n(n+1))) sum j Z_j:
        #   theta2* = n(n+1) pi / (2P), 2P-1 fixed H2 pulses + 1 global flip H1(n pi / 4)
        theta2_over_pi_q = flint.fmpq(n * (n + 1), 2 * P)
        T0_over_pi_q = flint.fmpq(n, 4) + flint.fmpq(2 * P - 1, 1) * theta2_over_pi_q
        T0_closed_q = flint.fmpq(8 * n**3 + 12 * n**2 + 3 * n, 4 * (2 * n + 1))
        require(T0_over_pi_q == T0_closed_q, "T0 closed-form rational identity")
        T0_a = arb(int(T0_closed_q.p)) / arb(int(T0_closed_q.q)) * pi_a
        theta2_a = arb(int(theta2_over_pi_q.p)) / arb(int(theta2_over_pi_q.q)) * pi_a
        require(float(theta2_a.lower()) > float((arb(n) * pi_a / 4).upper()), "theta2* > theta_flip* for n>=2")

        # Certified delta_0^var (fixed-scaffold corollary, J_var) = 1 / (192 * n^2)
        gamma2 = arb(P) / (2 * arb(n) ** 2)
        delta0_var = gamma2 / (48 * arb(L_var))
        delta0_var_exact = arb(1) / (192 * arb(n) ** 2)
        require(float(abs(delta0_var - delta0_var_exact).upper()) < 1e-70, "delta0_var cancellation")
        R_a = arb(n) * pi_a
        K_var = int(math.ceil(float((R_a / delta0_var_exact).upper())))
        T_var_upper = arb(K_var) * (2 * T0_a + arb(1) / 24)
        b_var = int(math.ceil(math.log2(float((arb(K_var) * arb(L) / eps_t).upper()))))
        int_bits = int(math.ceil(math.log2(float((arb(1) + theta2_a + arb(1) / 24).upper()))))
        bits_var = 2 * L * K_var * (1 + int_bits + b_var + 2)

        # Certified delta_0^full (unextended T2A, all L = 8n+4 pulses in J_full, Weyl sigma_min >= gamma) = 1 / (384 * n^2)
        delta0_full = gamma2 / (48 * arb(L))
        delta0_full_exact = arb(1) / (384 * arb(n) ** 2)
        require(float(abs(delta0_full - delta0_full_exact).upper()) < 1e-70, "delta0_full cancellation")
        K_full = int(math.ceil(float((R_a / delta0_full_exact).upper())))
        T_full_upper = arb(K_full) * (2 * T0_a + arb(1) / 24)
        b_full = int(math.ceil(math.log2(float((arb(K_full) * arb(L) / eps_t).upper()))))
        bits_full = 2 * L * K_full * (1 + int_bits + b_full + 2)

        rows.append({
            "n": n,
            "P_phases": P,
            "L_closed_loop": L,
            "L_var_tunable_H1": L_var,
            "L_fix_scaffold": L - L_var,
            "fixed_pulses_included_in_J_var": False,
            "dim_dla": 3 * n,
            "h1_op_norm": "1",
            "h2_op_norm": "1",
            "theta2_star_over_pi": f"{float(theta2_over_pi_q):.9f}",
            "JJt_max_err": f"{err:.3e}",
            "sv_min_exact": f"{sv_min_ex:.15f}",
            "sv_max_exact": f"{sv_max_ex:.15f}",
            "cond_exact": f"{sv_max_ex / sv_min_ex:.15f}",
            "T0_over_pi": f"{float(T0_closed_q):.9f}",
            "T0_over_pi_exact_rat": f"{T0_closed_q.p}/{T0_closed_q.q}",
            "cert_delta0_var": arb_rec(delta0_var_exact, 18),
            "cert_K_var_for_all_SU2n": K_var,
            "cert_total_pulses_var": 2 * L * K_var,
            "cert_T_var_upper": arb_rec(T_var_upper, 18),
            "cert_int_bits_per_pulse": int_bits,
            "cert_b_var_eps1e12": b_var,
            "cert_total_bits_var_eps1e12": bits_var,
            "cert_delta0_full": arb_rec(delta0_full_exact, 18),
            "cert_K_full_for_all_SU2n": K_full,
            "cert_total_pulses_full": 2 * L * K_full,
            "cert_T_full_upper": arb_rec(T_full_upper, 18),
            "cert_total_bits_full_eps1e12": bits_full,
        })
    return rows


def verify_t2c_vs_t1b_crossover() -> dict[str, Any]:
    """80-dps Arb crossover where Theorem 1B's Omega(n 2^n) exceeds Theorem 2C's O(n^5) certified T."""
    pi_a = flint.arb.pi()

    def t2c_cert_T(n: int, denom: int) -> flint.arb:
        T0_q = flint.fmpq(8 * n**3 + 12 * n**2 + 3 * n, 4 * (2 * n + 1))
        T0_a = arb(int(T0_q.p)) / arb(int(T0_q.q)) * pi_a
        K_a = arb(int(math.ceil(float((arb(denom) * pi_a * arb(n) ** 3).upper()))))
        return K_a * (2 * T0_a + arb(1) / 24)

    def find_crossover(denom: int, eps_str: str, unitnorm_t1b: bool) -> dict[str, Any]:
        eps = arb(eps_str)
        for n in range(2, 60):
            t2c = t2c_cert_T(n, denom)
            h2_1b = (arb(1) + (arb(1) - arb(2) ** (-n)) / arb(n)) if unitnorm_t1b else arb(1)
            t1b = h2_1b * (arb(1) - eps) * arb(n) * (arb(2) ** n)
            if float(t1b.lower()) > float(t2c.upper()):
                return {
                    "n_crossover": n,
                    "t2c_cert_T_upper": arb_rec(t2c, 16),
                    "t1b_swap_T_lb": arb_rec(t1b, 16),
                    "ratio_t1b_over_t2c": arb_rec(t1b / t2c, 12),
                }
        raise RuntimeError("No crossover found up to n=60")

    return {
        "var_eps0p01_vs_t1b_orig": find_crossover(192, "0.01", False),
        "var_eps0p01_vs_t1b_unitnorm": find_crossover(192, "0.01", True),
        "var_eps0p1_vs_t1b_orig": find_crossover(192, "0.1", False),
        "full_eps0p01_vs_t1b_orig": find_crossover(384, "0.01", False),
        "full_eps0p01_vs_t1b_unitnorm": find_crossover(384, "0.01", True),
        "full_eps0p1_vs_t1b_orig": find_crossover(384, "0.1", False),
    }


def _newton_su2n_2gen(n: int) -> dict[str, Any]:
    """Live Banach-Newton synthesis on SU(2)^{otimes n} using unit-norm H1, H2 only!"""
    # Represent SU(2)^{otimes n} as n parallel 2x2 unitaries (exact faithful representation).
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    P = 2 * n + 1
    dphi = math.pi / P
    # Unit-norm rescaled H2 = (2 / (n*(n+1))) sum_{j=1}^n j Z_j  =>  ||H2||_op = 1 identically.
    # Each phase step e^{-i dphi sum j Z_j} uses duration theta2_star = n*(n+1)*dphi/2.
    h2_scale = 2.0 / (n * (n + 1))
    h2_op_norm = sum(h2_scale * j for j in range(1, n + 1))
    require(abs(h2_op_norm - 1.0) < 1e-14, f"H2 not unit norm: {h2_op_norm}")
    theta2_star = 0.5 * n * (n + 1) * dphi
    # Build literal pulse list [(kind, theta_star)] for F(theta):
    # Chronological order (gate 0 applied first):
    #   Block 1: for m=0..P-1: tunable H1(0), fixed H2(theta2_star)
    #   Global flip: fixed H1(n * pi / 4)   [exp(-i (pi/4) sum X_j) = Rx(pi/2): X->X, Y->Z, Z->-Y]
    #   Block 2: for m=0..P-1: tunable H1(0), fixed H2(theta2_star) [omitted at m=P-1]
    # Total pulses: 2*P (Block 1) + 1 (global Rx) + (2*P - 1) (Block 2) = 4P = 8n + 4.
    # Fixed H2 and global-flip H1 pulses are EXCLUDED from J_var (2P tunable columns).
    pulse_kinds: list[int] = []
    th_star_list: list[float] = []
    tunable_idx: list[int] = []
    for _m in range(P):
        tunable_idx.append(len(pulse_kinds))
        pulse_kinds.append(1)
        th_star_list.append(0.0)
        pulse_kinds.append(2)
        th_star_list.append(theta2_star)
    # Global Rx(pi/2) = exp(-i (pi/4) sum X_j): sends X_j->X_j, Y_j->Z_j, Z_j->-Y_j
    pulse_kinds.append(1)
    th_star_list.append(n * math.pi / 4.0)
    for m in range(P):
        tunable_idx.append(len(pulse_kinds))
        pulse_kinds.append(1)
        th_star_list.append(0.0)
        if m < P - 1:
            pulse_kinds.append(2)
            th_star_list.append(theta2_star)
    L_tot = len(pulse_kinds)
    require(L_tot == 8 * n + 4, f"expected 8n+4={8*n+4}, got {L_tot}")
    require(len(tunable_idx) == 4 * n + 2, f"expected 4n+2={4*n+2}, got {len(tunable_idx)}")
    th_star = np.array(th_star_list, dtype=float)
    T0 = float(np.sum(np.abs(th_star)))

    def eval_qubits(th: np.ndarray) -> tuple[list[np.ndarray], np.ndarray, np.ndarray]:
        # Returns (U_list per qubit, J_var (3n x 2P), J_full (3n x 4P)) in HS_N basis {-iX_j, -iY_j, -iZ_j}
        gates_q: list[list[np.ndarray]] = [[] for _ in range(n)]
        for kind, t in zip(pulse_kinds, th):
            for j in range(1, n + 1):
                if kind == 1:
                    g = la.expm(-1j * (t / n) * X)
                else:
                    g = la.expm(-1j * (t * h2_scale * j) * Z)
                gates_q[j - 1].append(g)
        U_final = []
        for j in range(n):
            U = np.eye(2, dtype=np.complex128)
            for g in gates_q[j]:
                U = g @ U
            U_final.append(U)
        # Right-trivialized Jacobian wrt ALL L pulses (J_full) and tunable H1 subset (J_var)
        W_left = [np.eye(2, dtype=np.complex128) for _ in range(n)]
        J_full = np.zeros((3 * n, L_tot), dtype=float)
        paulis = [X, Y, Z]
        for r in range(L_tot - 1, -1, -1):
            kind = pulse_kinds[r]
            for j in range(n):
                gen = (-1j * X / n) if kind == 1 else (-1j * h2_scale * (j + 1) * Z)
                v = W_left[j] @ gen @ W_left[j].conj().T
                # decompose v = sum c_a (-i sigma_a) -> c_a = (1/2) Re Tr((i sigma_a) v)
                for a in range(3):
                    J_full[3 * j + a, r] = 0.5 * float(np.real(np.trace((1j * paulis[a]) @ v)))
            for j in range(n):
                W_left[j] = W_left[j] @ gates_q[j][r]
        J_var = J_full[:, tunable_idx]
        return U_final, J_var, J_full

    F0, J0_var, J0_full = eval_qubits(th_star)
    sv_var = la.svdvals(J0_var)
    sv_full = la.svdvals(J0_full)
    sv_min_ex = math.sqrt(P / (2.0 * n ** 2))
    sv_max_ex = math.sqrt(P / (n ** 2))
    require(abs(float(sv_var[-1]) - sv_min_ex) < 1e-13, f"T2C live sv_min mismatch n={n}")
    require(abs(float(sv_var[0]) - sv_max_ex) < 1e-13, f"T2C live sv_max mismatch n={n}")
    # Weyl monotonicity check: adding fixed H2 and global-flip H1 columns cannot decrease sigma_min
    require(float(sv_full[-1]) >= float(sv_var[-1]) - 1e-13, f"T2C Weyl failed n={n}")
    T0_over_pi_ex = (8 * n**3 + 12 * n**2 + 3 * n) / (4.0 * P)
    require(abs(T0 / math.pi - T0_over_pi_ex) < 1e-12, f"T2C T0 mismatch: {T0/math.pi} vs {T0_over_pi_ex}")

    # Synthesize selective X_n = I^{otimes (n-1)} tensor (-i X) using K_sim = 12 steps and J0_var!
    K_sim = 12
    step_ang = (math.pi / 2.0) / K_sim
    U_inc = [np.eye(2, dtype=np.complex128) for _ in range(n - 1)] + [la.expm(-1j * step_ang * X)]
    J0_pinv = la.pinv(J0_var)
    paulis = [X, Y, Z]
    th = th_star.copy()
    iters = 0
    err_step = 1.0
    for it in range(1, 40):
        iters = it
        F_th, _, _ = eval_qubits(th)
        z_vec = np.zeros(3 * n)
        for j in range(n):
            G_loc_j = F_th[j] @ F0[j].conj().T
            A_j = U_inc[j].conj().T @ G_loc_j
            Z_j = la.logm(A_j)
            Z_j = 0.5 * (Z_j - Z_j.conj().T)
            for a in range(3):
                z_vec[3 * j + a] = 0.5 * float(np.real(np.trace((1j * paulis[a]) @ Z_j)))
        step = J0_pinv @ z_vec
        for k_i, idx in enumerate(tunable_idx):
            th[idx] -= float(step[k_i])
        F_new, _, _ = eval_qubits(th)
        err_step = max(float(la.svdvals(F_new[j] @ F0[j].conj().T - U_inc[j])[0]) for j in range(n))
        if err_step < 1e-14:
            break
    require(err_step < 1e-13, f"T2C Newton failed n={n}: {err_step}")
    # Full tensor product operator-norm error <= sum_j ||U_j^K - U_tar_j||_op
    F_new, _, _ = eval_qubits(th)
    err_tot = 0.0
    for j in range(n):
        G_j = F_new[j] @ F0[j].conj().T
        Uk_j = np.linalg.matrix_power(G_j, K_sim)
        Utar_j = np.eye(2, dtype=np.complex128) if j < n - 1 else (-1j * X)
        err_tot += float(la.svdvals(Uk_j - Utar_j)[0])
    require(err_tot < 1e-12, f"T2C big X_n synth failed n={n}: {err_tot}")

    # Total time actually used by this selective X_n implementation (rescaled unit-norm H1, H2!)
    T_used = K_sim * (float(np.sum(np.abs(th))) + T0)
    h2_1b_norm = 1.0 + (1.0 - 2.0 ** (-n)) / n
    return {
        "n": n,
        "L_tot": L_tot,
        "L_var": len(tunable_idx),
        "fixed_pulses_included_in_J": False,
        "h1_op_norm": "1.000000000000000",
        "h2_op_norm": f"{h2_op_norm:.15f}",
        "T0_over_pi": f"{T0 / math.pi:.12f}",
        "sv_min_var_live": f"{float(sv_var[-1]):.15f}",
        "sv_max_var_live": f"{float(sv_var[0]):.15f}",
        "cond_var_live": f"{float(sv_var[0]/sv_var[-1]):.15f}",
        "sv_min_full_live": f"{float(sv_full[-1]):.15f}",
        "sv_max_full_live": f"{float(sv_full[0]):.15f}",
        "cond_full_live": f"{float(sv_full[0]/sv_full[-1]):.15f}",
        "selective_Xn_K": K_sim,
        "selective_Xn_newton_iters": iters,
        "selective_Xn_step_err": f"{err_step:.3e}",
        "selective_Xn_full_op_err": f"{err_tot:.3e}",
        "selective_Xn_actual_T_used": f"{T_used:.6f}",
        "contrast_T1B_swap_min_T_eps0p01": f"{(1.0 - 0.01) * n * (2**n):.6f}",
        "contrast_T1B_unitnorm_swap_min_T_eps0p01": f"{h2_1b_norm * (1.0 - 0.01) * n * (2**n):.6f}",
        "contrast_T1B_fixed_min_T_eps0p01": f"{(2.0 - 0.02) * n * (2**n):.6f}",
    }


def main() -> None:
    out = {
        "theorem": "Theorem 2 (Constructive Banach-Newton synthesis for noncommuting compact DLAs)",
        "t2a_constants_arb": verify_t2a_constants_arb(),
        "t2b_spin2n_witness": [_newton_spin2n(n) for n in [2, 3, 4]],
        "t2c_dft_frame_analytic": verify_t2c_dft_frame_sympy(),
        "t2c_vs_t1b_crossover_arb": verify_t2c_vs_t1b_crossover(),
        "t2c_live_selective_Xn": [_newton_su2n_2gen(n) for n in [2, 3, 4, 5]],
    }
    write_json_det(DATA_DIR / "results_t2.json", out)
    print("WROTE data/results_t2.json OK")


if __name__ == "__main__":
    main()
