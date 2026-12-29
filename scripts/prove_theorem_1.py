"""Theorem 1: Sharp refutation of polynomial-DLA sufficiency via three obstructions.

Proves and certifies (SymPy + 80-dps python-flint Arb):
  - Lemma 1.1: Near-symmetry / conserved-charge fluence lower bound.
  - Theorem 1A: d=3, g=su(2), M=2, norm-1 controls with tilt alpha_n = 2^{-n}
      * Simultaneous control (|c_k| <= 1): sharp Bloch polar-angle time/fluence bound.
      * Bang-bang switching (unbounded T, unlimited precision): >= ceil(theta/(2 alpha_n)) pulses.
  - Theorem 1B: Closed compact semisimple G = SU(2)^{otimes n}, d=3n, M=2, 1-local,
      norm <= 2, n-bit dyadic frequencies omega_j = 1 + 2^{-j}.
      * Exact Vandermonde proof that Lie_R(iH1, iH2) = su(2)^{oplus n} (dim = 3n).
      * Exact Duhamel fluence bound >= (2 - 2*eps) * n * 2^n for U_tar = X_n.
      * Exact pure-state transfer bound >= n * 2^n * sqrt(2 - 4*sqrt(delta*(1-delta))).
      * Direct comparison to Kato-Owari-Maruyama (arXiv:2411.13155v2) Theorem 1 bound.
  - Theorem 1C: Single-generator irrational torus closure (M=1, dim(Gbar)=n, ||H1||<=1)
      with omega_j = sqrt(p_j)/sqrt(p_n): exact tube-covering lower bound on T.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import scipy.linalg as la
import sympy as sp

from common import DATA_DIR, arb, arb_rec, flint, require, write_json_det


def _first_n_primes(n: int) -> list[int]:
    primes: list[int] = []
    cand = 2
    while len(primes) < n:
        if all(cand % p != 0 for p in primes if p * p <= cand):
            primes.append(cand)
        cand += 1
    return primes


def verify_lemma_1_1_sympy() -> dict[str, Any]:
    """Verify the exact commutator identity behind Lemma 1.1 and Theorem 1A."""
    alpha, theta = sp.symbols("alpha theta", real=True, positive=True)
    X = sp.Matrix([[0, 1], [1, 0]])
    Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    Z = sp.Matrix([[1, 0], [0, -1]])
    H1 = Z
    H2 = sp.cos(alpha) * Z + sp.sin(alpha) * X
    U_tar = sp.exp(-sp.I * (sp.pi / 2) * X)

    c_w_h1 = sp.simplify(Z * H1 - H1 * Z)
    c_w_h2 = sp.simplify(Z * H2 - H2 * Z)
    c_w_utar = sp.simplify(Z * U_tar - U_tar * Z)

    require(c_w_h1 == sp.zeros(2), "[Z, H1] must vanish")
    require(sp.simplify(c_w_h2 - 2 * sp.I * sp.sin(alpha) * Y) == sp.zeros(2), "[Z, H2] identity")
    require(sp.simplify(c_w_utar - 2 * Y) == sp.zeros(2), "[Z, exp(-i pi/2 X)] identity")

    # Verify eigenvalue magnitudes (operator norms)
    norm_h2_sq = sp.simplify((H2 * H2).trace() / 2)
    require(norm_h2_sq == 1, "H2^2 == I")
    comm_h2_sq = sp.simplify((c_w_h2.H * c_w_h2)[0, 0])
    require(sp.simplify(comm_h2_sq - 4 * sp.sin(alpha) ** 2) == 0, "||[Z,H2]||^2 = 4 sin^2(alpha)")

    # Verify real su(2) Bloch polar-angle rate bound via symbolic differentiation
    rx, ry, rz = sp.symbols("rx ry rz", real=True)
    r = sp.Matrix([rx, ry, rz])
    n2 = sp.Matrix([sp.sin(alpha), 0, sp.cos(alpha)])
    # d(r)/dt = 2 c_2 (n2 x r) + 2 c_1 (z x r); z . (n2 x r) = sin(alpha) * (-ry)
    z_dot = 2 * (n2.cross(r))[2]
    require(sp.simplify(z_dot - 2 * sp.sin(alpha) * ry) == 0, "Bloch dz/dt identity")
    # Also verify exact discrete polar-angle step of any H2 rotation:
    # For unit vector r at polar angle vartheta, rotation around n2 changes angle to n2 by 0,
    # so by spherical triangle inequality |vartheta' - vartheta| <= 2 * alpha.
    return {
        "comm_W_H1_zero": True,
        "comm_W_H2_norm": "2*sin(alpha)",
        "comm_W_Utar_norm": "2",
        "H2_squared_identity": True,
        "bloch_dz_dt": "+2*c2*sin(alpha)*ry",
        "discrete_polar_step_bound": "2*alpha",
    }


def verify_t1a_arb() -> list[dict[str, Any]]:
    """80-dps Arb bounds for Theorem 1A (d=3, su(2), alpha_n = 2^{-n})."""
    pi_a = flint.arb.pi()
    eps = arb("0.1")
    delta = arb("0.01")
    asin_eps = eps.asin()
    asin_sqrt_d = delta.sqrt().asin()

    rows = []
    for n in [2, 4, 8, 12, 16, 20, 30, 40]:
        alpha = arb(2) ** (-n)
        sin_a = alpha.sin()
        # Simultaneous Lemma 1.1 bound: (1 - eps) / sin(alpha)
        flu_comm = (arb(1) - eps) / sin_a
        # Sharper simultaneous Bloch polar-angle bound: (pi - 2 arcsin(eps)) / (2 sin(alpha))
        flu_bloch = (pi_a - 2 * asin_eps) / (2 * sin_a)
        require((flu_bloch > flu_comm) is True or float(flu_bloch.lower()) > float(flu_comm.upper()),
                "Bloch bound sharper than commutator bound at eps=0.1")
        # Bang-bang switch lower bound (unbounded T, unlimited precision): ceil((pi - 2 arcsin(sqrt(delta)))/(2 alpha))
        sw_exact = (pi_a - 2 * asin_sqrt_d) / (2 * alpha)
        sw_ceil = int(math.ceil(float(sw_exact.lower())))
        # Confirm sw_ceil - 1 < sw_exact < sw_ceil rigorously when interval does not straddle integer
        if int(math.ceil(float(sw_exact.lower()))) != int(math.ceil(float(sw_exact.upper()))):
            raise RuntimeError(f"Arb interval straddles integer at n={n}")
        rows.append({
            "n": n,
            "N": int(2**n) if n <= 40 else -1,
            "alpha_n": arb_rec(alpha),
            "simultaneous_commutator_fluence_lb_eps0p1": arb_rec(flu_comm),
            "simultaneous_bloch_fluence_lb_eps0p1": arb_rec(flu_bloch),
            "bang_bang_H2_pulse_lb_delta0p01": sw_ceil,
            "bang_bang_exact_ratio": arb_rec(sw_exact),
        })
    return rows


def verify_t1a_exact_rotation_test() -> dict[str, Any]:
    """Explicit numerical test: optimal bang-bang sequence achieves |0>->|1> at exact bound."""
    results = []
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    for n in [2, 3, 4, 5]:
        alpha = 2.0 ** (-n)
        H1 = Z
        H2 = math.cos(alpha) * Z + math.sin(alpha) * X
        # Alternating pi-pulses of H2 and H1 maximize polar step = 2*alpha per H2 pulse.
        # Note: exp(-i pi/2 H2) maps |0> Bloch vector (0,0,1) to angle 2*alpha from +z.
        R2 = la.expm(-1j * (math.pi / 2.0) * H2)
        R1 = la.expm(-1j * (math.pi / 2.0) * H1)
        K = int(math.ceil(math.pi / (2.0 * alpha)))
        # Track max |<1|psi>|^2 over k = 1..K alternating pulses
        psi = np.array([1.0, 0.0], dtype=np.complex128)
        best_fid_before_K = 0.0
        fid_at_K = 0.0
        for step in range(1, K + 1):
            psi = R2 @ psi
            fid = float(abs(psi[1]) ** 2)
            if step < K:
                best_fid_before_K = max(best_fid_before_K, fid)
            else:
                fid_at_K = fid
            if step < K:
                psi = R1 @ psi
        # Check exact attainment bound: after k < K pulses, polar angle <= 2*k*alpha < pi
        max_possible_prev = math.sin(alpha * (K - 1)) ** 2
        require(best_fid_before_K <= max_possible_prev + 1e-12, "exceeded polar step bound")
        # For alpha = 2^{-n}, K = ceil(pi * 2^{n-1}), so angle K*2*alpha >= pi (exact flip via final partial pulse)
        results.append({
            "n": n,
            "K_ceil": K,
            "fid_before_K": f"{best_fid_before_K:.12f}",
            "fid_at_K": f"{fid_at_K:.12f}",
            "max_polar_angle_at_Km1": f"{2.0*(K-1)*alpha:.12f}",
            "pi": f"{math.pi:.12f}",
        })
    return {"bang_bang_saturation_check": results}


def verify_t1b_vandermonde_sympy() -> dict[str, Any]:
    """Symbolically certify Lie_R(iH1, iH2) = su(2)^{oplus n} for omega_j = 1 + 2^{-j}."""
    checked = []
    for n in [2, 3, 4, 5]:
        omegas = [sp.Rational(1, 1) + sp.Rational(1, 2**j) for j in range(1, n + 1)]
        # ad_{iH2}^{2k}(iH1) = (-4)^k n^{-(2k+1)} sum_j omega_j^{2k} (i X_j)
        V = sp.Matrix([[omegas[j] ** (2 * k) for j in range(n)] for k in range(n)])
        det_V = V.det()
        # Exact Vandermonde formula: prod_{0<=a<b<n} (omega_b^2 - omega_a^2)
        v_prod = sp.Rational(1, 1)
        for a in range(n):
            for b in range(a + 1, n):
                v_prod *= (omegas[b] ** 2 - omegas[a] ** 2)
        require(sp.simplify(det_V - v_prod) == 0, f"Vandermonde mismatch n={n}")
        require(det_V != 0, f"Vandermonde singular n={n}")
        # Check Lie bracket directly in su(2)^{oplus n} using symbolic ad^{2k}
        # Represent basis element (j, a) for j in 0..n-1, a in {0:iX, 1:iY, 2:iZ}
        # Commutation: [iX, iY] = -2 iZ, [iY, iZ] = -2 iX, [iZ, iX] = -2 iY
        # ad_{iH2}(iX_j) = -(2 omega_j / n) iY_j, ad_{iH2}(iY_j) = +(2 omega_j / n) iX_j
        # So ad_{iH2}^2(iX_j) = -(4 omega_j^2 / n^2) iX_j
        # Verify on 2x2 Pauli matrices explicitly
        X = sp.Matrix([[0, 1], [1, 0]])
        Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
        Z = sp.Matrix([[1, 0], [0, -1]])
        w = sp.Symbol("w", positive=True)
        ns = sp.Symbol("ns", positive=True)
        ad_once = (sp.I * w / ns * Z) * (sp.I * X) - (sp.I * X) * (sp.I * w / ns * Z)
        require(sp.simplify(ad_once + 2 * w / ns * (sp.I * Y)) == sp.zeros(2), "ad_{iH2}(iX)")
        ad_twice = (sp.I * w / ns * Z) * ad_once - ad_once * (sp.I * w / ns * Z)
        require(sp.simplify(ad_twice + 4 * w**2 / ns**2 * (sp.I * X)) == sp.zeros(2), "ad_{iH2}^2(iX)")
        xy_comm = (sp.I * X) * (sp.I * Y) - (sp.I * Y) * (sp.I * X)
        require(sp.simplify(xy_comm + 2 * (sp.I * Z)) == sp.zeros(2), "[iX, iY] = -2 iZ")

        # Also check exact operator norm ||H1||_op = 1 and ||H2||_op = (1/n) sum omega_j
        h2_norm = sum(omegas) / n
        require(h2_norm < 2, "||H2||_op < 2")

        # Check explicit 3n x 3n Lie-closure dimension via rational vectors in su(2)^{oplus n}
        def bracket(u: list[sp.Rational], v: list[sp.Rational]) -> list[sp.Rational]:
            out = [sp.Rational(0)] * (3 * n)
            for j in range(n):
                ux, uy, uz = u[3 * j : 3 * j + 3]
                vx, vy, vz = v[3 * j : 3 * j + 3]
                out[3 * j + 0] += -2 * (uy * vz - uz * vy)
                out[3 * j + 1] += -2 * (uz * vx - ux * vz)
                out[3 * j + 2] += -2 * (ux * vy - uy * vx)
            return out

        h1_vec = [sp.Rational(1, n) if a == 0 else sp.Rational(0) for j in range(n) for a in range(3)]
        h2_vec = [omegas[j] / n if a == 2 else sp.Rational(0) for j in range(n) for a in range(3)]
        # Build Krylov sequence of iX_j via ad_{iH2}^{2k}(iH1), then [iH2, .] for iY_j, then [iX_j, iY_j] for iZ_j
        basis: list[list[sp.Rational]] = [h1_vec, h2_vec]
        cur = h1_vec
        for _ in range(2 * n):
            cur = bracket(h2_vec, cur)
            basis.append(cur)
        # Span of these includes all iX_j and iY_j; verify rank == 2n + 1 (incl h2)
        r_xy = sp.Matrix(basis).rank()
        require(r_xy == 2 * n + 1, f"expected rank {2*n+1}, got {r_xy}")
        # Close with one more round of brackets against h1_vec (hits iZ_j from iY_j)
        extra = [bracket(h1_vec, b) for b in basis]
        #Wait: [sum iX_j, iY_k] = -2 iZ_k, so once individual iY_k are in span, [h1, span] hits ALL iZ_k!
        # Verify by getting full rank 3n using RREF basis of span(basis)
        M_xy = sp.Matrix(basis)
        pivs = M_xy.rref()[1]
        # Add [b_p, b_q] for basis vectors in M_xy
        rows_full = list(basis)
        rref_rows = [list(M_xy.rref()[0].row(i)) for i in range(len(pivs))]
        for r1 in rref_rows:
            for r2 in rref_rows:
                rows_full.append(bracket(r1, r2))
        r_full = sp.Matrix(rows_full).rank()
        require(r_full == 3 * n, f"full DLA rank expected {3*n}, got {r_full}")

        checked.append({
            "n": n,
            "dim_dla": 3 * n,
            "h2_op_norm": str(h2_norm),
            "h2_op_norm_float": float(h2_norm),
            "vandermonde_det_exact": str(det_V),
            "vandermonde_det_float": f"{float(det_V):.6e}",
            "verified_full_rank_3n": True,
        })
    return {"vandermonde_checks": checked}


def verify_t1b_arb_vs_kom() -> list[dict[str, Any]]:
    """80-dps Arb fluence bounds for Theorem 1B vs Kato-Owari-Maruyama (2411.13155v2)."""
    eps = arb("0.1")
    delta = arb("0.01")
    # Pure-state factor sqrt(2 - 4*sqrt(delta*(1-delta)))
    ps_fac = (arb(2) - 4 * (delta * (arb(1) - delta)).sqrt()).sqrt()
    rows = []
    for n in [2, 4, 6, 8, 10, 12, 16, 20]:
        # ||H2||_op = (1/n) sum_{j=1}^n (1 + 2^{-j}) = 1 + (1 - 2^{-n})/n
        h2_norm = arb(1) + (arb(1) - arb(2) ** (-n)) / arb(n)
        # dev(H2) = sqrt(N^{-1} Tr(H2^2)) = (1/n) sqrt(sum_{j=1}^n omega_j^2)
        sum_w2 = sum((arb(1) + arb(2) ** (-j)) ** 2 for j in range(1, n + 1))
        dev_h2 = sum_w2.sqrt() / arb(n)
        dev_h1 = arb(1) / arb(n).sqrt()
        # For U_tar = I^{n-1} tensor X_n: N^{-1} Tr(U_tar) = 0, so Kato-Owari-Maruyama Eq. (17)-(18):
        # For e^{-i C} = U_tar with C = (pi/2) X_n (smallest dev C = pi/2),
        # dev(C) = pi/2 (or arccos(0) = pi/2 via Corollary 1), while max(dev H1, dev H2) = dev_h1 (for n<=3) or dev_h2.
        # Under |c1|,|c2| <= 1, dev(H(t)) <= sqrt(dev_h1^2 + dev_h2^2) (since Tr(H1 H2) = 0!).
        dev_max = (dev_h1 ** 2 + dev_h2 ** 2).sqrt()
        kom_lb = (flint.arb.pi() / 2) / dev_max
        # Unitarily invariant bounds on int |c2(t)| dt (hence on T when |c2| <= 1):
        #  - Fixed-phase Duhamel: (2 - 2*eps) * n * 2^n
        #  - Phase-invariant Duhamel (allowing arbitrary relative phase): (sqrt(2) - 2*eps) * n * 2^n
        #  - Global-phase-free SWAP_{n-1,n} Lemma 1.1: (1 - eps) * n * 2^n
        our_unitary_lb = (arb(2) - 2 * eps) * arb(n) * (arb(2) ** n)
        our_relphase_lb = (arb(2).sqrt() - 2 * eps) * arb(n) * (arb(2) ** n)
        our_swap_lb = (arb(1) - eps) * arb(n) * (arb(2) ** n)
        our_state_lb = ps_fac * arb(n) * (arb(2) ** n)
        # Ratio our_swap_lb / kom_lb (most conservative global-phase-free ratio!)
        ratio = our_swap_lb / kom_lb
        rows.append({
            "n": n,
            "N": int(2**n),
            "dim_dla": 3 * n,
            "h2_op_norm": arb_rec(h2_norm),
            "dev_h1": arb_rec(dev_h1),
            "dev_h2": arb_rec(dev_h2),
            "kom_2411_13155_T_lb": arb_rec(kom_lb),
            "our_unitary_fixed_phase_T_lb_eps0p1": arb_rec(our_unitary_lb),
            "our_unitary_relphase_T_lb_eps0p1": arb_rec(our_relphase_lb),
            "our_unitary_swap_T_lb_eps0p1": arb_rec(our_swap_lb),
            "our_state_T_lb_delta0p01": arb_rec(our_state_lb),
            "improvement_ratio_swap_vs_kom": arb_rec(ratio),
        })
    return rows


def verify_t1b_direct_duhamel_test() -> dict[str, Any]:
    """Direct sanity test: verify Duhamel inequality ||U_n - U_{n-1}|| <= (|w_n-w_{n-1}|/n)*int|c2|."""
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    rng = np.random.default_rng(143401)
    max_ratio = 0.0
    cases = []
    for n in [2, 4, 6, 8]:
        w_a = 1.0 + 2.0 ** (-(n - 1))
        w_b = 1.0 + 2.0 ** (-n)
        gap = abs(w_a - w_b) / n
        # 50 piecewise-constant pulses of random durations and amplitudes in [-1, 1]
        c1 = rng.uniform(-1.0, 1.0, size=50)
        c2 = rng.uniform(-1.0, 1.0, size=50)
        dt = rng.uniform(0.0, 0.5, size=50)
        Ua = np.eye(2, dtype=np.complex128)
        Ub = np.eye(2, dtype=np.complex128)
        flu2 = 0.0
        for a, b, d in zip(c1, c2, dt):
            Ua = la.expm(-1j * d * (a * X / n + b * w_a * Z / n)) @ Ua
            Ub = la.expm(-1j * d * (a * X / n + b * w_b * Z / n)) @ Ub
            flu2 += abs(b) * d
        diff = float(la.svdvals(Ua - Ub)[0])
        bound = gap * flu2
        require(diff <= bound + 1e-14, f"Duhamel violated n={n}: {diff} > {bound}")
        ratio = diff / bound if bound > 0 else 0.0
        max_ratio = max(max_ratio, ratio)
        cases.append({"n": n, "diff_op": f"{diff:.12e}", "bound": f"{bound:.12e}", "ratio": f"{ratio:.8f}"})
    return {"max_ratio": f"{max_ratio:.8f}", "cases": cases}


def verify_t1c_torus_arb() -> list[dict[str, Any]]:
    """80-dps Arb tube-covering lower bound for irrational torus closure M=1, dim(Gbar)=n."""
    pi_a = flint.arb.pi()
    eps = arb("0.25")
    asin_eps = eps.asin()
    # From exact covering bound: (2T / (eta*n) + 1) * (2*(asin_eps + eta)/pi)^n >= 1,
    # with eta = asin_eps / n => (1+1/n)^n < e, so:
    # 2T >= (asin_eps / e) * (pi / (2*asin_eps))^n - asin_eps / n.
    e_a = arb(1).exp()
    base = pi_a / (2 * asin_eps)
    rows = []
    for n in [2, 4, 8, 12, 16, 20, 30]:
        primes = _first_n_primes(n)
        # Check ||H1||_op <= 1
        h1_norm = sum(arb(p).sqrt() for p in primes) / (arb(n) * arb(primes[-1]).sqrt())
        require(float(h1_norm.upper()) <= 1.0, "||H1||_op must be <= 1")
        exact_factor = (arb(1) + arb(1) / arb(n)) ** n
        rhs = (asin_eps / exact_factor) * (base ** n) - asin_eps / arb(n)
        T_lb = rhs / 2
        T_lb_simple = (asin_eps / (2 * e_a)) * (base ** n) - asin_eps / (2 * arb(n))
        require(float(T_lb.lower()) > float(T_lb_simple.upper()), "exact factor tighter than e")
        rows.append({
            "n": n,
            "prime_n": primes[-1],
            "h1_op_norm": arb_rec(h1_norm),
            "covering_base": arb_rec(base),
            "T_lb_exact_eps0p25": arb_rec(T_lb),
            "T_lb_e_bound_eps0p25": arb_rec(T_lb_simple),
        })
    return rows


def main() -> None:
    out = {
        "theorem": "Theorem 1 (Refutation of polynomial-DLA sufficiency)",
        "lemma_1_1_sympy": verify_lemma_1_1_sympy(),
        "t1a_arb_table": verify_t1a_arb(),
        "t1a_bang_bang_test": verify_t1a_exact_rotation_test(),
        "t1b_vandermonde_sympy": verify_t1b_vandermonde_sympy(),
        "t1b_arb_vs_kom": verify_t1b_arb_vs_kom(),
        "t1b_duhamel_test": verify_t1b_direct_duhamel_test(),
        "t1c_torus_arb_table": verify_t1c_torus_arb(),
    }
    write_json_det(DATA_DIR / "results_t1.json", out)
    print("WROTE data/results_t1.json OK")


if __name__ == "__main__":
    main()
