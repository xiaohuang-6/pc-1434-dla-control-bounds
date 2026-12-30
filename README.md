# PC-1434 — Partial Result: DLA-Dimension Refutation, $\kappa$-Free Banach–Newton Synthesis, Parameter-Order Gap Laws, and Equal-Reachable-Set Rigidity

This repository accompanies our **partial result** submission for [PC-1434 (*Characterization of easy open-loop quantum control objectives and Hamiltonian dependence*)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1434).

## Scope & Relation to Earlier Work

- **Honest scope:** A general necessary-and-sufficient structural classification of *all* noncommuting open-loop control libraries yielding $\mathrm{poly}(\log N)$ pulse descriptions remains **open**. We claim **four certified partial-result theorems** plus a **dynamic primary-source literature audit** addressing parts explicitly left open by the problem card and earlier community submissions:
  - Prior accepted submission `#3011` (`PCR-3011`, Bo Chen, Grade C, 2026-12-19) gave a finite-budget exponential-degree barrier reformulation and qutrit $\mathrm{SU}(3)^{\otimes h}$ separations using an exponential time cap.
  - Prior accepted submission `#5515` (`PCR-5515`, Denis Titov, Grade C, 2026-12-23) classified commuting diagonal tree-projector libraries (time cap $4$, $2N-1$ channels) and bounded active-width compression, explicitly leaving noncommuting libraries and the polynomial-DLA-dimension question open.
  - Upheld challenge `#10766` gave a single 2-qubit ($N=4$) counterexample showing $\dim(\mathfrak{g}_S)$ does not bound the parameter count $M_c$ for simultaneous QFIM rank saturation.

## Main Results

1. **Theorem 1 — Sharp Refutation of Polynomial-DLA Sufficiency (`scripts/prove_theorem_1.py`, `data/results_t1.json`).**
   - **Lemma 1.1:** Universal near-symmetry fluence bound $\|[W, U_{\mathrm{tar}}]\| - 2\varepsilon\|W\| \le \sum_k \|[W, H_k]\|\int_0^T |c_k(t)|\,dt$ (unitarily invariant norm), complementing norm-based BCH speed limits (`arXiv:2411.13155v2`).
   - **Theorem 1A ($d=3$, $\mathfrak{g}=\mathfrak{su}(2)$, $M=2$, $\|H_k\|_{\mathrm{op}}=1$, $\alpha_n=2^{-n}$):** Simultaneous Bloch polar-angle fluence lower bound $\ge (\pi - 2\arcsin\varepsilon)/(2\sin\alpha_n)$ (`2.354539e1` at $n=4$, `1.542066e6` at $n=20$, `1.616974e12` at $n=40$ for $\varepsilon=0.1$), and bang-bang switching lower bound $P_{H_2} \ge \lceil(\pi - 2\arcsin\sqrt{\delta})/(2\alpha_n)\rceil$ (`24` at $n=4$, `1542067` at $n=20$, `1616973581888` at $n=40$ for $\delta=0.01$) even at unbounded $T$ and unlimited precision.
   - **Theorem 1B (Closed compact semisimple $G=\mathrm{SU}(2)^{\otimes n}$, $d=3n$, $M=2$, $\omega_j=1+2^{-j}$, $\|H_k\|_{\mathrm{op}}<2$):** Exact Vandermonde proof of $\mathfrak{g}=\mathfrak{su}(2)^{\oplus n}$ (verified symbolically for $n=2..5$), global-phase-free `SWAP` fluence bound $(1-\varepsilon)n2^n$ (`9216.0` at $n=10$ vs `3.3240` from `arXiv:2411.13155v2`, ratio **`2772.56x`**; `1.887437e7` at $n=20$, ratio **`3.908983e6x`**), relative-phase-invariant Duhamel $(\sqrt{2}-2\varepsilon)n2^n$, fixed-phase Duhamel $(2-2\varepsilon)n2^n$, and pure-state bound $n2^n\sqrt{2-4\sqrt{\delta(1-\delta)}}$.
   - **Theorem 1C ($M=1$, $\overline{G}=\mathbb{T}^n$, $\|H_1\|_{\mathrm{op}}\le 1$, $\omega_j=\sqrt{p_j/p_n}$):** Exact tube-covering time lower bound (`base = 6.216538` at $\varepsilon=0.25$: `3.537747e14` at $n=20$, `3.025417e22` at $n=30$), explicitly noting that $M=1$ admits $O(\log T)=O(n)$ bit length if $T$ is unconstrained.

2. **Theorem 2 — Constructive $\kappa$-Free Banach–Newton Synthesis for Noncommuting Compact DLAs (`scripts/prove_theorem_2.py`, `data/results_t2.json`).**
   - **Theorem 2A:** Any compact connected $G=\exp(\mathfrak{g})\subset\mathrm{SU}(N)$ with a basepoint pulse sequence $F(\theta)$ of length $L$, time $T_0$, and right-trivialized differential $J$ having $\sigma_{\min}(J)\ge\gamma>0$ in $(\ell_2,\mathrm{HS}_N)$ achieves universal synthesis of every $U=e^X$ ($\|X\|_{\mathrm{op}}\le R$) to error $\varepsilon$ with $\delta_0=\gamma^2/(48L)$, contraction $\le 3/8 < 1/2$, $P\le 2LK$, $T\le K(2T_0+1/24)$, and $\mathcal{L}(U,\varepsilon)=O((L^2R/\gamma^2)(\log M+\log(LR/(\gamma^2\varepsilon))))$ bits (all proof constants certified in 80-dps Arb: $c_\phi=0.594885$, $\psi$-coeff $=1.693484<2$). An explicit fixed-scaffold corollary restricts $J$ to $L_{\mathrm{var}}\le L$ tunable pulses ($\delta_0^{\mathrm{var}}=\gamma^2/(48L_{\mathrm{var}})$) while keeping block pulse count $2L$, block time $\le 2T_0+1/24$, and rounding all $2L$ angles (incl. sign and integer-part bits $\lceil\log_2(1+\max_r|\theta_r|)\rceil+1$).
   - **Theorem 2B ($\mathrm{Spin}(2n)$, $d=n(2n-1)$, $M=2n-1$ Majorana bilinears):** Odd-even transposition sorting network gives exact $J^T J=I_d$ ($\kappa(J)=1.000000000000001$, Gram err $\le 1.11\times 10^{-15}$), Cartan-alcove radius $R\le n\pi$, sharp $\kappa_{\mathrm{norm}}=\sqrt{n}$, $\mathcal{L}(U,\varepsilon)=O(n^5\log(n/\varepsilon))$, and live $2^n\times 2^n$ Newton synthesis of $\|X\|_{\mathrm{op}}=1.5$ targets ($K=15$) to error `1.608e-14` ($n=2$), `1.859e-14` ($n=3$), `1.926e-14` ($n=4$).
   - **Theorem 2C (2-generator DFT frame on $\mathrm{SU}(2)^{\otimes n}$, unit-norm $H_1=\frac{1}{n}\sum X_j$, $H_2=\frac{2}{n(n+1)}\sum j Z_j$):** Exact unit norms $\|H_1\|_{\mathrm{op}}=\|H_2\|_{\mathrm{op}}=1$ (strictly satisfying Theorem 2A and tighter than Theorem 1B's $\|H_2\|_{\mathrm{op}}<2$), $L=8n+4$ pulses ($L_{\mathrm{var}}=4n+2$ tunable $H_1$, $L_{\mathrm{fix}}=4n+2$ fixed scaffold), $\theta_2^*=\frac{n(n+1)\pi}{2(2n+1)}$, $T_0=\frac{8n^3+12n^2+3n}{4(2n+1)}\pi=\Theta(n^2)$. Excluding fixed $H_2$ and global-flip $H_1$ pulses from $J_{\mathrm{var}}$ (matching the live Newton solver) gives exact $\kappa(J_{\mathrm{var}})=\sqrt{2}$ (`1.414213562373095`), $\delta_0^{\mathrm{var}}=1/(192n^2)$, $K^{\mathrm{var}}=\lceil 192\pi n^3\rceil=O(n^3)$, $P=O(n^4)$, $T=O(n^5)$, and $\mathcal{L}(U,\varepsilon)=O(n^4\log(n/\varepsilon))$ (if fixed pulses are included in $J_{\mathrm{full}}$, Weyl monotonicity yields $\sigma_{\min}(J_{\mathrm{full}})\ge\sigma_{\min}(J_{\mathrm{var}})$, $\delta_0^{\mathrm{full}}=1/(384n^2)$, $T=O(n^5)$, and $\mathcal{L}=O(n^4\log(n/\varepsilon))$). Live selective-$X_n$ Newton synthesis converges in 13 iterations to error `1.847e-14`–`1.299e-13` ($n=2..5$, actual time `449.28, 903.21, 1508.07, 2263.82`, scaling $\Theta(n^2)$); certified $O(n^5)$ crosses Theorem 1B's $\Omega(n2^n)$ `SWAP` lower bound at $n=32$ ($J_{\mathrm{var}}$) / $n=34$ ($J_{\mathrm{full}}$) for $\varepsilon=0.01$.

3. **Theorem 3 — Exact Parameter-Order Gap Laws Generalizing `#10766` (`scripts/prove_theorem_3.py`, `data/results_t3.json`).**
   - **Theorem 3A (Path graph, $N$ levels, $\mathfrak{g}=\mathfrak{su}(N)$, $K=3(N-1)$):** Descending order gives $L_{\mathrm{desc}}=N-1$, $M_{\mathrm{desc}}=3(N-1)^2 > N^2-1$ for all $N\ge 3$ (reproducing `#10766` at $N=4$: $M=18>15$ gives rank $4$, $M=27$ gives rank $6$; exact SymPy QFIM block $4I_{2N-2}$ for $N=2..6$), vs ascending $L_{\mathrm{asc}}=1$, $M_{\mathrm{asc}}=3(N-1)$: exact ratio $M_{\mathrm{desc}}/M_{\mathrm{asc}} = N-1 = 2^n-1$.
   - **Theorem 3B (2-local Pauli TFXY chain, 1-excitation sector $\mathfrak{g}_S=\mathfrak{su}(n)$, $K=3n-2$):** $L_{\mathrm{desc}}=n-1$, $M_{\mathrm{desc}}=(n-1)(3n-2) > n^2-1$ for all $n\ge 2$ vs $L_{\mathrm{asc}}=1$, $M_{\mathrm{asc}}=3n-2$ (ratio $n-1$ for $n\ge 3$).
   - **Theorem 3C (Full unitary $\mathfrak{so}(2n)$ band-rank law vs odd-even saturation):** Reverse-Givens induction proves $\max_\theta \mathrm{rank}\,dW_L(\theta) \le \binom{2n}{2} - \binom{2n-L}{2}$ for sequential `asc`/`desc` ($L_{\mathrm{sat}}=2n-1$, $M_{\mathrm{sat}}=(2n-1)^2 = 2d-n$), vs odd-even $L_{\mathrm{oe}}=n$, $M_{\mathrm{oe}}=n(2n-1)=d$ ($\kappa=1.0$, zero redundancy; verified for $n=2..5$).
   - **Theorem 3D (General connected graph pass-distance bound):** $L_{\min}(\sigma)\ge\max_{v\in V}\mathrm{pass}_\sigma(v_0, v)$, strictly respected and exact (`tight=True`) on all 7 tested instances (path, star, cycle, binary tree, $K_4$).

4. **Theorem 4 — Equal-Reachable-Set Rigidity Dichotomy (`scripts/prove_theorem_4.py`, `data/results_t4.json`).**
   - **Theorem 4A:** Local-in-time equality $\mathcal{R}_t(\mathcal{H}_1)=\mathcal{R}_t(\mathcal{H}_2)$ for all $t\in(0,T_0]$ forces $\mathrm{conv}(\mathcal{V}_1)=\mathrm{conv}(\mathcal{V}_2)$, and $\mathcal{V}_1=\mathcal{V}_2$ identically for convex boxes (with Hadamard $O(Db)$ bit-length bound for exact single-pulse conversion to all precisions).
   - **Theorem 4B:** Explicit integration-by-parts first-order averaging bound $\|U(\tau)-e^{-i\tau\bar{H}}\|_{\mathrm{op}}\le C_1^2\tau^2\le M_1^2\tau^2$ (bang-bang test converges to exact BCH lead $\tau^2/4$: `err/tau^2 = 0.24999861` at $\tau=0.01$).
   - **Theorem 4C:** Noncommuting pair $\mathcal{H}_1=\{X_j,Z_j\}$ vs $\mathcal{H}_2=\{X_j,Y_j\}$ has $\mathcal{V}_1\ne\mathcal{V}_2$ yet identical $\mathcal{R}_T=\mathrm{SU}(2)^{\otimes n}$ for all $T\ge 3\pi/2$ (2000 Haar samples, max time `4.621252`, max err `2.474e-15`; 5000 in C++17), contrasted with Theorems 1B vs 2C.

5. **Dynamic Primary-Source Audit (`scripts/audit_literature.py`, `data/audit_report.json`).**
   - `10` `checked_by_calculation` entries (**`6` flagged**, zero hardcoded `verified` booleans) and `14` `manual_reading_only` entries:
     - `AUD-01` (flagged): `arXiv:1304.0819v3` author is **Kurt Jacobs** (27 Jan 2014), not Seth Lloyd as written in `#3011`.
     - `AUD-02` (flagged): `arXiv:2104.00728v4` p. 4 cites `2n(n^2-1)/3` as `1320` for $n=10$ (formula gives `660` for $K$ alone; `1320` counts $K^\dagger e^{-iht}K$).
     - `AUD-03` (flagged): `arXiv:2104.00728v4` p. 4 cites `n(n-1)` as `180` for $n=10$ (formula gives `90` for $K$ alone; `180 = 2n(n-1)` counts $K^\dagger e^{-iht}K$, matching Fig. 4).
     - `AUD-05` (flagged): `arXiv:2104.00728v4` Fig. 4(b) rendered PNG inset reads `sigma = 3` vs caption `sigma = 4`.
     - `AUD-06` (flagged): `arXiv:2109.11676v1` Eq. (10) p. 5 states $M\ge\dim(\mathfrak{g}_S)$ suffices for overparametrization (refuted by `#10766`, generalized in Theorem 3A).
     - `AUD-07` (flagged): `arXiv:2411.13155v2` Theorem 1 yields `3.3240` vs Theorem 1B `SWAP` bound `9216.00` at $n=10$ (`2772.56x`).

## Reproduce

```bash
chmod +x verify.sh
./verify.sh
```

`verify.sh` checks `-O` and `PYTHONOPTIMIZE=1` refusal (`exit 2`), verifies `manifest.json` SHA-256 digests, regenerates all five JSON certificates (`SymPy 1.14.0`, `python-flint 0.9.0` 80-dps Arb, `mpmath 1.4.1`, `NumPy 2.5.4`, `SciPy 1.18.1`), compiles and runs the standalone ISO C++17 cross-check (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`, reporting `T1=0.00e+00 T2=8.28e-15 T3=2.96e-31 T4=6.26e-14`), runs `34/34` adversarial tamper tests, and enforces `PYC_COUNT=0`, `LEAK_HITS=0`, and balanced Markdown math delimiters.

## Repository Layout

- `proof.md` — Complete step-by-step proofs for Theorems 1–4.
- `scripts/common.py` — Optimization-refusing guard and 80-dps Arb helpers.
- `scripts/prove_theorem_{1,2,3,4}.py` — Symbolic, Arb, and numerical verification scripts.
- `scripts/audit_literature.py` — Dynamic primary-source audit.
- `scripts/crosscheck.cpp` — Zero-dependency ISO C++17 cross-check.
- `scripts/check_manifest.py`, `scripts/tamper_suite.py`, `scripts/check_md.py` — Integrity, 34-test tamper, and hygiene gates.
- `data/*.json` — Deterministic verification outputs.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance record.
- `log.md` — Chronological bug-catch and verification log.
- `manifest.json` — SHA-256 checksums for all tracked repository files.

## License

Code is licensed under **Apache-2.0**; documentation, proofs, and derived data are licensed under **CC BY 4.0**. Zero third-party PDFs or `.tex` sources are redistributed.
