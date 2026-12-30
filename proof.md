# Mathematical Proofs for PC-1434

This document gives complete, self-contained proofs for **Theorems 1–4** of our partial result on **PC-1434** (*Characterization of easy open-loop quantum control objectives and Hamiltonian dependence*). Every symbolic identity, interval bound, matrix Jacobian, live synthesis run, and literature check is verified by the scripts in `scripts/` and cross-checked in zero-dependency ISO C++17 (`scripts/crosscheck.cpp`). Exact numerical certificates appear in `data/results_t1.json`–`data/results_t4.json` and `data/audit_report.json`.

## Setup and Model

Let $N = 2^n$ ($n = \log_2 N$) be the Hilbert-space dimension of a closed quantum system driven by piecewise-constant open-loop controls

$$
H(t) = \sum_{k=1}^{M} c_k(t) H_k, \qquad H_k = H_k^\dagger \in \mathbb{C}^{N \times N}, \qquad U(T) = \mathcal{T}\exp\!\left(-i \int_0^T H(t)\,dt\right).
$$

We write $\|A\|_{\mathrm{op}}$ for the spectral (operator) norm, $\|A\|_{\mathrm{HS},N} := \sqrt{N^{-1}\operatorname{Tr}(A^\dagger A)}$ for the normalized Hilbert–Schmidt norm (note $\|A\|_{\mathrm{HS},N} \le \|A\|_{\mathrm{op}}$ always), $\mathfrak{g} := \mathrm{Lie}_{\mathbb{R}}\{iH_1,\dots,iH_M\} \subseteq \mathfrak{u}(N)$ for the dynamical Lie algebra (DLA), and $\mathcal{R}_T(\mathcal{H})$ for the time-$T$ reachable set under a stated amplitude constraint set $B \subseteq \mathbb{R}^M$ (with velocity set $\mathcal{V} = \{\sum_{k=1}^M c_k H_k : c \in B\}$). The Pauli matrices are $X, Y, Z$ with eigenvalues $\pm 1$.

A piecewise-constant description lists $P$ segments $(\text{index or amplitude vector}, \text{duration})$, with amplitudes/durations rounded to $b$ bits to achieve target operator-norm error $\varepsilon$ (or pure-state infidelity $\delta = 1 - |\langle \psi_{\mathrm{tar}}|\psi(T)\rangle|^2$).

---

## Theorem 1 — Sharp Refutation of Polynomial-DLA Sufficiency

**Question (problem card "first step").** Does $\dim(\mathfrak{g}) = \mathrm{poly}(\log N)$, with $M = \mathrm{poly}(\log N)$ and $\|H_k\|_{\mathrm{op}} \le 1$, suffice to make open-loop unitary synthesis or pure-state transfer easy (description length $\mathrm{poly}(\log N)$ under stated time and amplitude bounds)?

**Answer.** **No.** It fails through three strictly distinct, quantified obstructions.

### Lemma 1.1 (Near-Symmetry Fluence Lower Bound)

Let $H(t) = \sum_{k=1}^M c_k(t) H_k$ generate $U(T)$ on $[0, T]$, let $W \in \mathbb{C}^{N \times N}$ be arbitrary, and let $\|\cdot\|$ be any unitarily invariant norm. If $\|U(T) - U_{\mathrm{tar}}\| \le \varepsilon$, then

$$
\|[W, U_{\mathrm{tar}}]\| - 2\varepsilon \|W\| \;\le\; \int_0^T \|[W, H(t)]\|\,dt \;\le\; \sum_{k=1}^M \|[W, H_k]\| \int_0^T |c_k(t)|\,dt.
$$

*Proof.* Set $V(t) := W U(t) - U(t) W$. Using $\dot{U}(t) = -i H(t) U(t)$ and $V(0) = 0$,

$$
\dot{V}(t) = -i H(t) V(t) - i [W, H(t)] U(t).
$$

By variation of constants (Duhamel's formula),

$$
V(T) = -i \int_0^T U(T) U(t)^\dagger [W, H(t)] U(t)\,dt.
$$

Taking $\|\cdot\|$ and using unitary invariance yields $\|[W, U(T)]\| \le \int_0^T \|[W, H(t)]\|\,dt$. By the triangle inequality, $\|[W, U_{\mathrm{tar}}] - [W, U(T)]\| = \|[W, U_{\mathrm{tar}} - U(T)]\| \le 2\varepsilon \|W\|$. Finally, expand $H(t) = \sum_k c_k(t) H_k$ and apply the triangle inequality. $\square$

*Remark.* Unlike Kato–Owari–Maruyama (`arXiv:2411.13155v2`, Theorem 1), which bounds $\mathrm{dev}\,C[T] \le \int_0^T \mathrm{dev}\,H(t)\,dt$ and sees only generator norms, Lemma 1.1 detects arbitrarily small commutators $\|[W, H_k]\|$.

### Theorem 1A ($\mathfrak{g} = \mathfrak{su}(2)$, $d = 3$, $M = 2$, $\|H_k\|_{\mathrm{op}} = 1$)

Embed in $\mathbb{C}^N$ ($N = 2^n$) via $H_1 = Z \otimes I_{N/2}$ and $H_2 = (\cos\alpha_n\,Z + \sin\alpha_n\,X) \otimes I_{N/2}$ with $\alpha_n = 2^{-n}$. Then $M = 2$, $\|H_1\|_{\mathrm{op}} = \|H_2\|_{\mathrm{op}} = 1$, $G = \mathrm{SU}(2)$ is compact and simple with $d = 3 = O(1)$, and $H_k$ are 1-local with $n$-bit entries.

1. **Simultaneous control ($|c_k(t)| \le 1$).** Let $U_{\mathrm{tar}} = e^{-i(\pi/2)X} \otimes I_{N/2} = -i X \otimes I_{N/2}$ and $W = Z \otimes I_{N/2}$. Since $[W, H_1] = 0$, $[W, H_2] = 2i\sin(\alpha_n)\,Y\otimes I_{N/2}$, and $[W, U_{\mathrm{tar}}] = 2 Y \otimes I_{N/2}$, Lemma 1.1 gives

$$
\int_0^T |c_2(t)|\,dt \;\ge\; \frac{1 - \varepsilon}{\sin\alpha_n} \;=\; \Omega(N)
$$

for every $\varepsilon \in (0, 1)$. Tracking the Bloch vector $\vec{r}(t) = (\langle X\rangle, \langle Y\rangle, \langle Z\rangle)$ of the first qubit from $(0,0,1)$ under $\dot{\vec{r}} = 2 c_1 (\hat{z}\times\vec{r}) + 2 c_2 (\hat{n}_2\times\vec{r})$ with $\hat{n}_2 = (\sin\alpha_n, 0, \cos\alpha_n)$ yields $\dot{r}_z = +2 c_2 \sin(\alpha_n)\, r_y$, so $|\dot{\vartheta}| = |\dot{r}_z|/\sqrt{1-r_z^2} \le 2 |c_2|\sin\alpha_n$ (since $|r_y| \le \sqrt{1-r_z^2}$). For $\|U(T) - U_{\mathrm{tar}}\|_{\mathrm{op}} \le \varepsilon$, we have $|U_{00}| \le \varepsilon$, so $r_z(T) = 2|U_{00}|^2 - 1 \le 2\varepsilon^2 - 1 = \cos(\pi - 2\arcsin\varepsilon)$ and $\vartheta(T) \ge \pi - 2\arcsin\varepsilon$. Integrating gives the sharper bound

$$
\int_0^T |c_2(t)|\,dt \;\ge\; \frac{\pi - 2\arcsin\varepsilon}{2\sin\alpha_n}.
$$

2. **Bang-bang switching ($H(t) \in \{H_1, H_2\}$, unbounded $T$, unlimited precision).** Each $H_1$-pulse preserves the polar angle $\vartheta = \arccos(\hat{z}\cdot\vec{r})$ identically. Each $H_2$-pulse is a rotation around $\hat{n}_2$ (at angle $\alpha_n$ from $\hat{z}$), preserving the spherical distance $\angle(\vec{r}, \hat{n}_2)$. By the spherical triangle inequality, before and after any $H_2$-pulse,

$$
|\vartheta' - \vartheta| = |\angle(\vec{r}', \hat{z}) - \angle(\vec{r}, \hat{z})| \le |\angle(\vec{r}', \hat{z}) - \angle(\vec{r}', \hat{n}_2)| + |\angle(\vec{r}, \hat{n}_2) - \angle(\vec{r}, \hat{z})| \le 2\alpha_n.
$$

Thus reaching $|0\rangle \to |1\rangle$ with infidelity $\le \delta$ (requiring $\vartheta(T) \ge \pi - 2\arcsin\sqrt{\delta}$) requires at least

$$
P_{H_2} \;\ge\; \left\lceil \frac{\pi - 2\arcsin\sqrt{\delta}}{2\alpha_n} \right\rceil \;=\; \Omega(N)
$$

$H_2$-pulses, forcing exponential description length even with unbounded time and arbitrary precision. $\square$

### Theorem 1B (Closed Semisimple $G = \mathrm{SU}(2)^{\otimes n}$, $d = 3n$, $M = 2$, Simultaneous Control)

Take $H_1 = \frac{1}{n}\sum_{j=1}^n X_j$ and $H_2 = \frac{1}{n}\sum_{j=1}^n \omega_j Z_j$ with $\omega_j = 1 + 2^{-j}$. Then $M = 2$, both operators are $1$-local with $n$-bit dyadic entries, $\|H_1\|_{\mathrm{op}} = 1$, and $\|H_2\|_{\mathrm{op}} = 1 + (1-2^{-n})/n < 2$.

1. **Exact DLA dimension $3n$.** Direct computation gives $\mathrm{ad}_{iH_2}(iX_j) = -\frac{2\omega_j}{n} iY_j$ and $\mathrm{ad}_{iH_2}^2(iX_j) = -\frac{4\omega_j^2}{n^2} iX_j$, so

$$
\mathrm{ad}_{iH_2}^{2k}(iH_1) = \frac{(-4)^k}{n^{2k+1}} \sum_{j=1}^n \omega_j^{2k} (iX_j), \qquad k = 0,\dots,n-1.
$$

Since $\omega_j^2$ are pairwise distinct, the $n \times n$ Vandermonde matrix $V_{kj} = \omega_j^{2k}$ has determinant $\prod_{1\le a<b\le n}(\omega_b^2 - \omega_a^2) \ne 0$. Hence every $iX_j \in \mathfrak{g}$, then $iY_j = -\frac{n}{2\omega_j}[iH_2, iX_j] \in \mathfrak{g}$, and $iZ_j = -\frac{1}{2}[iX_j, iY_j] \in \mathfrak{g}$. Thus $\mathfrak{g} = \bigoplus_{j=1}^n \mathfrak{su}(2)_j$ with $\dim(\mathfrak{g}) = 3n = 3\log_2 N$, and $G = \mathrm{SU}(2)^{\otimes n}$ is compact, connected, simply connected, and semisimple.

2. **Exponential fluence lower bound.** Any control evolves the $n$ qubits independently as $U(T) = \bigotimes_{j=1}^n U_j(T)$ with single-qubit Hamiltonian $h_j(t) = \frac{c_1(t)}{n} X + \frac{c_2(t)\omega_j}{n} Z$. By Duhamel's formula comparing $U_n(t)$ and $U_{n-1}(t)$,

$$
\|U_n(T) - U_{n-1}(T)\|_{\mathrm{op}} \;\le\; \int_0^T \|h_n(t) - h_{n-1}(t)\|_{\mathrm{op}}\,dt \;=\; \frac{|\omega_n - \omega_{n-1}|}{n} \int_0^T |c_2(t)|\,dt \;=\; \frac{1}{n\,2^n} \int_0^T |c_2(t)|\,dt.
$$

For the target $U_{\mathrm{tar}} = I^{\otimes(n-1)} \otimes X_n$ with error $\|U(T) - U_{\mathrm{tar}}\|_{\mathrm{op}} \le \varepsilon$ (even allowing arbitrary global phase $e^{i\gamma} U_{\mathrm{tar}}$), apply Lemma 1.1 with the unitary involution $W = \mathrm{SWAP}_{n-1,n}$: since $[W, H_1] = 0$, $\|[W, H_2]\|_{\mathrm{op}} = \frac{|\omega_n - \omega_{n-1}|}{n}\|Z_{n-1} - Z_n\|_{\mathrm{op}} = \frac{2}{n\,2^n}$, and $\|[W, U_{\mathrm{tar}}]\|_{\mathrm{op}} = \|X_{n-1} - X_n\|_{\mathrm{op}} = 2$, we obtain the phase-invariant lower bound

$$
\int_0^T |c_2(t)|\,dt \;\ge\; (1 - \varepsilon)\,n\,2^n.
$$

(Moreover, comparing single-qubit factors $U_n, U_{n-1} \in \mathrm{SU}(2)$ directly by Duhamel yields $\|U_n - U_{n-1}\|_{\mathrm{op}} \ge 2\max(|\sin\alpha|,|\cos\alpha|) - 2\varepsilon \ge \sqrt{2} - 2\varepsilon$ for arbitrary relative phase $e^{i\alpha}$, and $\ge 2 - 2\varepsilon$ at zero relative phase, giving $(\sqrt{2} - 2\varepsilon)\,n\,2^n$ and $(2 - 2\varepsilon)\,n\,2^n$, respectively.)

3. **Pure-state transfer bound.** For $|0^{\otimes n}\rangle \to |0^{\otimes (n-1)} 1\rangle$ with fidelity $|\langle 0^{\otimes (n-1)} 1|U(T)|0^{\otimes n}\rangle|^2 \ge 1 - \delta$ ($\delta < 1/2$), since $U(T)$ is a product unitary, $|\langle 0|U_{n-1}|0\rangle|^2 \ge 1 - \delta$ and $|\langle 1|U_n|0\rangle|^2 \ge 1 - \delta$. Then

$$
\|U_n|0\rangle - U_{n-1}|0\rangle\|_2^2 = 2 - 2\operatorname{Re}\langle 0|U_n^\dagger U_{n-1}|0\rangle \ge 2 - 2\big(|\langle 0|U_n|0\rangle||\langle 0|U_{n-1}|0\rangle| + |\langle 1|U_n|0\rangle||\langle 1|U_{n-1}|0\rangle|\big) \ge 2 - 4\sqrt{\delta(1-\delta)}.
$$

Thus $\|U_n - U_{n-1}\|_{\mathrm{op}} \ge \sqrt{2 - 4\sqrt{\delta(1-\delta)}}$, giving $\int_0^T |c_2(t)|\,dt \ge n\,2^n \sqrt{2 - 4\sqrt{\delta(1-\delta)}}$ (which is $\sqrt{2}\,n\,2^n$ at $\delta = 0$, strictly independent of any global or relative phases!). $\square$

### Theorem 1C (Single-Generator Irrational Torus Closure, $M = 1$, $\dim(\overline{G}) = n$)

Let $p_1 < p_2 < \dots < p_n$ be the first $n$ primes and set $H_1 = \frac{1}{n}\sum_{j=1}^n \frac{\sqrt{p_j}}{\sqrt{p_n}} Z_j$. Then $M = 1$, $\|H_1\|_{\mathrm{op}} \le 1$, and by Besicovitch's theorem the frequencies $\sqrt{p_j}$ are $\mathbb{Q}$-linearly independent, so the closure $\overline{G} = \overline{\{e^{-itH_1} : t \in \mathbb{R}\}}$ is the $n$-torus $\mathbb{T}^n$ ($\dim(\overline{G}) = n$).

For any two diagonal unitaries $U(\phi) = e^{-i\sum \phi_j Z_j}$ and $U(\psi) = e^{-i\sum \psi_j Z_j}$ within operator-norm distance $\varepsilon \in (0, 1/\sqrt{2})$ modulo global phase (i.e., $\min_\gamma \|e^{i\gamma} U(\phi) - U(\psi)\|_{\mathrm{op}} \le \varepsilon$), comparing two basis strings $s, s'$ differing only on bit $j$ gives $|e^{i(\gamma + \phi_j - \psi_j)} - e^{i(\gamma - \phi_j + \psi_j)}| \le 2\varepsilon$, hence $|\sin(\phi_j - \psi_j)| \le \varepsilon$ and $\mathrm{dist}(\phi_j - \psi_j, \pi\mathbb{Z}) \le \arcsin\varepsilon$. This occupies fraction $2\arcsin(\varepsilon)/\pi$ of $[0,\pi)$ in each coordinate.

Since each coordinate $\phi_j(t) = t \sqrt{p_j}/(n\sqrt{p_n})$ moves at speed $\le 1/n$, cover $[-T, T]$ by at most $2T/(\eta n) + 1$ points spaced by $\eta n$. Every point of $[-T, T]$ lies within $\eta$ of a sample point in every coordinate, so the $\varepsilon$-neighborhood of $\{e^{-itH_1} : |t| \le T\}$ covers at most fraction $(2T/(\eta n) + 1)(2(\arcsin\varepsilon + \eta)/\pi)^n$ of $\mathbb{T}^n$. Choosing $\eta = \arcsin(\varepsilon)/n$ gives $(1 + 1/n)^n < e$ and yields

$$
T \;\ge\; \frac{\arcsin\varepsilon}{2(1 + 1/n)^n}\left(\frac{\pi}{2\arcsin\varepsilon}\right)^n - \frac{\arcsin\varepsilon}{2n} \;>\; \frac{\arcsin\varepsilon}{2e}\left(\frac{\pi}{2\arcsin\varepsilon}\right)^n - \frac{\arcsin\varepsilon}{2n}.
$$

Note honestly that for $M = 1$ a single pulse $e^{-iTH_1}$ still has bit length $O(\log T) = O(n)$ if $T$ is unconstrained; Theorem 1C proves exponential **time** lower bounds even with $\|H_1\|_{\mathrm{op}} \le 1$, whereas Theorems 1A–1B kill polynomial-time and switching-complexity bounds in strictly closed compact simple/semisimple groups. $\square$

---

## Theorem 2 — Constructive Banach–Newton Synthesis for Noncommuting Compact DLAs

### Theorem 2A (Universal $\kappa$-Free Quantitative Geodesic–Newton Theorem)

Let $G = \exp(\mathfrak{g}) \subset \mathrm{SU}(N)$ be a compact connected Lie group of dimension $d$, generated by $\{iH_k\}_{k=1}^M$ with $\|H_k\|_{\mathrm{op}} \le 1$. Suppose there exists a pulse sequence $F(\theta) = e^{-i\theta_L H_{k_L}} \cdots e^{-i\theta_1 H_{k_1}}$ and basepoint $\theta^* \in \mathbb{R}^L$ ($T_0 = \|\theta^*\|_1$) whose right-trivialized differential $J = dF(\theta^*) F(\theta^*)^\dagger : (\mathbb{R}^L, \ell_2) \to (\mathfrak{g}, \|\cdot\|_{\mathrm{HS},N})$ is surjective with smallest singular value $\sigma_{\min}(J) \ge \gamma > 0$. Set $G_{\mathrm{loc}}(\theta) := F(\theta) F(\theta^*)^\dagger$ and

$$
\delta_0 := \frac{\gamma^2}{48 L}.
$$

Then for every $U = e^X \in G$ with $X \in \mathfrak{g}$ and $\|X\|_{\mathrm{op}} \le R$, and every $\varepsilon \in (0, 1)$, setting $K := \lceil R / \delta_0 \rceil$ and $b := \lceil \log_2(KL/\varepsilon) \rceil$, there exists a piecewise-constant control sequence of at most $P \le 2LK$ pulses, total time $T \le K(2T_0 + \tfrac{1}{24})$ (with $|c_k(t)| \le 1$), and description length

$$
\mathcal{L}(U, \varepsilon) \;\le\; 2LK\big(\lceil \log_2 M \rceil + b + O(1)\big) \;=\; O\!\left(\frac{L^2 R}{\gamma^2}\left(\log M + \log\frac{LR}{\gamma^2 \varepsilon}\right)\right)
$$

achieving $\|U_{\mathrm{synth}} - U\|_{\mathrm{op}} \le \varepsilon$.

*Proof.* First observe $\gamma \le \|J\|_{\ell_2\to\mathrm{HS}_N} \le \|J\|_{\ell_2\to\mathrm{op}} \le \sqrt{L}$ because each column $v_\ell(\theta) = W_\ell(-iH_{k_\ell})W_\ell^\dagger$ satisfies $\|v_\ell(\theta)\|_{\mathrm{op}} \le 1$, so $\|J(\theta)[h]\|_{\mathrm{op}} \le \|h\|_1 \le \sqrt{L}\|h\|_2$. Also $\|X\|_{\mathrm{HS},N} \le \|X\|_{\mathrm{op}}$ for all $X$, so the Moore–Penrose pseudoinverse satisfies $\|J^+ X\|_2 \le \gamma^{-1}\|X\|_{\mathrm{HS},N} \le \gamma^{-1}\|X\|_{\mathrm{op}}$.

Fix any $Y \in \mathfrak{g}$ with $\|Y\|_{\mathrm{op}} \le \delta_0$, let $r_0 := 2\|Y\|_{\mathrm{op}}/\gamma \le \gamma/(24L)$, and consider the $d$-dimensional affine subspace $\mathcal{A} = \theta^* + (\ker J)^\perp$ and closed ball $\mathcal{B} = \overline{B}_2(\theta^*, r_0) \cap \mathcal{A}$. For $\theta \in \mathcal{B}$, define $A(\theta) = e^{-Y} G_{\mathrm{loc}}(\theta)$ and let $Z(\theta) = \log A(\theta) \in \mathfrak{g}$ be the continuous branch with $Z(\theta^*) = -Y$ (staying in $\mathfrak{g}$ via ODE lifting $\dot{Z} = \psi(\mathrm{ad}_Z)(\dot{A}A^{-1})$ as long as $\|Z\|_{\mathrm{op}} \le 1/4$). Define the modified Newton map

$$
\Phi(\theta) := \theta - J^+ Z(\theta) \in \mathcal{A}.
$$

We verify the three Banach fixed-point bounds on $\mathcal{B}$:

1. *Proximity to identity:* $\|G_{\mathrm{loc}}(\theta) - I\|_{\mathrm{op}} \le \sqrt{L}\|\theta - \theta^*\|_2 \le \sqrt{L}r_0 \le \gamma/(24\sqrt{L}) \le 1/24$, and $\|e^{-Y} - I\|_{\mathrm{op}} \le \|Y\|_{\mathrm{op}} \le \gamma^2/(48L) \le 1/48$, so $\|A(\theta) - I\|_{\mathrm{op}} \le 1/16 < 1/(2\pi)$. Since $|e^{i\lambda} - 1| = 2|\sin(\lambda/2)| \ge (2/\pi)|\lambda|$ for $|\lambda| \le \pi$, this implies $\|Z(\theta)\|_{\mathrm{op}} \le (\pi/2)\|A(\theta)-I\|_{\mathrm{op}} \le 1/4$, hence $a := \|\mathrm{ad}_{Z(\theta)}\|_{\mathrm{op}\to\mathrm{op}} \le 2\|Z(\theta)\|_{\mathrm{op}} \le 1/2$.
2. *Derivative contraction:* Writing $\phi(-x) = (1 - e^{-x})/x$ and $\psi(x) = \phi(-x)^{-1}$, we have $\|\phi(-\mathrm{ad}_Z) - \mathrm{id}\| \le (e^{1/2} - 3/2)/(1/2)^2 \cdot a < 0.6\,a \le 1.2\|Z\|_{\mathrm{op}} \le 0.3$. By Neumann series, $\|\psi(\mathrm{ad}_Z) - \mathrm{id}\| \le \frac{1.2}{0.7}\|Z\|_{\mathrm{op}} < 2\|Z\|_{\mathrm{op}} \le \pi\|A(\theta)-I\|_{\mathrm{op}}$. Furthermore, $\|W_\ell(\theta) - W_\ell(\theta^*)\|_{\mathrm{op}} \le \|\theta - \theta^*\|_1 \le \sqrt{L}r_0$, giving $\|v_\ell(\theta) - v_\ell(\theta^*)\|_{\mathrm{op}} \le 2\sqrt{L}r_0$ and $\|J(\theta) - J\|_{\ell_2\to\mathrm{op}} \le 2Lr_0$. Also $\|\mathrm{Ad}_{e^{-Y}} - \mathrm{id}\| \le 2\|e^{-Y}-I\|_{\mathrm{op}} \le 2\|Y\|_{\mathrm{op}}$. For any $h \in (\ker J)^\perp$ (where $J^+ J h = h$),

$$
\|D\Phi(\theta)[h]\|_2 = \|J^+\big(J - \psi(\mathrm{ad}_Z)\mathrm{Ad}_{e^{-Y}} J(\theta)\big)h\|_2 \le \frac{1}{\gamma}\Big((\pi+2)\sqrt{L}\|Y\|_{\mathrm{op}} + (\pi+2)Lr_0\Big)\|h\|_2.
$$

Using $\pi + 2 < 6$, $\|Y\|_{\mathrm{op}} \le \gamma^2/(48L)$, and $r_0 \le \gamma/(24L)$ gives

$$
\|D\Phi(\theta)\|_{\mathrm{op}} \le \frac{6}{\gamma}\left(\frac{\gamma^2}{48\sqrt{L}} + \frac{\gamma}{24}\right) = \frac{\gamma}{8\sqrt{L}} + \frac{1}{4} \le \frac{1}{8} + \frac{1}{4} = \frac{3}{8} < \frac{1}{2}.
$$

3. *Self-map:* $\|\Phi(\theta^*) - \theta^*\|_2 = \|J^+ Y\|_2 \le \|Y\|_{\mathrm{op}}/\gamma = r_0/2$, so $\|\Phi(\theta) - \theta^*\|_2 \le \frac{1}{2}\|\theta - \theta^*\|_2 + r_0/2 \le r_0$.

By the Banach contraction mapping theorem, $\Phi$ has a unique fixed point $\theta_\infty \in \mathcal{B}$, satisfying $J^+ Z(\theta_\infty) = 0$. Since $J: \mathbb{R}^L \to \mathfrak{g}$ is surjective, $\ker(J^+|_{\mathfrak{g}}) = \{0\}$, so $Z(\theta_\infty) = 0$ and $G_{\mathrm{loc}}(\theta_\infty) = e^Y$ exactly. The total pulse time of the block $F(\theta_\infty)F(\theta^*)^\dagger$ is at most $2T_0 + \|\theta_\infty - \theta^*\|_1 \le 2T_0 + \sqrt{L}r_0 \le 2T_0 + 1/24$.

Finally, factor $U = (e^{X/K})^K$ with $K = \lceil R/\delta_0 \rceil$ so $\|X/K\|_{\mathrm{op}} \le \delta_0$, apply the block $K$ times, and round each of the $2L$ angles in the block to step $2^{-b}$ (error $\le 2^{-b-1}$ per pulse, total error $\le 2L \cdot 2^{-b-1} = L \cdot 2^{-b} \le \varepsilon/K$ for $b = \lceil \log_2(KL/\varepsilon)\rceil$). Subadditivity of operator-norm error yields $\|U_{\mathrm{synth}} - U\|_{\mathrm{op}} \le \varepsilon$. (Accounting explicitly for the sign and integer part of pulse angles adds $\lceil\log_2(1 + \max_r|\theta_r|)\rceil + 1$ bits per pulse, which is $O(1)$ whenever $|\theta_r| = O(1)$, or $O(\log(1 + T_0))$ in general.)

*Fixed-scaffold corollary (restricted Jacobian).* Suppose the $L$ pulses of $F(\theta)$ are partitioned into $L_{\mathrm{var}} \le L$ tunable parameters $\theta_{\mathrm{var}}$ and $L_{\mathrm{fix}} = L - L_{\mathrm{var}}$ fixed scaffold parameters held constant at $\theta_{\mathrm{fix}}^*$. Let $J_{\mathrm{var}} : (\mathbb{R}^{L_{\mathrm{var}}}, \ell_2) \to (\mathfrak{g}, \|\cdot\|_{\mathrm{HS},N})$ be the right-trivialized differential with respect to the tunable parameters alone, with $\sigma_{\min}(J_{\mathrm{var}}) \ge \gamma > 0$. Restricting $\Phi$ to $\theta^* + \{h \in \mathbb{R}^L : h_{\mathrm{fix}} = 0,\, h_{\mathrm{var}} \in (\ker J_{\mathrm{var}})^\perp\}$, only the $L_{\mathrm{var}}$ tunable gates move between $\theta^*$ and $\theta$, so every variation bound in Steps 1–3 replaces $L$ by $L_{\mathrm{var}}$: $\|G_{\mathrm{loc}}(\theta) - I\|_{\mathrm{op}} \le \sqrt{L_{\mathrm{var}}}\,r_0$, $\|J_{\mathrm{var}}(\theta) - J_{\mathrm{var}}\|_{\ell_2\to\mathrm{op}} \le 2L_{\mathrm{var}}\,r_0$, and $\|\theta_\infty - \theta^*\|_1 \le \sqrt{L_{\mathrm{var}}}\,r_0 \le 1/24$. Thus setting $\delta_0^{\mathrm{var}} := \gamma^2/(48 L_{\mathrm{var}})$ and $K^{\mathrm{var}} := \lceil R/\delta_0^{\mathrm{var}} \rceil$ yields the exact fixed point $G_{\mathrm{loc}}(\theta_\infty) = e^Y$ in $P \le 2LK^{\mathrm{var}}$ total pulses, total time $T \le K^{\mathrm{var}}(2T_0 + 1/24)$, and (rounding all $2L$ angles — including the fixed scaffold angles — to $b = \lceil\log_2(K^{\mathrm{var}} L / \varepsilon)\rceil$ bits, using $\|H_k\|_{\mathrm{op}} \le 1$ on every pulse) description length $\mathcal{L}(U, \varepsilon) \le 2LK^{\mathrm{var}}(\lceil\log_2 M\rceil + b + \lceil\log_2(1 + \max_r|\theta_r|)\rceil + O(1))$. $\square$

### Theorem 2B (Exact Zero-Redundancy Witness on $\mathrm{Spin}(2n)$, $d = n(2n-1)$)

Let $\gamma_1, \dots, \gamma_{2n}$ be the $2n$ Jordan–Wigner Majorana operators on $n$ qubits ($\{\gamma_a, \gamma_b\} = 2\delta_{ab} I$, $\gamma_a = \gamma_a^\dagger$), and let $H_a = i\gamma_a \gamma_{a+1}$ ($a = 1,\dots,2n-1$; physically $\{Z_1, X_1 X_2, Z_2, \dots, Z_n\}$). Then $M = 2n-1$, $\|H_a\|_{\mathrm{op}} = 1$, $H_a^2 = I$, and $\mathfrak{g} = \mathrm{span}\{i\gamma_p\gamma_q : 1 \le p < q \le 2n\} \cong \mathfrak{so}(2n)$ has dimension $d = n(2n-1)$.

At angle $\theta^*_r = \pi/4$, the unitary $e^{-i(\pi/4)H_a}$ conjugates $(\gamma_a, \gamma_{a+1}) \mapsto (-\gamma_{a+1}, \gamma_a)$ and fixes all other $\gamma_c$ (a signed adjacent transposition). Ordering the $L = \binom{2n}{2} = d$ gates as the odd-even transposition sorting network of $2n$ half-layers brings every unordered pair $\{p, q\}$ ($1 \le p < q \le 2n$) to adjacency **exactly once**. Pulling each derivative $-iH_{a_r}$ back through the preceding signed transpositions yields the $d$ distinct signed Majorana bilinears $\{\pm \gamma_p \gamma_q : 1 \le p < q \le 2n\}$. These are pairwise orthogonal and unit-norm in $\|\cdot\|_{\mathrm{HS},N}$, so

$$
J^T J = I_d, \qquad \sigma_1(J) = \dots = \sigma_d(J) = 1, \qquad \kappa(J) = 1.
$$

Furthermore, every $U \in \mathrm{Spin}(2n)$ is conjugate in $\mathrm{Spin}(2n)$ to $\exp(-i\sum_{j=1}^n \mu_j Z_j)$ with $\mu_j \in [-\pi, \pi]$, giving Cartan-alcove radius $R \le n\pi$ (and sharp norm ratio $\kappa_{\mathrm{norm}}(\mathfrak{so}(2n)) = \sqrt{n}$). Theorem 2A therefore fires with $\gamma = 1$, $\delta_0 = \frac{1}{48 n(2n-1)}$, $T_0 = \frac{\pi}{4}n(2n-1)$, $K = \lceil 48\pi n^2(2n-1)\rceil = O(n^3)$, $P = O(n^5)$, and $\mathcal{L}(U, \varepsilon) = O(n^5 \log(n/\varepsilon))$ for every $U \in \mathrm{Spin}(2n)$. $\square$

### Theorem 2C (2-Generator DFT-Frame Witness on $\mathrm{SU}(2)^{\otimes n}$, Contrasting Theorem 1B)

Replace the dyadic frequencies of Theorem 1B by unit-norm-rescaled commensurate polynomial-gap frequencies:

$$
H_1 = \frac{1}{n}\sum_{j=1}^n X_j, \qquad H_2 = \frac{2}{n(n+1)}\sum_{j=1}^n j Z_j.
$$

Then $M = 2$, both generators are $1$-local, traceless, Hermitian, with $O(\log n)$-bit rational coefficients, $\mathfrak{g} = \mathfrak{su}(2)^{\oplus n}$ ($d = 3n$), and **exact unit operator norms** $\|H_1\|_{\mathrm{op}} = 1$ and $\|H_2\|_{\mathrm{op}} = \frac{2}{n(n+1)}\sum_{j=1}^n j = 1$ for every $n \ge 1$ — strictly satisfying Theorem 2A's hypothesis $\|H_k\|_{\mathrm{op}} \le 1$. (By contrast, the unrescaled operator $\frac{1}{n}\sum_{j=1}^n j Z_j$ has operator norm $(n+1)/2 > 1$ for all $n \ge 2$ and violates $\|H_k\|_{\mathrm{op}} \le 1$; rescaling by $\frac{2}{n+1}$ multiplies every $H_2$ pulse duration by $\frac{n+1}{2}$.)

Let $P = 2n+1$, $\Delta\phi = \pi/P$, and $\theta_2^* = \frac{n(n+1)}{2}\Delta\phi = \frac{n(n+1)\pi}{2(2n+1)}$, so each fixed $H_2(\theta_2^*)$ pulse executes the exact same unitary $e^{-i\Delta\phi \sum_{j=1}^n j Z_j}$ as before. Build the basepoint sequence $F(\theta)$ of $L = 4P = 8n + 4$ pulses:
- Block 1 ($2P$ pulses): for $m = 0,\dots,P-1$, tunable $H_1(0)$ followed by fixed $H_2(\theta_2^*)$ (accumulated $H_2$ phase $\pi\sum_{j=1}^n j Z_j$, giving $e^{-i\pi\sum j Z_j} = \bigotimes_{j=1}^n (-1)^j I_2$, trivial under $\mathrm{Ad}$);
- Global flip ($1$ pulse): fixed $H_1(n\pi/4) = \bigotimes_{j=1}^n R_x(\pi/2)$, sending $\mathrm{Ad}(X_j, Y_j, Z_j) = (X_j, Z_j, -Y_j)$;
- Block 2 ($2P - 1$ pulses): for $m = 0,\dots,P-1$, tunable $H_1(0)$ followed (for $m < P-1$) by fixed $H_2(\theta_2^*)$ (with the trailing $H_2(\theta_2^*)$ omitted, as $G_{\mathrm{loc}}(\theta) = F(\theta)F(\theta^*)^\dagger$ cancels $F(\theta^*)$ identically).

This partitions the $L = 8n + 4$ pulses into $L_{\mathrm{var}} = 2P = 4n + 2$ tunable $H_1$ pulses (initialized at $\theta_r^* = 0$) and $L_{\mathrm{fix}} = 2P = 4n + 2$ fixed scaffold pulses ($2P-1$ pulses of $H_2(\theta_2^*)$ and $1$ global-flip pulse $H_1(n\pi/4)$). The total basepoint time is

$$
T_0 = \frac{n\pi}{4} + (2P - 1)\frac{n(n+1)\pi}{2P} = \left(n^2 + n - \frac{1}{8} + \frac{1}{8(2n+1)}\right)\pi = \frac{8n^3 + 12n^2 + 3n}{4(2n+1)}\pi = \Theta(n^2).
$$

**Convention on $J$ (fixed $H_2$ pulses excluded vs included).** Matching our live Newton solver (`scripts/prove_theorem_2.py`, `scripts/crosscheck.cpp`), we **exclude** the parameters of the $2P - 1$ fixed $H_2(\theta_2^*)$ pulses and the $1$ global-flip $H_1(n\pi/4)$ pulse from the Jacobian, forming the restricted Jacobian $J_{\mathrm{var}} \in \mathbb{R}^{3n \times 2P}$ over the $L_{\mathrm{var}} = 4n + 2$ tunable $H_1$ pulses only. In the $\mathrm{HS}_N$-orthonormal basis $\{-iX_j, -iY_j, -iZ_j\}_{j=1}^n$, the $2P$ columns of $J_{\mathrm{var}}$ are $R_z(-2j\Delta\phi)\cdot n^{-1}(\cos(2\pi mj/P)X_j - \sin(2\pi mj/P)Z_j)$ (Block 1, mapped from $(X_j, Y_j)$ to $(X_j, Z_j)$ by the subsequent $R_x(\pi/2)$ flip) and $R_z(-2j\Delta\phi)\cdot n^{-1}(\cos(2\pi mj/P)X_j - \sin(2\pi mj/P)Y_j)$ (Block 2), where $R_z(-2j\Delta\phi)$ reflects the omitted trailing $H_2(\theta_2^*)$ pulse. Because $1 \le j, k \le n$ implies $0 < j+k < P$ and $|j-k| < P$, the root-of-unity sum $\sum_{m=0}^{P-1} e^{2\pi i m r/P} = 0$ gives exact orthogonality:

$$
J_{\mathrm{var}} J_{\mathrm{var}}^T \;=\; \left(\bigoplus_{j=1}^n R_z(-2j\Delta\phi)\right)\left(\bigoplus_{j=1}^n \mathrm{diag}\!\left(\frac{2n+1}{n^2},\, \frac{2n+1}{2n^2},\, \frac{2n+1}{2n^2}\right)\right)\left(\bigoplus_{j=1}^n R_z(-2j\Delta\phi)\right)^T,
$$

hence $\gamma = \sigma_{\min}(J_{\mathrm{var}}) = \frac{\sqrt{2n+1}}{\sqrt{2}\,n}$, $\sigma_{\max}(J_{\mathrm{var}}) = \frac{\sqrt{2n+1}}{n}$, and $\kappa(J_{\mathrm{var}}) = \sqrt{2}$ for every $n \ge 1$.

1. **Restricted-Jacobian bound ($J_{\mathrm{var}}$, fixed $H_2$ and flip pulses excluded from $J$).** Applying the fixed-scaffold corollary of Theorem 2A with $L_{\mathrm{var}} = 4n+2 = 2(2n+1)$, $L = 8n+4$, $R \le n\pi$, and $\gamma^2 = \frac{2n+1}{2n^2}$ cancels $(2n+1)$ identically:

$$
\delta_0^{\mathrm{var}} = \frac{\gamma^2}{48 L_{\mathrm{var}}} = \frac{2n+1}{96 n^2 \cdot 2(2n+1)} = \frac{1}{192 n^2}.
$$

This yields $K^{\mathrm{var}} = \lceil 192\pi n^3 \rceil = O(n^3)$, total pulses $P_{\mathrm{tot}}^{\mathrm{var}} \le 2LK^{\mathrm{var}} = 8(2n+1)\lceil 192\pi n^3 \rceil = O(n^4)$, total time

$$
T^{\mathrm{var}} \le K^{\mathrm{var}}\!\left(2T_0 + \frac{1}{24}\right) = \lceil 192\pi n^3 \rceil\!\left(\frac{8n^3 + 12n^2 + 3n}{2(2n+1)}\pi + \frac{1}{24}\right) = O(n^5),
$$

rounding precision $b^{\mathrm{var}} = \lceil \log_2(K^{\mathrm{var}} L / \varepsilon) \rceil = O(\log(n/\varepsilon))$ (with every pulse angle bounded by $\max_r|\theta_r| \le \theta_2^* + 1/24 = O(n)$ for $n \ge 2$, adding $\lceil\log_2(1 + \theta_2^* + 1/24)\rceil = O(\log n)$ integer-part bits per pulse), and description length

$$
\mathcal{L}^{\mathrm{var}}(U, \varepsilon) \le 2LK^{\mathrm{var}}\!\big(1 + \lceil\log_2(1 + \theta_2^* + 1/24)\rceil + b^{\mathrm{var}} + O(1)\big) = O(n^4 \log(n/\varepsilon)).
$$

2. **Full-Jacobian bound ($J_{\mathrm{full}}$, if all fixed $H_2$ and flip pulses are included in $J$).** If instead all $L = 8n+4$ pulse parameters are allowed to vary in $J_{\mathrm{full}} = [J_{\mathrm{var}},\, J_{\mathrm{fix}}] \in \mathbb{R}^{3n \times 4P}$, then $J_{\mathrm{full}} J_{\mathrm{full}}^T = J_{\mathrm{var}} J_{\mathrm{var}}^T + J_{\mathrm{fix}} J_{\mathrm{fix}}^T \succeq J_{\mathrm{var}} J_{\mathrm{var}}^T$, so Weyl's monotonicity theorem guarantees $\sigma_{\min}(J_{\mathrm{full}}) \ge \sigma_{\min}(J_{\mathrm{var}}) = \gamma$. (Because Theorem 2A is $\kappa$-free, any growth of $\sigma_{\max}(J_{\mathrm{full}})$ from $J_{\mathrm{fix}}$ has zero effect on the bound; moreover, for all $n \ge 1$, the fixed basepoint angles $\theta_{\mathrm{flip}}^* = n\pi/4$ and $\theta_2^* = \frac{n(n+1)\pi}{2(2n+1)}$ vastly exceed $r_0 \le \gamma/(24L) < 10^{-2}$, while tunable $H_1$ pulses use signed controls $c_1 \in \{-1, +1\}$.) Applying Theorem 2A verbatim with $L = 8n+4$ gives $\delta_0^{\mathrm{full}} = \frac{\gamma^2}{48L} = \frac{1}{384 n^2}$, $K^{\mathrm{full}} = \lceil 384\pi n^3 \rceil = O(n^3)$, $P_{\mathrm{tot}}^{\mathrm{full}} \le 2LK^{\mathrm{full}} = O(n^4)$, $T^{\mathrm{full}} \le K^{\mathrm{full}}(2T_0 + 1/24) = O(n^5)$, and $\mathcal{L}^{\mathrm{full}}(U, \varepsilon) = O(n^4 \log(n/\varepsilon))$.

3. **Comparison with Theorem 1B.** Both systems act on the identical compact semisimple group $G = \mathrm{SU}(2)^{\otimes n}$ ($d = 3n$) with $M = 2$ one-local generators. With rescaled $H_2$, Theorem 2C satisfies the **strictly stronger** norm bound $\|H_1\|_{\mathrm{op}} = \|H_2\|_{\mathrm{op}} = 1$ (versus Theorem 1B's $\|H_1\|_{\mathrm{op}} = 1$, $\|H_2\|_{\mathrm{op}} = 1 + (1-2^{-n})/n \in [1.5, 2)$; rescaling Theorem 1B's $H_2$ to unit norm strictly *increases* its time lower bound under $|c_k| \le 1$ to $\|H_2\|_{\mathrm{op}}(1-\varepsilon)n 2^n > (1-\varepsilon)n 2^n$). Nevertheless, Theorem 2C synthesizes every $U \in \mathrm{SU}(2)^{\otimes n}$ in polynomial time $O(n^5)$ (and $\Theta(n^2)$ in our live selective-$X_n$ Newton run) and polynomial description length $O(n^4\log(n/\varepsilon))$, whereas Theorem 1B requires exponential time/fluence $\Omega(n 2^n)$ — an exponential separation unchanged by rescaling. Certified 80-dps crossover values appear in `data/results_t2.json` (at $\varepsilon = 0.01$, Theorem 1B's global-phase-free `SWAP` lower bound overtakes Theorem 2C's certified $O(n^5)$ upper bound at $n = 32$ for $J_{\mathrm{var}}$ — `1.361e11` vs `1.311e11`, or `1.403e11` with unit-norm-rescaled Theorem 1B — and at $n = 34$ for $J_{\mathrm{full}}$ — `5.783e11` vs `3.545e11`). $\square$

---

## Theorem 3 — Exact Parameter-Order Gap Laws Generalizing Challenge `#10766`

### Theorem 3A ($N$-Level Path Graph: $\Theta(N) = \Theta(2^n)$ Order Gap)

On $\mathbb{C}^N$ with input $|0\rangle$ and the $K = 3(N-1)$ linearly independent generators $X_{j,j+1} = E_{j,j+1}+E_{j+1,j}$, $Y_{j,j+1} = -i(E_{j,j+1}-E_{j+1,j})$, $Z_{j,j+1} = E_{jj}-E_{j+1,j+1}$ ($j=0,\dots,N-2$), the DLA is $\mathfrak{su}(N)$ ($\dim = N^2-1$) and the maximal pure-state QFIM rank is $R_{\max} = 2N - 2$.

1. **Descending order** $(N{-}2,N{-}1),\dots,(0,1)$, then diagonals $Z$: by induction on layer $\ell$, for all $\theta$, the state $|\psi(\theta)\rangle$ and all partial derivatives lie in $\mathrm{span}\{|0\rangle,\dots,|\min(\ell,N-1)\rangle\}$. (Within a single layer, the $(j,j+1)$ gates act before $(j-1,j)$ gates, so amplitude at max index $r$ cannot be moved to $r+1$ by the $(r,r+1)$ gate in the same layer; hence each layer increases max support index by at most $1$.) Projecting off the complex line $\mathbb{C}|\psi\rangle$ gives $\max_\theta \mathrm{rank}\,\mathcal{F}^{(L)}(\theta) \le 2\min(L, N-1)$. Setting $X_{l-1,l} = \pi/2$ in layer $l = 1,\dots,N-2$ and $X_{N-3,N-2} = \pi/2$ in layer $N-1$ (all other angles $0$; for $N=2$ all angles $0$) producing final state $|\psi\rangle = (-i)^{N-1} |N-3\rangle$ (for $N \ge 3$); the $2(N-1)$ derivatives from $(X_{\ell-1,\ell}, Y_{\ell-1,\ell})$ in layers $\ell = 1,\dots,N-4$ (spanning $\mathbb{C}|0\rangle,\dots,\mathbb{C}|N-5\rangle$, untouched by all subsequent gates) together with the first six derivatives $(X_{N-2,N-1}, Y_{N-2,N-1}, X_{N-3,N-2}, Y_{N-3,N-2}, X_{N-4,N-3}, Y_{N-4,N-3})$ in layer $N-1$ (spanning $\mathbb{C}|N-1\rangle, \mathbb{C}|N-2\rangle, \mathbb{C}|N-4\rangle$; for $N=3$, the first four in layer $2$) form an orthonormal real basis of $|\psi\rangle^\perp$ with QFIM block $4 I_{2N-2}$. Hence $L_{\mathrm{desc}}(N) = N-1$ and $M_{\mathrm{desc}}(N) = 3(N-1)^2 > N^2 - 1$ for all $N \ge 3$ (ratio $\to 3$). At $N=4$ this reproduces `#10766` identically ($M=18>15$ gives rank $4$; $M=27$ gives rank $6$).
2. **Ascending order** $(0,1),(1,2),\dots,(N{-}2,N{-}1)$, then diagonals $Z$: in $L = 1$ layer, set $\theta_{X_{j,j+1}} = \pi/2$ for $j = 0,\dots,N-3$ and all other angles $0$. Then $|\psi\rangle = (-i)^{N-2}|N-2\rangle$; the derivatives of $X_{j,j+1}, Y_{j,j+1}$ ($j \le N-3$) span $\mathbb{C}|j\rangle$ (untouched by subsequent gates $k \ge j+1$), and $X_{N-2,N-1}, Y_{N-2,N-1}$ span $\mathbb{C}|N-1\rangle$. Their QFIM block is $4 I_{2N-2}$, so $L_{\mathrm{asc}}(N) = 1$ and $M_{\mathrm{asc}}(N) = 3(N-1)$.

The order-induced parameter ratio is $M_{\mathrm{desc}}(N)/M_{\mathrm{asc}}(N) = N - 1 = 2^n - 1$. $\square$

### Theorem 3B (2-Local Pauli TFXY Chain in the 1-Excitation Sector)

On $n$ qubits, the $3n-2$ strictly 2-local traceless Hermitian generators $\frac{1}{2}(X_j X_{j+1} + Y_j Y_{j+1})$, $\frac{1}{2}(X_j Y_{j+1} - Y_j X_{j+1})$ ($j=1,\dots,n-1$), and $Z_j$ ($j=1,\dots,n$) commute with total excitation number and restrict on the $n$-dimensional single-excitation sector $\mathrm{span}\{|10\cdots 0\rangle,\dots,|0\cdots 01\rangle\}$ identically to the path-graph generators $X_{j,j+1}, Y_{j,j+1}$ plus diagonal generators spanning the same Cartan subalgebra of $\mathfrak{su}(n)$. By Theorem 3A (with $N \to n$, $K = 3n-2$, $\dim\mathfrak{g}_S = n^2-1$), $L_{\mathrm{asc}} = 1$ ($M_{\mathrm{asc}} = 3n-2$) while $L_{\mathrm{desc}} = n-1$ ($M_{\mathrm{desc}} = (n-1)(3n-2) > n^2-1$ for all $n \ge 3$), giving an $(n-1)$-fold order gap from strictly 2-local Pauli controls. $\square$

### Theorem 3C (Full Unitary $\mathfrak{so}(2n)$ Band-Rank Law vs Odd-Even Saturation)

Consider the $m - 1$ nearest-neighbor $\mathfrak{so}(m)$ generators $E_{a,a+1} = e_a e_{a+1}^T - e_{a+1} e_a^T$ ($m = 2n$, $a=0,\dots,m-2$, corresponding to $H_a = i\gamma_a\gamma_{a+1}$).

1. **Sequential ascending (and descending) order.** For `asc`, each layer computes $R_\ell = R_{0,1}(\theta_{\ell,0}) \cdots R_{m-2,m-1}(\theta_{\ell,m-2}) \in \mathrm{SO}(m)$, which is upper-Hessenberg ($(R_\ell)_{p,q} = 0$ for $p - q > 1$). By matrix multiplication, any product $W_L = R_1 \cdots R_L$ of $L$ layers is $L$-lower-banded: $(W_L)_{p,q} = 0$ for all $p - q > L$. Let $\mathcal{Z}_L = \{W \in \mathrm{SO}(m) : W_{p,q} = 0\;\forall\,p-q>L\}$.
   We prove by reverse-Givens induction that $\mathcal{Z}_L$ is a finite union of smooth images of $\mathbb{R}^{d_L}$ with $d_L := \binom{m}{2} - \binom{m-L}{2}$: for $p = m-1, m-2, \dots, L$ in descending order, set $q = p-L$ and right-multiply columns $(q, q+1)$ by a Givens rotation $R_{q,q+1}(\alpha_p)$ zeroing entry $(p, q)$. This creates zero fill-in in positions $(r, c)$ with $r - c > L-1$ (for $c=q$, $r > p$ has $(r,q)$ already zero since $r-q>L$, and $(r,q+1)$ zero either because $r=p+1$ was just zeroed or because $r>p+1$ implies $r-(q+1)>L$; for $c=q+1$, $r>p$ is identical). Repeating from $L$ down to $0$ yields a diagonal matrix in $\mathrm{SO}(m)$ (finitely many choices $\epsilon \in \{\pm 1\}^m$ with $\prod \epsilon_i = 1$) using $(m-L) + \dots + (m-1) = d_L$ angles. Inverting expresses $\mathcal{Z}_L = \bigcup_\epsilon \Phi_\epsilon(\mathbb{R}^{d_L})$. By the constant-rank and Sard theorems, the Jacobian rank of $W_L(\theta)$ satisfies

$$
\max_\theta \mathrm{rank}\,dW_L(\theta) \;\le\; \binom{m}{2} - \binom{m-L}{2} \qquad (1 \le L \le m-1),
$$

forcing $L_{\mathrm{asc}} \ge m-1 = 2n-1$ and $M_{\mathrm{asc}} \ge (2n-1)^2 = 2d - n$ parameters. (By index reversal, the identical bound holds for `desc`.)
2. **Odd-even order** $(0, 2, \dots, m-2, 1, 3, \dots, m-3)$: $L_{\mathrm{oe}} = n = m/2$ layers contain exactly $n(2n-1) = d$ gates matching the odd-even sorting network of Theorem 2B, attaining full rank $d$ at $\theta^* = \pi/2$ (in $\mathrm{SO}(2n)$) with exact condition number $\kappa(J) = 1.0$ and zero parameter redundancy. Ratio: $M_{\mathrm{asc}}/M_{\mathrm{oe}} = (2n-1)/n \to 2$. $\square$

### Theorem 3D (General Connected Graph Pass-Distance Lower Bound)

Let $G = (V, E)$ be a connected graph with $|V| = N$, initial state $|v_0\rangle$, and edges ordered chronologically as $e_0, \dots, e_{|E|-1}$ (applying $X_{e_p}, Y_{e_p}$ in order $p = 0,\dots,|E|-1$, then diagonal generators). Define $\mathrm{pass}_\sigma(v_0, v)$ as the minimum integer $L$ such that there is a walk $v_0 = u_0, u_1, \dots, u_r = v$ whose edge-order indices partition into $L$ strictly increasing runs (equivalently, the lexicographically smallest `(layer, pos)` distance computed by Bellman–Ford relaxation). By induction on the gate index $t$ inside layer $\ell$, for all $\theta$ the support of $|\psi_t(\theta)\rangle$ and of all $\partial_{\theta_s}|\psi_t(\theta)\rangle$ ($s \le t$) is contained in $\{v \in V : (\ell, p_t) \ge_{\mathrm{lex}} d(v_0, v)\}$. Therefore after $L < \max_v \mathrm{pass}_\sigma(v_0, v)$ layers, at least one vertex $v^*$ lies strictly outside the support of $|\psi\rangle$ and all its derivatives, capping QFIM rank at $\le 2(N-2) < 2N-2$. Thus $L_{\min}(\sigma) \ge \max_{v \in V} \mathrm{pass}_\sigma(v_0, v)$. $\square$

---

## Theorem 4 — Equal-Reachable-Set Rigidity Dichotomy Under Polynomial Time Caps

### Theorem 4A (Local-in-Time Velocity-Set Rigidity and Hadamard Bit Bound)

Let $\mathcal{H}_1, \mathcal{H}_2$ be control libraries with $\|H_k^{(i)}\|_{\mathrm{op}} \le 1$, compact control sets $B_i \subset \mathbb{R}^{M_i}$ ($C_i := \sup_{c\in B_i} \|\sum_k c_k H_k^{(i)}\|_{\mathrm{op}}$), and velocity sets $\mathcal{V}_i = \{\sum_k c_k H_k^{(i)} : c \in B_i\}$.

1. If $\mathcal{R}_t(\mathcal{H}_1) = \mathcal{R}_t(\mathcal{H}_2)$ for all $t \in (0, T_0]$ (for any $T_0 > 0$), then $\mathrm{conv}(\mathcal{V}_1) = \mathrm{conv}(\mathcal{V}_2)$.
2. If $B_1, B_2$ are convex, then $\mathcal{V}_1 = \mathcal{V}_2$ identically. Every single pulse $e^{-i\tau H_k^{(2)}}$ is therefore identically a single simultaneous pulse of $\mathcal{H}_1$ with zero Trotter error; when the operators have $b$-bit rational entries and $M_1 = \mathrm{poly}(\log N)$, by Carathéodory's theorem and Hadamard's inequality a basic feasible solution $c \in B_1$ has numerator and denominator of at most $D(b + \frac{1}{2}\log_2 D) = \mathrm{poly}(\log N)$ bits ($D \le \min(M_1, \dim\mathrm{span}\,\mathcal{H}_1)$), so the easy objective classes coincide identically to **all** precisions $\varepsilon$.

*Proof.* Let $X \in \mathcal{V}_2$. For every $t \in (0, T_0]$, $e^{-itX} \in \mathcal{R}_t(\mathcal{H}_2) = \mathcal{R}_t(\mathcal{H}_1)$, so some measurable $c^{(t)}: [0,t] \to B_1$ generates $U(t) = e^{-itX}$. Set $\bar{H}_t := \frac{1}{t}\int_0^t H^{(1)}(s)\,ds \in \mathrm{conv}(\mathcal{V}_1)$. By the second-order Dyson expansion,

$$
\|U(t) - (I - it\bar{H}_t)\|_{\mathrm{op}} \le \frac{C_1^2 t^2}{2}, \qquad \|e^{-itX} - (I - itX)\|_{\mathrm{op}} \le \frac{\|X\|_{\mathrm{op}}^2 t^2}{2}.
$$

Since $U(t) = e^{-itX}$, dividing by $t$ gives $\|X - \bar{H}_t\|_{\mathrm{op}} \le \frac{1}{2}(C_1^2 + \|X\|_{\mathrm{op}}^2) t \to 0$ as $t \to 0^+$. As $\mathrm{conv}(\mathcal{V}_1)$ is compact, $X \in \mathrm{conv}(\mathcal{V}_1)$. Taking convex hulls and invoking symmetry yields $\mathrm{conv}(\mathcal{V}_1) = \mathrm{conv}(\mathcal{V}_2)$, and convexity of $B_i$ yields $\mathcal{V}_1 = \mathcal{V}_2$. $\square$

### Theorem 4B (Single-Time-Cap First-Order Averaging Bound)

Suppose $\mathcal{R}_T(\mathcal{H}_1) = \mathcal{R}_T(\mathcal{H}_2)$ at a single time cap $T$ with convex amplitude boxes $B_i = [-1,1]^{M_i}$ and $\|H_k^{(i)}\|_{\mathrm{op}} \le 1$ (so $C_1 \le M_1$). For any control $H^{(1)}(s)$ on $[0, \tau]$ with average $\bar{H} = \frac{1}{\tau}\int_0^\tau H^{(1)}(s)\,ds$, let $V(s) = e^{-is\bar{H}}$ and $A(s) = \int_0^s (H^{(1)}(u) - \bar{H})\,du$. Because $A(0) = A(\tau) = 0$, integrating Duhamel's formula $\Delta(\tau) = -i\int_0^\tau V(\tau-s)(H^{(1)}(s)-\bar{H})U(s)\,ds$ by parts gives

$$
\Delta(\tau) = \int_0^\tau V(\tau-s)\big(-i\bar{H}A(s) + i A(s) H^{(1)}(s)\big)U(s)\,ds.
$$

Since $\|H^{(1)}(u) - \bar{H}\|_{\mathrm{op}} \le 2C_1$ and $A(s) = -\int_s^\tau (H^{(1)}(u)-\bar{H})\,du$, we have $\|A(s)\|_{\mathrm{op}} \le 2C_1 \min(s, \tau-s)$, so

$$
\|U(\tau) - e^{-i\tau\bar{H}}\|_{\mathrm{op}} \le 2C_1 \int_0^\tau 2C_1 \min(s, \tau-s)\,ds = C_1^2 \tau^2 \le M_1^2 \tau^2.
$$

Subdividing $[0, T]$ into $Q = \lceil M_1^2 T^2 / \eta \rceil$ subintervals and replacing each subinterval by its average control (which stays inside the convex box $B_1$) approximates any element of $\mathcal{R}_T(\mathcal{H}_2)$ to error $\eta$ in $Q = \mathrm{poly}(M_1, T, 1/\eta)$ pulses. Thus at constant or $1/\mathrm{poly}(\log N)$ error with $M_1, M_2, T = \mathrm{poly}(\log N)$ and convex boxes, the easy classes coincide (refining `PCR-3011` Section 2 with explicit constants), whereas achieving $\varepsilon = 2^{-\mathrm{poly}(\log N)}$ cannot be certified by first-order averaging alone. $\square$

### Theorem 4C (Noncommuting Equal-Reachable-Group Pair at Constant Time Cap $3\pi/2$)

Let $\mathcal{H}_1 = \{X_j, Z_j\}_{j=1}^n$ and $\mathcal{H}_2 = \{X_j, Y_j\}_{j=1}^n$ with parallel amplitude boxes $|c_{k}| \le 1$ ($M_1 = M_2 = 2n$, $\|H_k\|_{\mathrm{op}} = 1$). Then $\mathcal{V}_1 \ne \mathcal{V}_2$ (since $Y_j \perp \mathrm{span}\{X_j, Z_j\}$), yet $\mathcal{R}_T(\mathcal{H}_1) = \mathcal{R}_T(\mathcal{H}_2) = \mathrm{SU}(2)^{\otimes n}$ for all $T \ge 3\pi/2$ (independent of $n$). Indeed, every $U_j \in \mathrm{SU}(2)$ admits an exact ZXZ Euler factorization $U_j = e^{-iaZ} e^{-ibX} e^{-icZ}$ with $b \in [0, \pi/2]$ and $a, c \in (-\pi, \pi]$. Whenever $|a| + |c| > \pi$, shifting $(a, c) \mapsto (a - \operatorname{sgn}(a)\pi, c - \operatorname{sgn}(c)\pi)$ multiplies $U_j$ by $(-I)(-I) = +I$ (preserving $\mathrm{SU}(2)$ identically) and enforces $|a'| + |c'| = 2\pi - (|a|+|c|) < \pi$, hence $|a'| + |b| + |c'| \le 3\pi/2$. Running all $n$ qubits in parallel finishes within $T = 3\pi/2$, and $e^{-itY_j} = e^{-i(\pi/4)Z_j} e^{-itX_j} e^{+i(\pi/4)Z_j}$ converts pulses between $\mathcal{H}_1$ and $\mathcal{H}_2$ in exactly $3$ pulses (so both libraries agree to all precisions $\log(1/\varepsilon)$). In stark contrast, the equal-DLA pair of Theorems 1B and 2C shares $(G = \mathrm{SU}(2)^{\otimes n}, d = 3n, M = 2)$, with Theorem 2C satisfying the exact unit-norm bound $\|H_k\|_{\mathrm{op}} = 1$ (strictly tighter than Theorem 1B's $\|H_2\|_{\mathrm{op}} < 2$), yet separates control time exponentially ($\Omega(n 2^n)$ vs $O(n^5)$ certified / $\Theta(n^2)$ live). $\square$
