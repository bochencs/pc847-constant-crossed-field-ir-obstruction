# Uncancelled Two-Loop Infrared Divergence of the Feynman-Gauge Tree-Shell 1PI Electron Mass Operator in a Constant Crossed Field

**PC-847 · High-energy physics (strong-field quantum electrodynamics)**

We resolve the Primary Open Problem of **PC-847** in the negative (Refutation, Clause 2 — failure of the finite photon-mass limit $\mu_\gamma \to 0^+$ at fixed $\chi > 0$ in the prescribed zero-field on-shell renormalized Feynman-gauge tree-shell 1PI loop expansion):

**Theorem.** Let $r = \mu_\gamma / m > 0$ denote the dimensionless photon-mass regulator in Feynman gauge ($\xi = 1$), and let $\mathcal{M}(\chi; \mu_\gamma) = \frac{1}{2}\operatorname{Tr}[(\slashed{p} + m) M(p; F, \mu_\gamma)]|_{p^2 = m^2} = m^2 \sum_{L=1}^\infty \alpha^L f_L(\chi; \mu_\gamma)$ denote the UV-renormalized spin-averaged tree-shell 1PI Dirac mass operator in a constant crossed field at fixed renormalized $e F_{\mu\nu}$ with zero-field ($F = 0$) on-shell QED counterterms at the same $\mu_\gamma > 0$. For every fixed $0 < \chi < \infty$,

$$\lim_{r \downarrow 0} \frac{f_2(\chi; r m)}{\ln(1 / r)} = -\frac{2}{\pi}\, f_1(\chi; 0).$$

Moreover, at the explicit finite witness $\chi = 10^8$, elementary integral bounds prove $\operatorname{Re}\big(\pi e^{i\pi/3} \chi^{-2/3} f_1(10^8; 0)\big) > \frac{1}{2} > 0$, so $f_1(10^8; 0) \neq 0$ and $\lim_{\mu_\gamma \to 0^+} f_2(10^8; \mu_\gamma)$ fails to exist in $\mathbb{C}$.

## Mechanism and Proof Architecture

[PROOF.md](PROOF.md) establishes the theorem across all two-loop 1PI topologies (one-bubble polarization, rainbow, crossed two-photon, and zero-field on-shell counterterms):

1. **Zero-field wave-function/vertex counterterms ($+f_1(\chi; 0)/\pi$ per $\ln(1/r)$):** On the external tree shell $(\slashed{p} - m) u_{p,s} = 0$, the external wave-function counterterm $\delta Z_2(\mu_\gamma)(\slashed{p} - m)$ vanishes, whereas the two internal vertex counterterms and internal fermion wave-function counterterm leave $(z + Z_R - 2 Z_X) f_1(\chi; r m) = \big(\frac{1}{\pi}\ln(1/r) + O(1)\big) f_1(\chi; 0)$ (Eqs. (4), (12)–(13)).
2. **Accelerated outer soft rainbow ($-3 f_1(\chi; 0)/\pi$ per $\ln(1/r)$):** In vacuum ($F = 0$), a soft outer photon around a hard insertion yields $-\frac{1}{\pi}\ln(1/r)$ over $1 \le |S| \le r^{-1}$ ($\nu = 2$), cancelling $+\frac{1}{\pi}\ln(1/r)$. In a constant crossed field ($\chi > 0$), Lorentz spin rotation $L(t) = 1 + 2 t f + 2 t^2 f^2$ along the outer duration $S = s_1 + s_3$ produces $+2\chi^2 S^2 n \otimes n$ and $-24 c\,\frac{dS}{S} = -\frac{6}{\pi}\frac{dS}{S}$ after integrating against the cubic field phase $e^{-i\chi^2 S^4/(3v)}$ (Eq. (16)), while the fourth-power scaling $v \sim \chi^2 S^4$ ($\nu = 4$) halves the logarithmic duration window under $e^{-i r^2 v}$ to $1 \le |S| \le r^{-1/2}$, contributing $-\frac{6}{\pi}\cdot\frac{1}{2}\ln(1/r) = -\frac{3}{\pi}\ln(1/r)$ in units of $f_1(\chi; 0)$.
3. **Uniform $O(1)$ infrared bounds on the crossed two-photon and polarization-bubble topologies:** Height-variance domination $B \ge \frac{1}{3}\sum_{i=1}^2 x_i(v_i x_i)^3$ (Eqs. (9)–(10), covering backward middle-electron segments in the crossed graph), uniform local UV subtractions (Eqs. (11)–(15)), and transverse Pauli–Villars / $Z_3$-subtracted polarization bounds (Eqs. (17)–(20)) prove $\Delta X_* = O(1)$ and $\mathcal{B} = O(1)$ uniformly as $r \downarrow 0$, leaving the net coefficient $(+\frac{1}{\pi} - \frac{3}{\pi}) f_1(\chi; 0) = -\frac{2}{\pi} f_1(\chi; 0)$.

## Offline Verification

Exact symbolic Clifford-algebra, proper-time characteristic, free-Gaussian rank-one moment, polarization-identity, and rational singular-limit checks, 4 formal theorems in [PC847.lean](PC847.lean) (Lean 4.35.0 with Mathlib `v4.35.0`, standard axioms `[propext, Classical.choice, Quot.sound]` only), and Sobol proper-time quadrature diagnostics:

```sh
python3 -I -B verify_pc847.py
python3 -I -B integral.py 14 4
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_CACHE`, run `lake exe cache get && lake build` before running `verify_pc847.py`.
