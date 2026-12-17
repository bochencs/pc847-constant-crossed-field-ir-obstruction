# Uncancelled Two-Loop Infrared Divergence of the Feynman-Gauge Tree-Shell 1PI Electron Mass Operator in a Constant Crossed Field

**PC-847 · High-energy physics (strong-field quantum electrodynamics)**

We disprove PC-847 under the first alternative of clause 2. The finite photon-mass limit fails at two loops at fixed positive $\chi$.

**Theorem.** Let $r = \mu_\gamma / m > 0$ denote the dimensionless photon-mass regulator in Feynman gauge ($\xi = 1$), and let $\mathcal{M}(\chi; \mu_\gamma) = \frac{1}{2}\operatorname{Tr}[(\slashed{p} + m) M(p; F, \mu_\gamma)]|_{p^2 = m^2} = m^2 \sum_{L=1}^∞ \alpha^L f_L(\chi; \mu_\gamma)$ denote the UV-renormalized spin-averaged tree-shell 1PI Dirac mass operator in a constant crossed field at fixed renormalized $e F_{\mu\nu}$ with zero-field ($F = 0$) on-shell QED counterterms at the same $\mu_\gamma > 0$. For every fixed $0 < \chi < ∞$,

$$\lim_{r \downarrow 0} \frac{f_2(\chi; r m)}{\ln(1 / r)} = -\frac{2}{\pi}\, f_1(\chi; 0).$$

The Airy integral in the proof gives $\operatorname{Im} f_1(\chi;0)<0$ for every fixed finite $\chi>0$. Independently, at the explicit finite witness $\chi = 10^8$, elementary integral bounds prove $\operatorname{Re}\big(\pi e^{i\pi/3} \chi^{-2/3} f_1(10^8; 0)\big) > \frac{1}{2} > 0$, so $f_1(10^8; 0) \neq 0$ and $\lim_{\mu_\gamma \to 0^+} f_2(10^8; \mu_\gamma)$ fails to exist in $\mathbb{C}$.

## What PC-847 fixes

The following are verbatim excerpts from [PC-847, accepted proposal 16](https://github.com/OpenRSI-Foundation/physics-commons/issues/16), Statement, under “Conventions, gauge choice, renormalization, and order of infrared limits” and “Refutation”, first alternative. The excerpts are separate. The first two end immediately before displayed equations.

> All UV counterterms ($\delta m(\mu_\gamma)$, $Z_2(\mu_\gamma)$, $Z_1(\mu_\gamma) = Z_2(\mu_\gamma)$, $Z_3(\mu_\gamma)$) are fixed by **zero-field ($F_{\mu\nu} = 0$) on-shell QED renormalization** at $p^2 = m^2$ and $l^2 = 0$ evaluated at the same photon mass $\mu_\gamma > 0$ (with no additional background-field $Z_2(F)$ external-leg rescaling applied to the 1PI mass operator); explicitly, the vacuum electron wave-function and mass counterterm Lagrangian is written using the **background-covariant derivative $D_\mu$** to preserve background gauge invariance,

> Letting $M(p', p; \mu_\gamma) = (2\pi)^4\delta^{(4)}(p' - p)\,M(p; F, \mu_\gamma)$ denote this UV-renormalized Feynman-gauge 1PI Dirac mass operator at fixed renormalized $eF$ and nonzero $\mu_\gamma > 0$, and projecting onto free on-shell Dirac spinors $u_{p,s}$ ($(\slashed{p} - m)u_{p,s} = 0$, normalized by $\bar{u}_{p,s}u_{p,s'} = 2m\,\delta_{ss'}$), define the spin-averaged tree-shell ($p^2 = m^2$) invariant amplitude and dimensionless $L$-loop 1PI coefficients **at nonzero $\mu_\gamma > 0$**:

> At each fixed loop order $L$, the target prescription takes **first the infrared limit $\mu_\gamma \to 0^+$ at fixed finite $\chi > 0$**,

> **Failure of the finite photon-mass limit at fixed $\chi > 0$:** Demonstrate that $\lim_{\mu_\gamma \to 0^+} f_L(\chi; \mu_\gamma)$ fails to exist as a finite complex number at some $L \ge 2$ and $\chi > 0$ (e.g., an uncancelled $\ln(\mu_\gamma/m)$ or stronger IR divergence in the complete Feynman-gauge tree-shell 1PI sum); OR

The projection stays at the free tree shell. The vacuum wave-function condition fixes the positive logarithm. After local UV and mass subtractions the field rainbow already has a negative logarithm before this term is added. No pole shift, external-leg factor or sum over real emissions is implicit in the statement.

## Mechanism and proof

The [proof](PROOF.md) separates the coefficients of $f_1(\chi;0)\log(1/r)$ using the UV-finite grouping (12).

| Contribution | Coefficient | Reason |
|---|---:|---|
| Outer rainbow $\Delta R_*$ | $-3/\pi$ | Spin rotation and the projected trace give $-6/\pi$ per unit of $\log \lvert S\rvert$. The mass cutoff at $r^2\lvert S\rvert^4\sim1$ halves the window. |
| Residual wave and vertex term | $+1/\pi$ | The external wave insertion vanishes. Two vertex insertions and the internal line give $2z-z$ in (4). |
| Crossed $\Delta X_*$ | $0$ | The overlap length is at most the shorter span. The integrated envelope after (15) is finite. |
| Bubble $\mathcal B$ | $0$ | The subtracted integral (20) remains uniformly bounded, including the mass term from the Ward reduction and the Fourier derivative on both axes. |
| **Complete tree-shell 1PI sum** | **$-2/\pi$** | The vacuum conditions at the same photon mass fix the residual term. |

In vacuum a test hard insertion gives $-1/\pi$ over the full $1\le \lvert S\rvert\le r^{-1}$ window. The cubic acceleration phase in a constant crossed field changes both the time scale and the numerator. The mass subtraction sets the actual vacuum hard remainder to zero.

## Independent check at $\chi=1$

[Method A](PROOF.md#method-a-split-length-spin-projection-and-reciprocal-photon-time) integrates the photon time and bounds the two ends of the logarithmic window. [Method B](PROOF.md#method-b-integrate-the-inner-loop-first-and-take-a-mellin-residue) reduces the inner off-shell matrix first. Its Mellin transform has double-pole coefficient $-6c$ in the variable conjugate to $r^2$, hence $-12c=-3/\pi$ per $\log(1/r)$.

The standalone [finite-mass verification](verify_soft_rainbow_convergence.py) integrates (16b), (6) and the smooth counterterm of (22) at 17 masses from $10^{-2}$ to $10^{-18}$. It computes $f_1(1;0)=0.258111576485-1.033913949320i$ separately. Divide the change from $r$ to $r/10$ by $\log 10$ to compare with $-2 f_1(1;0)/\pi$. The old reference used a one-loop value at $10^{-4}$.

| Quantity | Last normalized increment |
|---|---:|
| Subtracted rainbow plus OS, deterministic | $-0.164318861+0.658209991i$ |
| Including sampled crossed and bubble terms | $-0.16431896+0.65821010i$ |
| Massless prediction | $-0.164318933+0.658210063i$ |

The predicted **raw** change per decade is $-0.378358326+1.515584679i$. See the [complete table](PROOF.md#convergence-at-unit-field) and [execution record](outputs/verification_output.txt) for the separate coefficients, quadrature refinement and sampling uncertainty. The estimates are numerical checks. The analytical bounds establish the limit.

## Offline verification

Use Python 3 with NumPy, SciPy and SymPy. The first command is self-contained and requires no Lean installation. The second includes the bounded graphs using eight scrambled Sobol samples of $2^{18}$ points each. The third checks the sign conventions, operator reduction, singular limits, integrals of the majorants and five Lean theorems.

```sh
python3 -I -B verify_soft_rainbow_convergence.py
python3 -I -B integral.py 18 8
python3 -I -B verify_pc847.py
shasum -a 256 -c SHA256SUMS.txt
```

Use `python3 -I -B verify_soft_rainbow_convergence.py --order 32 --pad 6` for the slower refinement run. For the formal checks use Lean 4.35.0 and Mathlib v4.35.0 with built dependencies in `.lake/packages` or set `MATHLIB_CACHE` to a populated Lake build directory containing `packages`. The five Lean results cover three inequalities, the logarithmic window arithmetic and the conditional nonexistence implication. The diagram estimates and the Airy sign argument are in [PROOF.md](PROOF.md).
