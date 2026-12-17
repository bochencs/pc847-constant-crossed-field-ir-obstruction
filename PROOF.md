# A two-loop obstruction for the tree-shell prescription in PC-847

## 1. Result and conventions

Let $r=\mu_\gamma/m$. With the conventions of PC-847, the two-loop Feynman-gauge tree-shell 1PI mass-operator coefficient satisfies
$$
 \boxed{\displaystyle\lim_{r\downarrow0}{f_2(\chi;rm)\over\log(1/r)}
       =-{2\over\pi} f_1(\chi;0) \qquad (0<\chi<∞).}                 \tag{1}
$$
Here the semicolon followed by zero denotes a limit. The Airy argument below gives $\Im f_1(\chi;0)<0$ for every fixed finite $\chi>0$. A separate elementary bound covers the witness $10^8$. Thus the first alternative in clause 2 applies. No high-energy limit of a two-loop amplitude is needed. An important point in (1) is that the outer soft rainbow itself supplies $-3/\pi$ in units of $f_1$. Keeping just the on-shell field renormalization would give $+1/\pi$.

### What PC-847 fixes

The following are verbatim excerpts from [PC-847, accepted proposal 16](https://github.com/OpenRSI-Foundation/physics-commons/issues/16), Statement, under “Conventions, gauge choice, renormalization, and order of infrared limits” and “Refutation”, first alternative. The excerpts are separate. The first two end immediately before displayed equations.

> All UV counterterms ($\delta m(\mu_\gamma)$, $Z_2(\mu_\gamma)$, $Z_1(\mu_\gamma) = Z_2(\mu_\gamma)$, $Z_3(\mu_\gamma)$) are fixed by **zero-field ($F_{\mu\nu} = 0$) on-shell QED renormalization** at $p^2 = m^2$ and $l^2 = 0$ evaluated at the same photon mass $\mu_\gamma > 0$ (with no additional background-field $Z_2(F)$ external-leg rescaling applied to the 1PI mass operator); explicitly, the vacuum electron wave-function and mass counterterm Lagrangian is written using the **background-covariant derivative $D_\mu$** to preserve background gauge invariance,

> Letting $M(p', p; \mu_\gamma) = (2\pi)^4\delta^{(4)}(p' - p)\,M(p; F, \mu_\gamma)$ denote this UV-renormalized Feynman-gauge 1PI Dirac mass operator at fixed renormalized $eF$ and nonzero $\mu_\gamma > 0$, and projecting onto free on-shell Dirac spinors $u_{p,s}$ ($(\slashed{p} - m)u_{p,s} = 0$, normalized by $\bar{u}_{p,s}u_{p,s'} = 2m\,\delta_{ss'}$), define the spin-averaged tree-shell ($p^2 = m^2$) invariant amplitude and dimensionless $L$-loop 1PI coefficients **at nonzero $\mu_\gamma > 0$**:

> At each fixed loop order $L$, the target prescription takes **first the infrared limit $\mu_\gamma \to 0^+$ at fixed finite $\chi > 0$**,

> **Failure of the finite photon-mass limit at fixed $\chi > 0$:** Demonstrate that $\lim_{\mu_\gamma \to 0^+} f_L(\chi; \mu_\gamma)$ fails to exist as a finite complex number at some $L \ge 2$ and $\chi > 0$ (e.g., an uncancelled $\ln(\mu_\gamma/m)$ or stronger IR divergence in the complete Feynman-gauge tree-shell 1PI sum); OR

Thus $p^2=m^2$ enters twice, once in the **vacuum** subtraction conditions and once in the **field** matrix element between free Dirac spinors. A positive photon mass enters both. At $L=2$ there is no shift of the argument by the order-$\alpha$ mass operator. The question is about a specified, gauge- and prescription-dependent 1PI coefficient. Its infrared behavior need not describe an inclusive probability. Soft real-emission contributions in inclusive observables and the derivative and iteration terms from solving a pole equation address different quantities. No cancellation in either quantity is assumed here.

### Conventions

We use $m=1$, dimensionless momenta and Schwinger times, the metric $+---$, $p^2=1$, and $\langle J\rangle=\operatorname{tr}[(1+\not p)J]/2$. In particular $\langle 1\rangle=2$. Factor out $\alpha$ per loop. Write $\Delta$ for subtraction of the value at zero field, keeping the regulator, momentum and spin projection fixed. Use
$$
 n^2=n\cdot a=p\cdot a=0,\quad n\cdot p=1,\quad a^2=-\chi^2,\quad
 P=i\partial+a\phi,\quad\phi=n\cdot X,\quad
 f=n\otimes a-a\otimes n,\quad N=\not n\not a .
$$
Tensors act using the Minkowski inner product. This gauge and choice of axes are available by writing the null field as a null vector wedged with a spacelike vector, normalizing the null vector and adding a multiple of it to the spacelike vector. In the rest frame of $p$ this just uses orthogonal equal electric and magnetic fields. Then
$$
 [P^\mu,P^\nu]=i f^{\mu\nu},\quad K=\not P^2-1=P^2-1+iN,\quad
 E=(1-\phi N/2)\exp[-ipX-i\chi^2\phi^3/6].
$$
Substitution gives $\not P E=E\not p$ and $KE=0$. All open-line products below act on the right on $E$ and are evaluated at $\phi=0$ with the plane wave stripped. This extracts the Ritus matrix. Indeed after loop integration the products are Lorentz contractions of $P,\gamma,f$ and scalars, with no explicit $X$. They commute with $K$ since
$$
 e^{itK}(P,\gamma)e^{-itK}=L(t)(P,\gamma),\qquad
 L(t)=1+2tf+2t^2 f^2, \qquad f^2=\chi^2 n\otimes n.                 \tag{2}
$$
This follows by taking commutators, using $f^3=0$. Both $f$ and the loop measures are invariant under this transformation. At the given conserved transverse and null momenta $K$ is first order in $\phi$ with derivative coefficient $2i$, so the output is $E$ times its matrix at zero. This argument applies at each fixed set of proper times. It also applies with a constant $\not n$ at either end, since $[\not n,N]=0$.

## Integrals and counterterms

Use $S_k=(\not P-\not k-1)^{-1}$ with Feynman prescription, represented by
$-i\int_0^∞ ds\,(\not P-\not k+1)e^{isK_k}$, where $K_k=(\not P-\not k)^2-1$. Photon scalar resolvents have the same $-i$ representation. Below each integrated four-dimensional Gaussian contributes $-i/(16\pi^2)$ times its inverse squared parameter. From $-iM$, with vertices $ie\gamma^\mu$, electron propagator $iS$ and photon numerator $-ig$, the normalized one-loop proper-time prefactor is $c=1/(4\pi)$ and that for the two open-line graphs is $-ic^2$. There is one of each ordering. An insertion of a local matrix $J$ into the one-loop line has prefactor $-ic$ with two electron times. Equivalently the insertion replaces $S_k$ by $S_k J S_k$.

In order along the open line from the left, take three electron times $s_1,s_2,s_3$ between four gamma matrices. Photon times are $v,w$. The shifts of $P$ are minus the rows of $C(k_1,k_2)^t$, and the gamma indices contract in pairs as follows.
$$
 C_R=\begin{pmatrix}1&0\\1&1\\1&0\end{pmatrix}\quad (14)(23),
 \qquad C_X=\begin{pmatrix}1&0\\1&1\\0&1\end{pmatrix}\quad (13)(24).     \tag{3}
$$
These follow by moving the photon plane waves through the electron resolvents. Write $D_i=\sum_j s_j C_{ji}$ for durations, $b=s_2$, $G=C^t\operatorname{diag}(s_j)C+\operatorname{diag}(v,w)$, $U=\det G$, $x=G^{-1}D$, $d=Cx$, $q=1-d$. In one loop take $C=(1),D=s,G=U=s+v,x=s/(s+v)$. In prose on estimates lengths mean moduli on the ray $\rho\mathbb R_+$, $\rho=e^{-i\pi/6}$. Polynomial formulas use the complex times themselves.

One convenient temporary UV regulator multiplies each open photon time by $R_\Lambda(v)=1-\exp(-i\Lambda^2 v)$, or a fixed power thereof. This is a difference of massive Feynman propagators and leaves the electron Ward identity intact. In the polarization graph one may first renormalize the closed loop and use the convergent field difference below. The estimates justify removal of the open-photon cutoff. The vacuum mass condition removes the entire field-independent spin average including all products of lower counterterms. The covariant external wave counterterm has zero projection. In particular the open two-photon contribution is exactly
$$
 \Delta(R+X+\operatorname{Ins}[-A-z(\not P-\not k-1)])+
 2z\, f_1(\chi;r),                                                     \tag{4}
$$
where $R,X$ denote the raw projected graphs, $A$ is the scalar vacuum one-loop self-energy eigenvalue at $\not p=1$ and $z=\delta Z_2^{(1)}/\alpha=\delta Z_1^{(1)}/\alpha$ is its derivative. The insertion argument uses the outer photon momentum $k$. The internal wave insertion collapses to $-z f_1$. This is also the expansion of the vacuum field normalization times the bare inverse kernel at fixed $eF$. Photon field renormalization occurs in the subtracted vacuum polarization. Its one-loop counterterm has only massive electron lines. No rescaling of $eF$, pole iteration or reducible graph occurs.

For explicit formulas let $h=s+v,\ x=s/h,\ Q=1-x,\ l=x^2+r^2 Q$. With the UV factor understood in $A,z$,
$$
 \begin{split}
 A&=c\int {dh\over h}dx\, (2+2x)e^{-ihl},\\
 z&=c\int {dh\over h}dx\,e^{-ihl}
 [-2Q+ 2ihxQ(2+2x)] .                                               \tag{5}
 \end{split}
$$
All fraction integrals here are from 0 to 1. Indeed at vacuum eigenvalue $y$ the numerator is $4-2Q y$ and the phase adds $ihxQ(y^2-1)$. This proves (5) including the sign. An exact one-loop integral is
$$
 f_1(\chi;r)={1\over\pi}\int dx {dh\over h} e^{-ihl}
 \left\{[1+x+C(x)\chi^2 s^2]e^{-i\chi^2 x Q^2s^3/3}-(1+x)\right\},
 \qquad C(x)=2Q(3-2x)/3 .                                             \tag{6}
$$
For a derivation, $e^{isK_k}$ translates the residual wave by $-2s(1-nk)$ and supplies $1-sN$. For $\phi=0$ the phase including the photon, apart from $-ir^2v$, is
$ih k^2-2is p k+2i(1-nk)s^2 k a-4i\chi^2(nk)(1-nk)^2s^3/3$.
The component conjugate to $nk$ fixes $nk=x$ by Fourier integration. The transverse stationary shift is $-Qxs a$. Differentiating the Fourier delta for the remaining longitudinal component adds $\chi^2s^2 xQ(2-3x)n/3$ to $xp-Qxs a$. The residual $\phi$ derivative in $\not P$ adds $n(2s k a-2\chi^2xQs^2)$ of zero mean, and $\not n N=0$. Thus trace
$\gamma^\mu(1+Q\not p+Qxs\not a-\chi^2s^2 xQ(2-3x)\not n/3)(1-sN)\gamma_\mu(1+sQN)$.
The Clifford relation gives $4[1+x+C(x)\chi^2s^2]$. Completing the square gives (6).

For $r=0$ the $C$ term divided by $\chi^{2/3}$ has integrable majorant a constant times $C(x)x^{-2/3}Q^{-4/3}$ after scaling $s$ by $(\chi^2 xQ^2)^{-1/3}$. The subtracted constant term costs at most a constant times $\int_0^1[1+\log(1+\chi^2/x^2)]dx$ by bounding the exponential difference by $\min(1,\chi^2xQ^2 |s|^3/3)$ and using $e^{-x|s|/2}$. These estimates also give continuity at $r=0$ by domination. Consequently
$$
 \lim_{\chi\to∞}\chi^{-2/3} f_1(\chi;0)=
 {\rho^2\over\pi}\int_0^∞ y e^{-y^3/3}dy
 \int_0^1 C(x)x^{-2/3}Q^{-4/3}dx\ne0.                               \tag{7}
$$
Both real integrals are strictly positive. This nonvanishing argument is independent of prior asymptotic calculations.

## Exact reduction of the two open-line graphs

Here are two equivalent ways of specifying the polynomial numerator, useful for bounding it in different regions. Both include all longitudinal and contact terms.

* In the direct translation formula start at $\phi=0$. For a segment shifted by $k$ the residual generator on $E$ with its scalar exponential stripped is
$$
 K_k=2i(1-nk)\partial_\phi+k^2-2pk-2ka\phi-\chi^2(nk)\phi^2+iN.
$$
Integrate its scalar potential along the translation and multiply the spin factor $1-s_jN$. Before each segment one may generate the numerator by inserting $\exp[-2iJ_j\cdot(P-k)]$ and applying $1+(i/2)\gamma\cdot\partial_{J_j}$ at zero. This translates by $2nJ_j$ and integrates $-2iJ_j\cdot(p+a\phi+n\chi^2\phi^2/2-k)$ along the unit translation parameter. End with $1-\phi N/2$. Keep the gamma matrices in their original order. All scalar phases here include the $i$ multiplying the segment potential. Integrate the components $k_{i+}$ in the decomposition $k_i=(nk_i)(p-n/2)+k_{i+}n+k_{i\perp}$ first. They impose $Gx=D-C^t(nJ)$ where $nJ$ is the vector of $nJ_j$. Integrate the transverse Gaussian by completing its square. The determinant factor, with the loop constants already extracted, is $U^{-2}$. Take source derivatives **after** these operations.
### Sign check for the ordered product in (8)

Alternatively commute all unshifted $e^{isK}$ to the right using (2). The time $t$ increases from the left and its origin may be shifted arbitrarily, by conjugating the whole integrated operator in (2). Each vertex is $L(t)\gamma$. In each interval put $k(t)=L(-t)\sum_i C_{ji}k_i$. Use $1+\not P-\not k(t)$ at the start, and the ordered product of $\exp[-2ik(t)\cdot P\,dt]$ along the interval, with the scalar Gaussian $\exp(i\sum G_{ij} k_i k_j-ir^2(v+w))$. This follows by splitting the exponential into infinitesimal factors, or differentiating in its upper endpoint. For sources in the numerator include atoms $J_j$ at the starts and scalar factors $e^{2iJ_j k(t_j)}$. For the resulting vector measure $dH$ (continuous part $k(t)dt$), $H=\int dH$, the ordered product on $E$ at zero is
$$
 (1-(nH)N)\exp\left[-2ipH-2i(Ha)(nH)-{4i\over3}\chi^2(nH)^3
             -2i\int_{t<u} dH(t)\cdot f\,dH(u)\right].                \tag{8}
$$
For two atoms $A$ on the left and $B$ on the right, $[-2iA\cdot P,-2iB\cdot P]=-4iA\cdot fB$ is central. The half commutator in the product formula is therefore $-2iA\cdot fB$. One can check the order without using commutators. In units of $-2i$ the potential of the two consecutive translations integrates to
$$
 (Aa)(nA)+(Ba)(2nA+nB).
$$
Subtract the single-translation value $((A+B)a)(n(A+B))$. The remainder is $(nA)(aB)-(aA)(nB)=A\cdot fB$. Summing over ordered pairs gives exactly the last term of (8). A self-pair vanishes by antisymmetry. This fixes the sign independently of the endpoint calculation. Since $-2iH\cdot P=2H\cdot\partial-2i(Ha)\phi$, the characteristic from zero has $\phi=2\tau nH$ for $0\le\tau\le1$. The potential integrates to $-2i(Ha)nH$. Evaluating $E$ at $2H$ supplies the cubic phase and the spin factor on the far right of the gamma word. All terms beyond the Gaussian and the linear $pH$ are independent of every $k_{i+}$ and at most linear in transverse momenta. Thus this rule uses just Fourier deltas and ordinary Gaussian moments, with no division by any electron null momentum.

For one interval $[0,s]$ without sources, write $x=nk$, $Q=1-x$. Then $H=sk-s^2fk+2s^3f^2k/3$, $nH=sx$, $Ha=ska-\chi^2s^2x$ and $k(t)\cdot f k(u)=2\chi^2x^2(t-u)$. The ordered integral is $-\chi^2s^3x^2/3$. Thus (8) gives precisely $-2is pk+2iQs^2ka-4i\chi^2xQ^2s^3/3$ before the common Gaussian. Also $L(s)\gamma=(1-sN)\gamma(1+sN)$ by (2), so $[L(s)\gamma](1-sxN)=(1-sN)\gamma(1+sQN)$. These are the phase and spin factors used in (6).

An initial atom $J$ adds $J\cdot fH$ to the ordered integral. Applying $(i/2)\partial_J$ to the scalar factors at zero gives, after factoring out their value,
$$
 p-k+a(nH)+n(Ha)+2\chi^2(nH)^2n+fH
 =p-k+n(2ska-2\chi^2xQs^2).
$$
The endpoint spin derivative vanishes after contraction since $\not n [L(s)\gamma_\mu]N=2n_\mu N$ and $\not n N=0$. Thus the numerator also agrees with the direct translation before the Gaussian average in (6).

### Damping on the common ray

At zero sources the field-dependent scalar phase is $-i\chi^2 B$. To see its sign, use the first rule with real positive times. Set $y(0)=0,\ y'=q_j$ on the three consecutive intervals $I_j$ of lengths $s_j$. Write $C_i(t)$ for the indicator of photon $i$ along the line, and $d(t)=\sum C_i(t)x_i$. Then
$$
 A_* =D^tG^{-1}D,\qquad
 B=4\min_{\zeta\in\mathbb R^2}
 \left\{\int [d(t)y^2-2y C(t)\zeta+(C(t)\zeta)^2]dt
                       +v\zeta_1^2+w\zeta_2^2\right\}.                \tag{9}
$$
The full exponential is $\exp[-i(A_*+r^2(v+w)+\chi^2B)]$. Formula (9) is exactly the transverse square completion at $\phi=-2y$. The minimum is continued as a rational function, homogeneous of degree three.

For clarity, $x_i>0$ and $x_i\le D_i/(D_i+v_i)$ with $(v_1,v_2)=(v,w)$, by the two equations $(D_i+v_i)x_i+b x_{3-i}=D_i$ and $b\le\min D_i$. Each photon joins two heights differing by $v_i x_i>0$ because $\int C_i q=v_i x_i$. Consider a horizontal level $y$ avoiding the vertices. Follow all edges crossing this level upwards, reversing negative-$q$ electron edges. Their positive weights are $|q_j|$ or $x_i$. Their transverse numbers are $\operatorname{sgn}(q_j)(y-C_j\zeta)$ or $\zeta_i$, respectively. The weights sum to one and the numbers to $y$ between the external heights. This follows by conservation at each vertex, since the jumps of $C$ add or remove the corresponding photon. Outside this range there are no crossings by positivity (the final height is $s_1+s_2+s_3-A_*>0$, also the positive minimum of $\int(1-Cx)^2dt+\sum v_i x_i^2$). Thus the braces in (9), after changing to height on every edge, integrate the sum of the squared transverse numbers divided by their weights, minus $y^2$. This equals the sum of squared deviations from weight times $y$, divided by weight. In particular
$$
 B\ \ge\ {1\over3}\sum_i x_i(v_i x_i)^3 .                             \tag{10}
$$
Indeed each photon alone contributes at least the centered second moment over its height interval. Zero slopes follow by continuity. This also covers the crossed ordering with a backwards middle electron.

All ray rotations used here can be done on the single common radius at fixed positive ratios. Insert a positive Abel damping on the original times. On the intervening arc the linear and cubic phases have nonpositive real exponents by (9), and the damping decays. At zero the UV regulator, or the subtractions given below, provide an integrable power. One can first restrict ratios away from the boundary and then remove that restriction. Equivalently for the open graphs keep the UV regulator and Abel damping while removing ratio cutoffs on the original ray. The formulas above are polynomial moments times rational coefficients and the small-time bounds below hold there with the exponential majorized by the damping. The Gaussian identities can be read distributionally by Fourier inversion against test functions, with the transverse Fresnel Gaussian evaluated by continuation from positive damping, then differentiated finitely many times. Delta arguments have the nonsingular matrix $G$ at every interior point. The same ray gives decay $e^{-A_*/2-\chi^2B-r^2(v+w)/2}$ in length variables. There is no separate prescription at $nk_i=0$.

## Local subtractions and their uniformity

Here and below uniformity in the infrared regulator means $0<r\le1$. We detail the UV argument since a formal factorization before UV removal could give a wrong logarithm. For inner electron duration $u$, photon time $w$, $h=u+w$, $x=u/h$, use the following local weights with measure $du\,dw$, on $|h|\le1$, and zero elsewhere,
$$
 z_R=-2c(1-x)/h^2,\qquad z_X=-2cx/h^2.                               \tag{11}
$$
Use the same UV factor on $w$. Write $Z_R,Z_X$ for the integrated weights. In $R$ subtract, at the actual split of the outside electron, the local insertion $A+Z_R(\not P-\not k-1)$, using (5) with $s=u=s_2$ for $A$ over its **whole** range. Call the resulting graph $R_*$. In $X$ add $Z_X$ times the contracted one-loop graph at **each** of its two vertices. For each such term $u$ is the sum of the two electron times incident to that vertex inside the shrinking subgraph, and its split is distributed uniformly in $[0,1]$. Call the result $X_*$. With vacuum subtraction, (4) becomes
$$
       \Delta R_*+\Delta X_*+(z+Z_R-2Z_X) f_1(\chi;r).                 \tag{12}
$$
The internal wave insertion collapses by the resolvent identity at every fixed cutoff. Removing the cutoff in the last coefficient gives
$$
 z+Z_R-2Z_X={1\over\pi}\log(1/r)+O(1).                                \tag{13}
$$
Indeed $z-Z_R$ has a subtracted $dh/h$ term bounded after $x$ integration by a constant times $1+|\log x|$ since $l\ge x^2$. Integrating the $ih$ term gives $4c\int x(1-x^2)/l\,dx$. On $[0,1/2]$ replacing $l$ by $x^2+r^2$ costs at most $2\int r^2 x^2/(x^2+r^2)^2 dx=O(r)$, and the other changes are bounded. Also $Z_R-Z_X$ has a finite limit. Its angular weight $-2c(1-2x)$ integrates to zero, and the radial difference of cutoffs at $1-x$ and 1 is bounded by $C|\log(1-x)|$ by integrating the scale derivative of $R_\Lambda$. In fact the limiting radial difference is $\log(1-x)$.

Here are details establishing absolute convergence after the indicated groupings. They will also give majorants for the large-time analysis. Suppress fixed constants, spin matrices of bounded norm, and the common $U^{-2}$ in discussing numerator bounds. On bounded electron times $s_j\le M$ the integrated polynomial has bound
$$
 C(1+M)^k(1+1/\lambda),\qquad \lambda=\lambda_{\min}(G)
                                                                            \tag{14}
$$
with $G$ evaluated on lengths and $k$ some finite integer. To verify it in (8), the entries of $\operatorname{diag}(s)CG^{-1}$ are bounded by an absolute constant. For a row $(1,0)$ use $s_j\le D_1-b$ and $U\ge(D_1-b)(D_2+w)$, for $(0,1)$ interchange indices, and for $(1,1)$ use $U\ge b(D_i+v_i-b)$. Thus differentiated $x$ averaged along any interval stays bounded. More explicitly in (8) collect $-2ipH$ and the quadratic source-free Gaussian. The $+$ integrations fix $x$ affinely as above. A transverse linear coefficient from $H$ or the commutator contains a time integral on its own photon and its image under $G^{-1}$ is bounded by a polynomial in $1+M$, even after source differentiation. This follows by the same row bound, since every occurrence of $x$ in these terms is time-integrated. The sole unaveraged sources are the $J_j k(t_j)$ factors. Their $+$ part has already shifted $x$ and the other components are linear in $x$ and transverse momentum. Hence unbounded inverse entries can occur only in terms of source degree two, pairing two unaveraged sources (the transverse square or a direct $Jx$). They occur at most once through degree three. The endpoint spin factor obeys the same averaged bound. This proves (14).

For small common radius $T=\sum s_j+v+w\le1$ (using lengths), taking $\Delta$ improves (14) to $C(1+T/\lambda)$. In detail, divided by $T$, the normalized times give bounded $x$ and bounded averaged inverse entries. The only $1/T$ terms come from the two-source pairing just described. At order $T^0$ in its multiplying factors all $L$ are identity, the mean momentum is the vacuum one, and $H$ without sources is of order $T$ in its null component. A single source derivative remaining can give the spin term proportional to $N$ with no power of $T$, but that term is odd in the field and has zero scalar projection by reversing both transverse axes. All other field corrections in those factors have a power of $T$ (in the commutator a single derivative still leaves one integration). This proves the improvement including angular boundaries. The same reasoning holds for the local words with up to three numerator factors in the subtractions.

For explicit angular counting write $G$ as the sum of weights on the directions $(1,0),(0,1),(1,1)$. The weights are
$$
 (s_1+s_3+v,w,b)\quad\hbox{or}\quad(s_1+v,s_3+w,b).
$$
Then $U$ is the sum of pair products and $\lambda$ is comparable to the second largest weight. At fixed unit radius two small weights of total size $\delta$ involving $j$ original parameters cost at most $C\delta^j$ per dyadic shell. The determinant and (14) with $\Delta$ cost $\delta^{-3}$. The radial measure including determinant is $dT$ times the angular factor. Cases $j\ge4$ therefore converge. For $R$ with $h=b+w$ small ($j=2$), the singular pairing $1/h$ is absent since only one numerator contains the inner momentum and the other inverse entries are bounded by $C/T$. For $X$ the two $j=3$ cases are the two vertex subgraphs. The following leading-term calculation and remainder bound resolve exactly these exceptions.

Let $T_o$ be the sum of the surviving electron times and the surviving photon time, and $|h|\le T_o/4$. In $R$ the Schur complement after the inner photon is $T_o+u-u^2/h$, since the other photon covers the whole shrinking electron segment in $R$. In $X$ the precise complement is $T_o+b-b^2/h$, since the overlap is just $b$. Thus $U/h$ differs from $T_o$ by at most $|h|$. In the inner limit at fixed outer times one obtains

* in $R$, $c[4-2(1-x)(\not P-\not k)]/h^2$ inserted locally. Indeed the integrated inner shift has mean $x(P-k)$ to order zero by completing the inner square. In the exponential, terms linear in the inner momentum carry $u$ and a single contraction with the numerator gives precisely this mean. Terms involving further pairs carry at least one extra power of $h$. Equivalently this follows by expanding the inner exponential at fixed $P-k$ after rescaling the momentum by $h^{-1/2}$. The displayed term equals the small-$h$ part of the subtracted insertion by (5),(11).
* in $X$, the two inner numerators contract to $i g_{\mu\nu}/(2h)$, and $\gamma^\nu\gamma^\mu\gamma^\rho\gamma_\mu\gamma_\nu=4\gamma^\rho$. The relative prefactor $-ic$ and the split measure $u$ give $2cx/h^2$ multiplying the outer word with vertex $\gamma^\rho$. This cancels (11).

For precision about uniformity, multiply the integrands by $h^2 T_o^2$, including $u$ for the vertex split. At $T_o\le1$ these expressions after $\Delta$ and their first derivatives in $\delta=|h|/T_o$ are bounded. Indeed the normalized inverse matrices have only the Schur denominator $1+\delta t$ ($0\le t\le1$) and a possible $1/\delta$ in the inner-inner entry. Averaged entries cancel the latter, since the associated interval belongs to the shrinking subgraph. A direct pairing with that entry is absent in $R$ and multiplied by $u$ in $X$. The above $T$ improvement cancels the possible $1/T_o$ in $R$ and the split factor cancels it in $X$. This gives the same bounds after differentiation since the canceled factors are monomials and $t$ is independent of $\delta$. The exponentials and mass subtraction in this region have bounded derivatives. Therefore the subtracted expression gains $O(\delta)$, integrable against $d\delta/\delta$. The extra split of the two outer times in $R$ supplies a factor equal to their sum. For the counterterms outside the small-$h$ sectors, when $T_o\le1$ the projected outer difference is bounded after stripping $T_o^{-2}$ in $R$ and is $O(T_o^2)$ in $X$ by (6). The inner integral over $T_o/4\le |h|\le 1$ costs at most $C(1+|\log T_o|)$. These products are integrable with the outer split just described. The mass subtraction for $|h|>1$ has finite absolute integral since $\int_0^1 e^{-x^2|h|/2}dx\le C |h|^{-1/2}$.

These estimates extend to bounded electron times and arbitrary photon times. To see this, truncate photon lengths at 1 for angular counting and extract a factor $v_i^{-2}$ for each length above 1 from $U^{-2}$, using the pair products with bounded electron times (with a polynomial loss in $1+M$). For the exceptional small subgraphs the ratio can be taken as $|h|/\min(1,T_o)$, since inverse entries of the surviving loop are then bounded by $1/T_o$. Exponential derivatives in the inner scale at fixed outer photon time do not differentiate its mass factor. More generally on electron shells $M=\max s_j\ge1$ this argument gives polynomial losses in $1+M$ only, **before** using any scalar damping. In using the small-subgraph difference one may retain the minimum damping along the segment from 0 to $|h|$ by the derivative formula. All these statements follow also by using $G^{-1}_{11}=1/(T_o+b-b^2/h)$ in $X$, replacing $b$ by $u$ in $R$, $G^{-1}_{12}=-(b/h)G^{-1}_{11}$ and $G^{-1}_{22}=1/h+(b/h)^2 G^{-1}_{11}$ with the shrinking loop labeled 2. Thus the subtractions give genuine joint integrals, including the regions where a photon time alone is large.

## Large times and extraction of the logarithm

We analyze the field and vacuum parts separately when the electron lengths are large. The local products are grouped with their graphs for $|h|\le1$ at the shrinking subgraph, with an immaterial bounded transition region. For $R$ the mass insertion with $|h|>1$ is a separate product, with outer duration $s_1+s_3$ and the same outside split. Use $\nu=4$ in a fixed nonzero field and $\nu=2$ in vacuum. For a long photon duration $D_i$ the effective photon time scale is $D_i^\nu$. More explicitly set
$$
 H_i=1+D_i,\qquad E_i=H_i^\nu/(D_i+v_i).
$$
The following estimates apply outside bounded electron times. Constants may depend on the fixed field.

1. Put $a_0=\max D_i$, $a_1=\min D_i$. If the Schwinger length of the photon spanning duration $a_0$ is below $a_0$, then $A_*\ge a_0^2/(a_0+v_{\rm long})\ge a_0/2$ by the quadratic variational formula for $D^tG^{-1}D$ (complete the square and test along one coordinate). If $a_1\ge a_0/2$ the same exponential suppression holds when the Schwinger length of the photon spanning $a_1$ is below $a_1$. In these regions polynomial estimates above suffice, summably in $a_0$. For a shrinking subgraph with $|h|\le1$ the surviving duration changes by at most 1 along the subtraction, so this exponential estimate persists for large $a_0$.
2. In the rest, $G$ has determinant comparable to $\prod (D_i+v_i)$, since $b^2/[(D_1+v)(D_2+w)]\le1/2$. Whenever $D_i\ge1$, $E_i$ is bounded by a fixed polynomial in $1+A_*+\chi^2B$. In vacuum this follows from the variational bound. In field, for $v_i<D_i$ use $A_*\ge D_i/2$. Otherwise, if $D_i-bx_{3-i}\ge D_i/2$, apply (10) with $x_i\ge D_i/[2(D_i+v_i)]$. In the other case $A_*\ge b x_{3-i}>D_i/2$. For $D_i<1$ and $D_i+v_i\ge1$ the claim is immediate.
3. When $D_i+v_i\ge1$ for both, the numerator is bounded by
$$
             C\prod H_i^{\nu-2}\ (1+E_1+E_2)^k .                     \tag{15}
$$
Here is an explicit scaling proof. Choose the time origin at the start of the overlap, common to the closures of both photon intervals. On each respective interval $|t|\le D_i$. In field put
$$
 k_i=H_i^{-3}\xi_i(p-n/2)+H_i^{-1}\eta_i n+H_i^{-2}\kappa_{i\perp}.
$$
In vacuum scale all components by $H_i^{-1}$. In either case $L(-t)k_i$ has polynomial coefficients $O(1/H_i)$ in these variables. Thus all time integrals and direct source couplings in (8) have bounded coefficients. The vertex pair gives at most $C H_i^{\nu-2}$ since the contraction contains just $L(\pm D_i)$. The Fourier delta matrix in the scaled variables is $G_{ij}/(H_i H_j^{\nu-1})$, with bounded off-diagonals, diagonal $1/E_i$ and determinant comparable to $1/(E_1 E_2)$. The transverse matrix has entries $G_{ij}/(H_i H_j)^{\nu/2}$ and the same determinant. Their inverses are polynomially bounded in the $E_i$. Solving the affine constraints and completing the transverse Gaussian proves (15), also for all the required source derivatives. No transverse or longitudinal pole has been discarded.
4. If the short total $h=D_{\rm short}+v_{\rm short}<1$ and the long duration is large, apply (15) to the long photon only. After extracting $h^{-2}$ with its split convention as above, the **subtracted** numerator bound is $C |h| H_{\rm long}^{\nu-2}(1+E_{\rm long})^k$. Indeed scale only the long momentum, fix the origin at the start of the overlap and use the preceding Schur formula. The off-diagonal entries of the two scaled matrices are multiples of $b$ with bounded coefficients and their ratios to $h$ are bounded. The time integrals in (8) over the short interval have a factor $h$ for each short momentum, and the direct inner pairing is handled exactly as in the small-subgraph proof. Derivatives in $|h|$ at fixed split and fixed outside times preserve the bounds, since derivatives of $L(-t)k_{\rm long}$ are $O(1/H_{\rm long})$ or smaller and moving interval endpoints differentiate only polynomials and integrals of such factors. For the scale in this argument one can keep $H_{\rm long}$ at its outer value plus 1 throughout the interpolation. The surviving $E$ is comparable along it. Thus the leading local cancellation gains the stated power by the fundamental theorem of calculus. This gives an integrable short measure $O(d|h|)$.

The polynomials in $E_i$ can be absorbed in the damping, leaving $C\exp[-c_0\sum E_i^{1/4}]$ for totals above 1 with some $c_0>0$. Integration in each photon length then costs at most $C/H_i^2$ including the vertex bound, by changing to $E_i$. For a long duration one can retain an additional $\exp[-c_1(r^2 H_i^\nu)^{1/5}]$ by splitting at $E_i=(r^2 H_i^\nu)^{4/5}$, using $v_i\ge D_i$ (or absorbing the exceptional case in the exponential in $D_i$). This argument also gives a common integrable majorant in the variable $v_i/D_i^\nu$ for long lengths with $v_i\ge D_i$, proportional to $z^{-2}e^{-c_2 z^{-1/4}}$ at $z=v_i/D_i^\nu$. For the short unit subgraph its $d|h|$ bound suffices.

In $X$ the measure in electron lengths is $dD_1\,dD_2\,db$ with $0<b<\min D_i$. Hence for large lengths the total is bounded by an integral of $\min(D_1,D_2)/[(1+D_1)^2(1+D_2)^2]$, which converges by doing the larger integral first. The unit subgraphs give an integrable $dD_{\rm long}/(1+D_{\rm long})^2$. In $R$ let $S=D_1$, $u=D_2$, and split $s_1+s_3=S-u$ uniformly. The measure is $(S-u)dS\,du$ times the split fraction differential. There is now at most $dS/S$ times a finite inner measure, with tail in $u\ge B_0\ge1$ bounded by $C/(1+B_0)$. These bounds are independent of $r$. They include simultaneous soft limits and light-cone endpoints. The independent outer mass-insertion product obeys the same outer estimates, by (8) with a local insertion and the integrable vacuum mass weight for $|h|>1$.

## Two derivations of the outer soft logarithm

### Method A. Split length, spin projection and reciprocal photon time

Keep the inner variables fixed in the interior and $v/|S|^\nu$ fixed on its ray. Take $|S|\to∞$ and $r^2 |S|^\nu\to0$. In (8) the scaled long momentum at either numerator goes to zero. In field the integral of $L(-t)k_1$ over the long interval has only an $n$ component to leading order. In fact its transverse components are $O(1/|S|)$ and its null projection is $O(1/|S|^2)$, with these estimates holding for all partial intervals. Its contraction with $f$ vanishes to leading order. Its surviving linear exponential involves only $nP=1$. The off-diagonal scaled loop entries vanish. These coefficient limits commute with all finite moment operations since the limiting Fourier and transverse matrices are invertible. The resulting long scalar Gaussian has exactly the leading one-loop phase $-i\chi^2 S^4/(3v)$ by (6) or (9). In vacuum $L=1$ and $P=p$ on the plane wave, yielding $-i S^2/v$. In both cases $U$ factors to leading order as $v(u+w)$. The hard block is exactly its one-loop operator on $E$ with the local subtractions, since its center is at the chosen origin.

In field the outer gamma contraction divided by $S^2$ tends to $2\chi^2 n\otimes n$ by (2). Thus on the Ritus spin space the hard matrix $J$ occurs as
$$
 \langle\not n(1+\not p)J(1+\not p)\not n\rangle=4\langle J\rangle .
$$
This step uses $\not n E=E\not n$ before moving the two outer numerators onto the Ritus space. In vacuum use $\gamma^\mu$ and $\gamma_\mu$ instead for the same factor 4, since $(1+\not p)\gamma^\mu(1+\not p)=2p^\mu(1+\not p)$. The wave subtraction vanishes in both projections. The mass term subtracts the vacuum value of the hard loop, including the separately integrated $|h|>1$ part. Consequently the vacuum coefficient vanishes and the field hard coefficient is $f_1(\chi;0)$. For the separate product $S$ denotes the outside sum alone, which gives the same logarithmic measure.

Set $s=|S|$, $S=\rho s$, $v=\rho V$, $a_\chi=\chi^2/3$. The extra electron resolvent supplies $-i$, the outer Gaussian and coupling give $c=1/(4\pi)$, and there is one nested ordering. At fixed $u$ the change from $s_1,s_3$ to $S$ and the split has Jacobian $S-u$, asymptotic to $S$. The split fraction integrates to one. In the cyclic trace with $R_p=1+\not p$, $R_p\not n R_p=2R_p$ twice gives $R_p\not n R_p\not n R_p=4R_p$. The relative vertex rotation has quadratic coefficient $+2 f^2$ for either orientation. These are distinct factors of 4 and $2\chi^2 S^2$. With the hard matrix element factored out, the homogeneous outer integral is
$$
 (-ic)\,S\,dS\,(2\chi^2 S^2)\,4
 \int_{\rho\mathbb R_+}{dv\over v^2}\,
 e^{-i\chi^2 S^4/(3v)-ir^2v}
 =-24c\,{ds\over s}\,\Psi(a_\chi r^2s^4),                              \tag{16}
$$
$$
 \Psi(z)=\int_0^∞ e^{-y-i\rho z/y}\,dy,\qquad y={a_\chi s^4\over V}.
$$
Indeed $\rho^3=-i$ and at $r=0$ the reciprocal-time integral is $1/(\rho a_\chi s^4)=3/(i\chi^2S^4)$. Equivalently set $1/v=\xi^3$ on the reciprocal ray. The measure with limits reversed is **$3\xi^2d\xi$**, so integrating the cubic exponential gives the same factor. The phase product is $(-i)/i=-1$. Thus the density per $d\log s$ is $-24c=-6/\pi$, before the window length is applied.

**Why precisely half a logarithm.** The contributing photon time scales as $V\sim a_\chi s^4$. The real mass damping is $e^{-r^2V/2}$. For $0<z\le1$, $|\Psi(z)-1|\le C\sqrt z$ by $|1-e^{-i\rho z/y}|\le C(z/y)^{1/2}$. For $z\ge1$, $y/2+z/(2y)\ge\sqrt z$ gives $|\Psi(z)|\le 2e^{-\sqrt z}$. Consequently the replacement by a step at $z=1$ costs a bounded integral against $dz/(4z)$. Shifting the endpoint by the fixed factor $a_\chi^{-1/4}$ also costs $O_\chi(1)$. Hence
$$
 \int_1^∞\Psi(a_\chi r^2s^4){ds\over s}
 =\int_1^{r^{-1/2}}{ds\over s}+O_\chi(1)
 ={1\over2}\log(1/r)+O_\chi(1).
$$
The window is exact at logarithmic order. The regulated integrand has a smooth transition.

**Control of the replacement by the soft integrand.** For (1) alone, put $s=r^{-\tau}$ above 1. After division by $\log(1/r)$ the measure is $d\tau$. The majorants after (15) and the uniform inner tail allow the fixed-parameter limit for $0<\tau<2/\nu$. For $\tau>2/\nu$ the retained mass damping gives zero in the limit and an integrable majorant for $r<e^{-1}$. This applies to both field and vacuum and to the separate local product.

One can also bound the error before dividing by the logarithm. Here are details to separate the endpoint estimate from pointwise convergence. Keep the outer mass exponential exact. At fixed large $s$, truncate $V/s^\nu$ and $|h|=|u+w|$ to $[1/M,M]$ with $M>2$. The error per $d\log s$ is $O(M^{-1/4})$ plus exponentially small long-duration sectors. For the outer variable use the $z^{-2}\exp(-c_2 z^{-1/4})$ envelope above. For small $h$ use the subtracted $d|h|$ bound. For $|h|>M$ first remove $|u|>M^{1/4}$ by the inner tail estimate. Otherwise $|w|\ge M/2$ for large $M$ and the integrated cost is at most
$$
 C\int_0^{M^{1/4}}(1+b)^{\nu-2}db\int_{M/2}^∞{dW\over W^2}
 =O(M^{-1/4}).
$$
The separate mass weight costs $O(M^{-1/2})$. These bounds hold for the limiting hard block too.

On the retained set the error from the large-$s$ expansion is at most $C M^k/s$ for some fixed $k$ when $s>2M$. To see the uniformity, use the scaled variables in (15) with scale $s$ for the long photon and unscaled short variables. In the two matrices the product of diagonal entries is bounded below by a constant times $M^{-2}$ and the determinant by half this product, by the Schur estimate. This holds along $0\le 1/s'\le1/s$ with fixed scaled photon time, inner times and split. All entries and their first derivatives in $1/s'$ are polynomials with coefficients bounded by powers of $M$ (the long interval endpoints occur divided by $s'$). The inverse matrices, finitely many moments, phases and their derivatives therefore have polynomial bounds. The phase exponentials have modulus at most one. The short denominators are controlled by $|h|\ge1/M$, and the integration volume costs only another power of $M$. The separate insertion uses the one-dimensional version of the same estimate. Taking $M=s^\epsilon$ with $0<\epsilon<1/(k+1)$ gives an integrable error. This argument can be made at the actual inner mass, since its exponential is independent of $s'$ and bounded by one. The resulting hard factor is $f_1(\chi;r)$, with the entire vacuum mass subtraction included. Its difference from $f_1(\chi;0)$ is $O(r^{1/4})$ by the same inner tail with $M=1/r$ and $|1-e^{-ir^2w}|\le C r$ below it. This rate also suffices in (13).

**Vacuum comparison and the role of the prescription.** For a test hard insertion in vacuum the linear proper-time phase gives $S^2/v$ after the Gaussian. There is no quadratic vertex rotation. The integral $1/(i S^2)$ times $(-ic)4S\,dS$ gives $-4c\,ds/s$. Now $V\sim s^2$, so the upper scale is $r^{-1}$ and the coefficient is $-1/\pi$. This would cancel the $+1/\pi$ wave term for the same insertion. In the actual vacuum graph the on-shell mass subtraction has already set the projected hard remainder to zero. At fixed $\chi>0$ the acceleration phase is cubic in electron time at fixed fraction, giving $\chi^2 S^4/(3v)$ at small fraction. The spin weight and the window both change. Neither change occurs in the OS subtraction fixed at $F=0$.

Thus in the UV-finite grouping (12), **before** the residual wave and vertex term, $\Delta R_*$ alone supplies $(-6/\pi)(1/2) f_1(\chi;0)\log(1/r)$. The crossed and bubble terms are bounded. An unregulated raw diagram would still contain UV divergences. The coefficient just obtained refers to its locally subtracted field difference. The external wave insertion vanishes, whereas two vertices and one internal line give $(2-1)z$ in (4). With the local terms restored the logarithmic part of (13) is $+4c=+1/\pi$. Adding gives
$$
 f_2(\chi;rm)=\left(-{3\over\pi}+{1\over\pi}\right) f_1(\chi;0)
             \log{m\over\mu_\gamma}+O_\chi(1).
$$
In particular removing the positive logarithm would leave a larger divergence wherever $f_1$ is nonzero. This explains why the tree-shell failure cannot be attributed solely to the vacuum counterterm.

### Method B. Integrate the inner loop first and take a Mellin residue

This calculation starts with the unprojected inner loop at fixed outer momentum. It uses neither a relative rotation of the two outer vertices nor the value of the reciprocal-time integral in (16). We give the finite-mass formula as well, so the numerical test can be run without inserting a predicted coefficient.

**Inner operator.** In this subsection use $B=\not P-\not k$, $D=B^2$, $U=1+B$, $q=n\cdot(P-k)$, $A_N=\{B,N\}/2$. Write $b=s_2$, $d=s_1+s_3$, $h=b+w$, $x=b/h$, $y=1-x$, $t=by$, $z=x/y$ and
$$
 K_b={4\over3}y(3-2x)\chi^2 b^2,\qquad
 \kappa={\chi^2 x y^2 b^3\over3}={\chi^2 z t^3\over3}.
$$
The inner matrix, apart from $c\,dx\,dh/h$, is
$$
 [4-2yB+K_b q\not n+4tN-2(2-x)t A_N]\,
 e^{-ixb-ir^2w-i\kappa q^2+it(D-1)}.                                \tag{16a}
$$
On an eigenfunction of the shifted Dirac operator with eigenmomentum $p'$, take $n'=n/q$, $a'=qa-n(a\cdot p')$ so $n'p'=1$, $a'p'=0$, $N'=N$, $-(a')^2=q^2\chi^2$. In the one-loop square completion preceding (6), the free exponent becomes $-ixb+iby(p'^2-1)$ by $b(p'^2-1)-b^2p'^2/h$. The field exponent uses $q^2\chi^2$. Before spin projection the Clifford word is
$$
 \gamma^\mu[1+y\not p'+yx b\not a'-
 q^2\chi^2 b^2xy(2-3x)\not n'/3](1-bN)\gamma_\mu(1+byN).
$$
Use $\gamma^\mu\Gamma_{[j]}\gamma_\mu=(-1)^j(4-2j)\Gamma_{[j]}$ for a grade-$j$ blade and $\not p'N-\not a'=\{\not p',N\}/2$. The scalar and vector give $4-2y\not p'+K_b q^2\not n'$. The tensor and axial terms give $4tN-2(2-x)t\{\not p',N\}/2$. For the symbolic check on normalized axes one can set $p'=p+M n$ with arbitrary $M$, so $p'^2=1+2M$. Lifting back gives (16a). In this lifting $\not n$ and $N$ commute with the spin factor of the shifted eigenfunction. The expression is polynomial at $q=0$.

**Both outside propagators.** The bracket commutes with $D$ since $[D,N]=[D,\not n]=0$. The split therefore gives $d\,dd$. Multiply the bracket on both sides by $U$. Use $U\not n U=(1-D)\not n+2qU$, $[B,A_N]=0$ and $2BA_N=DN+BNB$. The coefficients and outer traces, stripping the common outer exponential and determinant, are

| matrix | coefficient in the sandwich | projected outer trace |
|---|---|---|
| $1$ | $4+4xD+2q^2K_b$ | $8$ |
| $B$ | $8-2y(1+D)+2q^2K_b$ | $P_*-8-4\kappa q/G$ |
| $\not n$ | $qK_b(1-D)$ | $-4$ |
| $A_N$ | $t[8-2(2-x)(1+D)]$ | $-4\chi^2 q T(q+1)$ |
| $BNB$ | $2xt$ | $16\chi^2 q^2 T$ |
| $N$ | $t[4-2(2-x)D]$ | $0$ |

Here $T=d+t$, $G=T+v$, $u=T/G$, $q=1-u$ after Fourier integration and $P_*=4[1+u+C(u)\chi^2T^2]$. For a direct trace recipe insert the indicated word before the outer evolution in the direct rule above (8), using one source per $B$ with zero time between them. For example the trace of $1$ is $\langle\gamma^\mu(1-TN)\gamma_\mu(1+TqN)\rangle=8$. The trace of $B$ follows by subtracting this from (6) and applying $(i/2G)\partial_{nk}$ to $e^{-i\kappa q^2}$ in the longitudinal term of coefficient $+4$ from $-k_+\not n$. For the $A_N$ and $BNB$ rows set $R=q\not p+\ell\gamma^1+j\gamma^2+k'\not n$. Applying the same trace map $W\mapsto\langle\gamma^\mu W(1-TN)\gamma_\mu(1+TqN)\rangle$ to $(RN+NR)/2$ and $RNR$ gives the displayed entries independent of $\ell,j,k'$. Indeed any longitudinal component next to $N$ vanishes since $\not n N=N\not n=0$. The remaining components commute with one another, so their symmetric Gaussian contractions are included by averaging the resulting polynomial, here constant. A derivative of the endpoint spin factor would also insert $\not n$ next to $N$. The table is for unit coefficients. The derivative acting on $2q^2K_b$ in the $B$ row adds $(+4)(i/2G)(-4qK_b)=-8i qK_b/G$. This term is independent of the derivative in the bubble below.

All dependence on $D-1$ in the sandwich is linear. Use $(D-1)e^{id(D-1)}=-i\partial_d e^{id(D-1)}$ and integrate by parts against $d\,dd$ at fixed $b,w,v$. This replaces $D$ by $1+i/d$ in the table. The boundary at zero vanishes by the split length and at the far end by the regulated damping. Perform this operation with the UV regulator in place. A check **before** this step is to write the trace as $H_0+(D-1)H_1$ and the scalar exponential as $e^{i\Phi}$. The original numerator is $H_0+H_1\partial_d\Phi-i(\partial_d H_1-2H_1/G)$. The exact checker compares this expression, including the derivative of the determinant, against the direct source words with arbitrary $d$ on several rational families.

**Finite-mass integral used in the test.** Define $A=4(1+x)$, $J=A+2q^2K_b$, $V=1/G=u/T$, $E_b=e^{-i\kappa q^2}$ and $E_m=e^{-it(z+r^2/x)}$. Including the split length, the table simplifies to
$$
\begin{aligned}
 H={}&[(T-t)J-2iy](P_*-4\kappa qV)+4iA+4iqK_b-8i(T-t)qK_b V\\
 &-16\chi^2 q u T(T-t)t x+8i\chi^2 q(q+1)Tt(2-x),\\
 H_c={}&A(TP_*+4i)-2iyP_* .
\end{aligned}
$$
In the raw graph change $d$ to $T=d+t$. In the two local terms use $T=d$. Their respective weights are $-A(TP_*+4i)E_m$ from $U^2$ and $+2iyP_*e^{-ih}$ from $U(B-1)U=(D-1)U$, using the smooth UV convention of (22). Since $dh/h=dt/t$ and $dT\,dv/G^2=dT\,du/T$ with limits ordered, the exact result is
$$
\begin{aligned}
 \Delta R_*={}&-ic^2\Delta\int_{\rho\mathbb R_+}{dT\over T}\int_0^1 du\,
 e^{-iT[u+r^2q/u]-i\chi^2 T^3u q^2/3}\int_0^1 dx\\
 &\quad\times\left[
 \int_0^T{dt\over t}E_m(E_b H-H_c)
 -H_c\int_T^{\rho∞}{dt\over t}E_m+2iyP_*\log(x^2+yr^2)\right].       \tag{16b}
\end{aligned}
$$
Indeed the last term integrates $2iyP_*(e^{-ih}-E_m)$ over the entire inner ray. Since $E_m=e^{-ih(x^2+yr^2)}$, the sign of the logarithm follows by differentiation in $x^2+yr^2$. At $t=0$, $E_b H=H_c$. Group before removing the cutoff and take the field difference at the common UV end. This change of variables does not modify the photon cutoff, which depends on $v,w$ alone.

The script evaluates (16b) by cumulative Gauss–Legendre integration in $\log|t|$ on the same panels as $\log|T|$. It expands $E_b H-H_c$ in $TP_*,P_*,1,u/T,T,T^2$. The inner $x$ integration needs the moments of $1,x,z,z^2$ against $E_m E_b\,dx$ and $1,x$ against $E_m\,dx$ because $zx=z-x$, $zy=x$, $K_b=4\chi^2t^2(3+z)/3$. This is the function `columns`, checked symbolically against the unsimplified table. An antiderivative of each panel's Legendre interpolant gives all partial integrals on that panel. For $q>0.8$ only the integrated bracket is interpolated in $q$. The outer exponential is evaluated directly on a grid in $\log u$. The finite-mass calculation uses the full $Z(r)$ of (22) and independently integrates (6), including its vacuum subtraction.

**Residue with the electron time integrated first.** For fixed inner data, the only $T^3$ term surviving as $u\to0$ is $TP_*J$. Its coefficient is $8\chi^2[4(1+x)+2K_b]$. Subtracting the local $8\chi^2 A$ with its own exponential gives exactly $8\chi^2 f_1(\chi;0)$ after the inner integration and one factor of $c$. In vacuum $P_*$ stays bounded and the possible leading $T$ term cancels between raw and mass. These are direct consequences of (16a) and the table. The bounds after (15) justify first taking compact inner sets and then removing them. At fixed hard parameters $T$ differs from $S$ by a bounded amount and $u\sim T/v$. The leading measure divided by the hard coefficient is therefore
$$
 -8ic\chi^2\int_0^1du\int_{\rho\mathbb R_+}T^2\,dT\,
   \exp[-i\chi^2 uT^3/3-i r^2 T/u].
$$
The replacement can also be seen by using $u'=S/v$ in the homogeneous term and renaming the variables. Extending $|T|$ down to zero for $u<1$ costs a bounded integral of $|T|^2$. Omitting $u'>1$ at $|S|>1$ costs an exponentially convergent tail. Neither endpoint can change the pole.

Take the Mellin transform in $r^2$ with variable $s$, $0<\Re s<3$. Write $T=\rho L$. The mass integral gives $\Gamma(s)(i\rho)^{-s}u^s L^{-s}$, and the electron integral is a gamma integral in $L^3$. The transform is
$$
 -8ic\chi^2\rho^3\,\Gamma(s)(i\rho)^{-s}
 {1\over3}\left({3\over\chi^2}\right)^{1-s/3}
 \Gamma(1-s/3)\underbrace{\int_0^1 u^{4s/3-1}\,du}_{3/(4s)}.
$$
Its double pole has coefficient $-6c$. Inversion gives $-6c\log(1/r^2)=-12c\log(1/r)$, hence **$-3/\pi$** per $\log(1/r)$. For example shift the inversion line to $\Re s=-1/2$. The two gamma factors give exponential decay $e^{-2\pi|\Im s|/3}$ up to powers, while the complex phase costs at most $e^{\pi|\Im s|/3}$. The simple-pole part gives a constant. This extraction obtains the factor $3/4$ from a momentum-fraction pole without imposing a time window. As a separate one-dimensional check of (16), the script integrates $\Psi(z)=w K_1(w)$, $w=2\sqrt{i\rho z}$ on the principal branch, in $\log s$. The finite-mass table uses (16b), independently of this profile.

## Polarization insertion

We give a separate convergence proof to include the full transverse vacuum tensor and the photon-mass dependence in its two adjacent propagators. Here $k$ denotes their common momentum. Overall finite multiplicative constants in this section have no bearing on the vanishing logarithmic coefficient.

The scalar heat kernel of $P^2$ between points separated by $z$ is the straight gauge phase times
$$
 {-i\over16\pi^2 t^2}\exp[-iz^2/(4t)-it z f^2 z/12] .
$$
Indeed in the symmetric gauge the derivative acting after the straight phase is $i\partial_z-fz/2$. Applying it once gives $A_t z$ with $A_t=1/(2t)-f/2+t f^2/6$. Applying it again verifies the evolution equation since $f^3=0$ and $\mathrm{tr}(f^2)=0$. The initial delta follows from the free Gaussian by scaling. The electron numerator and spin factor are therefore $(1+\not{A_t z})(1-tN)$, with a further $e^{-it}$. In the loop the two straight phases cancel. Put $t=hu$, $t'=h(1-u)$, $\beta=u(1-u)$, $d=h\beta$, $Q_0=1-hd f^2/3$. Fourier integration with $e^{ikz}$ gives the weight
$$
 {dh\over h}\,du\,e^{-ih} e^{iW},\quad
 W=h\beta k^2-h^3\beta^2 k f^2 k/3,
$$
times the following tensor up to a common constant. Take one quarter of the trace
$$
 \gamma^\mu(1+\not{A_t z})(1-tN)
 \gamma^\nu(1-\not{A_{t'} z})(1-t'N)                                 \tag{17}
$$
with Gaussian mean $2d Q_0 k$ and covariance $-2id Q_0 g$ (contravariant components). These follow by completing the square, using $(f^2)^2=0$. We may average in the two orientations, dropping odd powers of $f$ by transposing the Dirac trace and reversing the line. Explicitly charge conjugation sends $\gamma^{\mu\,t}$ to $-\gamma^\mu$ by similarity (in Dirac matrices use $i\gamma^2\gamma^0$), and integration by parts sends $i\partial$ to $-i\partial$. Thus transposition interchanges the two kernels at opposite field and the two vertex signs cancel.

The even, momentum-independent part of (17) is
$$
 g^{\mu\nu}(1-i/h)+(f^2)^{\mu\nu}
 [-2\beta h^2+2ih(\beta-1/3)].                                         \tag{18}
$$
For reproduction, insert the covariance for $z^\alpha z^\lambda$ in the negative quadratic term and reduce an even trace by moving the first gamma cyclically to the end, pairing it with each later gamma with alternating signs starting positive. The metric contractions of the zero-field term give $-i g/h$ and the two spin factors give $-2tt'f^2$. The remaining even covariance contractions give $2ih(\beta-1/3)f^2$. The mean product gives $\beta(g k^2-2k k)$ at zero field. Its other even terms are of degree two in $k$ with at least two factors of $hf$, bounded polynomial coefficients in $u$ since $d/t,d/t'\le1$ in modulus, and no negative powers of $h$.

The vacuum surface term in $g(1-i/h)$ is removed by the transverse vacuum prescription. More explicitly $e^{-ih}(1-i/h)/h=i\partial_h(e^{-ih}/h)$, so integration by parts replaces $1-i/h$ by $W'=\partial_h W$. One may justify dropping the surface by auxiliary vacuum Pauli–Villars electron masses with coefficients summing to zero and mass-squares summing to zero with the same weights. Use masses $1,M,\sqrt{2M^2-1}$ with weights $1,-2,1$. In (18) the mass terms $1,-2\beta h^2$ acquire the mass squared and $e^{-ih}$ the same replacement. The surface cancels, and all resulting field terms vanish for the auxiliary masses after the integrations by parts below by exponential damping and the integrable estimates there. The vacuum $k$ terms combine to $2\beta(gk^2-kk)$, with the value of its scalar coefficient at $k^2=0,F=0$ subtracted by $Z_3$. In the $f^2$ part of (18) integrate $-2\beta h e^{-ih}$ by parts in $dh$ in the same way, obtaining
$$
 (f^2)^{\mu\nu}\{ih(4\beta-2/3)-2\beta h^2 W'\}
$$
in the $dh/h$ convention. Use $4\beta-2/3=-(2/3)\partial_u[\beta(1-2u)]$ in the first term. Integration by parts replaces it by $-2h\beta(1-2u)\partial_u W/3$. The result, including the mean product and the vacuum subtraction, is
$$
 2\beta(g k^2-kk)(e^{iW}-1)
 +{2h^2\beta\over3}e^{iW}
 \left[(1-\beta)(fk)(fk)+(1+2\beta)(\tilde f k)(\tilde f k)\right].      \tag{19}
$$
Juxtaposed vectors here denote outer products. For an explicit algebraic check of this reduction put $V=2d A_t Q_0 k,\ V'=2d A_{t'} Q_0 k$, so
$V=(1-u)[1-t f+(t^2-hd)f^2/3]k$ and interchange $t,t'$ for $V'$. In $-\mathrm{tr}[\gamma^\mu\not V(1-tN)\gamma^\nu\not V'(1-t'N)]/4$ retain the even part. The coefficients after adding $gW'$ and the preceding two $f^2$ terms are $2\beta,-2\beta$ for $gk^2,kk$ and $2h^2\beta(1-\beta)/3,2h^2\beta(1+2\beta)/3$ for the two rank-one field tensors. One way to perform the expansion without tensor identities is to take $p=(1,0,0,0)$, $n=(1,0,0,1)$, and $a$ and its transverse perpendicular along the first two spatial axes. Then $N=\not n\not a$, $\tilde f$ uses the perpendicular in place of $a$, and the alternating pairing rule above proves the component identity by polynomial multiplication. The accompanying verifier performs all components with symbolic $k,u,h,\chi$. No polarization basis singular at $nk=0$ is required.

### Sign check for the Ward reduction and the bubble code

Here is a scalar integral for the entire field difference, also specifying normalizations for reproduction. Write $T=s+v$, $G=T+\beta h$, $x=s/G$, $Q=1-x$, $D=\chi^2 h^3\beta^2 x/(3G)$ and set
$$
 \begin{split}
 P_G&=-xs-\chi^2 xQ^2s^3/3-DxG,\qquad
 J_G={e^{iP_G}\over G^2}[4(1+x+C(x)\chi^2s^2)+4D],\\
 L&=-s\chi Qx,\qquad K_0=-\chi^2s^2 xQ(2-3x)/3-D,\\
 T_2&=2\chi Ls x^3-2i/G-2ix/G+2K_0 x^2-2x^3,\quad
 T_1=T_2+8\chi Ls xQ+4L^2,\\
 \mathcal B&={c\over\pi}\int ds\,dv\,{dh\over h}\,du\, e^{-ih-ir^2 v}
 \ \Delta\left\{-2\beta(1-ir^2v)(J_G-J_T)
  +{2iv h^2\beta\chi^2\over3}{e^{iP_G}\over G^2}
 [(1-\beta)T_1+(1+2\beta)T_2]\right\}.                              \tag{20}
 \end{split}
$$
$J_T$ uses $h=0$ in $J_G$. To derive this, the closed fermion sign, two vertices, two proper-time propagators, the Gaussian $-i/(16\pi^2)$ and the trace factor 4 give $-i\alpha/\pi$ times (19) in the photon insertion. The two photon factors give $v\,dv$. The $kk$ term vanishes between tree-shell states after integration. Indeed $\not k=S_0^{-1}-S_k^{-1}$, so the two endpoint inverse operators give zero, leaving $-\not k$ whose integral against the even weight vanishes, with symmetric UV regularization. For $k^2g$ use $k^2=(k^2-r^2)+r^2$, equivalently integrate by parts in $v$.

In detail, write $A=S_0^{-1}$, $C=S_k^{-1}$. Then $(A-C)S_k(A-C)=A S_k A-2A+C$ reduces between tree states to $C-A=-\not k$. The adjoint external equation is used on the left. The transverse vacuum subtraction in (19) is made **before** this Ward reduction. In particular it removes the scalar vacuum value at zero argument even though the open photon has mass. The relative phase of the extra photon and the loop is $(-i)^2(-i)=i$. With $v$ the sum of the photon times this gives $iv$. Accordingly
$$
 {k^2\over(k^2-r^2)^2}={1\over k^2-r^2}+{r^2\over(k^2-r^2)^2},
 \qquad
 \int dv\,v e^{-ir^2v}\partial_v e^{ivk^2}
 =-\int dv\,(1-ir^2v)e^{iv(k^2-r^2)}
$$
with the Feynman prescription understood. The boundary at zero has a factor $v$, and at the far end one uses the initial Abel regulator. Dropping the second fraction would lose the $+ir^2v$ in the metric term. The scalar subtraction gives $J_G-J_T$ since only the first term contains $e^{iW}$. In the tensor term the same relative phase gives $+iv$, with no integration by parts.

Write $\lambda=nk$. With Fourier factor $e^{2iG(\lambda-x)k_+}$ the normalized rule is
$$
 k_+g(\lambda)\ \longmapsto\ {i\over 2G}g'(x).
$$
Differentiating the remaining exponential gives the longitudinal mean in (6) increased by $Dn$. The $k_+$ coefficient is constant in the metric trace. For the two field traces contract the gammas with $fk/\chi$ or $\tilde f k/\chi$. In each trace the coefficient of $k_+$ is $-2\lambda^2$ because the longitudinal part of $-\not k$ contributes $-k_+\not n$ and each normalized field vector has square $-\lambda^2$ and is orthogonal to $n$. Thus the product rule adds $(i/2G)(-4x)=-2ix/G$ to both traces.

Write $l,j$ for transverse coordinates along the field and its perpendicular. After the Fourier derivative, the second trace has terms $2\chi l s x^3+4j^2-2x^3-2ix/G$ and a longitudinal shift with transverse average $2K_0x^2$. The first replaces $4j^2$ by $4l^2+8\chi l s xQ$. The means of $l,j$ are $L,0$ and their variances are $-i/(2G)$, giving (20).

For the Fourier sign use $k_+ e^{2iG(\lambda-x)k_+}=(2iG)^{-1}\partial_\lambda e^{2iG(\lambda-x)k_+}$. Transferring this derivative to the test function gives the plus $i$ above. The contribution $-2ix/G$ is distinct from the transverse variance $-2i/G$. Both must survive the free Gaussian check following (22). In the implementation, `moments.py` contains just $A,Z,R,X$ from the direct translation. The actual bubble is in `integral.py`. Its `gpart` is $2\beta(J_G-J_T)$, `pol` includes both field tensors, `rank_traces` includes the derivative once on each axis, and `ward_weight` combines the two terms. The extended run also differences the mass-dependent part of this weight.

### Uniform bound after the sign checks

We give bounds on (20), using length variables. Let $H=|h|$, $T_0=|T|$, $G_0=|G|=T_0+\beta H$. Since $|x|\le1$, the term $-2ix/G$ costs at most $2/G_0$. Including $|v|/G_0^2$ this gives at most $2|v|/G_0^3$ at small times, and $2/G_0\le2/T_0$ in the large-time trace bound below. All cubic phase terms damp on the common ray and the loop gives $e^{-H/2}$. The factor $1-ir^2v$ is bounded with half its photon damping.

* For $T_0\le1$ the unshifted $\Delta J_T$ is bounded by (6). Changing $T$ to $G$ with $D$ suppressed changes the difference by at most $C(1+H)^k\min(1,H/T_0)$, by differentiating the rational factors and the phase for $H\le T_0$, then bounding separately. The extra phase and numerator cost at most $C\beta^2 H^3(G_0^{-2}+G_0^{-3})$ since $s$ is bounded. The last term in braces costs at most $C(1+H)^k H^2 |v|(G_0^{-2}+G_0^{-3})$ because $|D|\le C H^2$. With measure $T_0\,dT_0$ the first cost is $O(H)$ near zero. For the others use $\int_0^1 T_0/(T_0+\beta H)^3 dT_0\le1/(\beta H)$ and $\int_0^1 T_0^2/(T_0+\beta H)^3 dT_0\le\log(1+1/(\beta H))$. Both are integrable with the indicated powers and $du\,dH/H$.
* For $T_0>1$ with $\beta H>T_0$ exponential loop damping absorbs all powers. Otherwise $G_0\in[T_0,2T_0]$. The scalar part with $H\le1$ gains $H$ by differentiation along the shift, and with $H>1$ use the terms separately. More explicitly in field for $|v|\ge |s|$ the bound is
$$
 C(1+H)^k\min(1,H)\,{1+|s|^2\over T_0^2}
                    \exp(-c_3 |s|^4/T_0).
$$
Indeed $Q\ge1/2$ and each derivative of the phase in the shift costs at most a polynomial in $1+|s|^4/T_0$, absorbed by decreasing $c_3$. In vacuum replace $1+|s|^2$ by 1 and the fourth power by the second. For $|v|<|s|$ use linear damping $e^{-c_4|s|}$ times a polynomial. Integrating $d|v|/T_0^2$ with the displayed exponential gives $O(|s|^{-4})$ for large $|s|$ by reciprocal substitution, or $O(|s|^{-2})$ in vacuum.
* For the tensor part $|T_i|\le C(1+H)^k[T_0^{-1}+(1+|s|^2)|s|^2/T_0^2]$ by the formulas. With $|v|\ge|s|$ the integral in photon length, including $|v|/G_0^2$, therefore costs at most $C(1+H)^k[|s|^{-4}+(1+|s|^2)|s|^2|s|^{-8}]$ for large $|s|$ by the same substitution. For bounded $|s|$ and $T_0>1$ the tail is bounded by a constant times $T_0^{-2}$ with polynomial losses in $H$. The other region again has linear damping.

These integrable bounds apply also with the stronger auxiliary loop damping. Thus the bubble is bounded as $r\downarrow0$. Together (12), (13), (16) and the crossed and polarization bounds prove (1).


## A nonzero coefficient at every positive field

One can determine the sign without a numerical witness. In (6) set $r=0$, $a_*=(\chi^2 xQ^2)^{1/3}$, $t=a_*s$ and $\zeta=x/a_*>0$. Define the Airy function here by
$$
 A(\zeta)={1\over\pi}\Re\int_{\rho\mathbb R_+}e^{-i(\zeta t+t^3/3)}dt .
$$
The rotated integral gives $A(0)>0$, $A=O(1/\zeta)$ and $A'=O(1/\zeta^2)$ at large $\zeta$, by bounding with $e^{-\zeta |t|/2}$. Integration by parts in $t$ gives $A''=\zeta A$ since the boundary term is purely imaginary. If $A$ vanished at a positive point, integrating $(AA')'=(A')^2+\zeta A^2$ from there to $+∞$ would force it to vanish identically by uniqueness. Thus $A>0$ and $-A'(\zeta)=\int_\zeta^∞ v A(v)\,dv$.

The imaginary part of the subtracted constant integral divided by $\pi$ is
$$
 {1\over\pi}\Im\int_{\rho\mathbb R_+}
 e^{-i\zeta t}(e^{-it^3/3}-1){dt\over t}=\int_\zeta^∞ A(v)\,dv .
$$
Its derivative is $-A(\zeta)$ because the free integral of $e^{-i\zeta t}$ is purely imaginary. Its limit at $+∞$ is zero by the cubic difference at the origin and the linear damping. The remaining $t\,dt$ integral gives $A'(\zeta)$ and $\chi^2/a_*^2=1/(\zeta Q^2)$. Hence the integrand of $\Im f_1$ in $dx$ is
$$
 (1+x)\int_\zeta^∞ A(v)\,dv+{C(x)\over\zeta Q^2}A'(\zeta)
 \ \le\ -{3-4x+3x^2\over3Q}\int_\zeta^∞ A(v)\,dv <0 .
$$
The numerator is $3(x-2/3)^2+5/3$. Convergence at the two fraction endpoints follows from the majorants preceding (7). This proves $\Im f_1(\chi;0)<0$ for every finite $\chi>0$. The following elementary real-part witness is independent of that sign argument.

## A specific witness

Take $\chi=10^8$ and multiply (6) at $r=0$ by $\pi \rho^{-2}\chi^{-2/3}$. In the $C$ term use the scaling of (7). Its weight is $W_0=2(3-2x)x^{-2/3}Q^{-1/3}/3$, with $2\le\int W_0\le18$ by the lower bound $(2/3)x^{-2/3}$ and splitting at $1/2$ for the upper bound. The leading positive integral is at least $2/3$ since $e^{-y^3/3}\ge2/3$ for $0\le y\le1$. The omitted linear phase is $e^{-i\rho y(x/(\chi Q))^{2/3}}$. On $Q\ge10^{-4}$ its deviation costs at most $18/400$, using $\int_0^∞ y^2e^{-y^3/3}dy=1$. On the remaining interval use $W_0\le4Q^{-1/3}$ and $\int_0^∞ y e^{-y^3/3}dy\le1/2+1$ by splitting at 1. The cost is at most $18/400$ again. For the subtracted $1+x$ term put $t=x|s|$ and split at $(x/\chi)^{2/3}$ and at 1. Its cost is bounded by
$$
 2\chi^{-2/3}\int_0^1 [1/9+(2/3)\log(\chi/x)+2]dx<1/100
$$
using $1-e^{-z}\le z$ for positive real $z$ in the first interval and $e^{-t/2}$ in the last. Thus the real part of the rescaled one-loop answer exceeds $1/2$. The witness is a fixed dimensionless field strength in the formal loop expansion. No assertion of convergence in $\alpha$ enters.

## Weak-field check with the regulator kept positive

Here are exact integral coefficients, including a compact evaluation rule for the two-loop coefficient in terms of rational functions. Define $c_{L,2}(r)$ as the coefficient of $\chi^2$ at fixed $r>0$. From (6),
$$
 c_{1,2}(r)={1\over\pi}\int_0^1
 \left[-{C(x)x^2\over l^2}+{2(1+x)x^4 Q^2\over 3 l^3}\right]dx,\qquad
 \lim_{r\downarrow0}r c_{1,2}(r)=-3/8 .                              \tag{21}
$$
Indeed on $x\le1/2$ put $x=rt$ and dominate the scaled integrand by a constant times $1/(1+t^2)$. The two integrals of $t^2/(1+t^2)^2$ and $t^4/(1+t^2)^3$ are $\pi/4,3\pi/16$ by $t=\tan\theta$. The other half gives zero after multiplication by $r$.

For the next coefficient it is useful to replace the radial cutoff in (11) by $e^{-ih}$ on the full ray. This changes neither (12) nor the proof. The last coefficient of (12) is now
$$
 Z(r)=c\left[\int_0^1 (2Q\log l+4x(1-x^2)/l)\,dx-2\right].
$$
This uses the elementary integral of a difference of exponentials divided by $h$ (differentiate in $l$, then integrate from 1) and $\int_0^1(1-2x)\log(1-x)dx=1/2$.

Use for $Y=R,X,A,Z$ the direct translation rule preceding (8) with three times $(a',b',c')$ and photon times $(v,w)$, returning phase $\Phi_Y$ excluding photon masses, determinant $U_Y$ and projected polynomial $N_Y$. The last two words have only one photon, times $(a',0,c')$, the same shift $k$ in every position and only the endpoint gammas. The middle numerator is replaced by the identity for $A$ or by $\not P-\not k-1$ for $Z$. Define
$$
 K_Y={e^{i\Phi_Y(0)}\over U_Y^2}
       [N_{Y,2}-i B_Y N_{Y,0}].
$$
Here $B_Y$ is (9), or $x Q^2s^3/3$ with $s=a'+c'$ for the local words. $N_{Y,0}=N_Y(0)$ and
$N_{Y,2}=[16N_Y(1)-N_Y(2)-15N_Y(0)]/12$.
Indeed in the direct translation rule the only field-square source term in a single momentum points along $n$, a transverse field term has one power, and spin factors each have one $n$ and one power. For each source direction $J_-,J_\perp,J_+$ assign weights $2,1,0$. The translated scalar phase after transverse completion has field degree at most the sum of source weights in every nonconstant source monomial. This follows from the terms $J_-\chi^2\phi^2,J_\perp\chi\phi$, the shifted null fractions depending only on $J_-$, and the transverse square. The matrices inserted by the three derivatives are respectively $\not n$, transverse gamma, and $\not p-\not n/2$. A nonzero trace with $j$ spin factors needs at least as many conjugate null vectors as null vectors, so $j+\#J_-\le 1+\#J_+$. The field degree is therefore at most $j+2\#J_-+\#J_\perp\le4$. The same bound holds if a derivative hits the endpoint spin coefficient, which depends only on $J_-$. Odd powers vanish by transverse reversal. This proves the interpolation formula.

Let $K_1(s,v)$ use the same $K$ rule with numerator $4(1+x+C(x)\chi^2s^2)$ and denominator $(s+v)^2$. Put $h=b'+w$, $x=b'/h$, $h_L=a'+b'+v$, $h_R=b'+c'+w$. Then an exact answer at two loops is
$$
\begin{split}
 c_{2,2}(r)={}&Z(r)c_{1,2}(r)+\mathcal B_2(r)\\
 &-ic^2\int da'\,db'\,dc'\,dv\,dw\,\left[
 e^{-ir^2(v+w)}(K_R+K_X)
 - {e^{-ir^2v}\over h^2}
 \{(2+2x)e^{-ih(x^2+r^2(1-x))}K_A-2(1-x)e^{-ih}K_Z\}\right.\\
 &\qquad\left.
 -2i {e^{-ih_L-ir^2w}\over h_L^3}K_1(c',w)
 -2i {e^{-ih_R-ir^2v}\over h_R^3}K_1(a',v)\right].                  \tag{22}
\end{split}
$$
For $\mathcal B_2$ use (20) dropping $\Delta$, replacing $J_G$ by
$$
 {4e^{-ixs}\over G^2}
 [C(x)s^2+D_2-i(1+x)(xQ^2s^3/3+D_2 xG)],\qquad D_2=h^3\beta^2 x/(3G)
$$
and similarly for $J_T$, and replacing the explicit $\chi^2 e^{iP_G}T_i$ by $e^{-ixs}(-2i(1+x)/G-2x^3)$. Indeed the explicit $\chi^2$ selects $T_i$ at zero field. For either unit transverse axis $a_0$ set $\ell=n(a_0 k)-a_0(nk)$. The free trace is $\langle\not\ell(1+\not p-\not k)\not\ell\rangle=4(p\ell)^2-2(pk)(nk)^2$. With mean $xp$ and covariance $ig/(2G)$ one has $\mathbb E[(p\ell)^2]=-i/(2G)$ and $\mathbb E[(pk)(nk)^2]=x^3+ix/G$, giving the same coefficient.

These integral coefficients require no differentiation of an unknown amplitude. If desired all common radii can be integrated by $\int t^n e^{-iAt}dt=n!/(iA)^{n+1}$ for $A>0,n\ge0$ by integration by parts. At fixed $r>0$ the linear damping is coercive since $A_*\ge D_i^2/(D_i+v_i)$ and the photon terms control $v_i$, and the UV estimates hold for each differentiated term by the same small-time counting. Thus expansion through this order is justified. Equation (21) already excludes a uniform Taylor argument at the origin. Also the 1PI kernel with background-dependent eigenfunctions lacks the intermediate external-line pole graphs of a full two-photon forward amplitude. A Ward identity for that amplitude alone cannot determine (1).


## Reproduction and scope

The proof uses the loop expansion as prescribed in PC-847. The ordinary self-energy graphs and required counterterms exhaust the 1PI terms at this order. Diagrams with a single-photon connection to a tadpole are reducible. There is no finite phase or vacuum persistence factor in the construction.

### What the checks establish

* `verify_pc847.py` checks the two-atom translation and one-interval reduction in (8), the gamma traces, the full polarization identity (18)–(19), both Ward contractions and the massive integration by parts. It imports the actual trace and Ward weights from `integral.py`. An independent free Wick calculation recovers (22). The singular limits and the pre-integration-by-parts comparison with `moments.py` are exact tests on rational families. The off-shell Clifford word and six quadrature coefficients are symbolic identities. `generate.py` regenerates the four open-line words.
* For the crossed term the integrated large-duration envelope is $2\int_0^∞ b(1+b)^{-3}db=1$. In the bubble the new $-2ix/G$ term is covered by the integrals of $T_0^2/(T_0+\beta H)^3$ near zero and $T_0^{-2}e^{-c_3|s|^4/T_0}$ at large times. The script checks the final majorant integrals, including the two $\beta$ endpoints. The inequalities reducing the graphs to them are analytic. This gives zero logarithmic weight for each of $\Delta X_*$ and $\mathcal B$. The corrected (8) yields the same hard operator as the direct translation in (6) and (16a), while the corrected bubble weight has a finite integral. Thus both sign checks leave (1) unchanged.
* Lean 4.35.0 checks the Schur, height-variance and soft-moment inequalities, the logarithm of $\sqrt{1/r}$ and its coefficient arithmetic, and the final nonexistence implication conditional on the normalized limits. The field-theory reduction and Airy argument are analytic. The five axiom reports and all numerical rows are recorded in [the verification output](outputs/verification_output.txt).

### Convergence at unit field

Set $\chi=1$. Write $Y(r)=\Delta R_*(r)+Z(r)f_1(1;r)$ in the smooth convention of (22), $r_k=10^{-k}$ and $D_kY=[Y(r_{k+1})-Y(r_k)]/\log 10$. The numerical target follows from (6) at **zero** photon mass,
$$
\begin{aligned}
 f_1(1;0)&=0.258111576485-1.033913949320i,\\
 -2 f_1(1;0)/\pi&=-0.164318933067+0.658210063064i,\\
 -2 f_1(1;0)\log(10)/\pi&=-0.378358325778+1.515584679270i .
\end{aligned}
$$
The second line is the normalized slope, the third the raw change per decade. The old comparison $-0.154573+0.648400i$ used $-2 f_1(1;10^{-4})/\pi$. Even the one-loop value was still changing at that mass.

`verify_soft_rainbow_convergence.py` uses no random samples. The default rule has 20 Gauss points per width-two log panel, $\log |T|,\log |t|\in[-22,48]$, $\log z\in[-120,32]$, and $\log(u/0.2)\in[-110,0]$ on the small-$u$ branch. The remaining branch uses 80 points. Repeating with `--order 32 --pad 6` increases the order and extends both ends of the time and inner ratio grids and the small-$u$ tail. The normalized changes agree within $4\times10^{-9}$ throughout. This is a refinement check, without an interval error certificate.

| $k$ | $D_k Y$ deterministic | absolute deviation | $D_k f_2$ all graphs | scramble SE | raw change in $f_2$ |
|---:|---:|---:|---:|---:|---:|
| 2 | $0.075579539+0.350103395i$ | 0.39 | $-0.17245242+0.75308474i$ | 0.00021 | $-0.39708637+1.73404170i$ |
| 3 | $-0.047630014+0.519088026i$ | 0.182 | $-0.19115039+0.71017238i$ | 0.00011 | $-0.44014003+1.63523234i$ |
| 4 | $-0.114176131+0.600838983i$ | 0.0762 | $-0.17995014+0.68137806i$ | 3.9e-05 | $-0.41435050+1.56893097i$ |
| 5 | $-0.144237943+0.635827711i$ | 0.0301 | $-0.17142134+0.66766565i$ | 1.8e-05 | $-0.39471222+1.53735698i$ |
| 6 | $-0.156629059+0.649790783i$ | 0.0114 | $-0.16725026+0.66187289i$ | 6.6e-06 | $-0.38510796+1.52401864i$ |
| 7 | $-0.161463139+0.655123442i$ | 0.00421 | $-0.16545644+0.65958022i$ | 2.6e-06 | $-0.38097753+1.51873957i$ |
| 8 | $-0.163281718+0.657099837i$ | 0.00152 | $-0.16474694+0.65871124i$ | 7.6e-07 | $-0.37934385+1.51673868i$ |
| 9 | $-0.163948517+0.657816558i$ | 0.00054 | $-0.16447535+0.65838925i$ | 2.2e-07 | $-0.37871850+1.51599727i$ |
| 10 | $-0.164188382+0.658072209i$ | 0.00019 | $-0.16437499+0.65827348i$ | 1.5e-07 | $-0.37848741+1.51573070i$ |
| 11 | $-0.164273406+0.658162228i$ | 6.6e-05 | $-0.16433878+0.65823221i$ | 4e-08 | $-0.37840403+1.51563567i$ |
| 12 | $-0.164303196+0.658193595i$ | 2.28e-05 | $-0.16432588+0.65821777i$ | 8.5e-09 | $-0.37837432+1.51560243i$ |
| 13 | $-0.164313532+0.658204431i$ | 7.8e-06 | $-0.16432135+0.65821270i$ | 3e-09 | $-0.37836388+1.51559075i$ |
| 14 | $-0.164317091+0.658208148i$ | 2.66e-06 | $-0.16431976+0.65821097i$ | 1.6e-09 | $-0.37836024+1.51558676i$ |
| 15 | $-0.164318308+0.658209416i$ | 9e-07 | $-0.16431922+0.65821037i$ | 5.6e-10 | $-0.37835898+1.51558539i$ |
| 16 | $-0.164318723+0.658209844i$ | 3.04e-07 | $-0.16431903+0.65821017i$ | 1.5e-10 | $-0.37835855+1.51558492i$ |
| 17 | $-0.164318861+0.658209991i$ | 1.02e-07 | $-0.16431896+0.65821010i$ | 5.5e-11 | $-0.37835840+1.51558476i$ |

In units of $f_1(1;0)/\pi$ the last deterministic slopes are $-2.99999980+0.00000012i$ for the subtracted rainbow and $1.00000006+0.00000004i$ for the residual OS term. Of the candidate multipliers $0,-1,-1.5,-2.5,-3$, the closest is over $0.1696$ away in the unscaled complex slope, compared with $1.02\times10^{-7}$ for $-2$. These finite differences test convergence independently. The limit of a ratio in (1) alone would not imply convergence of successive differences.

`integral.py 18 8` adds the crossed and bubble **differences** to the deterministic result, using eight independent scrambled Sobol sets of $2^{18}$ points. For (3) put the shorter span first and double the ordered sector. Reflection exchanges $(s_1,v)$ with $(s_3,w)$, reversing the open word and interchanging photon labels. Equivalently take the Dirac adjoint for real proper times, reverse the times' signs in the evolution and complex conjugate the scalar phases. The reversed trace has the same scalar continuation (or check the direct source polynomials). Ordering avoids cancellations from carrying a long initial translation through the short interval. Both spans are sampled logarithmically in $1+D_i$, with upper cutoff $64r_{\min}^{-2/\nu}$, $r_{\min}=10^{-18}$. Photon times use a rational map to the full ray at the appropriate field or vacuum scale. The bubble uses the same long-duration mapping and (20). The standard error in the table measures variation between scrambles of the normalized slope only. Truncation, roundoff and deterministic quadrature errors are separate. Tiny individual bubble differences at the last masses are below the useful precision of the full sum. The optional `--legacy` mode retains the original independent five-variable diagnostic over its short mass range. None of the numerical rows is used as a premise in the proof.

## Literature comparison and sources examined

The inputs for comparison are Physics Commons proposal 16 (Mingzhe Li, accepted as PC-847 on December 4, 2026) and the works below. Search date December 17, 2026. The prior results most closely related to the calculation are the older rainbow calculation, the known bubble, and the finite-mass one-loop and vertex representations. The distinction important for priority is the complete projected two-loop logarithmic coefficient **after** the crossed contribution and all vacuum counterterms. I found no earlier derivation of (1) or earlier resolution of PC-847 in the searched sources. There is no claim of priority for those individual older calculations.

* Mironov, Meuren and Fedotov, arXiv:2003.06909v4, DOI 10.1103/PhysRevD.102.053005, especially Table I, §§I–II and Appendix. The one-loop leading term and the polarization representation provide normalization checks. Their resummation treats the bubble subclass.
* Mironov and Fedotov, arXiv:2109.00634v1, especially (33) and discussion of Fig. 4. Di Piazza and Pătuleanu, arXiv:2106.13720v2, especially (18), (38). Di Piazza and Lopez-Lopez, arXiv:2006.15370v1, on the plane-wave vertex and its photon-mass regularization.
* Fedotov, arXiv:1608.02261v1, and Fedotov et al., arXiv:2203.00019v2, especially Table 1 and §9 of the arXiv text. The 1PI vertex graphs are missing from the historical table.
* Selivanov, Mironov, Alexeenko and Fedotov, arXiv:2605.12479v3, §§4–6. The cutting equations and the explicit polarization-graph calculation concern a different step from controlling all uncut graphs at positive photon mass. Lopez-Lopez, Audagnotto and Di Piazza, arXiv:2609.31366v1, §III, explicitly set infrared problems aside. Hartin, arXiv:2612.07436v2, concerns factorization of Furry-picture amplitudes.
* Podszus and Di Piazza, arXiv:1812.08673v2 and arXiv:2103.14637v1. Ilderton, arXiv:1901.00317v2. Heinzl, Ilderton and King, arXiv:2101.12111v2. Hernandez Acosta and Kämpfer, arXiv:2403.19034v3. These are relevant to high-energy versus high-intensity limits, damping, unitarity or nonlinear Compton scattering.
* Karbstein, arXiv:1709.03819v3. Ahmadiniaz, Edwards and Ilderton, arXiv:1901.09416v2. Edwards and Ilderton, arXiv:2010.02085v2. These address tadpoles, reducible terms and background-collinear corrections.
* Legacy journal scans from the JETP archive: Narozhny, Sov. Phys. JETP **28**, 371 (1969); Ritus, Sov. Phys. JETP **30**, 1181 (1970); Morozov and Narozhny, Sov. Phys. JETP **45**, 23 (1977); and Morozov, Narozhny, and Ritus, Sov. Phys. JETP **53**, 1103 (1981).

