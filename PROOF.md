# A two-loop obstruction for the tree-shell prescription in PC-847

## Result and conventions

Let $r=\mu_\gamma/m$. With the conventions of PC-847, the two-loop Feynman-gauge tree-shell 1PI mass-operator coefficient satisfies
$$
 \boxed{\displaystyle\lim_{r\downarrow0}{f_2(\chi;rm)\over\log(1/r)}
       =-{2\over\pi} f_1(\chi;0) \qquad (0<\chi<\infty).}                 \tag{1}
$$
Here the semicolon followed by zero denotes a limit. The right side is nonzero for all sufficiently large **fixed finite** $\chi$, including $10^8$ as shown below. Thus the first alternative in clause 2 applies. No high-energy limit of a two-loop amplitude is needed. An important point in (1) is that the outer soft rainbow itself supplies $-3/\pi$ in units of $f_1$. Keeping just the on-shell field renormalization would give $+1/\pi$.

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
$-i\int_0^\infty ds\,(\not P-\not k+1)e^{isK_k}$, where $K_k=(\not P-\not k)^2-1$. Photon scalar resolvents have the same $-i$ representation. Below each integrated four-dimensional Gaussian contributes $-i/(16\pi^2)$ times its inverse squared parameter. From $-iM$, with vertices $ie\gamma^\mu$, electron propagator $iS$ and photon numerator $-ig$, the normalized one-loop proper-time prefactor is $c=1/(4\pi)$ and that for the two open-line graphs is $-ic^2$. There is one of each ordering. An insertion of a local matrix $J$ into the one-loop line has prefactor $-ic$ with two electron times. Equivalently the insertion replaces $S_k$ by $S_k J S_k$.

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
 \lim_{\chi\to\infty}\chi^{-2/3} f_1(\chi;0)=
 {\rho^2\over\pi}\int_0^\infty y e^{-y^3/3}dy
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
* Alternatively commute all unshifted $e^{isK}$ to the right using (2). The time $t$ increases from the left and its origin may be shifted arbitrarily, by conjugating the whole integrated operator in (2). Each vertex is $L(t)\gamma$. In each interval put $k(t)=L(-t)\sum_i C_{ji}k_i$. Use $1+\not P-\not k(t)$ at the start, and the ordered product of $\exp[-2ik(t)\cdot P\,dt]$ along the interval, with the scalar Gaussian $\exp(i\sum G_{ij} k_i k_j-ir^2(v+w))$. This follows by splitting the exponential into infinitesimal factors, or differentiating in its upper endpoint. For sources in the numerator include atoms $J_j$ at the starts and scalar factors $e^{2iJ_j k(t_j)}$. For the resulting vector measure $dH$ (continuous part $k(t)dt$), $H=\int dH$, the ordered product on $E$ at zero is
$$
 (1-(nH)N)\exp\left[-2ipH-2i(Ha)(nH)-{4i\over3}\chi^2(nH)^3
             -2i\int_{t<u} dH(t)\cdot f\,dH(u)\right].                \tag{8}
$$
The central commutators give the double integral by the exponential product formula. Since $-2iH\cdot P=2H\cdot\partial-2i(Ha)\phi$, the characteristic from zero has $\phi=2\tau nH$ for $0\le\tau\le1$. The potential integrates to $-2i(Ha)nH$. Evaluating $E$ at $2H$ supplies the cubic phase and the spin factor on the far right of the gamma word. All terms beyond the Gaussian and the linear $pH$ are independent of every $k_{i+}$ and at most linear in transverse momenta. Thus this rule uses just Fourier deltas and ordinary Gaussian moments, with no division by any electron null momentum.

For one interval $[0,s]$ without sources, write $x=nk$, $Q=1-x$. Then $H=sk-s^2fk+2s^3f^2k/3$, $nH=sx$, $Ha=ska-\chi^2s^2x$ and $k(t)\cdot f k(u)=2\chi^2x^2(t-u)$. The ordered integral is $-\chi^2s^3x^2/3$. Thus (8) gives precisely $-2is pk+2iQs^2ka-4i\chi^2xQ^2s^3/3$ before the common Gaussian. Also $L(s)\gamma=(1-sN)\gamma(1+sN)$ by (2), so $[L(s)\gamma](1-sxN)=(1-sN)\gamma(1+sQN)$. These are the phase and spin factors used in (6).

An initial atom $J$ adds $J\cdot fH$ to the ordered integral. Applying $(i/2)\partial_J$ to the scalar factors at zero gives, after factoring out their value,
$$
 p-k+a(nH)+n(Ha)+2\chi^2(nH)^2n+fH
 =p-k+n(2ska-2\chi^2xQs^2).
$$
The endpoint spin derivative vanishes after contraction since $\not n [L(s)\gamma_\mu]N=2n_\mu N$ and $\not n N=0$. Thus the numerator also agrees with the direct translation before the Gaussian average in (6).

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

### The surviving integrand

Keep the inner variables fixed in the interior and $v/|S|^\nu$ fixed on its ray. Take $|S|\to\infty$ and $r^2 |S|^\nu\to0$. In (8) the scaled long momentum at either numerator goes to zero. In field the integral of $L(-t)k_1$ over the long interval has only an $n$ component to leading order. In fact its transverse components are $O(1/|S|)$ and its null projection is $O(1/|S|^2)$, with these estimates holding for all partial intervals. Its contraction with $f$ vanishes to leading order. Its surviving linear exponential involves only $nP=1$. The off-diagonal scaled loop entries vanish. These coefficient limits commute with all finite moment operations since the limiting Fourier and transverse matrices are invertible. The resulting long scalar Gaussian has exactly the leading one-loop phase $-i\chi^2 S^4/(3v)$ by (6) or (9). In vacuum $L=1$ and $P=p$ on the plane wave, yielding $-i S^2/v$. In both cases $U$ factors to leading order as $v(u+w)$. The hard block is exactly its one-loop operator on $E$ with the local subtractions, since its center is at the chosen origin.

In field the outer gamma contraction divided by $S^2$ tends to $2\chi^2 n\otimes n$ by (2). Thus on the Ritus spin space the hard matrix $J$ occurs as
$$
 \langle\not n(1+\not p)J(1+\not p)\not n\rangle=4\langle J\rangle .
$$
This step uses $\not n E=E\not n$ before moving the two outer numerators onto the Ritus space. In vacuum use $\gamma^\mu$ and $\gamma_\mu$ instead for the same factor 4, since $(1+\not p)\gamma^\mu(1+\not p)=2p^\mu(1+\not p)$. The wave subtraction vanishes in both projections. The mass term subtracts the vacuum value of the hard loop, including the separately integrated $|h|>1$ part. Consequently the vacuum coefficient vanishes and the field hard coefficient is $f_1(\chi;0)$. For the separate product $S$ denotes the outside sum alone, which gives the same logarithmic measure.

For clarity, the limiting coefficient per $dS/S$ in field follows from
$$
 -ic\,8\chi^2 S^3 dS\int_{\rho\mathbb R_+}{dv\over v^2}
             e^{-i\chi^2 S^4/(3v)}=-24c\,{dS\over S}.                  \tag{16}
$$
Here the factors are the insertion prefactor, two gamma rotations, the trace identity and the split length. The integral is elementary by the substitution $1/v$ and $\rho^3=-i$. To justify extracting the coefficient, write $|S|=r^{-t}$ on $|S|\ge1$. After division by $\log(1/r)$ the measure is $dt$. For $0<t<2/\nu$ the above limits hold by dominated convergence in the scaled photon variable, the split and the short loop, using the majorants and the uniform short tail already proved. For $t>2/\nu$ the limit is zero. The retained exponential bound gives an integrable tail in $t$ for $r<e^{-1}$, and the bounded-length and exponentially suppressed sectors contribute zero after division. Thus the rainbow contributes $-24c(2/4) f_1=-3 f_1/\pi$ in (1). This calculation explains why a cutoff inferred only from the oscillatory phase of an uninserted one-loop diagram would be misleading.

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

Write $\lambda=nk$. With Fourier factor $e^{2iG(\lambda-x)k_+}$ the normalized rule is
$$
 k_+g(\lambda)\ \longmapsto\ {i\over 2G}g'(x).
$$
Differentiating the remaining exponential gives the longitudinal mean in (6) increased by $Dn$. The $k_+$ coefficient is constant in the metric trace. For the two field traces contract the gammas with $fk/\chi$ or $\tilde f k/\chi$. In each trace the coefficient of $k_+$ is $-2\lambda^2$ because the longitudinal part of $-\not k$ contributes $-k_+\not n$ and each normalized field vector has square $-\lambda^2$ and is orthogonal to $n$. Thus the product rule adds $(i/2G)(-4x)=-2ix/G$ to both traces.

Write $l,j$ for transverse coordinates along the field and its perpendicular. After the Fourier derivative, the second trace has terms $2\chi l s x^3+4j^2-2x^3-2ix/G$ and a longitudinal shift with transverse average $2K_0x^2$. The first replaces $4j^2$ by $4l^2+8\chi l s xQ$. The means of $l,j$ are $L,0$ and their variances are $-i/(2G)$, giving (20).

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


## A specific witness

Take $\chi=10^8$ and multiply (6) at $r=0$ by $\pi \rho^{-2}\chi^{-2/3}$. In the $C$ term use the scaling of (7). Its weight is $W_0=2(3-2x)x^{-2/3}Q^{-1/3}/3$, with $2\le\int W_0\le18$ by the lower bound $(2/3)x^{-2/3}$ and splitting at $1/2$ for the upper bound. The leading positive integral is at least $2/3$ since $e^{-y^3/3}\ge2/3$ for $0\le y\le1$. The omitted linear phase is $e^{-i\rho y(x/(\chi Q))^{2/3}}$. On $Q\ge10^{-4}$ its deviation costs at most $18/400$, using $\int_0^\infty y^2e^{-y^3/3}dy=1$. On the remaining interval use $W_0\le4Q^{-1/3}$ and $\int_0^\infty y e^{-y^3/3}dy\le1/2+1$ by splitting at 1. The cost is at most $18/400$ again. For the subtracted $1+x$ term put $t=x|s|$ and split at $(x/\chi)^{2/3}$ and at 1. Its cost is bounded by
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

The proof uses the loop expansion as prescribed in PC-847. Its scope is the specified Feynman-gauge quantity with vacuum OS electron normalization. In particular this conclusion gives no claim of a divergent physical inclusive rate or a divergent dressed pole. The ordinary self-energy graphs and the required counterterms exhaust the 1PI terms at this order. Diagrams with a single-photon connection to a tadpole are reducible. There is no finite phase or vacuum persistence factor in the construction.

The standalone file `verify_pc847.py` checks the one-interval characteristic and spin factors in (8), the free rank-one Gaussian moments in (20) and (22), the Clifford identities, the complete polarization polynomial, flow and moment identities, and the singular limits of the directly translated expressions using rational functions over Gaussian rationals, and compiles `PC847.lean` under Lean 4.35.0 (verifying the Schur, height-variance, and soft-moment bounds and the limiting nonexistence theorem under standard axioms only).

`generate.py` enumerates gamma words and constructs `moments.py` by symbolic source differentiation. The algebra of (22) also gives a practical integral at arbitrary field by replacing every $K_Y$ by $e^{i\Phi_Y} N_Y/U_Y^2$, every $K_1$ by the corresponding full one-loop integrand without the photon mass factor or $c$, and taking the field difference of the integrand in square brackets. Replace $\mathcal B_2$ by (20) and $c_{1,2}$ by (6). The numerical script `integral.py` evaluates this representation at $\chi=1$. It pairs field and vacuum at identical times, samples both characteristic photon scales, uses a logarithmic outer split-sum grid in the rainbow capped at 500000, and uses log-time product Gauss quadrature for (6). Ten fixed Sobol scrambles of $2^{20}$ points each give the following **diagnostic estimates**.

| $r$ | $f_1$ | $f_2$ |
|---|---|---|
| 0.1 | $-0.09932-0.54726i$ | $0.326+0.157i$ |
| 0.01 | $0.11492-0.87941i$ | $0.427+1.706i$ |
| 0.001 | $0.21041-0.98517i$ | $0.030+3.438i$ |
| 0.0001 | $0.24280-1.01850i$ | $-0.410+5.072i$ |

A replay of the first 2048 points of the three diagram groups with 45-digit arithmetic gives a maximum absolute change of $9.83\times10^{-12}$ in the component means relative to double precision at those same points. For the bubble alone the maximum is $5.10\times10^{-16}$. The small sample by itself has considerable quadrature error. The large calculation has sampling and truncation errors and the table is not interval-certified. None of these numbers enters (1) or the witness bound.

## Literature comparison and sources examined

The inputs for comparison are Physics Commons proposal 16 (Mingzhe Li, accepted as PC-847 on December 4, 2026) and the works below. Search date December 17, 2026. The prior results most closely related to the calculation are the older rainbow calculation, the known bubble, and the finite-mass one-loop and vertex representations. The distinction important for priority is the complete projected two-loop logarithmic coefficient **after** the crossed contribution and all vacuum counterterms. I found no earlier derivation of (1) or earlier resolution of PC-847 in the searched sources. There is no claim of priority for those individual older calculations.

* Mironov, Meuren and Fedotov, arXiv:2003.06909v4, DOI 10.1103/PhysRevD.102.053005, especially Table I, §§I–II and Appendix. The one-loop leading term and the polarization representation provide normalization checks. Their resummation treats the bubble subclass.
* Mironov and Fedotov, arXiv:2109.00634v1, especially (33) and discussion of Fig. 4. Di Piazza and Pătuleanu, arXiv:2106.13720v2, especially (18), (38). Di Piazza and Lopez-Lopez, arXiv:2006.15370v1, on the plane-wave vertex and its photon-mass regularization.
* Fedotov, arXiv:1608.02261v1, and Fedotov et al., arXiv:2203.00019v2, especially Table 1 and §9 of the arXiv text. The 1PI vertex graphs are missing from the historical table.
* Selivanov, Mironov, Alexeenko and Fedotov, arXiv:2605.12479v3, §§4–6. The cutting equations and the explicit polarization-graph calculation concern a different step from controlling all uncut graphs at positive photon mass. Lopez-Lopez, Audagnotto and Di Piazza, arXiv:2609.31366v1, §III, explicitly set infrared problems aside. Hartin, arXiv:2612.07436v2, concerns factorization of Furry-picture amplitudes.
* Podszus and Di Piazza, arXiv:1812.08673v2 and arXiv:2103.14637v1. Ilderton, arXiv:1901.00317v2. Heinzl, Ilderton and King, arXiv:2101.12111v2. Hernandez Acosta and Kämpfer, arXiv:2403.19034v3. These are relevant to high-energy versus high-intensity limits, damping, unitarity or nonlinear Compton scattering.
* Karbstein, arXiv:1709.03819v3. Ahmadiniaz, Edwards and Ilderton, arXiv:1901.09416v2. Edwards and Ilderton, arXiv:2010.02085v2. These address tadpoles, reducible terms and background-collinear corrections.
* Legacy journal scans from the JETP archive: Narozhny, Sov. Phys. JETP **28**, 371 (1969); Ritus, Sov. Phys. JETP **30**, 1181 (1970); Morozov and Narozhny, Sov. Phys. JETP **45**, 23 (1977); and Morozov, Narozhny, and Ritus, Sov. Phys. JETP **53**, 1103 (1981).

