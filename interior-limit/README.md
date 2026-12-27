# A fixed bulk point of a planar log gas in a smooth trap

The inverse temperature is fixed in the range $`0<\beta<2`$.

## Theorem

Let $`g(x)=-\log |x|`$. On $`(\mathbb R^2)^N`$ take the probability law proportional to

```math
\exp\!\left[-\beta\left(\sum_{i<j}g(z_i-z_j)+N\sum_i V(z_i)\right)\right]\,dz_1\cdots dz_N.
```

Assume that the laws exist and the empirical probability measures converge weakly in probability to the deterministic equilibrium measure $`\mu`$. Fix $`a`$ in the interior of its support, with positive continuous density at $`a`$. Define

```math
\rho_0=\lim_{\delta\downarrow0}\frac{\mu(B_\delta(a))}{\pi\delta^2}>0.
```

By continuity this equals $`\rho(a)`$. Take $`V`$ smooth near $`a`$ (local $`C^{20}`$ suffices). Then

```math
X=\sum_i\delta_{L(z_i-a)},\qquad L=\sqrt{N\rho_0},
```

converges to $`\mathrm{Gin}_\beta`$ in total variation on each fixed bounded Borel window. The result requires no symmetry of the trap, rate of macroscopic convergence or regularity of the droplet boundary.

[Armstrong and Serfaty, Corollaries 1.1 and 1.2](https://arxiv.org/pdf/1906.09848#page=8) distinguish a fixed observation point from a spatially averaged empirical field. [Boursier and Leblé (BL), §1.3](https://arxiv.org/pdf/2611.17174#page=7) discuss the difficulty for a nonuniform background. We first prove stationarity at the specified point. A stress identity controls the spatially constant part of the force from distant charges. Only after taking this local limit do we use a spatial average, in an auxiliary neutral disk. We use [BL, Theorem 2(i)](https://arxiv.org/pdf/2611.17174#page=3) on uniqueness of the free-energy minimizer. We need no uniqueness theorem for general Gibbs specifications.

**Related work.** Damböck's bulk analysis [1] and variational argument [2] address the quadratic soft trap and a hard-wall ensemble. The disk comparison in Section 6 adapts that method. The argument below establishes stationarity at a prescribed point of a locally nonuniform equilibrium background before identifying that limit by a disk comparison.

## 1. Counts and forces

Write $`x_i=L(z_i-a)`$, $`W(x)=NV(a+x/L)`$, $`\mathcal H=\sum_{i<j}g(x_i-x_j)+X(W)`$, and $`b=\Delta W/(2\pi)`$. Let $`B_t(y)`$ denote a disk and omit $`y`$ at the origin. Fix $`r>0`$ sufficiently small that $`B_{100r}(a)`$ lies in the smooth interior. In microscopic coordinates $`D^2W=O(1)`$ and $`D^3W=O(1/L)`$ there. Constants below are independent of $`N`$. We state estimates for large $`N`$.

For $`n_t=X(B_t(y))`$, $`y\in B_{10rL}`$, $`1\le t\le rL`$,

```math
\mathbb E[n_t{\bf1}_{n_t\ge q}]
\le C e^{Ct^2-cq}\mathbb E n_{6t}. \tag{1}
```

Fix the other particles and evaluate the remaining particle's conditional density at $`u\in B_t(y)`$. If $`n_t\ge q`$, at least $`q-1`$ other particles lie within $`2t`$ of $`u`$. On a circle about $`u`$ of radius between $`4t`$ and $`5t`$, the average log distance to each of them increases by at least $`\log 2`$, and no other log distance decreases on average. The trap costs at most $`Ct^2`$ by Taylor expansion. Jensen's inequality and averaging over the annulus bound the density at $`u`$ by $`Ct^{-2}e^{Ct^2-cq}`$ times its unrestricted integral on $`B_{6t}(y)`$. Integrate in $`u`$ and sum over labels.

Cover $`B_6(y)`$ by a fixed number of unit disks with centers within 7 of $`y`$. In (1) at $`t=1`$, choose $`q`$ so large that the number times the coefficient is below $`1/2`$. The mean count is at most $`q`$ plus half the largest neighboring mean. Iterate $`\lfloor rL/8\rfloor`$ times starting in $`B_{8rL}`$, bounding the last mean by $`N`$. This gives uniformly bounded unit means. Covering and (1) now give

```math
\Pr(n_t>Ct^2+s)\le Ce^{-cs},\qquad
\mathbb E e^{c n_t/t^2}\le C,\qquad y\in B_{2rL},\quad 1\le t\le rL/2. \tag{2}
```

Set $`L_v=\sum_i v(x_i)\cdot\nabla_i`$ and $`S_v=\beta L_v\mathcal H-X(\operatorname{div}v)`$. For a field supported in such a disk with $`|v|\le1,\ |Dv|\le 1/t`$,

```math
\mathbb E e^{c|L_v\mathcal H|/t}\le C. \tag{3}
```

Identify the plane with $`\mathbb C`$. Change variables by $`x\mapsto x+w v(x)`$, $`w=\epsilon e^{i\theta}/t`$, for small fixed $`\epsilon>0`$. This is an orientation-preserving diffeomorphism. The transformed density times its Jacobian divided by the original density has mean one. Average its logarithm with weights $`(1\pm\cos\theta)d\theta/(2\pi)`$. Each pair contributes the real part of the analytic logarithm of $`1+w(v_i-v_j)/(x_i-x_j)`$, times $`\beta`$. Only the linear mode survives. The remaining Taylor errors from the trap and Jacobian are bounded by $`C\epsilon^2 n_t/t^2`$. Jensen gives $`\mathbb E\exp(\pm\epsilon S_v/(2t)-C\epsilon^2 n_t/t^2)\le1`$ for both signs. Use Cauchy–Schwarz, (2) and $`|X(\operatorname{div}v)|\le C n_t/t`$.

For each deterministic anchor $`y_0\in B_{rL/8}`$ there is a random $`K\ge1`$ with $`\Pr(K>s)\le Ce^{-cs}`$, uniformly in the anchor, such that simultaneously

```math
J=K+\log(2+|y-y_0|+t),\quad n_t\le C(t^2+J),\quad |L_v\mathcal H|\le CtJ \tag{4}
```

for $`y\in B_{rL/2},\ 1\le t\le c_0 rL`$, and fields supported there with $`t^j\|D^j v\|_\infty\le1,\ 0\le j\le6`$. Here $`c_0`$ is a sufficiently small absolute constant. Indeed enlarge disks to dyadic sizes at integer centers. Expand a field by Fourier series on a larger square, multiplying the modes by a smooth cutoff equal to one on the disk. After division by $`C(1+|k|)`$ each real mode obeys (3) on a fixed enlargement. The union bound with threshold $`C[J+\log(2+|k|)]`$ sums over centers, scales and modes. Coefficients $`O((1+|k|)^{-6})`$ suffice. Use (2) also for unit counts near the disk, enlarging the range of centers by a fixed margin in the union bound. All these estimates were obtained under the original law.

## 2. A local electric field bound

For the sole purpose of defining an event, replace the macroscopic positions of particles with $`|x_i|<L^{1/2}`$ by $`a`$ in the empirical probability measure. Denote the resulting measure by $`\mu_N^*`$. Its bounded Lipschitz distance from the original is at most $`L^{-1/2}`$. Choose deterministic $`\epsilon_N\downarrow0`$ so that

```math
A_N=\{d_{\mathrm{BL}}(\mu_N^*,\mu)\le\epsilon_N\},\qquad \Pr(A_N)\to1 . \tag{5}
```

Use a star for the law conditioned on $`A_N`$. Every sequence of configurations in these events has the prescribed macroscopic limit. The event is a function of the exterior and the interior count alone. A diffeomorphism supported strictly inside the disk preserves the indicator exactly, as does interior resampling at fixed count. No derivative of a conditioning boundary occurs. For larger supports we transfer probability estimates such as (4), at cost at most two, without changing variables under the conditional law.

Let $`\eta`$ be a smooth radial probability density supported in the unit disk. Write $`p=\eta*X,\ U=W+g*p,\ G=\nabla U`$. We claim

```math
\sup_{y_0\in B_{rL/8}}\mathbb E_* |G(y_0)|^q\le C_q,\qquad 1\le q<\infty . \tag{6}
```

For the tests in (4), $`t\ge4`$, let $`D=\sup_{B_{2t}(y)}|G|`$. Then

```math
\left|\int p\,v\cdot G-L_v\mathcal H\right|
\le C(t^2+J)\big(L^{-1}+J/t+D/t\big). \tag{7}
```

Replace $`v`$ on each smeared particle by its central value, at cost $`CD/t`$ per particle. Radial averaging changes $`\nabla W`$ by $`O(L^{-1})`$. Two radial averages leave the pair gradient unchanged beyond distance two. The self term is zero by oddness. For near pairs symmetrize in their labels. The velocity difference cancels the singularity, costing $`O(1/t)`$ per pair. Unit counts from (4) bound the number of neighbors by $`CJ`$.

First consider sequences in (5) with $`K=o(L^{1/5})`$. Uniformly for $`u\in B_{r/3}`$,

```math
G(Lu)/L\longrightarrow \rho_0^{-1}
(\nabla V+\nabla g*\mu)(a+u). \tag{8}
```

Cut off distances below $`\delta`$ in macroscopic units. The far kernels form a uniformly bounded Lipschitz family for fixed $`\delta`$. Summing (4) over dyadic shells from radius one to $`\delta L`$, the omitted contribution including the smeared core is bounded by $`C\delta+C(K+\log L)/L`$. The same counts on macroscopic balls give locally bounded density for $`\mu`$, hence continuity of the limiting field.

The limiting field vanishes throughout this disk. To see this without assumptions on the outer obstacle, take a sequence in (5) with bounded $`K`$, which exists by the probability bounds. Test (7) with smooth fields in $`x/L`$, partitioned into finitely many disks of radius $`cL`$ with small fixed $`c`$. Divide by $`L^3`$. By (4), (7) and $`G=O(L)`$, the limit of the pairing of the field in (8) with $`\mu`$ against every such test is zero. Continuity and full support there imply vanishing. Taking divergence yields $`\rho=\Delta V/(2\pi)`$ locally, so $`b(0)=1`$ and $`b`$ is bounded below on a smaller disk. We may decrease $`r`$ and use the preceding bounds there.

We prove (6) by bounding $`|G(y_0)|/(1+K)^{10}`$ on (5). Suppose instead that it diverges along a sequence of configurations and anchors. The smoothed gradient kernel is bounded, so $`|G(y_0)|=O(L^2)`$ and $`K=o(L^{1/5})`$. Thus $`H_{\max}=\sup_{B_{rL/3}}|G|=o(L)`$ by (8). Starting at $`y_0`$, at field strength $`H`$ move to a point of strength greater than $`2H`$ within

```math
d(H)=\min(H^2,\sqrt{HL})
```

if one exists. The distance already traveled plus the next search radius is bounded by $`C\sqrt{LH_{\max}}=o(L)`$ by geometric summation. This proves inductively that every search stays in the disk. The procedure terminates since the field is bounded. At its last point $`y_*`$ with strength $`H`$, the other geometric sum gives $`|y_*-y_0|\le CH^2`$. We have $`H\to\infty,\ H/L\to0,\ K=o(H^{1/10})`$, and $`|G|\le2H`$ on a disk of radius $`d(H)\gg H`$.

Set $`u_H(z)=[U(y_*+Hz)-U(y_*)]/H^2,\ p_H(z)=p(y_*+Hz)`$. On compact sets the gradients are bounded by two and $`\Delta u_H=2\pi(b(y_*+Hz)-p_H)`$. For $`s\ge H^{-1}`$, (4) gives mass at most $`Cs^2+C(K+\log H)/H^2`$ in a disk of radius $`s`$ on such sets, with $`p_H\le C(K+\log H)`$. Thus a weak limit $`p_\infty`$ is bounded. In the local Newton potential the gradient contribution from distances below $`\delta`$ is at most $`C\delta+C(K+\log H)/H`$ by dyadic summation and the core bound. The remaining smooth truncation converges uniformly. Subtracting this local potential on a larger disk leaves harmonic functions with locally bounded gradients. Interior estimates and the normalization at zero give subsequential $`C^1_{\mathrm{loc}}`$ convergence. Test (7) at scale $`t\asymp H`$ and divide by $`H^3`$. Now $`J=O(K+\log H)`$ and $`D\le2H`$, so (4) and (7) give, on the entire plane,

```math
\begin{gathered}
p_\infty\nabla u=0,\quad \Delta u=2\pi(b_*-p_\infty),\\
|\nabla u|\le2,\quad |\nabla u(0)|=1,\qquad b_*=\lim b(y_*)>0.
\end{gathered}\tag{9}
```

Where the gradient is nonzero its components are harmonic. Its norm is subharmonic there and satisfies the local submean inequality at its zeros by nonnegativity. Bounded subharmonic functions on the plane are constant. Hence $`|\nabla u|\equiv1,\ p_\infty=0`$. A positive constant Laplacian contradicts bounded flux per unit circumference on large disks. This proves the deterministic bound $`C(1+K)^{10}`$ on (5).

The bound is pointwise in the deterministic anchor, with constants uniform in that anchor. For each such $`y_0`$ take the variable $`K`$ from (4) under the original law. Once $`K`$ is fixed, (4) already controls the centers and radii chosen in the doubling argument. Transferring its tail to the law conditioned on (5) costs at most a factor of two for large $`N`$. Taking moments at this one $`y_0`$ and then the supremum proves precisely (6). This argument does not estimate the expectation of the maximum over a macroscopic set of anchors.

## 3. Removing the constant field and flattening the background

Set $`R=L^{1/4}`$. Any fixed multiple of $`R`$ fits inside the conditioning disk for large $`N`$. In the following test estimates allow centers and radii in $`B_{C_0R}`$ and $`[1,C_0R]`$, respectively, for any fixed $`C_0`$. In particular we can enlarge the disks by fixed factors before taking $`N\to\infty`$. Write $`Z_b=X-b\,dx,\ Z=X-dx,\ E=\nabla W+\nabla g*X`$, the last field locally integrable. Norms in this section are under the conditioned law.

For smooth $`f_t`$ supported on such a disk, with $`t^j\|D^j f_t\|_\infty\le1`$ for $`0\le j\le2`$, and any fixed smooth radial probability kernel scaled to that disk as $`\chi_t`$, we have

```math
\|Z_b(f_t)\|_2+\|Z(f_t)\|_2\le C,\qquad
\left\|\int\chi_t E\right\|_2\le C/t. \tag{10}
```

Indeed for the first-derivative tests of (3), $`\|\int pv\cdot G\|_2\le Ct`$. To check this, in (7) bound the velocity replacement error instead by $`Ct^{-1}\int_{B_{2t}(y)}p|G|`$, with norm $`O(t)`$ by (2), (6) and Hölder. The near-pair count is bounded by a sum of squares of counts on $`O(t^2)`$ fixed-size disks, with norm $`O(t^2)`$. The trap costs $`O(t^2/L)`$ in norm and (3) bounds the force itself. Bounded scales follow directly. Since $`G`$ is curl-free and $`\operatorname{div}G=2\pi(b-p)`$, integration by parts gives

```math
\int b v\cdot G=\int p v\cdot G-
\frac1{2\pi}\int Dv:(G\otimes G-|G|^2 I/2).
```

The last term has norm $`O(t)`$ by (6) and the derivative bound on $`v`$. Test with $`v=t\nabla f_t/b`$ and $`v=t^2\chi_t e_j/b`$, rescaled by fixed constants if necessary. This proves (10) with $`p,G`$ in place of $`X,E`$ and background $`b`$. Radial smearing costs $`Ct^{-2} X(B_{2t}(y))`$ for the count test. The difference $`\nabla g-\eta*\nabla g`$ is integrable, compactly supported and has integral zero. Its convolution with $`\chi_t`$ is $`O(t^{-3})`$, so the averaged field costs $`O(1/t)`$ in norm. Finally $`\left|\int f_t(b-1)\right|\le C R^3/L=o(1)`$.

Take a radial smooth $`\theta_t=\theta(\cdot/t)`$ equal to one on $`B_{4t}`$ and zero off $`B_{8t}`$, between zero and one. For $`1\le t\le R`$ define

```math
h_t=E-\nabla g*(\theta_t Z)
=\nabla W+\nabla g*((1-\theta_t)X)+\nabla g*\theta_t .
```

For the full field we claim

```math
\left\|\sup_{B_{2t}}\big(|h_t|+t|Dh_t|\big)\right\|_2\le C/t. \tag{11}
```

First replace $`Z`$ by $`Z_b`$ in the definition of $`h_t`$. The resulting field is harmonic componentwise on $`B_{4t}`$. At any point of $`B_{3t}`$, average it with a radial kernel of radius $`t/2`$. By (10) the $`E`$ term costs $`C/t`$. The other term tests $`Z_b`$ against $`\theta_t`$ times a translate of the averaged gradient kernel, whose derivatives of orders $`j=0,1,2`$ are $`O(t^{-1-j})`$ by scaling. Use (10) at radius $`8t`$. Harmonic interior bounds from the spatial mean square on $`B_{3t}`$ give (11) for this harmonic field. To return to $`h_t`$ subtract $`\nabla g*[\theta_t(b-1)]`$. Its supremum plus $`t`$ times its derivative supremum on $`B_{2t}`$ is $`O(t^2/L)`$ because the source is $`O(t/L)`$, its derivative $`O(1/L)`$, and one may move the derivative onto the source. Since $`R^3/L\to0`$, this proves (11). In particular the constant mode is controlled by the second test in (10), independently of any field difference estimate.

## 4. Stationarity at the prescribed point

For a unit vector $`e`$ choose a divergence-free smooth $`v_l`$ equal to $`e`$ on $`B_l`$ and zero off $`B_{2l}`$, by cutting off a linear stream function. Derivatives of order $`j`$ are $`O_j(l^{-j})`$. For $`1\le l\le m\le R`$, write $`v=v_l,\ w=v_m,\ a_{vw}=Dw\,v,\ \sigma=\theta_R Z`$. Then

```math
\begin{aligned}
\mathbb E_* S_vS_w&=\beta\mathbb E_* L_v L_w\mathcal H,\\
L_v L_w\mathcal H
&=\tfrac12\iint' K(x,y)\,d\sigma(x)d\sigma(y)\\
&\quad +(X|_{B_{3R}})\big(w\cdot Dh_R\,v+h_R\cdot a_{vw}\big),\\
K(x,y)&=D^2g(x-y)[v(x)-v(y),w(x)-w(y)]\\
&\qquad +\nabla g(x-y)\cdot(a_{vw}(x)-a_{vw}(y)).
\end{aligned}\tag{12}
```

The prime omits particle self-pairs. For the first identity use $`\mathbb E_* S_v F=\mathbb E_* L_v F`$ with $`F=S_w`$. Both flows preserve area and (5). For the second, split $`X`$ into $`\theta_R X`$ and its immobile complement. The weights of particles are constant along both flows. The measure $`\theta_R dx`$ is invariant. Therefore one may differentiate the centered pair energy by transporting both arguments. Its particle-background term differentiates the one-body potential $`-g*\theta_R`$, canceled by the plus sign in $`h_R`$. The remaining exterior and trap terms give exactly the displayed one-body term. One can take mixed derivatives along successive flows, first moving by $`v`$ then by $`w`$. The relative displacements and their mixed derivative are Lipschitz differences. The log ratios and their first two derivatives are bounded off the diagonal for each fixed $`N`$, justifying differentiation without a contact term.

We show

```math
|\mathbb E_* S_{v_l}S_{v_m}|\le C l/m. \tag{13}
```

By (2), (11), the one-body term costs $`Cl^2(R^{-2}+(mR)^{-1})\le 2Cl/m`$. At least one leg of $`K`$ lies in $`B_{2l}`$, and $`|K|\le C/(lm)`$ by velocity differences and $`\|Da_{vw}\|_\infty\le C/(lm)`$. At distances below two, unit count second moments bound the expected absolute integral by $`Cl/m`$, including continuous legs.

Here are details for separated pairs. Use a smooth dyadic partition at distances comparable to $`d\ge1`$. In a pair of boxes, after independent scaling of the variables to unit size, suppose derivatives through order 12 of the localized kernel are bounded by $`M`$. Its integral against $`\sigma\otimes\sigma`$ has absolute first moment at most $`CM`$. Indeed extend on a slightly larger periodic box and insert smooth one-leg cutoffs equal to one on the support. Fourier coefficients are bounded by $`CM(1+|k|+|k'|)^{-12}`$. Each leg costs $`C(1+|k|)^2`$ or $`C(1+|k'|)^2`$ in $`L^2`$ by (10), including the factor $`\theta_R`$ since box sizes are $`O(R)`$. Cauchy–Schwarz and summation in four dimensions suffice.

* For $`d\le 32l`$, use boxes of size $`d`$ and bounded overlap. There are $`O((1+l/d)^2)`$ relevant pairs. Under scaling, the differences of $`v,w,a_{vw}`$, including the indicated derivatives, are bounded respectively by $`Cd/l,Cd/m,Cd/(lm)`$. With the log derivatives this gives $`M=C/(lm)`$.
* For $`d>32l`$ distinguish the inner leg. It fits in a box of size $`O(l)`$ and the other in one of size $`O(d)`$. There are a bounded number of box pairs. The $`w`$ difference costs $`Cd/m`$ in scaled derivatives when $`d\lesssim m`$. When $`d\gg m`$, the outer $`w`$ is zero and the difference costs $`O(1)`$. The $`v`$ difference costs $`O(1)`$ and $`a_{vw}`$ costs $`O(1/m)`$, giving $`M=C/(dm)`$.

These dyadic sums are $`O(l/m)`$ and $`O(1/(lm))`$, respectively. This proves (13).

For fixed $`s`$ and displacement $`h\ne0`$, take $`e=-h/|h|`$, and average the fields at dyadic scales from $`s+|h|+1`$ up to $`R`$. With $`J_0`$ scales, (13) gives $`\|S_{\bar v}\|_2\le C/\sqrt{J_0}`$. For the flow $`\Phi_\tau`$ of $`\bar v`$, differentiate the expectation of a smooth bounded observable composed with $`\Phi_\tau`$ and use integration by parts against $`S_{\bar v}`$. The derivative is bounded by the supremum norm times $`\mathbb E_*|S_{\bar v}|`$. Approximation gives the same integrated bound in total variation. Every trajectory ending in $`B_s`$ at time $`|h|`$ translates exactly, by following it backwards. Consequently

```math
d_{\mathrm{TV}}\big(\mathcal L_*(X|_{B_s}),\mathcal L_*((X-h)|_{B_s})\big)
\le C|h|/\sqrt{J_0}\ \longrightarrow 0 . \tag{14}
```

For the original law add at most $`2\Pr(A_N^c)`$.

## 5. Passing the conditional law to a subsequence

The count bounds give tightness. The first two factorial moment densities are locally bounded, uniformly on the interior scales used above. For the original law, fix all other particles and average the density in one coordinate over a unit disk about its given value. Remove the affine Taylor part of the trap by a holomorphic exponential. The remaining distance factors times that exponential are the modulus of a holomorphic function to power $`\beta`$, and the Taylor remainder is bounded. The submean inequality therefore controls the value by a constant times its local integral. Repeat in the second coordinate, integrate the other labels and sum over distinct labels. The resulting expectations of products of unit counts are bounded by (2). Conditioning costs at most a factor two. These bounds pass to a vague limit $`P`$ by local uniform integrability. In particular it is simple, with no particles on fixed circles. By (14) it is stationary.

For smooth compactly supported $`f`$, (10) gives, in the limit,

```math
\|X(f(\cdot/t))-t^2\textstyle\int f\|_{L^2(P)}\le C_f,\qquad t\ge1. \tag{15}
```

Here and below $`X`$ also denotes the canonical configuration. Taking expectations at arbitrarily large $`t`$ gives intensity one. Write $`\nu`$ for the covariance spectral measure defined by $`\mathbb E_P|Z(f)|^2=\int|\widehat f|^2d\nu`$, with Fourier phase $`e^{-ik\cdot x}`$. It exists by the spectral representation of translation-invariant positive definite distributions, since unit second moments are bounded. Test with $`\widehat f`$ bounded below in modulus near zero. For $`t\le1`$ the squared norm on the left of (15) is $`O_f(t^2)`$ by the factorial bounds. Scaling and summing shells give

```math
\begin{gathered}
\nu(B_u)\le C\min(u^4,u^2),\\
\int (|k|^{-5/2}+|k|^{-3})\,d\nu(k)<\infty,\\
\operatorname{Var}_P X(B_s)\le Cs\quad(s\ge1).
\end{gathered}\tag{16}
```

For the last estimate use smooth approximation and the disk transform bound $`|\widehat{\mathbf1_{B_s}}(k)|^2\le Cs|k|^{-3}`$ from the Bessel formula.

Fix $`B=B_s`$, condition on its exterior and count $`n`$, and put

```math
F(Y,\alpha)=\tfrac12\iint' g(x-y)\,d(Y-\alpha)(x)d(Y-\alpha)(y).
```

For $`2s+1<t\le R`$, the conditional energy of the interior $`Y`$ under the starred law, relative to uniform binomial reference and up to constants, is

```math
\begin{gathered}
F(Y,\mathbf1_B dx)+
\int_B dY(x)\left\{\int_{B^c}\theta_t(y)\log\frac{|y|}{|x-y|}\,dZ(y)
+H_t(x)\right\},\\
\nabla H_t=h_t,\quad H_t(0)=0.
\end{gathered}\tag{17}
```

An anchored primitive of $`h_t`$ in the finite system is

```math
\begin{aligned}
H_t(x)={}&W(x)-W(0)\\
&+\int [g(x-y)-g(-y)](1-\theta_t(y))\,dX(y)\\
&+\int [g(x-y)-g(-y)]\theta_t(y)\,dy.
\end{aligned}\tag{17a}
```

The exterior particle integral has support at positive distance from $`B`$. Adding the exterior $`\theta_t Z`$ potential in (17) leaves the positive inner background potential $`+\int_B[g(x-y)-g(-y)]\,dy`$, which cancels the negative background term in $`F(Y,\mathbf1_B dx)`$ up to a constant at fixed count. Thus $`h_t`$ depends only on the exterior. The conditioning event (5) is constant over these interior choices. Omitting $`H_t`$ changes the conditional probability kernel in expected total variation by at most $`C_s/t`$. The energy oscillation is at most $`2sn\sup_B |h_t|`$, so use (11), the count second moment and the bound $`\min(1,e^{\beta\,\mathrm{osc}}-1)\le C_\beta\,\mathrm{osc}`$.

Under $`P`$, take $`t`$ dyadic. The gradient of the potential from $`(\theta_{2t}-\theta_t)Z`$ is harmonic in $`B_{2t}`$. At each point of $`B_{2t}`$ its kernel has size $`O(1/t)`$ with uniformly bounded scaled derivatives after multiplication by $`t`$. By (10) passed to the limit and the harmonic interior estimate, the $`L^2(P)`$ norm of its supremum on $`B_s`$ is $`O(1/t)`$. Potentials anchored at zero thus converge uniformly there almost surely and in $`L^2`$ of the supremum, with tail $`O_s(1/t)`$. This assertion concerns the distant shells only. The finitely many nearer exterior particles have positive distance from the closed disk almost surely. The same oscillation argument controls the limiting kernel truncation.

For fixed $`t`$, couple the locally weakly convergent configurations so they converge vaguely almost surely. The counts in $`B`$ eventually agree and the finitely many exterior points in the cutoff can be matched, since boundary circles are empty almost surely. Conditional densities without $`H_t`$ contain nonnegative powers of distances and a fixed bounded background weight. They converge in $`L^1`$ on $`B^n`$ by samplewise domination, with strictly positive limiting normalizer. The normalized kernels converge in total variation, also in expectation since distances of laws are bounded. Apply this to the finite resampling identity against continuous local tests of the interior, multiplied by bounded continuous local tests of the exterior and the count. First pass to the subsequence at fixed $`t`$, then send $`t\to\infty`$. A monotone class argument gives the conditional law (17) under $`P`$ with the limiting exterior potential and no remainder. For each fixed disk $`B_s`$, this statement holds for almost every exterior and interior count under their joint marginal. The limiting potential is defined by the fixed smooth dyadic cutoffs on a full-measure set for that disk. No assertion is made for arbitrary exterior configurations. Write $`K^t_N`$ and $`K^t`$ for the two conditional kernels with the exterior field cut off at $`t`$, on the coupled configurations. With counts included in the kernels, the marginal laws on the disk satisfy

```math
d_{\mathrm{TV}}\big(\mathcal L_*(X|_B),P_B\big)
\le 2C_s/t+\mathbb E\,d_{\mathrm{TV}}(K^t_N,K^t).
```

At fixed $`t`$ the last term tends to zero by the coupling just constructed. Letting the dyadic cutoff grow proves total variation convergence on $`B`$ along this subsequence.

## 6. Identifying the stationary law

Only now let $`s\to\infty`$ in $`P`$. Put $`A=\pi s^2,\ n=X(B),\ d=n-A`$. On the same disk let $`G_n`$ have energy $`F(Y,(n/A)\mathbf1_B dx)`$ and count $`n`$, with $`G_0`$ concentrated on the empty configuration. Write $`Q_s=\sum_n P(X(B)=n)G_n`$. We use the spectral comparison of [BL, §6](https://arxiv.org/pdf/2611.17174#page=38) and the disk comparison in Damböck [3, Eq. (U3)], allowing the reference background to vary with the actual count.

The potential of uniform probability on $`B`$ is a constant minus $`|x|^2/(2s^2)`$ inside. Subtracting the reference energy in (17) leaves, up to a constant at fixed count,

```math
\begin{gathered}
Y_{\mathrm{out}}+dT,\\
Y_{\mathrm{out}}=\int_B dX(x)\int_{B^c}\log\frac{|y|}{|x-y|}\,dZ(y),\\
T=\int_B(1/4-|x|^2/(2s^2))\,dX(x).
\end{gathered}\tag{18}
```

The exterior potential is harmonic on the disk and vanishes at zero. Thus $`G_n(Y_{\mathrm{out}})=0`$ by rotational symmetry for each exterior in the full-measure set specified in Section 5. The density ratio with respect to $`G_n`$ is $`e^{-\beta(Y_{\mathrm{out}}+dT)}/Z_{\mathrm{rel}}`$. Jensen gives $`-\log Z_{\mathrm{rel}}\le\beta d G_n(T)`$. Convexity upon mixing over exteriors at fixed count gives

```math
D(P_B\Vert Q_s)\le\beta\,\mathbb E_P[dG_n(T)-dT-Y_{\mathrm{out}}]. \tag{19}
```

Local absolute integrability follows from the two-point bound and local integrability of the logarithm, and integrability at infinity from the shell estimate after (17) and Cauchy–Schwarz.

**Radial errors.** By (16), $`\|d\|_2+\|T\|_2\le C\sqrt{s}`$ for $`s\ge1`$. Indeed $`T=s^{-2}\int_0^s X(B_u)u\,du-n/4`$, with zero mean. We need only

```math
G_n(|T|)\le C\sqrt{n\log(2+n)}. \tag{20}
```

Rescale to the unit disk with uniform probability $`\alpha`$. Rescaling adds only a constant at fixed count. The Gibbs variational inequality against uniform binomial reference gives
$`G_n F(X,n\alpha)\le-(n/2)\iint g(x-y)\,d\alpha(x)d\alpha(y)`$.
For $`n\ge1`$ spread each point on a circle of radius $`n^{-1/2}`$, obtaining $`\widetilde X`$. Two applications of circular averaging can only reduce distinct pair energies. The self energies cost $`O(n\log(2+n))`$, and the background costs $`O(n)`$ since $`\nabla (g*\alpha)`$ is Lipschitz across the circle bounding the disk. For $`\xi=\widetilde X-n\alpha`$ neutrality and integration by parts therefore give

```math
\begin{gathered}
G_n\!\left[\frac1{4\pi}\int|\nabla(g*\xi)|^2\right]\\
=G_n\!\left[\tfrac12\iint g(x-y)\,d\xi(x)d\xi(y)\right]\le Cn\log(2+n).
\end{gathered}
```

Extend the test in $`T`$ smoothly to compact support, retaining zero mean against $`\alpha`$. Smearing changes its sum by $`O(1)`$ by Taylor expansion. Pairing it with $`\xi`$ and using Cauchy–Schwarz proves (20). Since $`\mathbb E_P[n\log(2+n)]\le CA\log(2+A)`$ by (16) and $`\log(2+n)\le\log(2+A)+n/A`$, the two radial terms in (19) together cost $`O(s^{3/2}\sqrt{\log(2+s)})`$.

**Cross-boundary error.** Let $`\Gamma=\delta_0+(r_2(u)-1)\,du`$ be the reduced covariance, with $`r_2(y-x)`$ the bounded stationary two-point factorial density. Insert the exterior cutoff $`\theta_M`$ in (18). Centering the inner measure is harmless by the mean value property. Stationarity gives

```math
\begin{gathered}
\mathbb E_P Y_{{\mathrm{out}},M}=\int J_{s,M}\,d\Gamma,\\
J_{s,M}(u)=\int_{x\in B,\ x+u\notin B}
\theta_M(x+u)\log\frac{|x+u|}{|u|}\,dx ,\\
J_{s,M}(0)=0 .
\end{gathered}
```

Without a cutoff the kernel $`J_s`$ is continuous, supported on $`B_{2s}`$ up to its boundary, and
$`|\widehat J_s(k)|\le Cs^{3/2}|k|^{-5/2}`$ by [BL, Lemma 6.4, (6.7)–(6.8)](https://arxiv.org/pdf/2611.17174#page=38), scaling and division by $`|k|^2`$. For fixed $`s`$, $`M\gg s`$, the difference $`J_{s,M}-J_s`$ is supported at $`|u|\asymp M`$. Indeed away from the cutoff transition the integral over the whole disk is zero there by harmonic averaging. The derivatives of the difference of order $`j`$ are $`O_{s,j}(M^{-1-j})`$, since the log ratio on that annulus is $`O_s(M^{-1})`$ with the corresponding derivative bounds. Thus its Fourier transform is bounded by $`C_{s,j} M(1+M|k|)^{-j}`$, with integral against $`\nu`$ of order $`O_s(M^{-3})`$ by (16) for $`j>4`$. The spectral pairing for these continuous compactly supported kernels follows by smooth convolution, using uniform convergence on a common compact set and the integrable Fourier bounds. As the truncated random variables converge in $`L^1`$ along dyadic cutoffs, (16) and (19) yield

```math
|\mathbb E_P Y_{\mathrm{out}}|\le Cs^{3/2},\qquad
D(P_B\Vert Q_s)\le Cs^{3/2}\sqrt{\log(2+s)}=o(A). \tag{21}
```

No absolute integrability of the covariance at infinity was used.

**Returning to the prescribed point.** Take $`0\le f\in C_c^\infty`$, put $`F_f(X)=\exp[-X(f)]`$ and

```math
U_s(X)=A^{-1}\int_B F_f(X|_B-x)\,dx ,
```

where subtraction translates the configuration. For $`n>0`$ dilate the disk and particles under $`G_n`$ by $`\lambda=\sqrt{n/A}`$. The result is the neutral unit-density disk of area $`n`$. In macroscopic coordinates on the area-one closed disk the potential in [Leblé and Serfaty (LS), Theorem 1 and (1.6)–(1.8)](https://arxiv.org/pdf/1502.02970#page=4) is $`\pi|u|^2`$ inside and $`+\infty`$ outside. Their double sum with factor $`\beta/2`$ gives exactly our Gibbs weight up to normalization. The uniform probability is the equilibrium measure by the disk potential formula. [LS, H1–H5](https://arxiv.org/pdf/1502.02970#page=11) hold by lower semicontinuity, compact confinement, positive capacity, constant density and smooth circular boundary with exponent zero.

The LS tagged empirical field has a good rate function at speed $`n`$. Its finite-rate fibers are stationary and have intensity one almost everywhere by [LS, §§2.7–2.8 and Lemma 3.2](https://arxiv.org/pdf/1502.02970#page=19). For this unit-area uniform disk the rate integrates the excess unit-density free energy of those fibers. [BL, §6.1](https://arxiv.org/pdf/2611.17174#page=35) uses half the LS electric energy, hence the same inverse temperature. By BL Theorem 2(i) all zero-rate fibers equal $`\mathrm{Gin}_\beta`$ almost everywhere. The statistic $`U_{\lambda s}(\lambda X)`$ is the bounded continuous test $`F_f`$ of that empirical field ignoring its tag. Goodness and the closed-set upper bound make a fixed deviation $`\epsilon>0`$ from $`\mathrm{Gin}_\beta(F_f)`$ have probability at most $`e^{-c_\epsilon n}`$ for all sufficiently large $`n`$.

On $`|n-A|\le A^{3/4}`$, changing variables in the spatial average gives uniformly

```math
|U_{\lambda s}(\lambda X)-U_s(X)|
\le (n/A)\int |f(\lambda z)-f(z)|\,dz=o(1).
```

Intersect this count band with $`|U_s-\mathrm{Gin}_\beta(F_f)|\ge2\epsilon`$ to form $`D_s`$. Then $`Q_s(D_s)\le e^{-c'_\epsilon A}`$. Binary entropy contraction and (21) give

```math
P(D_s)\le [D(P_B\Vert Q_s)+\log 2]/(c'_\epsilon A)=o(1).
```

The count band has $`P`$-probability tending to one by (16). Thus $`\mathbb E_P U_s\to\mathrm{Gin}_\beta(F_f)`$. By stationarity already proved at the fixed point, $`\mathbb E_P U_s=P(F_f)+O_f(s^{-1})`$, since only anchors near the boundary can see the restriction. The Laplace functionals identify $`P`$.

Every subsequence has a further subsequence with this limit and the disk total variation convergence of Section 5. Conditioning changes any marginal by at most $`\Pr(A_N^c)`$. Restricting a disk to a bounded Borel subset contracts total variation. This proves the theorem. The identification uses only BL Theorem 2(i) in the stated inverse temperature range.

## Related manuscripts

[1] Jacob Damböck, *Arbitrary bulk centers and the hard wall*, opening estimates, revision `d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3`.

[2] Jacob Damböck, *The unaveraged bulk limit minimizes free energy at all temperatures*, revision `d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3`.

[3] Jacob Damböck, *A variational argument for arbitrary bulk centers*, Eq. (U3), revision `33325dd3bd8f244466cfcf75e850c1982796b1cf`.
