# A single two-droplet potential rules out a smooth free energy expansion at every positive coupling

[English PDF](proof.pdf) · [中文全文](zh.md)

**Theorem.** Independently of both the particle number $`n`$ and the coupling $`\beta`$, one can choose a smooth confining potential $`V`$ whose equilibrium measure is supported on two disjoint droplets, each with one hole and half the total mass. Both droplets have smooth boundaries. On each component the density is strictly positive and extends smoothly to the boundary. Define

```math
\begin{gathered}
Z_{n,\beta}=\int_{\mathbb C^n}\prod_{i<j}|w_i-w_j|^\beta
 e^{-\beta n\sum_iV(w_i)}\prod_i d^2w_i,\\[3pt]
\delta^2 f_n=f_{n+1}+f_{n-1}-2f_n .
\end{gathered}
```

Let $`A_\beta=-\beta(9/16+\log 2/8)=\lim n^{-2}\log Z_{n,\beta}`$ and $`D_n=\delta^2(\log Z_{n,\beta}-A_\beta n^2)`$. For the single potential defined in (2), we have

```math
\boxed{\displaystyle
\forall\,\beta\in(0,\infty),\qquad
\liminf_{n\to\infty} D_n<0<\limsup_{n\to\infty}D_n .}
\tag{1}
```

Thus, for any fixed real $`\beta>0`$, even if the coefficients may depend arbitrarily on $`\beta,V`$, there are no constants $`B,C,D,E`$ such that

```math
\log Z_{n,\beta}
=A_\beta n^2+\tfrac{\beta}{4}n\log n+Bn+C\sqrt n+D\log n+E+o(1).
```

Every term on the right except the quadratic term has second difference tending to zero. Equation (1) also rules out any alternative remainder whose second difference tends to zero. It does not identify the first order at which the expansion fails, settle the boundedness or periodicity of the remainder, or assign signs to the two parities. We make no claim that the lower bound is uniform in $`\beta`$. Section 5 gives explicit bounds in both directions. For example, if $`\beta\log 2/4\ge1`$, the absolute values of the limit superior and the limit inferior are both at least $`\beta\log 2/4-1/2`$.

This settles the universality question when disconnected supports are allowed. The counterexample leaves open the form of a corrected expansion for disconnected supports and does not address connected supports. [Byun, Hedenmalm, Wennman, and Yoo, Theorem 1.1](https://arxiv.org/pdf/2612.34400#page=4) obtained the expansion through the constant term for $`\beta=2`$ under Assumption A with connected support. [Zabrodin and Wiegmann, just before (4.14)](https://arxiv.org/pdf/hep-th/0601009#page=12) restrict attention to connected supports. For $`\beta=2`$, formulas for oscillations at a fixed potential are already available in [Ameur, Charlier, and Cronvall, Theorem 1.1, (1.19)](https://arxiv.org/pdf/2312.13904#page=5) and [Byun, Corollary 1.2, (1.27)](https://arxiv.org/pdf/2508.00316#page=5). For general real couplings we retain all integer allocations of the particles between the two components. The identical single-annulus weights of the two branches turn an alternating sum into the square of a real number. If the second differences were too small in either direction, this sum would be strictly negative.

## 1. The fixed potential and the masses of the two components

Fix $`\beta>0`$ throughout and suppress the corresponding subscript. Write $`\Delta(x)=\prod_{i<j}(x_i-x_j)`$. Set $`R=1/2`$ and $`b=\log R`$. With $`\eta(t)=e^{-1/t}`$ for $`t>0`$ and $`\eta(t)=0`$ for $`t\le0`$, define $`h_{a,c}(r)=\eta(r-a)/[\eta(r-a)+\eta(c-r)]`$. Let

```math
\begin{aligned}
v(r)&=1+h_{1/8,1/4}(r)
  \left[\frac{r^2}{2R^2}-\frac12\log(r/R)-1\right],\\
Q(r)&=(1-h(r))v(r)+h(r)\,[v(1/r)+\log r],
            \qquad h=h_{5/8,\,8/5},\\
V(w)&=Q(|1+1/w|)+\log|w|+|w|^2 h_{4,5}(|w|).
\end{aligned}\tag{2}
```

Take the smooth extensions at all removable singularities. The function $`Q`$ equals 1 near zero. For the potential $`V`$, the local expression near $`w=0`$ is $`1+\log|1+w|`$ and that near $`w=-1`$ is $`1+\log|w|`$. It grows quadratically at infinity. We use $`Q`$ only to verify the equilibrium conditions.

Let $`S=\{R/\sqrt2\le|x|\le R\}`$ and let $`\nu`$ be the uniform area probability measure on $`S`$. Define

```math
\phi(z)=1/(z-1),\quad
f(x)=\phi(x)=-1/(1-x),\quad g(y)=\phi(1/y)=y/(1-y).
```

The equilibrium measure is $`\mu=(f_*\nu+g_*\nu)/2`$. To verify this, write $`\ell_\rho(z)=\int\log|z-z'|\,d\rho(z')`$. In the $`z`$-plane, first consider $`\mu_0=(\nu+\iota_*\nu)/2`$, where $`\iota(z)=1/z`$. Circular averaging gives $`\partial_s\ell_{\mu_0}(e^s)=\mu_0\{|z|\le e^s\}`$. On the inner annulus $`S`$, this is precisely $`e^{2s}/R^2-1/2=v_s`$, where the subscript $`s`$ denotes differentiation with respect to $`\log r`$. On the outer annulus $`\iota(S)`$, the slope is one minus the slope at the inverted radius. At the two endpoints $`R,1/R`$ of the gap, the common tangent is $`1/2+(s-b)/2`$. Both branches lie strictly above it throughout the gap. In the inner hole, $`v`$ lies strictly above $`v(R/\sqrt2)`$ since both functions being interpolated lie strictly above the minimum there. Inversion gives the same strict inequality in the outer tail. Thus $`\ell_{\mu_0}-Q`$ attains its common maximum precisely on the two annuli, with no additional contact points in the gap.

The identity

```math
\log|\phi(z)-\phi(z')|=\log|z-z'|-\log|z-1|-\log|z'-1|
```

shows that $`\ell_\mu-V`$ is the original logarithmic potential minus the original external field, expressed in the new coordinates, up to a constant and a nonpositive correction in the far tail. Let $`D=\{1/4\le|x|\le5/8\}`$ and $`K=f(D)\cup g(D)`$. The two bands are disjoint, and $`K\subset\{|w|\le8/3\}`$, so the correction vanishes throughout both bands. The point $`w=0`$ inherits the strict inequality from the original outer tail. Applying the [equilibrium criterion of Leblé and Serfaty, 1609.08088v4, (1.9)–(1.12)](https://arxiv.org/pdf/1609.08088v4#page=3) with external potential $`2V`$ in their convention, we find that the contact set and the support both equal $`\Sigma=f(S)\cup g(S)`$. The map $`w\mapsto-1-w`$ interchanges the two components. On each, the density equals $`1/(\pi R^2)`$ times the area Jacobian of the corresponding inverse map. The support has four circular boundary curves and Euler characteristic zero. We do not require the background density to be strictly positive on the entire plane.

Let $`F(s)=\nu\{\log|x|\le s\}`$. Hereafter integrals with unspecified endpoints are over $`[\log(R/\sqrt2),b]`$. Write $`\bar v=\int v\,d\nu`$ and $`I=\int F^2ds`$. Angular averaging gives the logarithm of the larger of two independent radii, so $`\iint\log|x-y|\,d\nu(x)d\nu(y)=b-I`$. For particles on different branches, the angular average of $`\log|1-xy|`$ vanishes. The one-body logarithmic terms introduced by the maps cancel the corresponding terms in the external potential. The mean-field coefficient is therefore

```math
A=\frac{\beta}{2}\iint\log|w-w'|\,d\mu(w)d\mu(w')-\beta\int V\,d\mu
=\frac{\beta}{4}(b-I)-\beta\bar v .
```

From $`v_s=F/2`$ we obtain $`v(R)-\bar v=I/2`$. Setting $`t=r^2/R^2`$ gives $`I=\int_{1/2}^1(2t-1)^2dt/(2t)=(\log2)/2-1/4`$. Substitution yields the value of $`A_\beta`$ in the theorem. We shall use the two positive constants

```math
\gamma=-\tfrac{\beta b}4=\tfrac{\beta\log2}4,\qquad
c_0=-2[A+\beta v(R)]=\gamma+\tfrac\beta8,\qquad
\gamma<c_0<2\gamma .\tag{3}
```

## 2. Restriction to the bands and the fluctuation theorem

Let $`\mathcal Z_n`$ denote the integral restricted to $`K^n`$ and divided by $`n!`$, with $`\mathcal Z_0=1`$. Then $`\log\mathcal Z_n=\log Z_n-\log n!+O(e^{-cn})`$. Indeed, after fixing all other particles, the one-particle weight is $`|P|^\beta e^{-\beta nV}`$, where $`P`$ has degree $`n-1`$. Set $`M=\max_\Sigma |P|e^{-nV}`$ and $`\zeta=V-\ell_\mu+\max(\ell_\mu-V)`$. Outside $`\Sigma`$, apply the subharmonic maximum principle to $`\log|P|-n\ell_\mu`$. Since this function tends to $`-\infty`$ at infinity, we obtain

```math
|P|e^{-nV}\le M e^{-n\zeta}.
```

On the disk of radius $`1/n`$ centered at a maximizing point, apply the submean inequality to $`|P|^\beta`$. This bounds the normalizing integral below by $`c_1n^{-2}M^\beta`$. Outside the bands, $`\zeta`$ has a strictly positive lower bound and grows quadratically at infinity. A union bound over the particles proves the claim. The same argument allows us to restrict the single-annulus gas with potential $`2v`$ to $`D`$. By the same slope criterion its equilibrium measure is $`\nu`$.

We can also verify directly that $`\log\mathcal Z_n=An^2+o(n^2)`$. For the lower bound, apply Jensen's inequality under $`\mu^{\otimes n}`$, using the finite entropy of the density. For the upper bound, on the compact set $`K`$ truncate the logarithmic kernel from below at $`-M_0`$. Include the diagonal terms at a cost of $`O(nM_0)`$ and take the supremum over empirical measures. First let $`n\to\infty`$ and then $`M_0\to\infty`$. By compactness and the monotone decrease of the truncated functionals, their maxima converge to the maximum $`A`$ of the original functional.

**The only fluctuation result used.** We rely on the following statements of Leblé and Serfaty (hereafter LS) in [arXiv:1609.08088v4, equations (1.1)–(1.2)](https://arxiv.org/pdf/1609.08088v4#page=1), [Section 1.3](https://arxiv.org/pdf/1609.08088v4#page=3), [Theorem 1, macroscopic boundary case, (1.13)–(1.15)](https://arxiv.org/pdf/1609.08088v4#page=4), and [convergence of the Laplace transforms at the end of Section 4.4](https://arxiv.org/pdf/1609.08088v4#page=35). Their two-body sum counts each pair twice, and the prefactor in the exponent is $`-\beta/2`$. We therefore use the full-plane potentials $`2V`$ and $`4v`$, respectively, in their convention, keeping the coupling unchanged. Both potentials are smooth, have Lipschitz third derivatives, and grow quadratically at infinity, as required by H1. Their Laplacians are strictly positive in neighborhoods of the contact sets, and all boundary curves are regular circles, so H2 and H3 hold.

For a real test function $`\xi\in C_c^{3,1}`$, let $`\xi^\Sigma`$ denote its [bounded harmonic extension](https://arxiv.org/pdf/1609.08088v4#page=2) off the support. If the support has several components, each component must satisfy $`\int_{\partial\Sigma_i}\partial_{\bf n}^{\rm ext}\xi^\Sigma\,ds=0`$. Under this condition, $`\sum_i\xi(w_i)-n\int\xi\,d\mu`$ converges in distribution to a Gaussian with mean linear in $`\xi`$ and variance $`(2\pi\beta)^{-1}\int|\nabla\xi^\Sigma|^2`$. In the single-annulus case the corresponding measure and support are $`\nu`$ and $`S`$. The Laplace transforms also converge at every fixed real parameter. We first apply these results on the full plane. Upon restriction to the bands, the exponentially small escape probability leaves the limiting distribution unchanged. The moment bound at twice the parameter and the Cauchy–Schwarz inequality give convergence of the exponential moments. We never use component counts as test statistics in LS.

## 3. Isolating two identical single-annulus weights by a common rotation

Let $`p+l=n`$ and write the particles in the two groups as $`f(x_i),g(y_j)`$, respectively, with $`x_i,y_j\in D`$. Both maps have area Jacobian $`|1-x|^{-4}`$, and $`V(f(x))=V(g(x))=v(|x|)-\log|1-x|`$. The distance between particles in the same group is $`|x-x'|/(|1-x||1-x'|)`$, and the distance between particles in different groups is $`|1-xy|/(|1-x||1-y|)`$. The denominators, the potential, and the area Jacobian thus give a net exponent of $`-\beta(n-1)+\beta n-4=\beta-4`$ per particle. Define

```math
\begin{gathered}
J_{p,n}=\frac1{p!}\int_{D^p}|\Delta(x)|^\beta
             \prod_i e^{-\beta n v(|x_i|)}d^2x_i,\\[3pt]
W_{p,l}=J_{p,n}J_{l,n},\qquad J_{0,n}=1.
\end{gathered}
```

The number of allocations $`\binom np`$ combines with $`1/n!`$ to give exactly $`1/(p!l!)`$. For each $`W_{p,l}`$, multiplying the integrand by $`|C|^2`$ gives the full weight, where

```math
C=\prod_{i,j}(1-x_i y_j)^{\beta/2}
 \prod_i(1-x_i)^{(\beta-4)/2}\prod_j(1-y_j)^{(\beta-4)/2}.
\tag{4}
```

For all complex powers use the branch of $`\log(1-z)`$ on the unit disk that vanishes at zero. Since $`|x|,|y|\le5/8`$, multiplying both groups **simultaneously** by $`e^{i\theta}`$ makes $`C`$ a holomorphic function of the rotation variable in a neighborhood of the closed unit disk, with constant term 1. The integration measure defining the base weight $`W`$ is rotation invariant. Angular averaging gives $`\int\overline C\,d\theta/(2\pi)=1`$ and $`\int|C|^2d\theta/(2\pi)\ge1`$. Thus, under the full restricted law,

```math
H_n:=\frac{\sum_{p+l=n}W_{p,l}}{\mathcal Z_n}
=\mathbf E(1/C)=\mathbf E|1/C|^2\le1 .
\tag{5}
```

For any event depending only on the labels and radii, its constant-term weight divided by $`\mathcal Z_n`$ is likewise at most its probability.

**Lemma 1.** $`H_n\to H>0`$.

Let $`P_j=\sum_i x_i^j`$ and $`T_j=\sum_i y_i^j`$. By (4),

```math
\log(1/C)=\sum_{j\ge1}\frac{\beta P_jT_j+(\beta-4)(P_j+T_j)}{2j}.
```

In the auxiliary $`z`$-plane, apply smooth radial cutoffs to the functions $`z^j,z^{-j}`$ so that each is unchanged on its own band and vanishes on the other. Choose the supports away from zero and infinity and within $`|z|\le3/4,|1/z|\le3/4`$, respectively. Then compose with $`\phi^{-1}`$. The real and imaginary parts all have equilibrium mean zero. The harmonic extensions between the branches contain only nonzero angular modes, and there is also no net flux in either hole. Conformal maps preserve the product of the boundary normal derivative and the arc length element. The singularities of the bounded harmonic functions at the original pole and at infinity are removable. Thus the LS flux condition holds on each component, and any finite collection of the sums converges jointly in distribution.

To control the tail of the series, consider the summation operators on the space of real $`C^4`$ functions supported in a fixed compact set, with zero equilibrium mean and zero flux on each component. This space is closed because Green's identity expresses each flux as a pairing of the boundary values with a fixed harmonic measure. The LS moment bounds at fixed positive and negative parameters give pointwise boundedness of the summation operators in $`L^2`$. Embed the $`L^2`$ spaces for the different particle numbers into their Hilbert direct sum. The uniform boundedness principle then gives a uniform bound on the operator norms. Hence $`\|P_j\|_2+\|T_j\|_2\le C_1(1+j)^4(3/4)^j`$, since the cutoffs can be fixed independently of the mode. By $`\|P_jT_j\|_1\le\|P_j\|_2\|T_j\|_2`$, the tails of the series above tend uniformly to zero in $`L^1`$. Taking the distributional limit of the truncated series and then removing the truncation, we find that $`1/C`$ converges in distribution to a finite complex random variable $`Y`$ that is almost surely nonzero. The second-moment bound in (5) implies convergence of the first moments. Lower semicontinuity applied to the squared modulus then gives $`H_n\to\mathbf E Y\ge\mathbf E|Y|^2>0`$.

**Lemma 2.** For a fixed integer $`q=p-l`$, as $`p,l\to\infty`$ we have

```math
 \log\frac{W_{p,l}}{J_{p,2p}J_{l,2l}}=-(A+\gamma)q^2+o(1).
\tag{6}
```

Indeed, $`J_{p,n}/J_{p,2p}`$ is the exponential moment of $`\beta q\sum v`$ under the reference single-annulus law. The parameter for the other group is $`-\beta q`$. Choose a smooth, compactly supported test function whose restriction to $`D`$ agrees with $`v`$. The single-annulus support is connected, and the harmonic extension is constant in the hole and constant in the exterior. Thus LS gives the limiting variance $`\int v_s^2ds/\beta=I/(4\beta)`$. The contributions from the limiting means of the two centered statistics cancel. The sum of the logarithms is $`\beta q(p-l)\bar v+\beta Iq^2/4+o(1)`$, which gives (6). Each change of weight keeps the particle number fixed.

## 4. Integer particle allocations and the square of a real number

Set $`a_n=\log\mathcal Z_n-An^2`$. Then $`a_n=o(n^2)`$ and $`\delta^2 a_n=D_n+o(1)`$. Along a sequence of odd centers $`n=2t+1\to\infty`$, choose slopes $`d_n`$ and set

```math
b_j^{(n)}=a_{n+j}-a_n-jd_n .
```

Consider sequences satisfying the following two conditions. For every fixed integer $`j`$ there is a finite limit $`b_j^{(n)}\to b_j`$. Moreover, one can choose $`0<2\alpha<c_0`$ so that for every fixed integer $`m`$, all sufficiently large sizes in the sequence, and all $`|q|\le n+m`$,

```math
\tfrac12\big(b_{m+q}^{(n)}+b_{m-q}^{(n)}\big)-b_m^{(n)}
\le\alpha q^2+C_m(1+|q|).
\tag{7}
```

The next section gives two such choices. Both satisfy $`b_j\le\alpha j^2+C(1+|j|)`$.

**Tail control.** Let $`N=n+m=p+l`$ and $`q=p-l`$. Set

```math
U=\sum_x[v(|x|)-v(R)]-\sum_y[v(|y|)-v(R)] .
```

Apply a smooth cutoff to the corresponding one-body function outside the two bands. Its equilibrium integral vanishes. In the auxiliary plane it vanishes at both ends of the gap, so the harmonic extension is zero throughout the gap and constant in each hole. By the flux calculation in Section 3, LS gives tightness of $`U`$ under the full restricted law. The event comparison following (5) shows that the total constant-term weight lost on $`|U|>M`$, after normalization, tends uniformly to zero as $`M\to\infty`$.

On $`|U|\le M`$, replace the integrand defining $`W_{p,l}`$ by the one defining $`J_{p,2p}J_{l,2l}`$. The exact remaining factor is $`\exp[\beta q^2v(R)+\beta qU]`$. Drop the event restriction and use the diagonal term in (5) to obtain $`J_{p,2p}^2\le\mathcal Z_{2p}`$. Since $`2p=N+q,2l=N-q`$, the retained weight of this sector divided by $`\mathcal Z_N`$ is at most

```math
\exp\!\left[-(c_0/2-\alpha)q^2+\beta M|q|+C_m(1+|q|)\right].
```

The quadratic term comes from $`(A+\beta v(R))q^2=-c_0q^2/2`$ and the term $`\alpha q^2`$ in (7). Thus we need only $`2\alpha<c_0`$. First choose $`M`$ to control the loss, then let the cutoff on $`|q|`$ tend to infinity. This proves tightness of the constant-term weights in $`q`$. We have used no estimate from (6) for growing $`q`$.

**Passage to the limit.** By a countable diagonal extraction, arrange that the limits $`X_i=\lim J_{t+i,2(t+i)}/\sqrt{\mathcal Z_{2(t+i)}}\in[0,1]`$ exist simultaneously for all integers $`i`$. Write $`p=t+i,l=t+k`$, so that $`i+k=m+1`$ and $`q=i-k`$. For fixed $`m`$, first apply (6) to finitely many values of $`q`$, then remove the cutoff by the tightness just proved. Since $`2p-n=2i-1`$ and $`2l-n=2k-1`$, the affine terms cancel, giving

```math
H e^{b_m}=
\sum_{i+k=m+1}X_i X_k
\exp\left[\tfrac12(b_{2i-1}+b_{2k-1})-\gamma(i-k)^2\right].
```

For each $`m\in\mathbb Z`$, multiply by $`(-1)^{m+1}e^{-\gamma m^2}`$ and sum. Both sides converge absolutely by $`\alpha<c_0/2<\gamma`$ and the upper bound on $`b_j`$. Using $`m^2+(i-k)^2=((2i-1)^2+(2k-1)^2)/2`$ gives

```math
\boxed{\displaystyle
H\sum_{m\in\mathbb Z}(-1)^{m+1}e^{b_m-\gamma m^2}
=\left[\sum_{i\in\mathbb Z}(-1)^i X_i
e^{(b_{2i-1}-\gamma(2i-1)^2)/2}\right]^2\ge0 .}
\tag{8}
```

The right side is a square because the two components share the same sequence $`X_i`$. Equation (8) requires the sum of the odd-indexed terms on the left to be at least as large as the sum of the even-indexed terms, with both sums taken before applying the alternating signs.

## 5. Two-sided bounds

Let $`O(x)=\sum_{j\ {\rm odd}}e^{-xj^2}`$ and $`E(x)=\sum_{j\ {\rm even}}e^{-xj^2}`$. Both sums range over positive and negative integers of the indicated parity, with zero included in the even sum. For $`x>0`$, the identity $`E(x)-O(x)=\prod_{k\ge1}(1-e^{-2kx})(1-e^{-(2k-1)x})^2>0`$ follows from the [Jacobi triple product, DLMF 20.5.9](https://dlmf.nist.gov/20.5.E9) by setting $`q=e^{-x},p^2=-1`$. Monotonicity and the endpoint limits give unique solutions $`s_+\in(0,2\gamma)`$ and $`s_->0`$, respectively, to the equations

```math
 O(\gamma-s_+/2)=E(\gamma),\qquad
 e^{s_-/2}O(\gamma)=E(\gamma+s_-/2).
```

We prove that

```math
\boxed{\limsup_n D_n\ge\min(c_0,s_+),\qquad
\liminf_n D_n\le-s_- .}\tag{9}
```

**Limit superior.** Suppose to the contrary that eventually $`\delta^2 a_n\le s`$ for some $`0<s<\min(c_0,s_+)`$. Let $`\kappa\downarrow0`$. For each $`\kappa`$, minimize over odd integers $`r\ge-1`$ the expression $`a_r+\kappa(r-M)^2`$, setting $`a_{-1}=0`$ to treat the endpoint uniformly. For each fixed $`\kappa`$, take $`M`$ sufficiently large that the resulting minimizers $`n`$ tend to infinity. This is possible because $`a_r=o(r^2)`$ ensures that the minimum is attained, and odd integers near $`M`$ eventually give smaller values than any point in a fixed bounded interval.

Take $`d_n=(a_{n+1}-a_{n-1})/2`$. For fixed $`j`$, iterating in both directions from $`b_{\pm1}^{(n)}=\delta^2a_n/2`$ gives $`b_j^{(n)}\le sj^2/2`$. For even $`j`$, minimality gives $`b_j^{(n)}+b_{-j}^{(n)}\ge-2\kappa j^2`$, so each summand is bounded below. For odd $`j`$, a lower bound follows from $`2b_j^{(n)}\ge b_{j-1}^{(n)}+b_{j+1}^{(n)}-s`$. We may thus extract a common subsequence along which the limit at every fixed offset is finite. For $`N=n+m`$, the left side of (7) equals $`\tfrac12\sum_{|j|<|q|}(|q|-|j|)\delta^2a_{N+j}`$. Hence (7) holds with $`\alpha=s/2`$, since the finitely many small sizes contribute at most an additional linear term.

In (8), the sum over odd indices is at most $`O(\gamma-s/2)`$. For the even indices, $`b_j+b_{-j}\ge0`$ and the arithmetic–geometric mean inequality applied to pairs of opposite indices give a sum of at least $`E(\gamma)`$. This contradicts $`s<s_+`$.

**Limit inferior.** Suppose to the contrary that eventually $`\delta^2 a_n\ge-s`$ for some $`0<s<s_-`$. Over odd integers $`r\ge-1`$, maximize $`a_r-\kappa(r-M)^2`$ and take a maximizer $`n`$, again with $`\kappa\downarrow0,n\to\infty`$. Set $`d_n=2\kappa(n-M)`$. Every admissible even offset satisfies $`b_j^{(n)}\le\kappa j^2`$. For odd offsets, the bounds at the adjacent even offsets and the lower bound on the second difference give $`b_j^{(n)}\le\kappa(j^2+1)+s/2`$, with $`s`$ replaced by a fixed constant at the finitely many small sizes. Here $`a_{-1}`$ is used only to handle $`n+j=0`$. For each fixed $`j`$ we also have $`b_j^{(n)}+b_{-j}^{(n)}\ge-sj^2`$, so again we can extract a common subsequence with finite limits. Applying the global upper bound at $`m\pm q`$ and using the lower bound for fixed $`m`$, we see that (7) eventually holds for any $`0<\alpha<c_0/2`$.

In the limit, the sum over odd indices is at most $`e^{s/2}O(\gamma)`$, while pairing opposite even indices gives a sum of at least $`E(\gamma+s/2)`$. This again contradicts (8), proving (9).

If $`\gamma\ge1`$, take $`s=\gamma-1/2`$. Then

```math
e^{s/2}O(\gamma)\le O(\gamma-s/2)
\le\frac{2e^{-3/4}}{1-e^{-6}}<1 .
```

Both even sums exceed 1, and $`s<c_0`$, so (9) gives the two-sided bound stated at the outset. The odd centers serve only to select offsets in the proof. Equation (9) holds for the full sequence of particle numbers. We have assumed no limiting law for the occupation numbers of the two components.
