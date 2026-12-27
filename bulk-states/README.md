# Can an exterior electric field sustain a different equilibrium? A variational principle for the two-dimensional one-component plasma

[English PDF](proof.pdf) · [中文全文](zh.md)

**Abstract.** Suppose that in every fixed disk the conditional distribution of the particles, given the exterior configuration and the interior count, is the corresponding logarithmic Gibbs distribution. Must a stationary process on the whole plane then minimize the free energy? We give a proof for each fixed positive inverse temperature. We isolate the coupling of the uniform field from distant charges to the dipole moment of the disk and compute its expectation by stationary integration by parts. A Gaussian average over radii, together with the nonnegativity of two kernels in real space, yields a sequence of disks on which the relative entropy per unit area with respect to a neutral disk with the same count tends to zero. The large deviation principle for the tagged empirical field then gives free energy minimization. The argument requires no assumption of two-point decay, hyperuniformity, ergodicity or convergence from a specified finite container.

Combined with the uniqueness theorem of Boursier and Leblé for minimizers, this proves uniqueness of the stationary unit-intensity DLR state for $`0<\beta\le2`$. The possibility of multiple minimizers at low temperatures remains open in general.

## 1. Physical question, cutoff convention and results

In the lowest Landau level at $`\nu=1/3`$, the planar Laughlin position distribution is proportional to

```math
 \prod_{i<j}|z_i-z_j|^6\,
 \exp\!\left(-\sum_i |z_i|^2/(2\ell_B^2)\right)\prod_i d^2z_i .
```

Rescaling positions from the mean density $`1/(6\pi\ell_B^2)`$ to unit intensity gives the two-dimensional one-component plasma at inverse temperature six. A uniform negative background cancels the mean positive charge. Even if the process at the center of a finite disk has a unique limit, could a different boundary preparation sustain another stationary local equilibrium? The difficulty is that the electric field of arbitrarily distant charges affects local relative weights, and second moments of local counts alone do not control its variance.

Let $`X`$ be a locally finite random point measure on the plane with translation-invariant law $`P`$. Write $`\mathbb E X=dx`$, $`Z=X-dx`$ and $`g(x)=-\log|x|`$. In a bounded region $`\Lambda`$, put

```math
 F(X_\Lambda,b)=\tfrac12\iint' g(x-y)\,d(X_\Lambda-b)(x)d(X_\Lambda-b)(y).
 \tag{1}
```

The prime removes only the self-interactions of the particles. The actual background is $`1_\Lambda dx`$. The Dobrushin–Lanford–Ruelle (DLR) equations specify the conditional law given the exterior and the count $`n=X(\Lambda)`$. Relative to the law of independent uniform positions in $`\Lambda`$ for $`n`$ labeled particles, the conditional density is proportional to

```math
\begin{gathered}
\exp[-\beta\{F(X',1_\Lambda dx)+M_\Lambda(X',X)\}],\\[3pt]
M_\Lambda=\lim_{M\to\infty}\int_{\Lambda\times\Lambda^c}
 g(x-y)\theta_M(y)\,d(X'-X_\Lambda)(x)dZ(y).
\end{gathered}\tag{2}
```

We use the canonical convention of [Leblé, 2410.04958, Theorem 0, (1.7)–(1.8) and (DLR)](https://arxiv.org/pdf/2410.04958#page=3). For $`M=2^p`$, construct $`\theta_M=\sum_{j=0}^p\chi_j`$ from a smooth dyadic partition about a single fixed origin. The cutoff equals one on $`B_M`$, vanishes outside $`B_{2M}`$, satisfies $`0\le\theta_M\le1`$ and has derivatives of orders $`j=1,2,3`$ bounded by $`O(M^{-j})`$. See [§2.1 of that work](https://arxiv.org/pdf/2410.04958#page=9). The partition need not be radial. For each fixed bounded region, the move energy must exist as a finite real number for $`P`$-almost every configuration and almost every rearrangement of the same number of particles under the binomial reference law. Theorem 0 of that work establishes existence for every such rearrangement for limits of finite disks. For the implication to minimization proved here, it suffices to impose the conditional law in every fixed disk. Allowing a separate, freely chosen uniform exterior field for each disk would change the definition.

**Theorem.** Fix $`\beta>0`$. Suppose that $`P`$ is stationary with unit intensity and satisfies (2) under the above convention. Then $`P`$ minimizes the following functional over stationary processes of unit intensity

```math
 \mathcal F_\beta(P)=\operatorname{ent}(P\mid\Pi^1)
             +\tfrac{\beta}{2}\widetilde{\mathbb W}(P,1).
 \tag{3}
```

Here $`\operatorname{ent}`$ is the specific entropy relative to the unit Poisson process and $`\widetilde{\mathbb W}`$ is the renormalized electric energy of [Leblé and Serfaty (LS), 1502.02970, (1.8) and §2.7.4](https://arxiv.org/pdf/1502.02970#page=18). The factor $`1/2`$ agrees with (1). Write $`B=B_R`$ and $`A=\pi R^2`$. Let $`G_{R,n}`$ denote the neutral canonical ensemble in this disk **with background density $`n/A`$**, and set $`Q_R=\sum_n P\{X(B)=n\}G_{R,n}`$. We also have

```math
 \lim_{R\to\infty}\frac{\operatorname{Ent}(P_B\mid Q_R)}{R^2}
 =\lim_{R\to\infty}\frac{\operatorname{Var}X(B_R)}{R^2}=0 .
 \tag{4}
```

We first prove the vanishing of the entropy density along a sequence of radii, then establish minimization, and finally deduce (4) from spectral properties of minimizers. This gives a test of charge fluctuations at low frequencies and identifies the remaining question for global phase selection from conditional equilibrium, namely uniqueness of the minimizer.

**Relation to earlier proofs.** [Boursier and Leblé (BL), 2611.17174, Proposition 1.1 and Definition 2.3](https://arxiv.org/pdf/2611.17174#page=12) prove a variational principle for good DLR states, with a condition (G3) of absolute integrability of the truncated two-point function against a logarithmic weight. Damböck's arguments U1–U3 [1] and his additional proof of minimization [2] address subsequential bulk limits of prescribed soft or hard disks. They control the far field using strong low-frequency bounds from the finite model. We use the kernel across the boundary from §2 of [1] together with the neutral-disk comparison in §5 below. We prove separately the integrability and signed scale-average estimates needed for an arbitrary stationary solution. Reference [3] studies uniqueness of good DLR states in a range of inverse temperatures just above two.

## 2. From local conditional laws to count moments and sample intensity

### 2.1. Harmonicity of the exterior potential

Fix $`B=B_R`$. Unit intensity implies that almost surely there are no particles on the boundary circle. Define

```math
 h_M(x)=\int_{B^c}\theta_M(y)\log\frac{|y|}{|y-x|}\,dZ(y).
```

For sufficiently distant charges, expand the integrand to second order in $`x`$. The remainder is bounded uniformly on the closed disk by $`C_R |y|^{-3}`$, which is almost surely integrable against $`X+dx`$ in the far field. The remaining far-field terms are harmonic polynomials of degrees one and two. If the disk contains a particle, fix all but one of the positions in the new configuration. By (2) and Fubini's theorem, the remaining particle can move to almost every new position. After subtraction of the convergent remainder and the near field, a sequence of polynomials of degree at most two, including an additive constant, converges pointwise almost everywhere. Finitely many interpolation points giving a full-rank system suffice to establish convergence of every nonconstant coefficient. Since $`h_M(0)=0`$, we have $`h_M\to h`$ uniformly on the closed disk, and $`h`$ is harmonic in the open disk. Nearby exterior particles lie at positive distance from the closed disk, and the logarithmic integral of the continuous background is continuous on it. If the disk is empty, take a larger concentric disk containing a particle and subtract the contribution of the intervening bounded annulus. Until we exclude the globally empty configuration, we prescribe only the zero-count rearrangement for it and set the corresponding energy terms to zero.

Thus the conditional relative weights depend only on the exterior and the count. The old interior positions contribute a common constant. Even if (2) is initially stated as Leblé's resampling identity for bounded tests, multiplication of each test by any bounded function of the exterior and the count gives the same regular conditional kernel.

### 2.2. Local moments from repulsion

Condition on the exterior of $`B_7`$ and on the total interior count $`N`$. When a specified set of $`j`$ particles all lie in $`B_1`$, translate each by a distance of four in an independent uniform direction. The new positions remain in $`B_7`$. Take the angular average of the logarithm of the conditional density. The mean exterior potential is unchanged, and the mean logarithmic distance to each unmoved particle does not decrease. For a pair of moved particles, averaging over one angle first shows that the new mean logarithmic distance is at least $`\log4`$. The old distance was at most two. The loss from the uniform background is at most $`C_\beta j`$. Jensen's inequality transfers the estimate back to the density. Each fixed set of translations preserves volume, so integration and a union bound give

```math
 P\{X(B_1)\ge j\mid X_{B_7^c},N\}
 \le {N\choose j}\exp\{C_\beta j-\beta\tbinom j2\log2\}.
 \tag{5}
```

On $`N\le e^{aj}`$, choose $`0<a<\beta\log2/2`$. The right-hand side then has a Gaussian tail. The complementary event has an exponential tail by $`\mathbb E N=49\pi`$. Hence counts in fixed windows have moments of all orders.

### 2.3. Translating the same conditional law rules out a random background density

With the convention $`\widehat f(k)=\int e^{-ik\cdot x}f(x)dx`$, write $`\mathbb E|Z(f)|^2=\int|\widehat f|^2d\mu`$. A fixed smooth compactly supported test function multiplied by an arbitrary plane wave gives a uniformly bounded second moment, so $`\sup_a\mu(B_1(a))<\infty`$. Denote the translation-invariant sigma-algebra by $`\mathcal I`$. The conditional mean point measure remains translation invariant. Write it as $`(1+q)dx`$, where $`\mathbb E q=0`$. Spectral projection for translations gives $`\mu(\{0\})=\mathbb E q^2`$. Equivalently, apply the mean ergodic theorem to the average density on growing disks. Thus the exterior still determines $`q`$ after deletion of any fixed bounded region.

For $`X-a`$ take the conditional kernel in $`B-a`$ and translate back to $`X`$. By stationarity this gives the same conditional law, now with cutoff $`\theta_M(y-a)`$. Up to a constant, the difference of the two exterior potentials is

```math
 \sum_{ij}x_i a_j Z\!\left(-\frac{y_i}{|y|^2}\partial_j\theta_M(y)\right)+o_{L^1}(1)
 \ \longrightarrow\ q\,x\cdot T a .
 \tag{6}
```

The remainder is uniform on the fixed disk. Its bound is $`O_{R,a}(M^{-3})`$ times the expected mass $`O(M^2)`$ in the outer annulus. The Fourier transform of the kernel inside the parentheses is bounded by $`C(1+M|k|)^{-2}`$ and tends to zero at nonzero frequencies. The matrix $`T_M`$ of its zero-frequency values is bounded. Choose one deterministic subsequence along which $`T_M\to T`$. Since $`\nabla\cdot(y/|y|^2)=2\pi\delta_0`$, we have $`\operatorname{tr}T_M=2\pi`$. The unit-cell mass bound and spectral projection yield convergence of the leading term in $`L^2`$, identifying the limit of the full difference of exterior potentials.

The ratio of the two limiting densities is proportional to $`\exp[-\beta q(Ta)\cdot\sum x'_i]`$. For a positive count, it must be constant under rearrangements of a single particle. Taking the two coordinate shifts and countably many integer radii gives $`q=0`$ on nonempty configurations. On the globally empty configuration $`q=-1`$, so $`\mathbb E q=0`$ rules out this component. Consequently,

```math
 \mu(\{0\})=0,\qquad X(B_R)/A\longrightarrow1\quad\text{in }L^2 .
 \tag{7}
```

If a sample density of one is prescribed from the outset, (6) can be omitted. If each disk uses a cutoff centered on itself, first resample inside a larger disk with a shifted center that strictly contains the smaller disk. Then fix the positions between the two disks and the count in the smaller disk. The cutoff origin of the larger disk gives a second representation of the same conditional law in the smaller disk.

## 3. Mean interaction energy of the exterior field and the dipole

### 3.1. Establishing integrability

Put $`Y_M=X_B(h_M)`$ and $`Y=X_B(h)`$. As a first reference take the finite Gibbs law in the disk with the original background density one and particle count $`n`$. It is rotation invariant, so the harmonic mean-value property gives zero mean for $`Y`$ under this reference. The actual conditional law has weight $`e^{-\beta Y}`$ relative to it. Jensen's inequality shows that the normalizing integral is at least one. Thus

```math
 \mathbb E(e^{\beta Y}\mid X_{B^c},n)\le1,\qquad \mathbb E Y^+<\infty .
 \tag{8}
```

This controls only the positive part. We cannot yet interchange expectation and an integral that may fail to converge absolutely at infinity.

Choose a smooth radial function $`\xi`$ that vanishes on $`B_{2R}`$ and equals one outside $`B_{3R}`$. Translating both the kernel and the cutoff with the center $`z`$, define two jointly stationary fields

```math
\begin{gathered}
F_M(z)=\int \xi(y-z)\theta_M(y-z)\frac{y-z}{|y-z|^2}\,dZ(y),\\[3pt]
V(z)=\int\frac{(R^2-|x-z|^2)_+}{2}\,dZ(x).
\end{gathered}
```

Here $`F_M`$ is the linear coefficient of the truncated exterior potential, and $`m=\nabla V(0)=\int_B x\,dX(x)`$ is the dipole moment inside the disk. Only the field at $`z=0`$ enters (2). We will need the decomposition and limits

```math
\begin{gathered}
Y_M=m\cdot F_M(0)+H_M,\\[3pt]
H_M\to H\text{ in }L^1,\quad
 F_M(0)\to F\text{ a.s.},\quad
 \nabla F_M(0)\to D\text{ in }L^2 .
\end{gathered}\tag{9}
```

The almost sure limit of the linear coefficient follows from §2.1. We estimate the remaining terms as follows.

1. On any fixed bounded region the local second count moment makes the stationary reduced second moment measure finite on compact sets. For fixed displacement $`u=y-x`$ near zero, the condition $`x\in B,x+u\notin B`$ of crossing the boundary leaves an area at most $`C_R|u|`$. The logarithmic singularity times this area stays bounded. This proves absolute integrability of the near field without a bound on the two-point density. For the far-field remainder of order three, summability of $`|y|^{-3}`$ over distant unit cells and the uniform second count moment give convergence in $`L^1`$ even after multiplication by the count in the disk.
2. Both the distant second harmonic and the principal part of the exterior field gradient are $`|y|^{-2}`$ times smooth angular functions of mean zero. Decompose into shells with a smooth radial partition. For a full shell at radius $`L`$ the Fourier transform is bounded by $`C_R\min(L|k|,(L|k|)^{-2})`$. The two bounds follow respectively from cancellation of the angular mean and two integrations by parts. At each nonzero $`k`$ the sum over dyadic shells converges absolutely with total bound $`C_R(1+|k|)^{-2}`$. The last finitely many shells containing the cutoff and its derivatives may be nonradial. Each is bounded by $`C_R(1+M|k|)^{-2}`$. By (7) and the unit-cell bound on the spectral measure, the multipliers converge in $`L^2(\mu)`$. Multiplying the quadratic coefficient by the second spatial moment inside the disk gives convergence in $`L^1`$. We use derivatives of $`\theta_M`$ only through order three.

### 3.2. Stationary integration by parts for the truncated field amplitude

Set $`T_b(f)=\zeta(|f|/b)f`$, where $`\zeta`$ is smooth and nonincreasing, equal to one on $`[0,1]`$ and zero on $`[2,\infty)`$. The derivative $`DT_b`$ is uniformly bounded. For fixed $`b,M`$, taking the expected divergence of the stationary vector field $`VT_b(F_M)`$ gives

```math
 \mathbb E[m\cdot T_b(F_M(0))]
 =-\mathbb E[V(0)\operatorname{tr}\{DT_b(F_M(0))\nabla F_M(0)\}].
 \tag{10}
```

At the boundary of the disk $`V`$ has only a weak derivative. One can first integrate by parts in $`z`$ against a compactly supported test function. At finite cutoff all products require only second moments of local counts. This step differentiates neither the limiting electric field nor the conditional density.

First let $`M\to\infty`$. The left-hand side is dominated by $`2b|m|`$. On the right, replace $`\nabla F_M(0)`$ by $`D`$ with error at most $`C\|V(0)\|_2\|\nabla F_M(0)-D\|_2`$, then use $`C|V(0)||D|`$ as a dominating function. Next let $`b\to\infty`$. The right-hand side tends to $`-\mathbb E[V(0)\operatorname{tr}D]`$. On the left, $`(m\cdot F)^+\le Y^++|H|`$ controls the positive part and the magnitude of the negative part increases monotonically. Hence the negative part is integrable as well. Finally, for each finite $`M`$, apply (10) separately with the identity map. This gives the same limit on the right. Consequently,

```math
\begin{gathered}
\mathbb E[m\cdot F]=-\mathbb E[V(0)\operatorname{tr}D]
 =\lim_M\mathbb E[m\cdot F_M(0)],\\[3pt]
Y\in L^1,\qquad \mathbb E Y=\lim_M\mathbb E Y_M\le0 .
\end{gathered}\tag{11}
```

Only the convergence of expectations is needed, without requiring $`\sup_M\mathbb E|F_M|^2<\infty`$. Here $`D`$ is the mean-square limit of the gradients at finite cutoff. No identification with a samplewise derivative of the limiting field is needed.

### 3.3. The cutoff error at low frequencies

Let $`\Gamma`$ denote the reduced covariance measure of $`Z`$, normalized by $`\mathbb E[Z(dx)Z(dy)]=dx\,d\Gamma(y-x)`$. At finite cutoff, stationarity gives

```math
\begin{gathered}
\mathbb E Y_M=\int J_{R,M}(u)\,d\Gamma(u),\\[3pt]
J_{R,M}(u)=\int_{x\in B,\,x+u\notin B}\theta_M(x+u)
                 \log\frac{|x+u|}{|u|}\,dx .
\end{gathered}
```

Write $`J_R`$ for the kernel with no cutoff, setting $`J_R(0)=0`$. It is continuous and supported in the closure of $`B_{2R}`$. For $`M>4R`$ the kernel difference is confined to $`M-R\le|u|\le2M+R`$. On this annulus the full disk contributes $`\int_B\log(|x+u|/|u|)dx=0`$. Thus we can replace $`\theta_M(x+u)`$ by $`\theta_M(x+u)-\theta_M(u)`$, giving a pointwise bound $`C_R M^{-2}`$ on the kernel difference. For third derivatives the crude bound $`C_R M^{-4}`$ before subtraction suffices. Hence

```math
 |\widehat{J_{R,M}-J_R}(k)|\le C_R\min(1,M^{-2}|k|^{-3}) .
 \tag{12}
```

The identity $`\widehat J_{R,M}(0)=0`$ is important. It follows by integrating first over the disk at each fixed exterior point. In the next section we will see that $`\widehat J_R(0)>0`$. Without (7), dropping the cutoff directly would miss a contribution from an atom. As a check, mix Poisson laws of intensities zero and two in equal proportions. The mean intensity is one and the reduced covariance measure is exactly $`\delta_0+du`$. The finite-cutoff pairing vanishes, yet replacing the kernel directly by $`J_R`$ gives $`\int J_R(u)du>0`$. This mixture violates the conclusion of (6)–(7) and serves only to test the interchange of limits.

For continuous compactly supported kernels with Fourier transform absolutely integrable against $`\mu`$, the stationary covariance identity $`\int J\,d\Gamma=\int\widehat J\,d\mu`$ follows by convolution with a smooth even approximate identity and passage to the limit on each side. The next section supplies the required decay. By (7), (11), (12) and the unit-cell bound,

```math
 \mathbb E Y=\int\widehat J_R\,d\mu .
 \tag{13}
```

## 4. How the neutralizing background changes the entropy kernel

Write $`d=n-A`$, $`u_B=1_B dx/A`$, $`\ell_R(x)=(1-|x|^2/R^2)/2`$ inside the disk and $`L=X_B(\ell_R)-n/4`$. The potential of the uniform probability measure on the disk is $`-\log R+\ell_R`$, and $`\int \ell_Rdu_B=1/4`$. Use the decomposition

```math
 X_B-1_Bdx=(X_B-n u_B)+d u_B
```

Expanding (1) shows that the position-dependent term due to the change of background inside the disk is $`+dL`$. Removing particle self-interactions does not affect the continuous background. The remaining term of order $`d^2`$ depends only on the count. Given the exterior and the count, the true conditional law relative to $`G_{R,n}`$ has weight $`e^{-\beta(Y+dL)}`$. Rotation invariance of the reference law gives $`G_{R,n}(Y)=0`$. Applying Jensen's inequality to the normalizing factor and convexity of entropy to the mixture of conditional laws at fixed count yields

```math
 0\le\mathcal H_R:=\operatorname{Ent}(P_B\mid Q_R)
 \le\beta\{\mathbb E[dG_{R,n}(L)]-\mathbb E(Y+dL)\}.
 \tag{14}
```

By (13) and the identities $`d=Z(1_B)`$ and $`L=Z(1_B(\ell_R-1/4))`$,

```math
\begin{gathered}
\mathbb E(Y+dL)=\int\widehat K_R\,d\mu,\\[3pt]
K_R(u)=J_R(u)+\int_{x\in B,\,x+u\in B}(\ell_R(x)-1/4)\,dx .
\end{gathered}\tag{15}
```

Both kernels vanish at zero, so self-interactions contribute no constant. The extra convolution has Fourier transform equal to the product of the transforms of two disk tests. For $`S=J,K`$ we have

```math
\begin{gathered}
S_R(u)=R^2S_1(u/R),\quad
 \widehat S_R(k)=R^4\widehat S_1(Rk),\\[3pt]
|\widehat S_1(k)|\le C(1+|k|)^{-5/2}.
\end{gathered}\tag{16}
```

For the geometry of $`J`$, see [BL, Lemma 6.4, (6.7)–(6.8) and Appendix B.7](https://arxiv.org/pdf/2611.17174#page=38). Alternatively, write $`J_1=1_{B_1}*\log^+|\cdot|-a(r)\log r`$, where $`a(r)`$ is the area displaced outside the disk and $`a'(r)=\sqrt{4-r^2}`$ for $`0<r<2`$. The Laplacian of the first term is bounded. Near zero and two the Laplacian of the second term is bounded by $`C(1+|\log r|)/r`$ and $`C(2-r)^{-1/2}`$, respectively, with no additional boundary mass. The radial Bessel integral then gives (16). Both factors of the convolution decay at least as fast as $`|k|^{-3/2}`$ in Fourier space, by the Bessel formula for the disk indicator and the identity $`\ell_1 1_{B_1}=\int_0^1 t1_{B_t}dt`$.

**Both kernels are nonnegative in real space.** Put $`r=|u|`$ and $`\rho=|x|`$ and take the disk radius to be one.

- For $`0<r<1`$ the integrand across the boundary is nonnegative. On a circle of fixed radius $`\rho`$, the angular fraction displaced outside the disk increases with $`\rho`$, since the condition for leaving the disk is $`\cos\phi>(1-r^2-\rho^2)/(2r\rho)`$. The function $`\ell_1-1/4`$ decreases radially and has zero mean over the disk. Its integral over the displaced part is therefore nonpositive, and its integral over the retained part is nonnegative.
- For $`1\le r<2`$, the harmonic mean-value property on the full disk expresses $`J_1`$ as the integral of $`\log(r/|x+u|)`$ over the intersection of the two disks. After the reflection $`x\mapsto-u-x`$, the kernel $`K_1`$ is the integral of $`\log(r/\rho)+1/4-\rho^2/2`$ over this intersection. For $`r\ge e^{1/4}`$ it is pointwise nonnegative. In the remaining case use $`-\log\rho\ge(1-\rho^2)/2`$. On any ray meeting the intersection, the radial interval $`[a,b]`$ satisfies $`b\le1`$ and $`a^2\le r^2-1`$. The latter follows from the product of the two roots before truncation. With area element $`\rho\,d\rho`$, the average of $`\rho^2`$ is $`(a^2+b^2)/2\le r^2/2`$. Thus the average of the integrand on this ray is at least $`\log r+3/4-r^2/2\ge1-\sqrt e/2>0`$.
- For $`r\ge2`$ or $`r=0`$ both kernels vanish.

In particular, $`J_1`$ is nonzero and has positive integral in real space. We do not require nonnegativity of its Fourier transform.

## 5. Count variance and radii of small relative entropy

### 5.1. Gaussian averaging over radii

For each of $`S=J,K`$, set $`j_S(|k|)=\widehat S_1(k)`$ and $`I_S(R)=R^4\int j_S(R|k|)\,d\mu(k)`$. For every $`T\ge1`$,

```math
 \int_1^\infty e^{-R^2/T^2}\,\frac{I_S(R)}{R^3}\,dR\ge-C .
 \tag{17}
```

First separate the contribution of $`|k|>1`$. Its absolute value is bounded by $`C\int_1^\infty R^{-3/2}dR\int_{|k|>1}|k|^{-5/2}d\mu`$. For the low frequencies alone, extend the integral to include $`0<R<1`$ at a cost of at most $`C\mu(B_1)`$. At fixed $`T`$ the low-frequency integral converges absolutely. By radial symmetry we can complete $`R\,dR`$ to the two-dimensional area element divided by $`2\pi`$. The Gaussian transform gives

```math
 \int_0^\infty R e^{-R^2/T^2}j_S(R|k|)\,dR
 =\frac{T^2}{2}\int_{\mathbb R^2} S_1(u)e^{-T^2|k|^2|u|^2/4}\,du\ge0 .
 \tag{18}
```

This proves (17) without requiring $`\mu`$ to be radial. Had we extended the radius integral down to zero before separating the high frequencies, the unit-cell mass bound would not have sufficed for absolute integrability.

For $`J`$ the integrand on the left of (17) is nonpositive at every radius by (11), while in the range $`|k|\le1/T`$ the right-hand side of (18) is at least $`cT^2`$. Thus $`0\ge cT^2\mu(B_{1/T})-C`$, which gives

```math
 \mu(B_s)\le Cs^2\quad(0<s\le1),\qquad \mathbb E d^2\le C R^2\quad(R\ge1).
 \tag{19}
```

For the second estimate use $`|\widehat{1_B}|^2\le C\min(R^4,R|k|^{-3})`$. Take the first bound on $`|k|\le1/R`$ and the second on the surrounding dyadic shells. Each shell contributes at most $`CR^2 2^{-j}`$, and the unit-cell bound handles the high frequencies. This step still allows the variance to grow proportionally to area.

### 5.2. A neutral-disk lemma at any fixed inverse temperature

We give the proof of the neutral-disk comparison to make clear that no integer-power restriction is needed. Set $`u_i=x_i/R`$ and $`S_n=\sum_i|u_i|^2`$. Up to position-independent factors, rescaling $`G_{R,n}`$ to the unit disk gives

```math
\begin{gathered}
G_n(du)=Z_{\rm hard}^{-1}\,1_{\max |u_i|\le1}
 \prod_{i<j}|u_i-u_j|^\beta e^{-\beta n S_n/2}\,d^{2n}u,\\[3pt]
L=n/4-S_n/2 .
\end{gathered}\tag{20}
```

Denote the normalized law obtained by removing the indicator by $`G_n^0`$. The corresponding external potential $`|u|^2`$ and its hard-wall counterpart, equal to infinity outside the disk, have the same equilibrium measure, the uniform probability measure on the unit disk. Both satisfy [LS §2.1, (H1)–(H5)](https://arxiv.org/pdf/1502.02970#page=10), including lower semicontinuity, constant density on the support and exponent zero at the smooth boundary. By [Corollary 1.1, (1.9) and (1.11)](https://arxiv.org/pdf/1502.02970#page=5), all terms of orders $`n^2,n\log n,n`$ cancel in the difference of the two log partition functions, including the term involving the area of the support. Hence

```math
 a_n=\operatorname{Ent}(G_n\mid G_n^0)
 =-\log G_n^0\{\max |u_i|\le1\}=o(n).
```

By homogeneity under rescaling, with $`b_n=\beta n/2`$ and $`k_n=n+\beta n(n-1)/4`$ we have

```math
 G_n^0(e^{sS_n})=(1-s/b_n)^{-k_n},\qquad
 G_n^0(S_n)=n/2+2/\beta-1/2 .
```

The centered log moment generating function on $`|s|\le b_n/2`$ is bounded above by $`C_\beta s^2`$ because $`k_n/b_n^2=O_\beta(1)`$. The entropy variational inequality applied with both signs gives $`|G_n(S_n)-G_n^0(S_n)|\le a_n/s+C_\beta s`$. Choose $`s=\sqrt{1+a_n}`$, which lies in the admissible range for large $`n`$. It follows that

```math
 |G_n(L)|=o_\beta(\sqrt n),\qquad
 \mathbb E|dG_{R,n}(L)|=o(R^2).
 \tag{21}
```

Use zero for the empty disk. The second estimate follows for any $`\varepsilon>0`$ from $`|G_n(L)|^2\le\varepsilon^2 n+C_{\beta,\varepsilon}`$, $`\mathbb E n=A`$, (19) and Cauchy–Schwarz. In particular the count $`n`$ and the discrepancy $`d`$ need not be independent.

### 5.3. Only the lower limit of the entropy density is needed

Insert (21) into (14) and apply (17) with $`K`$ to obtain

```math
 0\le\int_1^\infty e^{-R^2/T^2}\frac{\mathcal H_R}{R^3}\,dR
 \le O_\beta(1)+o(\log T).
```

Indeed, $`\int_1^\infty e^{-R^2/T^2}dR/R=\log T+O(1)`$ and the second quantity in (21) divided by $`R^2`$ tends to zero. On $`[1,T]`$ the Gaussian weight is at least $`e^{-1}`$, so

```math
 \frac1{\log T}\int_1^T\frac{\mathcal H_R}{R^2}\,\frac{dR}{R}\longrightarrow0,\qquad
 \liminf_{R\to\infty}\frac{\mathcal H_R}{R^2}=0 .
 \tag{22}
```

To select radii alone, one can apply the same argument to the nonnegative right-hand side of (14). It consists of a mixture over counts and an integral of a continuous kernel against the spectral measure. Measurability of $`\mathcal H_R`$ itself also follows by pulling both laws back to the unit disk and taking the supremum of the relative entropies over a countable generating family of partitions. In the next step we take limits only along a deterministic sequence of radii supplied by (22).

## 6. From disks of small entropy to the entire process

### 6.1. Why ergodicity is unnecessary

Let $`\mathcal M_\beta`$ be the set of stationary unit-intensity minimizers of (3). For a macroscopic disk of area one and density one, the tagged empirical field of LS records each macroscopic position together with the nearby point configuration magnified by $`\sqrt n`$. By [LS, Theorem 1](https://arxiv.org/pdf/1502.02970#page=4), §§2.7–2.8 and Lemma 3.2, at finite rate the fiber laws are stationary with intensity one almost everywhere. The rate is the integral of the excess of each fiber's free energy over the minimum. A zero rate therefore requires almost every fiber law to lie in $`\mathcal M_\beta`$. Laws with constant fibers form a closed class, and the zero set of the good rate function is compact. This gives compactness of $`\mathcal M_\beta`$. The electric energy is the expectation of a configuration energy, and specific entropy is affine under finite mixtures. Thus the set is convex.

For a finite family of smooth nonnegative compactly supported functions $`f_j`$, let $`F_j(X)=e^{-X(f_j)}`$ and define

```math
 \mathcal V=\{(P'F_j)_j:P'\in\mathcal M_\beta\},\qquad
 U_{R,j}(X)=A^{-1}\int_B F_j(X_B-x)\,dx ,
```

Here $`X_B-x`$ translates all the points of the disk by $`-x`$. The set $`\mathcal V`$ is compact and convex, and the vector of untagged test expectations of any zero-rate tagged law lies in $`\mathcal V`$.

Under $`G_{R,n}`$, rescale both coordinates and disk by $`\lambda=\sqrt{n/A}`$. This gives a neutral disk of area $`n`$ with background density one. At fixed count the additive constant in the logarithmic potential is absorbed in the normalization. Rewriting this disk at macroscopic area one gives external potential $`\pi|u|^2`$ inside the disk and infinity outside. LS Theorem 1 therefore applies. Write $`\mathcal D_\lambda`$ for the dilation. Fix $`\eta>0`$. The good rate function and the closed-set upper bound give, for all sufficiently large $`n`$,

```math
 G_{R,n}\{\operatorname{dist}(U_{\lambda R}(\mathcal D_\lambda X),\mathcal V)\ge\eta\}
 \le e^{-c_\eta n}.
 \tag{23}
```

This is a statement about spatial averages. Integrating particle by particle bounds the change under dilation by $`C_j(n/A)|\lambda-1|`$, since $`\int|f_j(\lambda z)-f_j(z)|dz\le C_j|\lambda-1|`$ when $`\lambda`$ is near one. Thus on the count window $`\mathcal D=\{|n-A|\le A^{3/4}\}`$ the difference is uniformly $`o(1)`$.

Include the count window in the bad event $`E_R=\mathcal D\cap\{\operatorname{dist}(U_R,\mathcal V)\ge2\eta\}`$. Mixing over the count gives $`Q_R(E_R)\le e^{-c'_\eta A}`$. Contraction of relative entropy to a binary event yields

```math
 P(E_R)\le\frac{\mathcal H_R+\log2}{c'_\eta A}\longrightarrow0
 \tag{24}
```

along the sequence of radii from (22). Equation (19) also gives $`P(\mathcal D^c)\to0`$. Boundedness of the tests and convexity of the distance to a convex set imply $`\operatorname{dist}(\mathbb E_P U_R,\mathcal V)\to0`$. Stationarity gives $`\mathbb E_P U_{R,j}=P F_j+O_j(R^{-1})`$, where the error comes only from a boundary strip of fixed width. Letting $`\eta\to0`$ yields $`(P F_j)_j\in\mathcal V`$. Apply this argument to successive initial segments of a countable family of Laplace tests determining the law. Compactness and the finite intersection property yield a single minimizer agreeing with $`P`$ on every test. This proves (3) without treating any prescribed center as a typical tag.

### 6.2. Returning to all observation radii

As observed by [Huesmann and Leblé, 2404.18588, p. 4 and §1.4](https://arxiv.org/pdf/2404.18588#page=4), LS minimizers have finite renormalized electric energy. Thus at a fixed regularization scale there is a compatible stationary electric field with finite second moment. Their [Proposition 4.8](https://arxiv.org/pdf/2404.18588#page=38) and [Definition 4.3 and Lemma 4.4](https://arxiv.org/pdf/2404.18588#page=36) give

```math
 \int_{|k|\le1}|k|^{-2}d\mu(k)<\infty,\qquad
 \sum_{j\ge0}2^{-2j}\operatorname{Var}X(B_{2^j})<\infty .
 \tag{25}
```

Equation (19) alone does not imply (25). Here we use the minimization property just proved.

For a fluid with continuous spectral density, write $`d\mu(k)=S(k)d^2k/(2\pi)^2`$ and let $`\overline S(q)`$ be the angular average on a circle of fixed radius. Equation (25) requires

```math
 \int_0^1 \overline S(q)\,\frac{dq}{q}<\infty .
```

Thus even if $`\overline S(q)`$ tends to zero, a lower bound $`\overline S(q)\ge c/\log(1/q)`$ with $`c>0`$ at all sufficiently small wave numbers rules out this conditional equilibrium. When only counts are available, a lower bound on $`\operatorname{Var}X(B_R)/R^2`$ of $`c/\log R`$ at all sufficiently large dyadic radii likewise contradicts (25). Both tests are asymptotic. A single finite wave number or field of view cannot settle either test. The static structure factor here is for the full position density, including the particle self-term, with the Landau-orbit form factor left in place.

Let $`f(t)`$ successively denote the radial profiles of $`|\widehat{1_{B_1}}|^2,|\widehat J_1|,|\widehat K_1|`$. All three are bounded by $`C(1+t)^{-5/2}`$, so

```math
 R^2f(R|k|)+\int_1^\infty s f(s|k|)\,ds
 \le C\begin{cases}|k|^{-2},&0<|k|\le1,\\ |k|^{-5/2},&|k|>1,\end{cases}
 \qquad R\ge1 .
```

The right-hand side is integrable against $`\mu`$, and the first term on the left tends to zero at each nonzero frequency. Dominated convergence and Tonelli's theorem give

```math
\begin{gathered}
M(R)=\operatorname{Var}X(B_R)+|\mathbb E Y|+|I_K(R)|,\\[3pt]
M(R)=o(R^2),\qquad \int_1^\infty M(R)\frac{dR}{R^3}<\infty .
\end{gathered}\tag{26}
```

Substitution into (14) and (21) proves (4). This step avoids an unjustified passage from a logarithmic average to a pointwise limit. Even a uniformly continuous function of the logarithmic radius can have peaks of constant height separated by increasing gaps while its average tends to zero.

## 7. The range of inverse temperatures with uniqueness

**High-temperature consequence of the known minimizer theorem.** [BL, Theorem 2(i) and Proposition 1.1](https://arxiv.org/pdf/2611.17174#page=3) have different quantifiers. The former establishes uniqueness among all stationary minimizers of unit intensity for $`0<\beta\le2`$. The latter proves minimization for good DLR states at each inverse temperature. The electric energy in [BL §6.1](https://arxiv.org/pdf/2611.17174#page=35) is half that in the LS normalization, in agreement with (3). We apply Theorem 2(i) after (3), and obtain existence of a DLR state from the limit at the center using [BL, Proposition 2.4](https://arxiv.org/pdf/2611.17174#page=13) and [Leblé, Theorem 0](https://arxiv.org/pdf/2410.04958#page=3). From the outset we choose in Theorem 0 the same nonnegative smooth dyadic partition as in (2), with the annular support and derivative bounds of orders zero through three in §2.1 of that work. The cutoff convention is unchanged. In the class of stationary unit-intensity states satisfying (2), for $`0<\beta\le2`$ the only law is therefore $`\mathrm{Gin}_\beta`$. No extra goodness assumption on the unknown process is needed. [BL §7.4](https://arxiv.org/pdf/2611.17174#page=44) removes the rotational averaging using equality of the rotational averages and extremality of the reference process among stationary laws. Translation and rotation symmetry alone do not imply this step.

## Additional references

The following three notes are from Jacob Damböck's *Large disk fluctuations of the two-dimensional Coulomb gas*, all at revision `33325dd3bd8f244466cfcf75e850c1982796b1cf`.

[1] A variational argument for arbitrary bulk centers, `uniqueness.md`.

[2] The unaveraged bulk limit minimizes free energy at all temperatures, `minimize.md`.

[3] Uniqueness for a right neighborhood of two, `unique-two.md`.
