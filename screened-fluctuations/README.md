# Number fluctuations across the Debye length in three-dimensional periodic jellium

[Typeset PDF](proof.pdf)

## 1. Model and results

Let $`N=L^3`$ be an integer. On the flat torus of side $`L`$ take $`N`$ particles with law proportional to

```math
\begin{gathered}
\exp\!\left[-\beta\sum_{i<j}G_L(x_i-x_j)\right]\prod_i dx_i,\\[3pt]
-\Delta G_L=4\pi(\delta_0-L^{-3}),\qquad \int G_L=0 .
\end{gathered}
```

The background has density one and the pair singularity is $`1/|x|`$. Write $`Q_R`$ for an axis-parallel cube of side $`0<R\le L/4`$ with any deterministic center, $`n_R`$ for its count and

```math
 X_R=(n_R-R^3)/R^{3/2},\qquad T=L\sqrt\beta,\qquad r=R\sqrt\beta,\qquad
 \kappa=\sqrt{4\pi}.
```

We use $`\widehat f(k)=\int e^{-ik\cdot x}f(x)\,dx`$ and $`d\bar k=d^3k/(2\pi)^3`$. Define

```math
 B(r)=\frac1{r^3}\int_{\mathbb R^3}
 |\widehat{1_{Q_r}}(k)|^2\frac{|k|^2}{|k|^2+4\pi}\,d\bar k .
 \tag{1}
```

**Theorem.** In the joint limit $`\beta\downarrow0`$, $`T\to\infty`$ the following hold.

**1.** If $`r\to r_0\in(0,\infty)`$, then $`X_R\Rightarrow\mathcal N(0,B(r_0))`$ and $`\mathbb E X_R^2\to B(r_0)`$. The function $`B`$ decreases strictly from 1 to 0.

**2.** At every finite size the variance ratio is bounded below by the periodic version of (1), specified in (4) below. For all $`r\to\infty`$ this gives

```math
 \liminf\frac{\sqrt\beta}{R^2}\operatorname{Var}n_R\ge\frac3{\sqrt{4\pi}} .
 \tag{2}
```

**3.** If $`N^{-2/3}\ll\beta\ll N^{-37/60}`$ and $`\beta^{-1/2}\ll R\le L/4`$, then

```math
 \operatorname{Var} n_R\sim\frac{3R^2}{\sqrt{4\pi\beta}} .
 \tag{3}
```

Here $`a\ll b`$ means $`a/b\to0`$. The upper temperature-scale restriction on $`\beta`$ in part 3 is sufficient for our finite-volume comparison. For fixed density $`\rho`$ replace $`(L,R,\beta)`$ by $`(\rho^{1/3}L,\rho^{1/3}R,\rho^{1/3}\beta)`$ throughout. In physical coordinates the screening wave number is $`\sqrt{4\pi\beta\rho}`$ and the coefficient of $`R^2`$ in (3) is $`3\rho/\sqrt{4\pi\beta\rho}`$.

**Scope.** The sub-Debye Poisson approximation and the count central limit theorem with variance ratio tending to one for $`1\ll R\ll\beta^{-1/2}`$ are already in [1, Theorems 2–3]. Its scope note (e) leaves the crossover profile open and (a) asks about hard cubes above the Debye scale. Part 1 gives the profile and the limiting law for the periodic model. Part 3 gives the matching upper bound in a simultaneous limit within (a). The structure-factor lower bound underlying part 2 is classical [2]. The same crossover integral appears in the charge fluctuations of a linearized binary electrolyte [6, Eqs. (8) and (10)]. The contribution here is the joint-limit proof for the actual one-component Gibbs measure. The screened kernel itself is familiar from Debye–Hückel theory [3]. We use the ideas of shell regularization and canonical entropy localization in [1] and Gaussian cell comparisons in [4]. We derive the moments under the actual Gibbs measure. The general super-Debye upper bound, nonuniform traps and the sharpness of the local electric-energy bound in [5] are outside these conclusions.

## 2. A lower bound at all scales

Use $`y_i=\sqrt\beta\,x_i`$, $`V=T^3`$, $`\lambda=\beta^{-3/2}`$, so $`N=\lambda V`$. Let $`Q`$ denote independent uniform labeled points on $`\mathbb T_T^3`$. Write

```math
 H_a=\frac1{2\lambda}\sum_{i\ne j}a(y_i-y_j),\qquad
 P=Z^{-1}e^{-H_G}Q,\qquad G=G_T .
```

This follows from $`G_L(x)=\sqrt\beta\,G_T(\sqrt\beta x)`$ and $`\beta^{3/2}=1/\lambda`$. On the torus the inverse Fourier sum has factor $`1/V`$ and $`k\in(2\pi/T)\mathbb Z^3`$. We remove the zero mode of the interaction kernels.

For $`k\ne0`$ put $`\rho_k=\sum_j e^{ik\cdot y_j}`$ and $`S(k)=N^{-1}\mathbb E_P|\rho_k|^2`$. We include a proof of the bound of [2] in this convention. For a unit direction $`e`$ take $`v_j=e\,e^{ik\cdot y_j}`$ and $`D_v=\operatorname{div}v-v\cdot\nabla H_G`$ in configuration space. Periodic integration by parts twice gives

```math
\begin{gathered}
\mathbb E_P[D_v\overline{\rho_k}]=iN(k\cdot e),\\[3pt]
\mathbb E_P|D_v|^2=N(k\cdot e)^2+\mathbb E_P D^2H_G[v,\bar v].
\end{gathered}
```

Indeed in $`-\mathbb E_P v\cdot\nabla\overline{D_v}`$ the first derivatives of $`H_G`$ cancel on integrating the divergence term by parts, leaving $`\sum_{a,b}\partial_b v_a\,\partial_a\bar v_b`$ and the Hessian. At each finite size the Boltzmann factor vanishes faster than any power at collisions. For two transverse directions the expected Hessians are nonnegative. Summing over an orthonormal frame gives the trace

```math
 \frac{4\pi}{\lambda V}\sum_{i<j}|e^{ik\cdot y_i}-e^{ik\cdot y_j}|^2
 =\frac{4\pi}{N}(N^2-|\rho_k|^2)
```

since $`\Delta G=4\pi/V`$ off the origin. Cauchy–Schwarz in the longitudinal direction gives $`|k|^2\le S(k)[|k|^2+4\pi(1-S(k)/N)]`$. Translation invariance and Parseval in the cube center now yield

```math
\begin{gathered}
\mathbb E_P X_R^2=\frac1{Vr^3}\sum_{k\ne0}|\widehat{1_{Q_r}}(k)|^2 S(k)\\[3pt]
\ \ge\ B_T(r):=\frac1{Vr^3}\sum_{k\ne0}|\widehat{1_{Q_r}}(k)|^2
                    \frac{|k|^2}{|k|^2+4\pi}.
\end{gathered}\tag{4}
```

The mean of $`X_R`$ is exactly zero. The multiplier on the right vanishes at zero, so the corresponding kernel is the identity minus the full periodization of $`e^{-\kappa|x|}/|x|`$. Nonzero images contribute $`O(r^3e^{-cT})`$ for $`T\ge1`$, $`r\le T/4`$. Hence

```math
\begin{gathered}
B_T(r)=B(r)+O(r^3e^{-cT}),\\[3pt]
B(r)=1-\int_{\mathbb R^3}\frac{e^{-\kappa|h|}}{|h|}
              \prod_{j=1}^3(1-|h_j|/r)_+\,dh .
\end{gathered}\tag{5}
```

The kernel has mass one. The overlap factor gives strict monotonicity and both endpoint limits. Its first-order expansion gives $`B(r)=3/(\kappa r)+O(r^{-2})`$, since each absolute coordinate moment equals $`4\pi/\kappa^3=1/\kappa`$ and the second moment is finite. This proves (2).

## 3. A finite-volume short-range estimate

Split $`G=h+w`$ with nonzero-frequency symbols

```math
 g(k)=4\pi/|k|^2,\qquad \widehat h(k)=4\pi/(|k|^2+M^2),\qquad
 \widehat w(k)=g(k)-\widehat h(k).
```

In integrals use the same formulas on continuous frequencies. We write $`w(0)`$ for the kernel at coincidence. Let $`\epsilon=\lambda^{-3/4}`$. For large $`T,\lambda,M`$, $`M\epsilon\le1`$, $`1\le s\le M`$ and $`s/(\lambda\epsilon)`$ sufficiently small, we claim

```math
 \log\mathbb E_Q e^{-sH_h}
 \le C\left(s\lambda V\epsilon^2+s^2 V/M+s^2/(\lambda M)\right).
 \tag{6}
```

Let $`\sigma`$ be uniform probability on the sphere of radius $`\epsilon`$, $`d=\sinh(M\epsilon)/(M\epsilon)`$ and $`h_e=d^{-2}h*\sigma*\sigma`$. Adding $`4\pi/(M^2 V)`$ to $`h`$ gives the positive periodization of the Yukawa kernel. Its free-space spherical average at distance $`a\ge\epsilon`$ is $`d e^{-Ma}/a`$, and inside is $`e^{-M\epsilon}\sinh(Ma)/(M\epsilon a)\le d e^{-Ma}/a`$. Averaging twice and subtracting the constant yields

```math
\begin{gathered}
h_e\le h+C\epsilon^2/V,\qquad h_e(0)\le C/\epsilon,\\[3pt]
0\le\widehat h_e\le 4\pi/M^2,\quad \int |h_e|^2\le C/M.
\end{gathered}
```

The additive error is $`4\pi(1-d^{-2})/(M^2 V)`$. The self bound follows from the Coulomb shell self-energy and the exponentially small images. The last estimate follows by summing $`V^{-1}(4\pi)^2/(|k|^2+M^2)^2`$ below $`M`$ and on successive dyadic shells. In particular $`H_h\ge H_{h_e}-C\lambda V\epsilon^2`$.

Let $`K`$ be convolution by $`h_e`$ and $`\psi`$ a real Gaussian field with covariance $`sK/\lambda`$. Put $`A=V^{-1}\int e^{i\psi}`$ and $`c=\exp[-s h_e(0)/\lambda]\ge1/2`$. The diagonal subtraction and the tangent to $`\log`$ at $`c`$ give

```math
\begin{gathered}
\mathbb E_Q e^{-sH_{h_e}}=e^{sVh_e(0)/2}\mathbb E A^N
 \le e^{sVh_e(0)/2}\mathbb E |A|^N\le\mathbb E e^F,\\[3pt]
F=\frac N{2c}(|A|^2-c).
\end{gathered}\tag{7}
```

Indeed $`N\log c/2`$ cancels the self term. Since $`\int h_e=0`$ and $`s h_e(0)/\lambda`$ is bounded,

```math
 \mathbb EF=\frac N{2V}\int (e^{s h_e(x)/\lambda}-1)\,dx\le Cs^2/(\lambda M).
```

Use finite real Fourier truncations first, with their own self terms and $`c`$. In standard Gaussian coordinates $`z`$, $`\psi=(s/\lambda)^{1/2}K^{1/2}z`$. Differentiating the double integral of $`\cos(\psi(x)-\psi(y))`$ gives

```math
 |D^2F[v,v]|\le\frac N{2cV^2}\iint
       |D_v\psi(x)-D_v\psi(y)|^2dxdy\le(s/c)\langle v,Kv\rangle .
```

Thus $`\|D^2F\|_{\rm op}<1/2`$ and $`\|D^2F\|_{\rm HS}^2\le Cs^2 V/M`$. For the latter, $`-B\le D\le B`$ gives $`D=B^{1/2}UB^{1/2}`$ with $`U`$ contractive and $`\operatorname{Tr}D^2\le\operatorname{Tr}B^2`$ by $`2b_i b_j\le b_i^2+b_j^2`$ in the eigenbasis of $`B`$.

Under density proportional to $`e^{-|z|^2/2+uF}`$, $`0\le u\le1`$, the Poincaré constant is at most 2 by uniform convexity. Equivalently, for potential $`U_0`$ with Hessian at least $`I/2`$, the diffusion with generator $`\Delta-\nabla U_0\cdot\nabla`$ contracts gradients by $`e^{-t/2}`$, and integration of the variance derivative gives this bound. As $`F`$ is even, $`\mathbb E_u\nabla F=0`$. Applying the inequality twice gives $`\operatorname{Var}_u F\le4\mathbb E_u\|D^2F\|_{\rm HS}^2`$. Integrate the second derivative of $`\log\mathbb E e^{uF}`$ to prove (6). At fixed parameters the Fourier series for $`h_e`$ converges absolutely by the squared shell multiplier, and the fields converge in mean square in $`L^2`$, so the truncations can be removed in (7).

## 4. The pressure bound needed for the crossover

Put $`H(t)=t-\log(1+t)`$ and $`f_*=\tfrac12\int H(g)\,d\bar k<\infty`$. We prove

```math
 \liminf_{\lambda,T\to\infty} V^{-1}\log Z\ge f_* .
 \tag{8}
```

Tile with $`\lfloor T/b\rfloor^3`$ disjoint cubes of side $`b`$. Retain the full multinomial law of their counts and the leftover count. Given these counts, sample interiors independently, leaving the remainder uniform. Divide each cube into $`J=j^3`$ congruent cubes $`E_i`$ and write $`v=b^3`$, $`e_i=1_{E_i}/\sqrt{|E_i|}`$. Let $`P_0`$ remove the constant vector and $`K_T=P_0(\langle e_i,G*e_l\rangle)_{il}P_0\ge0`$. At fixed grid $`K_T\to K_\infty`$ with $`G`$ replaced by $`1/|x|`$, by scaling the torus Green function.

For count $`m`$ within $`(\lambda v)^{2/3}`$ of $`\lambda v`$, tilt the conditional multinomial law of the subcounts $`n_i=n(E_i)`$ by

```math
\begin{gathered}
Z_m^{-1}\exp[-\xi^\top K_T\xi/2+\ell_m\cdot\xi],\\[3pt]
\xi_i=\frac{n(E_i)-m/J}{\sqrt{\lambda |E_i|}},\qquad
 \mathbb E_{\rm trial}\xi=0 .
\end{gathered}\tag{9}
```

Outside this band leave the law unchanged. Sample uniformly within subcubes and randomize labels. The log normalizer on $`\operatorname{ran}P_0`$ has a unique minimum $`\ell_m`$ since zero lies inside the relative convex hull of the support. Uniformly in the band, the original $`\xi`$ converges to a standard normal on this space and has bounded linear exponential moments on compact parameter sets by the bounded multinomial summands. The log normalizers converge locally uniformly to

```math
 -\tfrac12\log\det(I+K_\infty)+\tfrac12\ell^\top(I+K_\infty)^{-1}\ell .
```

Comparing the center of each small ball with its boundary and using convexity gives $`\ell_m=o(1)`$ uniformly.

The exact means in (9) preserve all expected interactions between boxes conditional on their counts. Inside a box the change of expected energy equals the change of the mean of $`\xi^\top K_T\xi/2`$. The linear terms, including the correction from $`n_i^2`$ to $`n_i(n_i-1)`$, have unchanged expectations. The original covariance is $`mP_0/(\lambda v)`$. Thus the gain in negative energy minus entropy cost per tilted box is $`\log Z_m+m\operatorname{Tr}K_T/(2\lambda v)`$. The band has probability tending to one and $`\mathbb E_Q H_G=0`$. Gibbs' inequality yields the lower bound $`\operatorname{Tr}H(K_\infty)/(2b^3)`$ in (8).

Refine the grid first. The zero-mean compression $`K_b`$ of the free-space Coulomb operator on the box is Hilbert–Schmidt. Step projections converge strongly, hence the compressions converge in operator norm. Nonnegativity of $`H`$ allows a lower bound by any finite set of diagonal entries of $`H(K_b)`$. For normalized box plane waves with $`k\in(2\pi/b)\mathbb Z^3\setminus\{0\}`$, each such entry is at least $`H(\langle e_k,K_b e_k\rangle)`$ by convexity. The quadratic form is the average of $`g`$ against the normalized translated Fourier power of the box. On a fixed compact annulus it is at least $`g(k)-o(1)`$ uniformly, by retaining the mass near $`k`$. Sum over the annulus, let $`b\to\infty`$ and exhaust the frequencies to obtain (8).

## 5. Local comparison with a screened Gaussian field

Set $`Y=\lambda^{-1/2}(\sum_i\delta_{y_i}-\lambda\,dy)`$, $`D=D(P\Vert Q)`$ and

```math
 E_M=H_w+Vw(0)/2=\frac1{2V}\sum_{k\ne0}\widehat w(k)|\widehat Y(k)|^2\ge0 .
```

For fixed $`M`$, $`w(0)\to\int\widehat w\,d\bar k`$ by Riemann sums, with the small and large frequency tails bounded by $`C\delta`$ and $`CM^2/K`$ at cutoffs $`\delta,K`$. Since $`D=-\log Z-\mathbb E_P H_G`$, applying the entropy inequality to $`-s H_h`$ gives

```math
 D+\mathbb E_P E_M
 \le Vw(0)/2-\log Z+D/s+s^{-1}\log\mathbb E_Q e^{-sH_h}.
 \tag{10}
```

First fix a large $`M`$ and $`s=2`$. Since $`\log Z\ge0`$, (6) gives $`\limsup D/V\le C_0`$. Now for any sufficiently large fixed $`M`$ take $`s=\sqrt M`$. Equations (6), (8) and (10) give

```math
 \limsup_{\lambda,T\to\infty}V^{-1}(D+\mathbb E_P E_M)
 \le\tfrac12\int\widehat w\,d\bar k-f_*+CM^{-1/2}.
 \tag{11}
```

On a box $`U_b`$ of side $`b`$ define the form and the local energy

```math
\begin{gathered}
a(u)=\frac1{4\pi}\int_{U_b}(|\nabla u|^2+M^{-2}|\Delta u|^2),\\[3pt]
E_b(Y)=\sup_{u\in H^2_0(U_b)}[Y(u)-a(u)/2].
\end{gathered}
```

The analogous periodic supremum equals $`E_M`$, since the symbol of the form is $`1/\widehat w`$ off zero and $`Y(1)=0`$. Zero extension from $`H^2_0`$, the closure of smooth compactly supported functions, gives $`E_M\ge\sum E_b`$ for disjoint boxes.

Let $`P_b`$ be the restriction of $`P`$, $`\Pi_\lambda`$ the Poisson law of intensity $`\lambda`$ on $`U_b`$ and $`\nu_b=Z_b^{-1}e^{-E_b}\Pi_\lambda`$. Use $`m`$ boxes filling a fraction tending to $`1-\delta`$ from below, $`0<\delta<1`$. On their union the density of the independent fixed-count reference relative to Poisson is at most $`C/\sqrt\delta`$. Indeed it is the probability that the remaining Poisson count fills the deficit divided by $`\Pr(\operatorname{Pois}(N)=N)`$, and the remaining mean is at least $`\delta N`$. Data processing, superadditivity relative to the product reference and stationarity therefore give

```math
 m[D(P_b\Vert\nu_b)-\log Z_b]\le D+\mathbb E_P E_M+\log(C/\sqrt\delta).
 \tag{12}
```

Keeping a fixed unused fraction avoids a cost of order $`\log N`$ when $`T`$ grows very slowly.

For fixed $`b,M`$ let $`A_b`$ be the positive operator of $`a`$. The embedding $`J`$ from the form space, with norm $`\sqrt a`$, into $`L^2`$ is Hilbert–Schmidt. Indeed $`a`$ controls the $`H^2`$ norm for fixed parameters, and point evaluations in dimension three have uniformly bounded dual norms. Sum the squares of a form-orthonormal basis pointwise and integrate. Thus $`K_b^D=JJ^*=A_b^{-1}`$ is trace class. Under $`\Pi_\lambda`$, $`Y`$ converges in the dual form space to white noise. Finite projections converge by the Poisson characteristic function and the expected squared tail in this basis is $`\sum_{j>m}\|Ju_j\|_2^2`$ uniformly in $`\lambda`$. Any finite list of $`L^2`$ statistics can be included by the Poisson isometry, also for tests converging in $`L^2`$. Since $`E_b`$ is half the squared dual norm, diagonal Gaussian integration yields

```math
 \log Z_b\to-\tfrac12\operatorname{Tr}\log(I+K_b^D),\qquad
 S_b=(I+K_b^D)^{-1}\le I
 \tag{13}
```

where $`S_b`$ is the covariance of the limiting centered field under $`\nu_b`$.

For the determinant use $`l(t)=\log(1+1/t)`$, convex on $`t>0`$. Multiply the normalized Fourier basis of $`U_b`$ by a cutoff in $`[0,1]`$ vanishing within distance one of the boundary and equal to one beyond distance two, with two uniformly bounded derivatives. The resulting $`f_k`$ satisfy $`\sum_k|f_k\rangle\langle f_k|\le I`$. On compact frequency annuli, $`\|f_k\|_2^2=1+O(1/b)`$ and $`a(f_k)=1/\widehat w(k)+O_M(1/b)`$. Spectral Jensen applied to each normalized $`f_k`$ in $`l(A_b)`$ gives

```math
 \liminf_{b\to\infty}b^{-3}\operatorname{Tr}\log(I+K_b^D)
 \ge\int\log(1+\widehat w)\,d\bar k
```

by summing on an annulus and exhausting frequency space. Take the joint limit first in (12), let $`\delta\downarrow0`$ at fixed $`b,M`$, then let $`b\to\infty`$. By (11)–(13),

```math
 \limsup_{b\to\infty}\limsup_{\lambda,T\to\infty}
 b^{-3}D(P_b\Vert\nu_b)
 \le\tfrac12\int H(\widehat w)\,d\bar k-f_*+CM^{-1/2}
 \le CM^{-1/2},
 \tag{14}
```

since $`0\le\widehat w\le g`$.

## 6. The hard-cube crossover

Assume $`r\to r_0>0`$ finite. In $`U_b`$ place $`m_b`$ cubes of side $`r`$ with centers spaced $`4r_0`$ on a cubic grid and at least $`\sqrt b+4r_0`$ from the boundary. Then $`m_b/b^3\to(4r_0)^{-3}`$. Let $`X_i=Y(1_{Q_r(x_i)}/r^{3/2})`$. All have law $`X_R`$ under $`P`$. In (13) their limiting tests $`f_i=1_{Q_{r_0}(x_i)}/r_0^{3/2}`$ are orthonormal. Hence the limiting Gaussian covariance $`C_b=(\langle f_i,S_bf_j\rangle)`$ satisfies $`0\le C_b\le I`$.

**Exponential integrability for the second moment.** Take translated nonnegative smooth functions $`\varphi_i`$ at least one on the target cubes, supported on concentric cubes of side $`3r_0`$. The supports are disjoint for all large sizes. Then $`E_b\ge\sum_i Y(\varphi_i)^2/(2a(\varphi_i))`$ by testing their span. If the target count $`n_i>2\lambda\int\varphi_i`$, then $`Y(\varphi_i)\ge n_i/(2\sqrt\lambda)`$ and $`X_i^2\le n_i^2/(\lambda r^3)`$. Thus for some $`\theta_0>0`$ depending only on $`r_0`$, uniformly in $`M\ge1`$,

```math
 2\theta_0\sum_i X_i^2-E_b
 \le 2\theta_0\sum_i X_i^2\,1_{\{n_i\le2\lambda\int\varphi_i\}}.
```

Under Poisson the counts are independent. On the truncated range the count divided by its mean stays bounded, so the Poisson Chernoff bound gives
$`\Pr(|X_i|>x,\ n_i\le2\lambda\int\varphi_i)\le2e^{-c_{r_0}x^2}`$. Decreasing $`\theta_0`$ makes the exponential of the right side integrable with expectation at most $`C_{r_0}^{m_b}`$. At fixed $`b,M`$ this bounds the second moments of $`e^{\theta\sum X_i^2-E_b}`$ for $`|\theta|\le\theta_0`$. An untruncated positive quadratic exponential of a Poisson count would diverge.

Consequently, for $`0<|\theta|\le\min(\theta_0,1/4)`$,

```math
 \log\mathbb E_{\nu_b} e^{\theta\sum_i X_i^2}
 \ \longrightarrow\ -\tfrac12\log\det(I-2\theta C_b)
 =\theta\operatorname{Tr}C_b+O(\theta^2m_b).
```

Use the entropy inequality with both signs to obtain

```math
 \limsup_{\lambda,T\to\infty}
 \left|\mathbb E_P X_R^2-\frac{\operatorname{Tr}C_b}{m_b}\right|
 \le\frac{\limsup_{\lambda,T\to\infty}D(P_b\Vert\nu_b)}{|\theta|m_b}
      +C|\theta|.
 \tag{15}
```

The diagonal entries admit the formula

```math
 \langle f_i,S_b f_i\rangle
 =\inf_{u\in H^2_0(U_b)}\big(\|f_i-u\|_2^2+a(u)\big).
```

Zero extension gives the whole-space lower bound. Conversely choose a smooth compactly supported near-minimizer in $`H^2(\mathbb R^3)`$ for the cube at the origin. Translating it to the cube centers gives the matching upper bound uniformly as $`b\to\infty`$. Fourier minimization on $`\mathbb R^3`$ therefore shows that all diagonal entries tend to

```math
 r_0^{-3}\int |\widehat{1_{Q_{r_0}}}(k)|^2(1+\widehat w(k))^{-1}\,d\bar k .
```

Let $`b\to\infty`$, then $`M\to\infty`$, then $`\theta\to0`$ in (15). Equation (14) and dominated convergence prove the assertion on variance.

For the distribution repeat the comparison with $`\sum_i F(X_i)`$ for $`F(x)=\cos(tx)`$ and $`\sin(tx)`$. At fixed $`b`$ these tests are bounded. In the limiting Gaussian law the sum is $`|t|\sqrt{m_b}`$-Lipschitz in standard normal coordinates since $`C_b\le I`$. Its centered log moment generating function is at most $`C_t\theta^2m_b`$ for small $`|\theta|`$, by the same convexity argument as in §3 since its Hessian norm is at most $`t^2`$. The diagonal limits just proved give the limiting characteristic function $`e^{-t^2B(r_0)/2}`$. This proves part 1.

## 7. A simultaneous super-Debye upper bound

The comparison in (15) loses a factor of order $`r_0^3`$ in the entropy term. For a growing window we compare on the full torus instead. The assumptions of part 3 are exactly $`T\to\infty`$, $`\lambda/T^{37}\to\infty`$, $`r\to\infty`$, $`r\le T/4`$, since $`\lambda/T^{37}=N^{-37/3}\beta^{-20}`$. Choose

```math
 d=(\lambda/T^{37})^{1/16},\quad q=T^3d,\quad p=q/(q-1),\quad M=q^2 .
 \tag{16}
```

Here $`q/(\lambda\epsilon)\to0`$, $`M\epsilon\to0`$ and $`qV/M=1/d`$. Thus (6) gives $`q^{-1}\log\mathbb E_Q e^{-qH_h}=o(1)`$.

Let $`W`$ be convolution by $`w`$ and $`f=r^{-3/2}(1_{Q_r}-r^3/V)`$. Then $`\int f=0`$, $`\|f\|_2\le1`$, $`\|f\|_\infty\le1`$ for $`r\ge1`$ and $`X_R=\lambda^{-1/2}\sum_i f(y_i)`$. For $`1\le u\le2`$ put

```math
\begin{gathered}
Z_u=\mathbb E_Q e^{-uH_w},\quad P_u=Z_u^{-1}e^{-uH_w}Q,\\[3pt]
F_u=\tfrac12\operatorname{Tr}H(uW),\quad
 B_u=\langle f,(I+uW)^{-1}f\rangle .
\end{gathered}
```

We will prove, uniformly for complex $`|z|\le1`$ and $`1\le r\le T/4`$,

```math
\begin{gathered}
e^{-F_u}\mathbb E_Q e^{-uH_w+zX_R}
 =e^{z^2B_u/2}+O(\eta_T),\\[3pt]
\eta_T=\frac{V^{3/2}M^2}{\sqrt\lambda}+e^{-cVM}
       =T^{-2}d^{-4}+e^{-cVM}=o(T^{-2}).
\end{gathered}\tag{17}
```

**Gaussian comparison.** Use the real mean-zero Gaussian field $`\phi`$ of covariance $`uW`$ and define

```math
 A_z=V^{-1}\int e^{(i\phi+zf)/\sqrt\lambda},\qquad
 D_u=\mathbb E e^{-\|\phi\|_2^2/2}=\det(I+uW)^{-1/2}.
```

The Gaussian characteristic function, including the subtracted diagonal $`uVw(0)/2`$, makes the left side of (17) exactly $`\mathbb E A_z^N/D_u`$. The bounds $`w(0)\le CM`$ and $`D_u\ge e^{-CVM}`$ follow by splitting the Fourier sum at $`M`$. For every field, $`|A_z|^N\le(V^{-1}\int e^{(\operatorname{Re} z) f/\sqrt\lambda})^N\le e^C`$ by centering.

Let $`H_0=K\sqrt V M`$ with $`K`$ a sufficiently large fixed constant. Then

```math
 \Pr(\|\phi\|_\infty>H_0)\le e^{-cK^2VM}.
 \tag{18}
```

Indeed $`\mathbb E\phi(x)^2\le CM`$ and for $`|a|\le M^{-1}`$ the increment variance is at most $`CM^2|a|`$. Sum $`C\widehat w(k)\min(1,|k|^2|a|^2)/V`$ over the ranges separated by $`M`$ and $`1/|a|`$. Higher Gaussian moments give a continuous version. Start with $`\lceil4MT\rceil`$ subdivisions per side and bisect repeatedly. Bound the initial values by $`H_0/2`$ and parent-child increments at level $`j\ge1`$ by $`c_0 H_0 2^{-j/4}`$, with their bounds summing to $`H_0/2`$. The failure probability is at most $`C(TM)^3\sum_{j\ge0}2^{3j}e^{-cH_0^2 2^{j/2}/M}`$. This proves (18) with room to divide by $`D_u`$ even after one Cauchy–Schwarz inequality.

On the complementary event $`H_0/\sqrt\lambda=o(1)`$. Taylor expansion at 1, using $`\int\phi=\int f=0`$, gives

```math
\begin{gathered}
N\log A_z=-\tfrac12\|\phi\|_2^2+iz\langle\phi,f\rangle
              +\tfrac12 z^2\|f\|_2^2+E_z,\\[3pt]
|E_z|\le\delta(\|\phi\|_2^2+1),\qquad \delta=CH_0/\sqrt\lambda .
\end{gathered}\tag{19}
```

The cubic integral is bounded by $`CH_0(\|\phi\|_2^2+1)`$ and the quadratic remainder of the logarithm costs an extra factor $`O(H_0/\sqrt\lambda)`$ relative to this error bound. Absorb the first term into the Gaussian measure and divide by $`D_u`$. The new covariance $`C_u=uW(I+uW)^{-1}`$ is at most $`I`$ with trace at most $`CVM`$. In this law $`\mathbb E_* e^{4\delta\|\phi\|_2^2}\le e^{C\delta VM}`$ by diagonal integration and $`\langle\phi,f\rangle`$ has variance at most one. Since $`\delta VM=o(1)`$, Hölder's inequality and Gaussian moments give

```math
 \mathbb E_*[(1+\|\phi\|_2^2)e^{\delta(1+\|\phi\|_2^2)+|\langle\phi,f\rangle|}]
 \le C(1+VM).
```

Dropping $`E_z`$ thus costs $`O(\delta VM)`$. The discarded tails of both integrals are exponentially small by (18). Gaussian integration now gives $`\exp[z^2(\|f\|_2^2-\langle f,C_u f\rangle)/2]`$, proving (17).

By Cauchy's integral formula at zero, writing $`m_{j,u}=\mathbb E_{P_u}X_R^j`$,

```math
 \log Z_u=F_u+O(\eta_T),\qquad
 m_{2,u}=B_u+O(\eta_T),\qquad m_{4,u}=3B_u^2+O(\eta_T).
 \tag{20}
```

Also $`F_u,|F'_u|\le CV`$, since $`\sum_{k\ne0}\min(\widehat w,\widehat w^2)\le CV`$ by splitting at 1. Replacing $`\widehat w`$ by $`g`$ in $`B_u`$ costs at most $`C/M^2`$ in operator norm. The resulting multiplier on nonzero modes is $`|k|^2/(|k|^2+4\pi u)`$. Its extension by zero at the origin allows use of the uncentered indicator. Applying (5) with kernel $`u e^{-\sqrt{4\pi u}|x|}/|x|`$ gives

```math
 B_u=\frac{3}{\sqrt{4\pi u}\,r}
       +O(r^{-2}+r^3e^{-cT}+M^{-2}) .
 \tag{21}
```

In particular $`m_{2,u}\sim3/(\sqrt{4\pi u}\,r)`$ and $`m_{4,u}=O(r^{-2})`$ uniformly as $`r\to\infty`$.

**Restoring the point interaction.** We need $`|\mathbb E_{P_1}H_h|\le CV/M`$. In the Gaussian representation at $`u=1`$ reserve two particles and write $`v=e^{i\phi/\sqrt\lambda}-1`$. As $`\int h=0`$,

```math
 e^{-F_1}\mathbb E_Q[H_h e^{-H_w}]
 =\frac{N(N-1)}{2\lambda V^2D_1}\,
 \mathbb E\left[A_0^{N-2}\iint h(x-y)v(x)v(y)\,dx\,dy\right].
 \tag{22}
```

The bilinear integral has modulus at most $`4\pi\|\phi\|_2^2/(\lambda M^2)`$ by the convolution norm. Furthermore

```math
 D_1^{-1}\mathbb E[|A_0|^{N-2}\|\phi\|_2^2]\le CVM .
```

Indeed (19) with $`N-2`$ at $`z=0`$ adds at most $`\|\phi\|_2^2/N`$ to the error estimate, and $`VM/N=M/\lambda=o(1)`$. On the large-field event use $`|A_0|\le1`$, (18) and $`\mathbb E\|\phi\|_2^4\le C(VM)^2`$. Together with (20) and $`N=\lambda V`$ this proves the required bound.

Jensen now gives $`\log Z\ge\log Z_1-CV/M`$. By (20), $`p^{-1}\log Z_p-\log Z_1=O(V/q+\eta_T)=o(1)`$. Using (6) and Hölder with (16),

```math
\begin{gathered}
\mathbb E_P X_R^2
 \le\frac{Z_p^{1/p}(\mathbb E_Q e^{-qH_h})^{1/q}}{Z}
       (\mathbb E_{P_p}|X_R|^{2p})^{1/p}\\[3pt]
\le (1+o(1))\,m_{2,p}\!
       \left(\frac{m_{4,p}}{m_{2,p}^2}\right)^{1-1/p}.
\end{gathered}\tag{23}
```

The last inequality interpolates between the second and fourth moments for $`1<p<2`$. The ratio is bounded by (20)–(21), and $`p\to1`$. This proves the upper bound matching (2). No positive exponential moment of the singular repulsion was used.

## 8. What a window can distinguish

For the complete point configuration in $`Q_R`$, let $`d_R`$ denote total variation distance to the unit-intensity Poisson restriction. Throughout $`\beta\downarrow0`$, $`T\to\infty`$ and $`0<R\le L/4`$,

```math
 d_R\to0\quad\Longleftrightarrow\quad r\to0,\qquad
 r\to\infty\quad\Longrightarrow\quad d_R\to1 .
 \tag{24}
```

The forward estimate for small windows is in [1]. It also follows from $`D=O(V)`$ after (10) and the Poisson comparison in (12), packing order $`V/r^3`$ copies while leaving half the volume unused. Pinsker gives $`d_R=O(r^{3/2})`$.

Conversely at fixed limiting $`r_0>0`$ the event $`|X_R|\le a`$, $`a>0`$, gives a limiting probability difference $`2[\Phi(a/\sqrt{B(r_0)})-\Phi(a)]>0`$ by part 1 and the Poisson central limit theorem, with $`\Phi`$ the standard normal distribution function. Any subsequence bounded away from $`r=0`$ contains a window of fixed positive scaled side. For $`r\to\infty`$ restrict to a subcube of any fixed scaled side $`r_0`$, then let $`r_0\to\infty`$ and finally $`a\downarrow0`$. This proves (24) by contraction under restriction. For the single total count, part 3 gives distance tending to one in its stated regime by testing $`|X_R|\le r^{-1/4}`$. Restriction to a smaller cube requires position information and does not extend this last conclusion to all super-Debye sequences.

## References

[1] Yixiong Chen, *Sharp Debye-Length Threshold for Local Rigidity in the Three-Dimensional High-Temperature Coulomb Gas*. Public manuscript, `solution.md`, revision `6478d9ace67ecf44758c511889c5b0d738d874b8`. Summary, line 24, parts (a), (d), (e). Sections 1.1, 1.3, 2 and 4, in particular Theorems 2–3 for periodic jellium.

[2] N. D. Mermin, [*Exact Lower Bounds for Some Equilibrium Properties of a Classical One-Component Plasma*](https://link.aps.org/doi/10.1103/PhysRev.171.272). Physical Review **171**, 272 (1968). Only the abstract was checked, for the structure factor and periodic boundaries.

[3] [*One-Component Plasma: Going Beyond Debye-Hueckel*](https://arxiv.org/pdf/cond-mat/9908131#page=3). arXiv:cond-mat/9908131, p. 3, Eq. (6) and the screening length.

[4] Jacob Damböck, *Debye–Hückel free energy of quantum and classical point jellium*. Public manuscript, revision `74acf79ab48b2068cf6cd0674bf6245248b43577`. *Debye–Hückel free energy for point jellium*, §3, and *Upper bound by screened quantum trial states*, §§6–8. The comparison there takes the thermodynamic limit first.

[5] [*Local laws and rigidity for Coulomb gases at any temperature*](https://arxiv.org/pdf/1906.09848#page=6). arXiv:1906.09848v3, Theorem 1, Eqs. (1.15)–(1.20).

[6] Minh, Rotenberg and Marbach, [*Ionic fluctuations in finite volumes: fractional noise and hyperuniformity*](https://sophie.marbach.fr/documents/Faraday_2023_Minh.pdf#page=9) (2023), Eqs. (8) and (10).
