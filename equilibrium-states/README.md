# Free-energy minimizers satisfy the canonical DLR equations for the planar one-component plasma

## Statement and conventions

Fix an inverse temperature $`\beta>0`$. Let $`P`$ be the law of a stationary locally finite point process $`X`$ of intensity one on $`\mathbb R^2`$, with neutralizing background $`dx`$. Write $`Z=X-dx`$ and $`g(x)=-\log|x|`$, so that $`-\Delta g=2\pi\delta_0`$. We prove that if $`P`$ minimizes the specific free energy defined below among stationary unit-intensity laws, then it satisfies the canonical Dobrushin–Lanford–Ruelle (DLR) equations. No ergodicity, decay of correlations, rigidity, or uniqueness assumption is imposed.

For each fixed bounded Borel set $`\Lambda`$, let $`Y_0=X|_\Lambda`$, $`n=X(\Lambda)`$, $`\xi=X|_{\Lambda^c}`$, and let $`\pi_n`$ be the law of $`n`$ independent uniform points in $`\Lambda`$, viewed as an unordered configuration. When $`|\Lambda|=0`$ or $`n=0`$ the conclusion is trivial. Define

```math
F_\Lambda(Y)=\tfrac12\iint_{\mathrm{distinct}}g(x-y)\,d(Y-1_\Lambda dx)(x)d(Y-1_\Lambda dx)(y),
```

where the diagonal exclusion applies to the particle self-pairs. For equal-count configurations the external moving energy is the limit of

```math
\int_{\Lambda^c}\int_\Lambda \theta_R(y)g(x-y)\,d(Y-Y_0)(x)d(\xi-1_{\Lambda^c}dy)(y).
```

Here $`R=2^j`$ and $`\theta_R`$ is any fixed smooth dyadic cutoff as in [Leblé, §2.1](https://arxiv.org/pdf/2410.04958#page=9), equal to one near the origin, supported in a ball of radius $`O(R)`$, with its derivatives of order $`k`$ bounded by $`C_kR^{-k}`$ on the transition annulus. We show that this limit exists on a full-measure set, for every equal-count replacement. The conditional law of $`Y_0`$ given $`(\xi,n)`$ is

```math
\begin{gathered}
\frac{\exp[-\beta h_\xi(Y)]}{\int\exp[-\beta h_\xi]d\pi_n}\,\pi_n(dY),\\
h_\xi(Y)=F_\Lambda(Y)+\int V_\xi(x)dY(x),
\end{gathered}
```

where $`\int V_\xi d(Y-Y_0)`$ is the external moving energy. Additive constants in $`V_\xi`$ cancel. The almost-sure assertion is for each fixed $`\Lambda`$ and each fixed cutoff choice. No claim of simultaneous exceptional sets for all Borel regions is needed.

Let $`\Pi`$ be the unit Poisson process and $`Q_L=[-L/2,L/2)^2`$. Define

```math
s(P)=\lim_{L\to\infty}L^{-2}D(P_{Q_L}\Vert\Pi_{Q_L}),\qquad
\mathcal F_\beta(P)=s(P)+\beta\mathcal W(P).
```

With $`\sigma_r`$ the uniform probability on the circle of radius $`r`$, put $`g_r=g*\sigma_r=\min(g,g(r))`$, $`f_r=g-g_r`$, $`g_{rr}=g*\sigma_r*\sigma_r`$. For any field $`E`$ with $`-\mathrm{div}\,E=2\pi(X-dx)`$, put $`E_r=E-\nabla f_r*X`$. The energy normalization is

```math
4\pi\mathcal W(P)=\mathbb E_P\inf_E\lim_{r\downarrow0}
\left(\limsup_{L\to\infty}\frac{1}{L^2}\int_{Q_L}|E_r|^2-2\pi g(r)\right).
```

The fields are locally $`L^p`$ for $`1<p<2`$. This is half the renormalized energy normalization in [Leblé–Serfaty, §§2.6–2.7](https://arxiv.org/pdf/1502.02970v3#page=16). In particular the pair interaction in the Gibbs exponent is $`-\beta g`$, without a further factor. The entropy limit exists by superadditivity on disjoint sets and stationary square tilings.

## 1. A fixed-radius energy representation

Fix rational $`0<r<1/4`$ and set $`k_r=g-g_{rr}`$. Two applications of the circle mean formula show $`k_r\ge0`$ and $`k_r=0`$ for $`|x|\ge2r`$. Write

```math
C_r(P)=\tfrac12\mathbb E\sum_{x\in X\cap Q_1}\sum_{y\in X,\ y\ne x}k_r(x-y)
```

with distinct particle labels. We need the identity

```math
\mathcal W(P)=\frac{S_r(P)}{4\pi}-\frac{g(r)}2-\frac{\pi r^2}2+C_r(P),
\qquad
S_r(P)=\inf_V\mathbb E\int_{Q_1}|V|^2,
```

where the infimum is over jointly stationary fields and configurations satisfying $`-\mathrm{div}\,V=2\pi(\sigma_r*X-dx)`$. Additional randomness and nonzero curl are allowed. In particular any such field with finite second moment gives an upper bound on the energy after adding the displayed constants and $`C_r`$. We justify this without assuming that a proposed competitor already has finite energy.

First work on a translation-ergodic component $`\nu`$. Put $`\tau_yX=X-y`$. Consider bounded smooth stationary test potentials

```math
u_X(x)=\int\phi(y-x)B(\tau_yX)dy,
\quad \phi\in C_c^\infty,\quad B\text{ bounded measurable}.
```

It suffices initially to use a countable dense family of kernels on integer balls and rational simple functions of a countable generating algebra of configurations, including constants, and their finite rational linear combinations. Define

```math
\begin{gathered}
L_r(u)=2\pi\mathbb E_\nu\int_{Q_1}u_X\,d(\sigma_r*X-dx),\\
S_r(\nu)=\sup_u\{2L_r(u)-\mathbb E_\nu|\nabla u_X(0)|^2\}.
\end{gathered}
```

For a typical sample the spatial ergodic theorem applies simultaneously to these tests, their squared gradients, and their integrals against $`\sigma_r*X-dx`$. For the latter one can average translates of the unit-square integral. The discrepancy is bounded by the point count in a fixed-width boundary band plus its area. The band count is $`o(L^2)`$ by the density limit in nested squares. All tests are bounded with bounded derivatives.

If $`V'`$ is any sample field with the specified divergence and finite upper square mean, test its divergence against $`\chi_Lu_X`$, where $`\chi_L`$ equals one on $`Q_{L-2}`$, vanishes outside $`Q_L`$, and has uniformly bounded gradient. The term with $`\nabla\chi_L`$, divided by $`L^2`$, is $`O(L^{-1/2})`$ by Cauchy–Schwarz and $`\|V'\|_{L^2(Q_L)}=O(L)`$. Applying $`2V'\cdot\nabla u\le |V'|^2+|\nabla u|^2`$ and taking spatial averages gives

```math
S_r(\nu)\le\limsup_{L\to\infty}\frac{1}{L^2}\int_{Q_L}|V'|^2.
```

The exceptional set is chosen for the countable tests, independently of the choice of $`V'`$. In addition, testing the divergence against a translated smooth bump covering $`z+Q_1`$ and its $`r`$-neighborhood yields

```math
X(z+Q_1)^2\le C_r\left(1+\int_{z+Q_6}|V'|^2\right).
```

Averaging over translations and truncating the count square before applying the ergodic theorem proves $`\mathbb E_\nu X(Q_1)^2<\infty`$ whenever such a field exists. Changing the fixed smoothing radius adds a bounded compactly supported kernel convolved with $`X`$, so finiteness of the square mean is independent of the fixed positive radius. In particular $`S_r(\nu)=\infty`$ excludes finite-energy witness fields.

If $`S_r(\nu)<\infty`$, constant tests force intensity one and scalar multiples of each test give $`|L_r(u)|^2\le S_r(\nu)\mathbb E_\nu|\nabla u_X(0)|^2`$. Riesz representation on the closure of stationary test gradients gives $`T_r`$ with squared norm $`S_r(\nu)`$. Stationarize it as $`T_{r,X}(x)=T_r(\tau_xX)`$. Substitution of $`u_X`$ and stationarity, followed by Fubini, gives

```math
\mathbb E_\nu B(X)\left[\int T_{r,X}(x)\cdot\nabla_x\phi(-x)dx
-2\pi\int\phi(-x)d(\sigma_r*X-dx)(x)\right]=0 .
```

The generating algebra separates finite signed measures and the kernels are dense. Thus the divergence equation holds distributionally almost surely. The gradient closure gives zero curl and zero mean on the component. For measurability across components, orthogonalize the fixed countable gradient family, replacing zero vectors by zero. Projection coefficients are measurable integrals under the component laws. A measurable subsequence of finite sums with squared tails below $`2^{-2j}`$ converges almost surely in each component and supplies a joint version. Translation covariance is needed for each fixed translation almost surely, and Fubini suffices for spatial integrations.

The local count bound above applies to $`T_r`$. Define $`E=T_r+\nabla f_r*X`$ and $`E_s=E-\nabla f_s*X`$ for any $`s>0`$. The added difference $`\nabla(f_r-f_s)*X`$ belongs to the stationary gradient closure. Indeed $`f_r-f_s`$ is compactly supported and Lipschitz. Smooth it in space, approximate its random value at zero by bounded simple functions in $`L^2`$, and use the $`L^1`$ norm of the kernel gradient to control the approximation. Removing the smoothing gives convergence in $`L^2`$ by the local count bound and the circle boundary having zero expected particle mass. The divergence of $`E_s`$ is $`-2\pi(\sigma_s*X-dx)`$. Integration by parts against stationary tests, using a compactly supported spatial weight of integral one, identifies $`E_s`$ as the Riesz representative for radius $`s`$. Hence $`\mathbb E_\nu|E_s|^2=S_s(\nu)`$. The singular part $`\nabla f_r*X`$ belongs locally to $`L^p`$ for $`1<p<2`$, with finite expected local $`L^p`$ norm.

For $`0<t<r`$, stationary integration by parts gives

```math
\begin{gathered}
a_t-a_r=2\pi\mathbb E_\nu\sum_{x\in X\cap Q_1}\sum_{y\ne x}
(g_{tt}-g_{rr})(x-y)-2\pi^2(r^2-t^2),\\
a_s=S_s(\nu)-2\pi g(s).
\end{gathered}
```

Indeed set $`h=f_r-f_t=g_t-g_r`$. The square difference is $`(E_t+E_r)\cdot\nabla(h*X)`$. Move the derivative to the divergence, use $`h*(\sigma_t+\sigma_r)=g_{tt}-g_{rr}`$, and count each circle by its center under stationarity. The self term is $`2\pi[g(t)-g(r)]`$ and cancels the renormalization. The identity $`\int h=\pi(r^2-t^2)/2`$ gives the background term. The integration can first be made with smooth $`h`$ and passed to the limit using the local count second moment. The pair kernel increases to $`k_r`$ as $`t\downarrow0`$.

For completeness the same differences apply to arbitrary sample witness fields, even with curl. If $`E'`$ has finite square mean at radius $`r`$, then $`W=E'-E`$ has zero divergence and $`\|W\|_{L^2(Q_L)}=O(L)`$. The extra cross term has vanishing spatial mean since

```math
\begin{gathered}
\left|L^{-2}\int_{Q_L}W\cdot\nabla(h*X)\right|\\
\le C L^{-2}\|W\|_{L^2(Q_L)}
\left(\int_{Q_L\setminus Q_{L-2}}X(z+Q_6)^2dz\right)^{1/2}=o(1).
\end{gathered}
```

Use $`\chi_L`$ to integrate by parts in the interior. Only the boundary band remains. Its squared-count integral is $`o(L^2)`$ by the ergodic theorem on nested squares. The test is justified by local $`W^{1,2}`$ approximation. Thus the radius differences themselves have limits, so the two upper limits can be compared. For $`s,s'\in[\epsilon,1]`$ the squared spatial mean of $`E_s-E_{s'}`$ is bounded by $`C_\epsilon|s-s'|`$ times the enlarged-square mean of $`X(z+Q_8)^2`$: each point contributes on the annulus between the two circles, and only pairs within distance two contribute to the cross terms. This extends the rational-radius ergodic identities to all radii by the square-root triangle inequality.

Consequently the sample infimum is attained by $`E`$ on finite components, and its value is $`\lim_{s\downarrow0}a_s`$. The monotone pair-kernel limit and the preceding identity give the asserted formula. On infinite components the preceding witness bound gives infinite energy. Averaging over components yields the result for general stationary laws. For a jointly stationary competitor, apply the sample bound on joint ergodic components, whose point-process marginals are ergodic, and average. This also gives the upper-bound assertion with additional randomness, without a prior finiteness assumption on the competitor's energy.

The lower bound in the representation is uniform in the law, since $`S_r,C_r\ge0`$. For a finite trial value, randomly shift the unit-square grid by a uniform phase and put one independent uniform point in every square. In each cell the point charge minus the cell's Lebesgue measure is neutral. Use the zero-normal disk construction in Section 3 for this signed measure after circularizing both its positive and negative parts, with a disk of radius 3 around the cell center. The same moment expansion applies to these finite signed measures, and the smoothed gradients are bounded at fixed $`r`$. Summing the zero-extended fields gives a stationary compatible field with bounded overlap and finite square moment. Its divergence is the required one because the circularized backgrounds sum to $`dx`$. The two-point contribution $`C_r`$ is finite because only finitely many neighboring cells contribute, and their conditional joint densities are bounded by one, while $`k_r`$ is locally integrable. For entropy, each complete cell costs $`-\log\Pi(X(\mathrm{cell})=1)=1`$. Covering a large square by complete cells and averaging over phase yields $`s\le1`$. Thus a minimizing law has finite $`s`$ and finite $`\mathcal W`$, and the representation implies finite $`S_r`$ and $`C_r`$.
## 2. Identification of the exterior potential

Fix a bounded Borel set $`\Lambda`$ of positive area. Choose disks centered at the origin with
$`\overline\Lambda\subset D'\Subset D''\Subset D`$ with more than $`2r`$ between successive boundaries. Write $`X_D=X|_D`$ and $`Z_D=Z|_D`$. The preceding field is curl free, so write $`E=\nabla U`$ and $`T_r=\nabla U_r`$ in the distributional sense. Potentials are defined modulo constants, and may be obtained by smoothing and integrating on the simply connected plane. Set

```math
H_D=U-g*Z_D.
```

Then $`H_D`$ is harmonic in $`D`$. The field chosen above has conditional mean zero on every ergodic component. We need the stronger consequence

```math
\inf_c\int_{B_{CR}} |U-c|\,dx=o(R^3)
\quad(R\to\infty)
```

for each fixed $`C`$. To see this, the ergodic theorem applied to $`|E|^p`$ for $`1<p<2`$ bounds the rescaled gradients $`E(R\cdot)`$ in $`L^p`$ on fixed disks. The same theorem for $`E`$ on rational rectangles gives weak convergence to zero, by density. The functions $`R^{-1}U(R\cdot)`$ after subtraction of their means are bounded in $`W^{1,p}`$ by Poincaré. Compactness in $`L^1`$ gives limit points with gradient zero and mean zero, hence convergence to zero. The finite local charge potential $`g*Z_D`$ contributes $`O_X(R^2\log R)`$ in $`L^1(B_{CR})`$. Thus the same sublinearity holds for $`H_D`$.

For $`x,x'\in D'`$, put $`d(y)=g(x-y)-g(x'-y)`$. Let $`\theta_R`$ be the fixed cutoff from the statement. Integrating against the distributional Laplacian of $`H_D`$ gives

```math
\int_{D^c}\theta_R d\,dZ
= H_D(x)-H_D(x')
+\frac1{2\pi}\int (H_D-c)
(-2\nabla\theta_R\cdot\nabla d-d\Delta\theta_R)\,dy.
```

Indeed $`-\Delta H_D=2\pi Z|_{D^c}`$ on the plane, and $`-\Delta d=2\pi(\delta_x-\delta_{x'})`$. Smooth radial approximations to the point sources justify the integration, with harmonicity in $`D`$ giving the displayed values in the limit. The remainder kernel integrates to zero, since the integral of a compactly supported Laplacian and the integral of $`\delta_x-\delta_{x'}`$ both vanish. On the transition annulus, $`d=O(R^{-1})`$, $`\nabla d=O(R^{-2})`$ uniformly for $`x,x'\in D'`$. The remainder is bounded by $`C R^{-3}\inf_c\int_{B_{C'R}}|H_D-c|=o(1)`$, uniformly for these positions. Consequently the potential difference has a version depending only on $`X|_{D^c}`$, as a limit of the displayed exterior integrals. This identifies the limit for every fixed admissible cutoff, including fixed shifts of its center.

Define

```math
V_\xi(x)=H_D(x)-H_D(0)+g*(Z|_{D\setminus\Lambda})(x),
\qquad
h_\xi(Y)=F_\Lambda(Y)+\int V_\xi\,dY .
```

The previous exterior representation and the finite near-region term show that $`V_\xi`$ is measurable in the exterior alone. For every replacement of the same count the external moving energy equals $`\int V_\xi\,d(Y-Y_0)`$, since the part of the background inside $`\Lambda`$ does not occur in the exterior integral. The near-region contribution is finite at each $`x\in\Lambda`$ for the particle term, even if there is no uniform positive distance from exterior points. The background logarithm is locally integrable. In particular the additive constant in $`V_\xi`$ is immaterial.

We will need integrability before claiming any density for the full conditional law. The harmonic interior gradient estimate, applied on $`D''`$ and $`D'`$, and
$`H_D=U_r-g_r*X|_D+g*1_D`$ on $`D''`$ give

```math
\sup_{D'}|H_D-H_D(0)|
\le C\left(1+X(D)+\int_{D''}|T_r|\right)\in L^2(P).
```

Here $`g_r*X|_D`$ means $`g_r*(X|_D)`$, and the bound uses $`|\nabla g_r|\le 1/r`$ and local integrability of $`|x|^{-1}`$. By the local count bound and the finite expected field square, the right side has finite second moment. All old particle-pair logarithms in $`D`$ are integrable in absolute value: $`g=k_r+g_{rr}`$, the first term is controlled by $`C_r`$ and the second is bounded on the fixed difference set. The background contributions are bounded by a constant times local counts. For the new uniform points,
$`|\Lambda|^{-1}\sup_{y\in D}\int_\Lambda |g(x-y)|dx<\infty`$,
so their pair and exterior contributions have finite expectations using the second count moment. Cauchy–Schwarz handles the product of the harmonic bound with $`n`$. Thus

```math
\mathbb E\left[|h_\xi(Y_0)|+\int |h_\xi|\,d\pi_n\right]<\infty. \tag{A}
```

No conditional absolute continuity has been assumed in obtaining this estimate.

## 3. A compactly supported neutral field correction

Choose $`\Lambda\subset B_d`$, $`b>2d`$. For two configurations $`Y,Y_0`$ with $`n`$ particles put $`\delta=Y-Y_0`$. The complex moments $`M_j=\int z^j\,d\delta(z)`$ satisfy $`|M_j|\le 2nd^j`$. Define inside the disk

```math
J_b(z)=\operatorname{Re}\sum_{j\ge1}
\frac{\overline{M_j}z^j}{j b^{2j}},
\qquad
V_b=1_{B_b}\nabla(g_r*\delta+J_b). \tag{B}
```

Since $`\delta(1)=0`$, for $`|z|>d`$ we have
$`g*\delta(z)=\operatorname{Re}\sum_{j\ge1}M_j/(jz^j)`$.
At $`|z|=b`$ its radial derivative is the negative of the radial derivative of $`J_b`$. The series and derivatives converge in a neighborhood of that circle. Also $`g_r*\delta=g*\delta`$ there when $`b>d+r`$, as we can arrange. Thus the normal trace of the interior gradient vanishes. Extending the **field** by zero gives

```math
-\operatorname{div} V_b=2\pi\sigma_r*\delta .
```

A tangential jump is permitted. No assertion that the extended field is a global gradient is required. In particular, no boundary trace of the original random field is used.

The compact-support integration by parts identity with the original potential gives

```math
\frac1{2\pi}\int T_r\cdot V_b=\int (\sigma_r*U_r)\,d\delta. \tag{C}
```

This is legitimate by local Sobolev approximation, since the correction is square integrable and $`U_r`$ has a continuous local representative. The latter follows from $`U_r=H_D+g_r*X_D-g*1_D`$ on $`D''`$ and the analogous representation on larger disks. Testing the divergence of $`V_b`$ with its own interior potential gives

```math
\begin{gathered}
\frac1{4\pi}\int |V_b|^2
=\frac12\iint g_{rr}(x-y)d\delta(x)d\delta(y)+e_b,\\
e_b=\frac12\sum_{j\ge1}\frac{|M_j|^2}{j b^{2j}} .
\end{gathered}\tag{D}
```

In detail, the testing gives one half of the integral of $`g_r*\delta+J_b`$ against $`\sigma_r*\delta`$. The circular mean of $`J_b`$ equals $`J_b`$ on the support, and its integral against $`\delta`$ is precisely the series without the factor one half. Consequently
$`0\le e_b\le -2n^2\log(1-d^2/b^2)`$.

Define the short-distance contribution involving the target by

```math
G_r^\Lambda(Y)=\frac12\iint' k_r(x-y)dY(x)dY(y)
+\iint k_r(x-y)dY(x)dX|_{D\setminus\Lambda}(y).
```

The prime excludes self-pairs. On $`\Lambda`$ one has
$`\sigma_r*U_r=H_D+g_{rr}*X_D-g_r*1_D`$.
The disk margins ensure this formula holds for the circle averages. Combining (C) and (D) yields the exact one-update identity

```math
\frac1{4\pi}\int (2T_r\cdot V_b+|V_b|^2)
+G_r^\Lambda(Y)-G_r^\Lambda(Y_0)
=h_\xi(Y)-h_\xi(Y_0)+e_b . \tag{E}
```

To verify the cancellation, the quadratic term in $`\delta`$ cancels the mixed old-new terms from the cross term. The remaining same-configuration terms use $`g_{rr}`$ on $`Y^{\otimes2}-Y_0^{\otimes2}`$, with equal diagonal contributions $`ng(r)`$ canceling. The $`G`$ difference replaces the off-diagonal kernel by $`g`$. The background uses $`g_r*1_D`$ in the cross term. Its difference from $`g*1_D`$ on $`\Lambda`$ is the constant $`\int f_r=\pi r^2/2`$ and cancels against $`\delta`$. These are the only terms, since $`k_r`$ vanishes outside distance $`2r`$. In particular $`G`$ includes both halves of every unordered cross-boundary pair.

## 4. Sparse updates and a free-energy comparison

Fix integers $`m,k`$ and the event $`G=\{X(D)\le m,n=k\}`$. Choose $`a`$ with $`D\subset B_a`$ and take an event $`A`$ in
$`\mathcal C_a=\sigma(n,X|_{B_a\setminus\Lambda})`$ with $`A\subset G`$.
Let $`q`$ be a fixed probability law with bounded density relative to $`\pi_k`$. For $`b>2a`$ set $`\ell=6b`$. Take an independent uniform phase $`T\in Q_\ell`$, and independent marks $`Y_i\sim q`$ for $`i\in\mathbb Z^2`$. At centers $`z_i=T+\ell i`$, evaluate $`A`$ on $`X-z_i`$. If it holds, replace the configuration in $`z_i+\Lambda`$ by $`z_i+Y_i`$. Use the original configuration for every decision. Denote the resulting process and law by $`X'`$ and $`P'`$.

The phase is uniform modulo the grid and the independent marks can be relabeled by any integer shift. Together with stationarity of $`X`$ and its field this gives joint stationarity. The count in each target is preserved. For any compactly supported test $`f`$, phase integration and stationarity give

```math
\mathbb E (X'-X)(f)=\ell^{-2}\int_{\mathbb R^2}
\mathbb E[1_A\delta(f(z+\cdot))]dz=0.
```

Thus $`P'`$ has intensity one. Local finiteness and second moments persist since only finitely many targets meet a bounded set and the count cap holds on updates.

For the energy use the original fixed-radius field plus the translated corrections (B) in active cells. They have disjoint supports, so their squared-field differences add exactly. The resulting field is jointly stationary, has the prescribed divergence for $`X'`$, and finite local second moment. The fixed-radius representation in Section 1 gives an upper bound without assuming $`P'`$ has finite energy in advance.

There is one further boundary issue in $`C_r`$. Regard its summand as the random measure assigning half of each ordered pair's $`k_r`$ weight to its first endpoint. A single replacement changes this measure only within distance $`2r`$ of $`\Lambda`$, and the total mass of the difference is $`G_r^\Lambda(Y)-G_r^\Lambda(Y_0)`$. This includes the half-weight assigned to an unchanged endpoint outside $`\Lambda`$. Distinct updates have disjoint affected neighborhoods. The expected total variation of a single difference on $`A`$ is finite by $`C_r`$, the count cap and the bounded density of $`q`$.

For either the squared-field difference measure or the short-range difference measure, write $`\Delta`$ for the single-cell change. Phase integration gives

```math
\begin{gathered}
\mathbb E\sum_i1_{A_i}(\mathsf S_{z_i}\Delta_i)(Q_1)\\
=\ell^{-2}\int_{\mathbb R^2}\mathbb E[1_A\Delta(Q_1-z)]dz\\
=\ell^{-2}\mathbb E[1_A\Delta(\mathbb R^2)].
\end{gathered}\tag{F}
```

Here $`\mathsf S_z`$ translates measures by $`z`$. The first equality follows by summing the translated fundamental cells after integrating the phase. The second is Fubini. The integrability for the field term follows from the finite local second moment of $`T_r`$, bounded count cap and bounded fixed-radius corrections. In particular $`C_r(P')`$ is finite. Applying (E) and the energy upper bound now gives

```math
\begin{gathered}
\ell^2[\mathcal W(P')-\mathcal W(P)]\\
\le \mathbb E 1_A\left[\int h_\xi(Y)dq(Y)-h_\xi(Y_0)
-2m^2\log(1-d^2/b^2)\right].
\end{gathered}\tag{G}
```

Write $`p_a`$ for the conditional law of $`Y_0`$ given $`\mathcal C_a`$. We prove the corresponding entropy bound using only finite volumes.

```math
\ell^2[s(P')-s(P)]\le
\mathbb E 1_A[D(q\Vert\pi_k)-D(p_a\Vert\pi_k)]. \tag{H}
```

Fix the phase and take a finite union $`W`$ of whole cells, indexed by $`J`$. Reveal the configuration outside every target and the count in every target. These data determine the active set $`J_*`$ because each $`A_i`$ is measurable from those data and the local count. Reveal also the interiors of inactive targets. These records have identical laws before and after updating. Under the Poisson reference, conditional on the records, the unrevealed targets have independent laws $`\pi_k`$. The new conditional law is $`q^{\otimes J_*}`$. Denote the old joint conditional law by $`\lambda`$. The entropy chain rule gives the difference of the two finite-volume entropies as

```math
\mathbb E[|J_*|D(q\Vert\pi_k)-D(\lambda\Vert\pi_k^{\otimes J_*})].
```

All old finite-volume entropies are finite: superadditivity on disjoint tiles gives $`D(P_{Q_L}\Vert\Pi_{Q_L})\le L^2 s(P)`$. The joint conditional entropy is at least the sum of its marginal entropies. For each active cell, reducing the information to its translated $`\mathcal C_a`$ and using conditional Jensen gives
$`\mathbb E 1_{A_i}D(\lambda_i\Vert\pi_k)\ge\mathbb E 1_A D(p_a\Vert\pi_k)`$.
The indicator remains measurable after this reduction. Thus the difference is at most $`|J|c_a`$, where $`c_a`$ is the right side of (H). Taking one cell also proves the integrability of the old conditional entropy on $`A`$.

Cover $`Q_L`$ by all cells meeting it. Their union $`W_T`$ is contained in $`Q_{L+2\ell}`$ and their number is $`L^2/\ell^2+O(L/\ell+1)`$ uniformly in phase. Restriction decreases relative entropy and mixing over phases cannot increase it beyond the mean. The old entropy on $`W_T`$ is at most $`(L+2\ell)^2s(P)`$. Divide the resulting bound by $`L^2`$ and take $`L\to\infty`$ at fixed $`\ell`$ to obtain (H), retaining the signed value of $`c_a`$. The phase need not be recoverable from the updated process. The entropy limit exists by superadditivity and tiling.

Combining (G) and (H) with minimality yields, for every finite $`b>2a`$,

```math
\begin{gathered}
\mathbb E 1_A\left[D(p_a\Vert\pi_k)+\beta h_\xi(Y_0)
-D(q\Vert\pi_k)-\beta\int h_\xi\,dq\right]\\
\le -2\beta m^2 P(A)\log(1-d^2/b^2).
\end{gathered}\tag{I}
```

Here $`\Lambda\subset B_d`$ with $`d<a`$. The left side is independent of $`b`$. Letting $`b\to\infty`$ makes it nonpositive. Equivalently, any strictly positive left side would permit a sufficiently large but finite spacing with strictly lower free energy. We do not first send the density of updates to zero.

## 5. Passing to the complete exterior

Let $`p_\infty`$ be the conditional law given $`(\xi,n)`$. For an event $`A`$ determined by a fixed finite exterior and $`n`$, contained in $`\{X(D)\le m,n=k\}`$, the integrated entropies
$`\mathbb E1_A D(p_a\Vert\pi_k)`$ increase to
$`\mathbb E1_A D(p_\infty\Vert\pi_k)`$ as $`a\uparrow\infty`$.
When $`P(A)>0`$, condition on $`A`$ and compare the joint law of exterior and interior with the product of its exterior marginal and $`\pi_k`$. Restrict the exterior to $`B_a\setminus\Lambda`$ while retaining the interior. The relative entropy of these projected laws is the integrated conditional entropy divided by $`P(A)`$. Relative entropy on increasing generating sigma algebras converges by its finite-partition characterization. This includes an infinite limit. No samplewise monotonicity of conditional entropies is asserted.

Take $`A=\{X(D)\le m,n=k\}`$ and $`q=\pi_k`$ in (I), after removing its spacing error. Sum over $`k\le m`$ and let $`m\to\infty`$. By (A), dominated convergence on the energy terms and monotone convergence on entropy give

```math
\mathbb E D(p_\infty\Vert\pi_n)
\le \beta\,\mathbb E\left[\int h_\xi\,d\pi_n-h_\xi(Y_0)\right]
<\infty . \tag{J}
```

In particular the complete conditional law is absolutely continuous. This is a consequence of minimality. Finite specific entropy by itself does not justify that conclusion.

Now fix $`m,k`$ and any bounded-density $`q`$ as above. First use events measurable in a finite exterior, then increase the exterior in (I). Conditional expectation gives the limit of the old energy term and (A) ensures integrability of the new energy term for bounded $`dq/d\pi_k`$. Thus the inequality holds in integrated form for all such events. By approximation of arbitrary exterior events from the increasing generating algebras in the finite measure weighted by the absolute value of the integrable difference, it holds almost surely pointwise on $`\{X(D)\le m,n=k\}`$:

```math
D(p_\infty\Vert\pi_k)+\beta\int h_\xi\,dp_\infty
\le D(q\Vert\pi_k)+\beta\int h_\xi\,dq . \tag{K}
```

Apply this simultaneously to a countable family of normalized nonnegative rational simple densities on finite partitions of the internal configuration space, chosen from a countable generating algebra. For each typical exterior, $`h_\xi`$ is bounded below, is finite $`\pi_k`$-almost surely and is absolutely integrable under $`\pi_k`$, by (A). Therefore
$`Z_\xi=\int e^{-\beta h_\xi}d\pi_k`$ is finite and strictly positive. The Gibbs density $`Z_\xi^{-1}e^{-\beta h_\xi}`$ is bounded for this exterior. Its conditional averages on the generating partitions converge almost everywhere, and can be approximated by normalized rational simple densities with a uniform bound for this exterior. The entropy converges by continuity of $`t\log t`$ on bounded intervals, including zero, and the energy converges by dominated convergence. Hence the infimum of the right side of (K) over the countable family is at most $`-\log Z_\xi`$. The difference between the left side and this value is

```math
D\left(p_\infty\middle\Vert Z_\xi^{-1}e^{-\beta h_\xi}\pi_k\right).
```

It is nonnegative and must vanish. Taking the countable union over $`m,k`$ proves the claimed conditional law. All updates used a fixed finite-exterior event and a fixed density. The exterior-dependent Gibbs density enters only after the variation and the information limit.

## Scope and related results

This argument proves the implication from minimization to the canonical DLR law for each fixed $`\beta>0`$. It does not prove uniqueness at arbitrary temperature, correlation decay, rigidity, or convergence from a specified finite container. The conditional statement is for each fixed bounded Borel region and fixed admissible cutoff. The proof permits positive-area boundaries.

A proof that a given Gibbs state minimizes free energy would run in the opposite direction. For $`0<\beta\le 2`$ one can use uniqueness together with the identification of a Gibbs minimizer [3]. Damböck [4] develops this route in a right neighborhood of two. The argument above works directly with any given minimizer. It therefore applies even when no uniqueness theorem is available.

## References and relation to earlier results

1. T. Leblé and S. Serfaty, [*Large Deviation Principle for Empirical Fields of Log and Riesz Gases*](https://arxiv.org/abs/1502.02970), especially [§§2.6–2.7](https://arxiv.org/pdf/1502.02970v3#page=16). This supplies the renormalized-energy and specific-entropy framework. The energy here is one half of their renormalized energy, with the normalization explicitly fixed above.

2. T. Leblé, [*DLR equations, number-rigidity and translation-invariance for infinite-volume limit points of the 2DOCP*](https://arxiv.org/abs/2410.04958), [(1.6)–(1.8) and §2.1](https://arxiv.org/pdf/2410.04958#page=3). This gives the DLR formulation and smooth dyadic moving-energy convention, and establishes properties of infinite-volume limit points under the hypotheses of that work. The argument here starts from an arbitrary minimizer and does not assume it is such a limit point.

3. J. Boursier and T. Leblé, [*Existence of a fluid phase for the two-dimensional one-component plasma*](https://arxiv.org/abs/2611.17174), [Theorem 2](https://arxiv.org/pdf/2611.17174v1#page=3) and [§6.1](https://arxiv.org/pdf/2611.17174v1#page=35). Their DLR-to-minimizer result is for their good DLR class, and their uniqueness theorem applies for $`0<\beta\le2`$. Neither result is an input to the minimizer-to-DLR implication proved here. No general uniqueness or correlation-decay conclusion is asserted.

4. Jacob Damböck, *Uniqueness for a right neighborhood of two*, §§3–4 and concluding discussion, revision `d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3`.
