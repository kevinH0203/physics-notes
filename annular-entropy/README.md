# Annular entropy counts point charges for Pauli stabilizers of arbitrary cyclic dimension

[Typeset PDF](proof.pdf)

**Abstract.** Consider an infinite square lattice with a finite number of cyclic $`d`$-level spins per cell. Assume a translation-invariant family of finite-range commuting Pauli checks, a common vacuum, and the following local completeness property. Every finitely supported Pauli commuting with all checks is a finite product of checks up to phase. For the concave Levin–Wen partition of Han et al., we prove that, at every sufficiently large scale, the conditional mutual information equals the logarithm of the number of point charges. Equivalently, the Levin–Wen entropy is exactly $`\log\mathcal D`$. The result holds for all $`d\ge2`$, including repeated prime factors, without a CSS assumption or a choice of disentangling circuit. The proof identifies the character group of the annular stabilizer quotient with the point-charge group. Two support lemmas over a finite coefficient ring control the inner and outer boundaries separately. The threshold depends on the code.

## 1. Setting and statement

[Han et al., Theorem 1 and Fig. 1(b)](https://arxiv.org/pdf/2604.27053#page=1) introduced the partition and proved the result for prime $`d`$, with an explicit uniform scale. They identify the obstruction posed by zero divisors in their [discussion on p. 5](https://arxiv.org/pdf/2604.27053#page=5). Damböck's work [1] extends the prime result to square-free cyclic dimensions and gives a separate circuit criterion for dressed quantum doubles. The formal result of X. Huang [2] treats a finite prime-square CSS identity and the extra hypothesis that makes its lift corrections additive. Here we work directly over $`\mathbb Z_d`$. Neither an independence condition on lifts nor an upper bound on their number will be needed. The question for general non-stabilizer states remains separate.

Put $`k=\mathbb Z/d\mathbb Z`$, $`R=k[x^{\pm1},y^{\pm1}]`$ and $`P=R^{2q}`$. A cell contains $`q`$ qudits. Elements of $`P`$ are Pauli labels of **finite support** modulo phase. The monomial $`x^i y^j`$ acts by the translation $`\tau_{(i,j)}`$. Write $`[p,p']\in k`$ for the sum of the on-site symplectic pairings, with the sign convention

```math
 W(p)W(p')=\exp(2\pi i[p,p']/d)\,W(p')W(p).
```

This pairing is perfect on every finite set of cells, also for composite $`d`$.

Let $`s_1,\ldots,s_t`$ be checks up to translation. Choose compatible operator phases so that the checks have a simultaneous eigenstate of eigenvalue one. Equivalently, all finite relations among check labels hold with trivial phase. Let

```math
\begin{gathered}
R^t \xrightarrow{\sigma} P \xrightarrow{\epsilon} R^t,\qquad
 \sigma e_i=s_i,\\[3pt]
(\epsilon p)_{i,z}=[\tau_z s_i,p],\qquad
 S=\operatorname{im}\sigma=\ker\epsilon .
\end{gathered}\tag{1}
```

All maps are translation covariant. The last equality is local completeness on the plane. It allows redundant checks and relations with nonunit coefficients. The Hamiltonian can be taken to be the sum of the commuting projectors onto violations of the checks. Each nonempty set of violations costs at least one unit of energy. The reference state below is its simultaneous vacuum on the plane.

For a set $`X`$, let $`P_X`$ denote the finite labels supported in $`X`$, $`\pi_X`$ restriction with zero extension, and $`S_X=S\cap P_X`$. We use all of $`S_X`$, including products whose factors extend outside $`X`$. With integer half-open intervals define the filled rectangle $`F`$, the hole $`D`$, and the exterior $`E`$ by

```math
 \begin{aligned}
 F&=[0,3L)\times[0,5L),& D&=[L,2L)\times[L,4L),& E&=\mathbb Z^2\setminus F,\\
 A&=[0,L)\times[2L,3L),& C&=[2L,3L)\times[2L,3L),\\
 \mathcal R&=F\setminus D,& B&=\mathcal R\setminus(A\cup C).
 \end{aligned}
 \tag{2}
```

The five rows of $`L\times L`$ blocks read

```math
 \begin{matrix}
 B&B&B\\
 B&D&B\\
 A&D&C\\
 B&D&B\\
 B&B&B .
 \end{matrix}
```

Thus $`B`$ has two components. Each arm meets the hole a distance $`L`$ from its upper and lower corners. The filled rectangle in (2) makes the finite outer extent of [Eq. (E185)](https://arxiv.org/pdf/2604.27053#page=38) explicit.

Write $`AB=A\cup B`$, and similarly for other unions. Define the group

```math
 \mathcal H_L=S_{\mathcal R}/(S_{AB}+S_{BC}).
```

A finite syndrome is an element $`\eta\in R^t`$ specifying check phase exponents. Compatibility means

```math
 \sum_{i,z}r_{i,z}\eta_{i,z}=0\pmod d\quad\text{for all }r\in\ker\sigma .
```

Let $`Y`$ denote all such syndromes. The point-charge group is

```math
 \mathcal Q=Y/\epsilon(P).
 \tag{3}
```

In particular, we never identify arbitrary assignments to redundant checks with physical excitations.

**Theorem.** For a fixed system satisfying (1) there exists $`L_0<\infty`$ such that for every integer $`L\ge L_0`$,

```math
\begin{gathered}
\widehat{\mathcal H_L}\simeq\mathcal Q,\qquad
 I(A:C\mid B)=\log|\mathcal Q|,\\[3pt]
\gamma_{\rm LW}=\tfrac12 I(A:C\mid B)=\log\mathcal D .
\end{gathered}\tag{4}
```

The hat denotes the group of complex characters. All logarithms are natural. Here $`\mathcal D`$ is the total quantum dimension of the transportable point sectors of the plane vacuum, specified in §6. The first two equalities are statements about finite regions and finite groups. Section 6 identifies the sectors independently of the entropy calculation.

## 2. Moving the entropy quotient to the two arms

The expectation of a local Pauli outside $`S`$ vanishes. Indeed by (1) it fails to commute with a check, whose vacuum eigenvalue is one. On $`S`$ the expectation is fixed by the check phases. Hence on a finite $`X`$ the reduced state is the normalized projector onto the joint vacuum of $`S_X`$. Averaging the representatives over this finite group gives the projector. Only the identity contributes to its trace, so

```math
 S_{\rm vN}(X)=q|X|\log d-\log|S_X|,\qquad
 I(A:C\mid B)=\log|\mathcal H_L|.
 \tag{5}
```

Indeed $`I(A:C\mid B)=S_{\rm vN}(AB)+S_{\rm vN}(BC)-S_{\rm vN}(B)-S_{\rm vN}(\mathcal R)`$. The volume terms cancel and $`S_{AB}\cap S_{BC}=S_B`$, so the remaining ratio is $`|S_{\mathcal R}||S_B|/(|S_{AB}||S_{BC}|)`$. In particular the counting unit is the order of a finite group, even if it has no basis over $`k`$.

Two elementary consequences of finite duality will be useful. A character of a subgroup of a finite abelian group extends to the whole group. To add one element $`v`$, let $`m`$ be its order modulo the present subgroup and choose an $`m`$-th root of the assigned value on $`mv`$. Iteration suffices. Since the Pauli pairing is perfect, orthogonal complementation in $`P_X`$ therefore has the double-complement property. For a finite $`X`$,

```math
 (\pi_X S)^{\perp_X}=S_X,\qquad
 \pi_X S=(S_X)^{\perp_X}.
 \tag{6}
```

For the first equality, a test label on $`X`$, extended by zero, commutes with all restrictions precisely if it commutes with $`S`$. Apply (1). Taking the finite double complement yields the second equality. The lift in (6) is a finite element of $`S`$ with no prescribed bound on its exterior support.

Set

```math
 Z=\{g\in S:\pi_B g=0\},\qquad
 Z_A=\{g\in Z:\pi_Ag=0\},\qquad Z_C=\{g\in Z:\pi_Cg=0\}.
```

**Lemma 1.** There is an isomorphism

```math
 Z/(Z_A+Z_C)\ \longrightarrow\ \widehat{\mathcal H_L},
 \qquad g\longmapsto\big(s\mapsto \exp(2\pi i[\pi_Ag,s]/d)\big).
 \tag{7}
```

For $`s\in S_{AB}`$ the pairing equals $`[g,s]=0`$, and for $`s\in S_{BC}`$ it vanishes by disjointness. The map kills $`Z_A`$ and $`Z_C`$. If the character is trivial, (6) gives $`g'\in S`$ with $`\pi_{\mathcal R}g'=\pi_Ag`$. Then $`g'\in Z_C`$ and $`g-g'\in Z_A`$.

For surjectivity extend any character pulled back from $`\mathcal H_L`$ to a character of $`P_{\mathcal R}`$, represented by pairing with $`p\in P_{\mathcal R}`$. It vanishes additively on both denominator subgroups. By (6) choose $`s_1,s_2\in S`$ matching $`p`$ on $`AB`$ and $`BC`$, respectively. Then $`g=s_1-s_2`$ vanishes on $`B`$ and $`\pi_Ag=p-\pi_{\mathcal R}s_2`$. It gives the requested character. This proves (7).

## 3. Which syndromes are point charges?

The rings used below are Noetherian. We use [Stacks Project, Lemmas 10.31.1, 10.31.3 and 10.31.4(2)](https://stacks.math.columbia.edu/tag/00FM) for polynomial rings, finite type algebras over the integers and submodules of finite modules. In particular $`\ker\sigma`$ has a finite list of module generators. To check that $`\eta\in Y`$, it suffices to test every translate of each relation on this list. If a compatible syndrome splits into two parts whose supports are farther apart than the maximum diameter of a generating relation, each part is compatible separately. Every tested relation meets at most one part. No independence of the checks is needed.

**Lemma 2.** The group $`\mathcal Q`$ is finite. There is an integer $`N\ge1`$ such that $`x^N`$ and $`y^N`$ act trivially on $`\mathcal Q`$.

We first give the precise connection to the known mobility theorem, and give an independent algebraic proof in Appendix A. For a compatible syndrome, the rule

```math
\begin{gathered}
\ell_\eta(\sigma r)=\sum_{i,z}r_{i,z}\eta_{i,z},\\[3pt]
f_\eta(s)=\sum_{z\in\mathbb Z^2}\ell_\eta(\tau_zs)\,x^{-z_1}y^{-z_2}
\end{gathered}\tag{8}
```

defines an $`R`$-linear map $`S\to R`$. Compatibility makes $`\ell_\eta`$ well defined. The sum is finite on each $`s`$. Conversely, for $`f\in\operatorname{Hom}_R(S,R)`$ take the constant coefficient to recover $`\ell`$, and evaluate it on the translated checks to recover a finite $`\eta`$. The translations on the two sides of this correspondence are related by inversion of both variables. Moreover $`f_{\epsilon p}`$ is the restriction of the functional obtained from $`[\,\cdot\,,p]`$ on $`P`$. Every $`R`$-linear functional on $`P`$ is obtained in this way by the perfect on-site pairing, since there are finitely many basis labels and their polynomial images have finite support. Thus $`\mathcal Q`$, with a possible inversion of the translation action, is the cokernel of

```math
 \operatorname{Hom}_R(P,R)\longrightarrow\operatorname{Hom}_R(S,R).
 \tag{9}
```

This is the charge module of [Ruba and Yang, Lemma 5, p. 8](https://arxiv.org/pdf/2204.06023#page=8) and [Definition 19, pp. 14–15](https://arxiv.org/pdf/2204.06023#page=14). The module denoted $`L`$ there is $`S`$ here. Vanishing of the symplectic Laurent pairing means commutation with every translate. Hence (1) gives $`S^\omega=S`$, so the code is Lagrangian and in particular saturated. [Proposition 21 and Definition 22, pp. 16–17](https://arxiv.org/pdf/2204.06023#page=16) identify the charge module with $`Q^0`$. [Proposition 25(4), p. 18](https://arxiv.org/pdf/2204.06023#page=18) bounds its Krull dimension by $`2-2=0`$ when nonzero. [Proposition 36 and Corollary 37, pp. 21–22](https://arxiv.org/pdf/2204.06023#page=21) give a finite-index subgroup of translations acting trivially. It contains $`N\mathbb Z^2`$ for some $`N`$. Since $`Y`$ is finitely generated and the ring modulo $`x^N-1,y^N-1`$ is finite, the charge module is finite. The zero module allows $`N=1`$.

## 4. Support control without division by a coefficient

**Lemma 3 (generation inside rectangles).** Let $`U`$ be a translation-invariant $`k`$-submodule of finite arrays on $`\mathbb Z^2`$ with $`m`$ components per cell. There is a finite list of rectangular patterns in $`U`$ such that every array of $`U`$ supported in any axis-aligned rectangle is a sum of translates of the listed patterns, with coefficients in $`k`$, and **each translated pattern with its bounding rectangle lies inside the prescribed rectangle**.

Translate the rectangle to $`[0,a]\times[0,b]`$, now using closed integer intervals. Encode an array $`u`$ therein by

```math
 \sum_{i=0}^a\sum_{j=0}^b u_{ij}
 X_1^i X_0^{a-i}Y_1^j Y_0^{b-j}.
 \tag{10}
```

Form the direct sum of the resulting spaces over all $`a,b\ge0`$. This is a bigraded submodule of $`k[X_0,X_1,Y_0,Y_1]^m`$. Multiplication by any variable pads one edge of the rectangle by zeros and at most translates the pattern. Both operations preserve membership. By Noetherianity there are finitely many generators. Taking their bihomogeneous components gives finitely many bihomogeneous generators within the submodule. In a representation of an array of bidegree $`(a,b)`$ keep just that degree of the identity and expand the coefficients into monomials. Every monomial translates a generator into the target rectangle by the required padding. Cancellations outside the target play no role. The same argument in one coordinate uses $`k[Y_0,Y_1]`$.

In particular $`S_F`$ is generated by bounded-diameter stabilizers inside $`F`$. These generators may themselves be products involving checks outside $`F`$. The distinction is important for boundary cancellations.

**Lemma 4 (a strip with a prescribed side).** Fix $`r`$. Suppose $`\epsilon p=\eta`$ with $`\eta`$ supported in the strip segment $`[-r,r]\times[a,b]`$. There are two versions of the assertion, each with its own existence hypothesis.

1. If a finite preimage exists on the plane, one exists in $`[-K,K]\times[a-K,b+K]`$.
2. If a finite preimage exists in the half-plane of first coordinate at least zero, one exists in $`[0,K]\times[a-K,b+K]`$.

One $`K`$ can be used for both statements, their reflected versions and all translations of the strip. It depends on $`r`$ and the check map, independently of $`a,b`$.

For each allowed input region $`J`$ take the outputs in $`\epsilon(P_J)`$ supported in the infinite strip $`[-r,r]\times\mathbb Z`$. Group an entire transverse row into a single vector of $`(2r+1)t`$ coefficients. These outputs form a submodule of arrays invariant under translations along the strip. Apply the one-dimensional proof of Lemma 3. For every pattern in the resulting finite list, choose one finite preimage in the allowed region. The maximum of its distances from the line of first coordinate zero and of its two longitudinal protrusions beyond the pattern interval gives a uniform bound after taking the maximum over the list. The same translations and coefficients now give a preimage for each desired output. The reflected half-plane requires its own list, with no reflection invariance of the model assumed.

A neutral charge is guaranteed a plane preimage only. The next step supplies the extra hypothesis of the second assertion before using it.

## 5. The charge left at the inner end of an arm

Choose $`r`$ so that every check is supported within $`\ell^\infty`$ distance $`r`$ of its label. A syndrome produced by an operator supported in $`X`$ has support inside the $`r`$-neighborhood $`X^{+r}`$. Take $`L`$ large enough that $`A^{+r},C^{+r}`$ are disjoint and $`D^{+r},E^{+r}`$ are disjoint. For $`g\in Z`$ write

```math
 g=a+c+d_0+e,\qquad
 (a,c,d_0,e)=(\pi_Ag,\pi_Cg,\pi_Dg,\pi_Eg).
```

Because $`\epsilon g=0`$, the syndrome of $`a`$ is supported in $`A^{+r}\cap(D^{+r}\cup E^{+r})`$. Split it according to the last two disjoint neighborhoods, and do the same for $`c`$. This gives

```math
 \begin{aligned}
 \epsilon a&=\eta_A+\zeta_A,&\epsilon c&=\eta_C+\zeta_C,\\
 \epsilon d_0&=-\eta_A-\eta_C,&\epsilon e&=-\zeta_A-\zeta_C .
 \end{aligned}
 \tag{11}
```

The $`\eta`$ terms are on the inner ends and the $`\zeta`$ terms on the outer ends. Inner and outer ends on the same arm are separated by at least $`L-2r-2`$. Take this larger than the diameter of the relation generators in §3. Each of the four pieces then belongs to $`Y`$. In particular $`\eta_A,\eta_C`$ are supported within horizontal distance $`r+1`$ of the lines of first coordinate $`L,2L-1`$, respectively, and within the closed vertical interval $`[2L-r,3L+r]`$.

If $`g\in Z_A`$ then $`\eta_A=0`$. If $`g\in Z_C`$ then $`\eta_A=-\epsilon d_0`$. Thus

```math
 \Phi: Z/(Z_A+Z_C)\longrightarrow\mathcal Q,\qquad
 [g]\longmapsto[\eta_A]
 \tag{12}
```

is a well-defined homomorphism.

### 5.1. Injectivity

Suppose $`[\eta_A]=0`$. Equation (11) gives $`[\eta_C]=0`$ as well. Let $`K`$ be as in Lemma 4 with strip radius $`r+1`$.

**First obtain a one-sided solution.** Use the plane part of Lemma 4 at the right end to find $`p_C`$ with $`\epsilon p_C=-\eta_C`$, supported horizontally within distance $`K`$ of $`2L-1`$. When $`L>K+1`$ it lies entirely to the right of or on the line of first coordinate $`L`$. Then

```math
 \epsilon(d_0-p_C)=-\eta_A,\qquad
 \operatorname{supp}(d_0-p_C)\subseteq [L,\infty)\times\mathbb Z .
```

We have used no assertion that $`p_C`$ stays inside $`D`$.

**Now confine the repair to the hole.** Apply the half-plane part of Lemma 4 at the left end to the existence statement just proved. We obtain $`d_A`$ with $`\epsilon d_A=-\eta_A`$ and

```math
 \operatorname{supp}d_A\subseteq
 [L,L+K]\times[2L-r-K,3L+r+K]\ \subset D
 \tag{13}
```

for $`L>r+K+1`$. Reversing left and right, using a plane solution for $`-\eta_A`$ first, gives $`d_C`$ with $`\epsilon d_C=-\eta_C`$ supported in $`[2L-1-K,2L-1]`$ times the same vertical interval. The vertical margins of the concave partition are used exactly here.

**Extend across the exterior.** Put $`u=a+d_A`$, $`v=c+d_C`$. Then $`\epsilon(u+v+e)=0`$, so $`u+v+e\in S`$ by (1). Consequently $`u+v`$ commutes with $`S_F`$, since $`e`$ has support outside $`F`$. The horizontal separation of $`u`$ and $`v`$ is at least $`L-1-2K`$. Once this exceeds the maximum pattern diameter in Lemma 3 for $`S`$, each bounded pattern generating $`S_F`$ meets at most one of $`u,v`$. Thus $`u`$ separately commutes with every element of $`S_F`$. Apply (6) to the entire filled rectangle $`F`$. There exists $`\tilde g\in S`$ with $`\pi_F\tilde g=u`$. In particular $`\tilde g\in Z_C`$ and $`g-\tilde g\in Z_A`$. This proves injectivity.

The exterior argument needs no width bound on $`\tilde g`$ outside $`F`$. Applying Lemma 3 to the punctured region instead of the filled rectangle would not justify the separation of the two repairs.

### 5.2. Surjectivity

For each of the finitely many charges $`b\in\mathcal Q`$ choose a finite representative $`\alpha\in Y`$. By Lemma 2 choose finite $`p_x,p_y`$ with

```math
 \epsilon p_x=\alpha-x^N\alpha,\qquad
 \epsilon p_y=\alpha-y^N\alpha .
 \tag{14}
```

Use translated negatives for the reverse steps. A sum of steps along a path in $`N\mathbb Z^2`$ has syndrome equal to the translated starting representative minus the translated final representative. Its support lies in a fixed-width neighborhood of the path. Take a common bound for the step widths and the representative radii over all the charges.

Choose $`o\in N\mathbb Z^2`$ within distance $`N`$ of the center of $`D`$. Travel horizontally left from $`o`$ through $`A`$ to a first coordinate below $`-L`$. Take a detour above $`F`$ at a height greater than $`6L`$, returning to the starting height at a first coordinate greater than $`4L`$. Close the path by moving left through $`C`$ back to $`o`$. Take all corners on the period grid. For sufficiently large $`L`$ the path neighborhood avoids $`B`$. Its total label $`g`$ has zero syndrome and hence belongs to $`S`$ by (1). Thus $`g\in Z`$.

Let $`p`$ be the sum on the first horizontal leg. This leg alone contributes to $`a`$, and $`\epsilon p=\tau_o\alpha-\tau_{\rm left}\alpha`$, where the second endpoint is deep in $`E`$. Restrict this equality to **check positions in $`D^{+r}`$**, including positions just beyond the hole. The contribution from $`\pi_Ep`$ vanishes there. The input on $`C`$ and $`B`$ is zero. Consequently

```math
 \epsilon(\pi_Dp)+\eta_A=\tau_o\alpha .
 \tag{15}
```

The right side represents $`b`$ since $`o`$ lies on the period grid. This proves surjectivity of (12).

All required scales are fixed by the model before $`L`$ is chosen. For instance, let $`H\ge1`$ bound $`r+1`$, the relation diameters, $`K`$, the rectangle pattern diameters, $`N`$, the radii of the representatives about their origins, and the step widths about their segments, in the maximum norm. Then $`L>20H`$ suffices for the above choices. A nonminimal list of generators or larger preimages simply gives a larger $`H`$. Combining (5), (7) and (12) proves the first two statements of (4).

## 6. Exhaustion and dimensions of the point sectors

We use the exact cone selection criterion of [Naaijkens, Eq. (2.1), p. 4](https://arxiv.org/pdf/1303.4420#page=4), with cells in place of bonds. Let $`\mathfrak A`$ be the quasi-local spin algebra and $`\pi_0`$ the plane vacuum representation. A point sector is a unitary equivalence class of irreducible representations $`\pi`$ such that

```math
\begin{gathered}
\pi|_{\mathfrak A(\Lambda^c)}\simeq
 \pi_0|_{\mathfrak A(\Lambda^c)}\\[3pt]
\text{for every infinite cone }\Lambda
 \text{ of opening between }0\text{ and }\pi .
\end{gathered}\tag{16}
```

The equivalence is of the restricted representations on their Hilbert spaces. In this section we prove the identification for the present models. We do not import a classification result specific to a toric code.

**States with specified checks.** Every $`\eta\in Y`$ gives a character of $`S`$ by (8). In a finite $`X`$ weight the stabilizer average in §2 by the conjugate character to project onto its eigenspace. The trace is again $`d^{q|X|}/|S_X|>0`$. The normalized states are consistent under restriction because their Pauli coefficients depend only on the label. They define a state $`\omega_\eta`$ with the specified check eigenvalues. It is unique with these eigenvalues, by the vanishing of every expectation outside $`S`$. It is pure. Indeed in any convex decomposition, the expectation of each unitary check has modulus one, forcing the same value in every component. Uniqueness then applies to each component. This includes the vacuum $`\eta=0`$.

In the representation of $`\omega_\eta`$, the finite Pauli translates of the cyclic vector span a dense subspace. They have joint check eigenvalues labeled by $`\eta+\epsilon p`$. Vectors with different labels are orthogonal. Two with the same label differ by a phase, by (1). Thus the possible joint eigenvalue lists are exactly $`\eta+\epsilon(P)`$. Two such representations are equivalent if and only if their syndromes differ by $`\epsilon p`$. Necessity follows from the joint eigenvalues, and sufficiency follows by taking the corresponding cyclic Pauli translate. In the vacuum representation the sum of violation projectors is diagonal on this basis. Its zero eigenspace is one-dimensional and every nonzero eigenvalue is at least one.

**Localization and transport.** In a given cone choose a nonzero period vector $`v\in N\mathbb Z^2`$ pointing strictly inside the cone. For a representative $`\alpha`$ choose $`p`$ with $`\epsilon p=\alpha-\tau_v\alpha`$. Translate the pair by a period vector sufficiently far into the cone that the support of $`p`$ and all its forward $`v`$ translates are inside. The translated charge stays in the same class. For the successive sums $`p_n=\sum_{j=0}^{n-1}\tau_{jv}p`$ consider the maps

```math
 O\longmapsto W(p_n)^\dagger O W(p_n).
```

They stabilize on each local observable because only finitely many steps intersect its support. Norm continuity gives an automorphism of $`\mathfrak A`$ with inverse obtained from the negative steps. It is the identity outside the cone. Composing the vacuum with it produces the desired syndrome at the initial endpoint, since the other endpoint escapes to infinity. Hence each class in $`\mathcal Q`$ has a representative in any cone and obeys (16).

**Exhaustion.** Fix an irreducible representation satisfying (16) and any unit vector in it. The countably many commuting checks have a joint spectral measure. In the vacuum representation every vector gives probability one to finitely many violations on the entire lattice, since there is a complete orthogonal basis with finite syndromes. For a given cone, (16) transfers this probability-one property to all checks supported wholly outside the cone. Take two cones with separated angular closures, so their fixed-radius neighborhoods overlap only in a bounded region. All but finitely many checks are supported wholly outside at least one of these cones. The intersection of the two probability-one events therefore gives probability one to finitely many violations in the whole lattice.

There are countably many finite violation patterns. One must have a nonzero joint spectral projection. Its pattern satisfies every finite relation. A unit vector in this projection has state $`\omega_\eta`$ for the corresponding $`\eta\in Y`$. This vector is cyclic by irreducibility. Consequently the representation was already counted by (3). This step requires neither an energy assumption on the representation nor a prior restriction to representations generated by Pauli strings.

**Fusion and statistical dimension.** The displayed automorphisms multiply local Pauli observables by phases. Composing two adds the syndromes. Changing either representative by a locally creatable syndrome leaves the resulting class unchanged. The inverse automorphism gives the inverse sector, so every simple charge is invertible. In particular, each fusion matrix is a permutation matrix on the finite set of charges. Its Perron eigenvalue is one, giving quantum dimension one in the fusion convention.

Here is a direct check on a cone algebra. Let $`\rho`$ be a ray automorphism localized in a cone $`\Lambda`$. Choose a representative $`\rho'`$ of the same charge in a disjoint cone. By the equivalence proved above there is a unitary $`U`$ such that $`U\pi_0(\rho(O))U^\dagger=\pi_0(\rho'(O))`$ for all $`O`$. For $`O\in\mathfrak A(\Lambda)`$ the right side equals $`\pi_0(O)`$. Hence conjugation by $`U^\dagger`$ extends the action of $`\rho`$ normally to $`\pi_0(\mathfrak A(\Lambda))''`$. Both $`\rho`$ and its inverse preserve the support of every local Pauli, so this extension maps the cone algebra onto itself. The resulting inclusion is the identity inclusion and has index one. For the automorphism and its inverse both compositions are exactly the identity. The identity intertwiners therefore solve both conjugate equations with norm one. This gives statistical dimension one as well. Thus

```math
 \mathcal D^2=\sum_{b\in\mathcal Q}d_b^2=|\mathcal Q|.
```

Together with the finite-region result, this proves (4). No assumption of a particular decomposition into topological layers or of a particular braiding matrix entered the count.

## Appendix A. A second proof of charge finiteness over a non-field

This gives a direct check of the input in §3. The only finiteness theorem for polynomials used here is the Noetherian property cited there. We prove that the cokernel in (9) is finite without assuming $`S`$ free or invoking a classification of codes.

By the Chinese remainder theorem it suffices to treat $`k=\mathbb Z/p^a\mathbb Z`$ with $`a\ge1`$. Indeed the central idempotents split (1) and (9) into the corresponding factors. Invert all monic polynomials in $`x`$ over $`k`$. Write $`A`$ for the localized $`k[x^{\pm1}]`$ and $`B=A[y^{\pm1}]`$ for the localized $`R`$ in this appendix only.

**Step 1.** $`A/pA=\mathbb F_p(x)`$. Every nonzero polynomial over the field is a scalar times a monic one and the latter has a monic lift. Every element outside $`pA`$ is a unit, since an inverse modulo $`p`$ lifts by a finite geometric sum using $`p^a=0`$. Each nonzero element of $`A`$ is therefore $`p^j`$ times a unit for some $`0\le j<a`$. The constants $`p^j`$ for $`j<a`$ stay nonzero because multiplication by a monic polynomial is injective. Every ideal of $`A`$ is of the form $`p^jA`$, and

```math
 \operatorname{Ann}_B(p^{a-j})=p^j B\qquad(0\le j\le a).
 \tag{A1}
```

The last equality follows coefficient by coefficient in $`y`$.

An $`A`$-linear map $`f`$ from any $`A`$-submodule $`U`$ of $`B^m`$ to $`B`$ extends to $`B^m`$ as an $`A`$-linear map. To add a single vector $`v`$, take the ideal $`\{c\in A:cv\in U\}=p^j A`$. Since $`p^{a-j} f(p^j v)=0`$, (A1) allows a choice $`b\in B`$ with $`p^j b=f(p^j v)`$. Set $`f(v)=b`$ on the extension. This respects all relations with $`U`$. Enumerate the countable $`A`$-basis of $`B^m`$ and repeat. The extension uses (A1) even for elements killed by a nonzero scalar.

**Step 2.** Write $`P_B,S_B,\epsilon_B`$ for the localizations of the modules and map in (1), so $`\ker\epsilon_B=S_B`$. This follows directly by clearing a common denominator. Given any $`B`$-linear functional $`f:S_B\to B`$, extend it by Step 1 to an $`A`$-linear map $`F:P_B\to B`$. Its defect $`F(yu)-yF(u)`$ vanishes on $`S_B`$, so

```math
 D(\epsilon_B u)=F(yu)-yF(u)
```

is a well-defined $`A`$-linear map on $`\epsilon_B(P_B)\subseteq B^t`$. Use Step 1 again to extend $`D`$ to $`\widetilde D:B^t\to B`$. Define an $`A`$-linear $`H:B^t\to B`$ on its Laurent basis by $`H(e_i)=0`$ and

```math
 H(y^{j+1}e_i)-yH(y^je_i)=\widetilde D(y^je_i),
 \qquad j\in\mathbb Z .
 \tag{A2}
```

The recursion runs in both directions since $`y`$ is a unit. For every fixed basis element only finitely many operations are required. Then $`F-H\epsilon_B`$ commutes with multiplication by $`y`$, hence also by $`y^{-1}`$. It is $`B`$-linear and agrees with $`f`$ on $`S_B`$.

**Step 3.** The target of (9) embeds into $`R^t`$ by evaluating on the check list. It has a finite set of module generators. Apply Step 2 to the localization of each such functional, then clear denominators in the values of its extending functional on the finite basis of $`P`$. This makes a monic polynomial in $`x`$ times the original functional extend over $`R`$. Equality after clearing denominators can be tested on the finite check list, since the map into the localization is injective. Multiplying the finitely many denominators shows that a single monic polynomial $`m_x(x)`$ kills the cokernel in (9). Interchanging the two directions gives a monic $`m_y(y)`$ as well.

The ring $`k[x,y]/(m_x,m_y)`$ is finite by monic division, and inverting $`x,y`$ in a finite ring still gives a finite ring. The cokernel is finitely generated over this finite ring. Hence it is finite and both invertible translations have finite order on it, as required. No division by a possibly nonunit stabilizer coefficient occurred in the argument.

## Appendix B. Checks on the hypotheses

**Nonfree subgroups.** On one cyclic four-level spin the commuting checks $`X^2,Z^2`$ have common state $`(|0\rangle+|2\rangle)/\sqrt2`$. Their label subgroup $`2\mathbb Z_4\oplus2\mathbb Z_4`$ equals its own annihilator, has order four, and is neither free nor a direct summand of the Pauli label group. Repeating the cell gives a product vacuum. Equation (5) gives zero entropy for every region. The two check exponents must be even, and all such assignments with finite support are produced by finite Pauli operations. Thus (3) gives the trivial charge group. Treating the two generators as independent free generators would already fail on a single cell.

**An interacting non-CSS test.** For the double-semion example of [Ruba and Yang, §7.9, Eq. (112), pp. 44–46](https://arxiv.org/pdf/2204.06023#page=44), take $`k=\mathbb Z_4`$, $`q=2`$, $`\bar x=x^{-1}`$ and $`\bar y=y^{-1}`$. Their check matrix and its syndrome map in the shift-then-clock convention are

```math
 \sigma=\begin{pmatrix}
 \bar x-1&0&0&2\\
 \bar y-1&0&2x&0\\
 1-y&2+2y&2&0\\
 x-1&2+2x&0&2\bar y
 \end{pmatrix},\qquad
 \epsilon=\begin{pmatrix}
 1-\bar y&\bar x-1&1-x&1-y\\
 2+2\bar y&2+2\bar x&0&0\\
 2&0&0&2\bar x\\
 0&2y&2&0
 \end{pmatrix}.
 \tag{B1}
```

Multiplication gives $`\epsilon\sigma=0`$. To test the converse write $`p=(u,v,w,z)^{\mathsf T}\in\ker\epsilon`$. The last three rows give, modulo two,

```math
 w=yv,\qquad z=xu,\qquad (1+\bar y)u+(1+\bar x)v=0 .
```

The relatively prime factors in the binary Laurent ring imply that $`(u,v)`$ is a multiple of $`(1+\bar x,1+\bar y)`$ there. Subtract the corresponding lifted multiple of the first check. All components become even. Use the fourth and third checks to clear the first and second components, respectively. The remaining $`(0,0,2f,2g)`$ satisfies $`(1+x)f+(1+y)g=0`$ modulo two, so the second check clears it. This verifies local completeness.

The relations are generated by $`2e_2,2e_3,2e_4`$ and

```math
 (2,\ 1+\bar x\bar y,\ \bar x(1+\bar y),\ 1+\bar x)^{\mathsf T}.
```

Indeed the displayed vector multiplies to zero under $`\sigma`$. The first coefficient of any relation is even by reduction modulo two. Subtract a multiple of the displayed vector to remove it. The first two rows of $`\sigma`$ now force coefficients four and three even, and the remaining coefficient is even by the third row. The check phases can be chosen consistently. Take the last three Pauli representatives to square to the identity. Adjust the common phase of the first check and its translates so that the mixed relation evaluates to the identity. This also fixes its fourth power to the identity, since all other factors in that relation commute and square to one. The generating relations now have trivial phase.

A compatible syndrome therefore has the form $`(a,2b,2c,2f)`$ with

```math
 a+(1+xy)b+x(1+y)c+(1+x)f=0\pmod 2 .
 \tag{B2}
```

First eliminate the last two entries with the first two columns of $`\epsilon`$. Input $`(u,v,yv,xu)`$ keeps them zero while changing $`b`$ by $`(1+\bar y)u+(1+\bar x)v`$ modulo two. Reduce $`b`$ to a constant $`t\in\{0,1\}`$. Equation (B2) fixes $`a`$ modulo two. Twice the third and fourth columns of $`\epsilon`$ remove the nonconstant part of the remaining even difference, since the kernel of evaluation at $`(1,1)`$ in the binary Laurent ring is generated by $`1+x,1+y`$. The resulting representatives are

```math
 (2s+(1+xy)t,\ 2t,\ 0,\ 0),\qquad s,t\in\{0,1\}.
```

Evaluation of the first two rows of $`\epsilon`$ at $`(1,1)`$ gives zero, distinguishing all four representatives. Their doubles are neutral. This recovers the known $`\mathbb Z_2\oplus\mathbb Z_2`$ charge group computed after [Eq. (117)](https://arxiv.org/pdf/2204.06023#page=45). Equation (4) now gives $`I(A:C\mid B)=\log4`$ on every sufficiently large cut (2).

**Geometric and algebraic limits.** Extending the arms all the way to the hole's upper and lower corners removes the longitudinal margins in (13). Even a bounded protrusion could leave the hole. [Han et al., Appendix A, Table I](https://arxiv.org/pdf/2604.27053#page=8) give examples of excess entropy for that rectangular partition, including a topologically trivial cluster state. The proof uses the margins as well as the filled outer rectangle. Local completeness in (1) is also essential to both (6) and the closed-path step. For instance, a nearest-neighbor Ising ferromagnet with checks $`Z_i Z_j`$ is gapped, yet a single $`Z_i`$ commutes with all checks and is not a finite product of them. A spectral gap alone cannot justify either use of (1).

**Scope.** The theorem addresses the composite-dimensional stabilizer branch of the question for the plane vacuum and the specified family of partitions. The ordinary rectangular cut can have excess entropy. General non-stabilizer states and a sharp uniform size bound lie outside this result.

## Additional references

[1] Jacob Damböck, *Exact concave-annulus result for square-free clock dimensions*, `squarefree.md`, revision `0191d75c55b4ca4023a05dfaa361222645dbdcd0`. The circuit criterion appears in `proof.md` at the same revision.

[2] Xiao Huang, `primeSquareAnnularCMI`, `Solution.lean`, lines 436–470, revision `1e52b19f83b867067f91e1925aba586368caf982`.
