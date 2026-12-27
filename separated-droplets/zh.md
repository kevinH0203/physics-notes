# 同一个双液滴势在所有正耦合下都排除平滑自由能展开

[English](README.md) · [英文 PDF](proof.pdf)

**定理。** 存在一个与粒子数 $`n`$ 和耦合 $`\beta`$ 都无关的光滑束缚势 $`V`$，其平衡支撑由两个分离的带孔液滴组成，各占一半质量，边界光滑，密度在各分量上严格为正并光滑延至边界。取

```math
\begin{gathered}
Z_{n,\beta}=\int_{\mathbb C^n}\prod_{i<j}|w_i-w_j|^\beta
 e^{-\beta n\sum_iV(w_i)}\prod_i d^2w_i,\\[3pt]
\delta^2 f_n=f_{n+1}+f_{n-1}-2f_n .
\end{gathered}
```

令 $`A_\beta=-\beta(9/16+\log 2/8)=\lim n^{-2}\log Z_{n,\beta}`$，$`D_n=\delta^2(\log Z_{n,\beta}-A_\beta n^2)`$。对式 (2) 的同一个势，

```math
\boxed{\displaystyle
\forall\,\beta\in(0,\infty),\qquad
\liminf_{n\to\infty} D_n<0<\limsup_{n\to\infty}D_n .}
\tag{1}
```

因此对任一固定实 $`\beta>0`$，即使允许系数任意依赖 $`\beta,V`$，也不存在常数 $`B,C,D,E`$ 使

```math
\log Z_{n,\beta}
=A_\beta n^2+\tfrac{\beta}{4}n\log n+Bn+C\sqrt n+D\log n+E+o(1).
```

右端除二次项外各项的二阶差分都趋零。式 (1) 也排除任何二阶差分趋零的替代余项。它不给出余项的首个失效阶数、有界性或周期，不指定符号与奇偶性的对应，也不要求下界关于 $`\beta`$ 一致。第 5 节给出双侧显式界。例如 $`\beta\log 2/4\ge1`$ 时，上极限和下极限的绝对值至少为 $`\beta\log 2/4-1/2`$。

这回答了允许分离支撑时的普适性问题。本反例不确定分离支撑的修正展开，也不处理连通支撑。[Byun、Hedenmalm、Wennman、Yoo 定理 1.1](https://arxiv.org/pdf/2612.34400#page=4) 已在 $`\beta=2`$、假设 A 和连通支撑下把展开求到常数项。[Zabrodin–Wiegmann 式 (4.14) 前](https://arxiv.org/pdf/hep-th/0601009#page=12) 限定支撑连通。$`\beta=2`$ 已有固定势振荡公式，见 [Ameur–Charlier–Cronvall 定理 1.1 式 (1.19)](https://arxiv.org/pdf/2312.13904#page=5) 和 [Byun 推论 1.2 式 (1.27)](https://arxiv.org/pdf/2508.00316#page=5)。下文在一般实耦合下保留所有整数粒子数分配。两支相同的单环权重使一个交错和成为实数的平方。若任一方向的差分过小，该和就会严格为负。

## 1　固定势和两支质量

以下固定 $`\beta>0`$，略去其下标。记 $`\Delta(x)=\prod_{i<j}(x_i-x_j)`$。取 $`R=1/2`$、$`b=\log R`$。以 $`\eta(t)=e^{-1/t}`$ 于 $`t>0`$、$`\eta(t)=0`$ 于 $`t\le0`$ 定义 $`h_{a,c}(r)=\eta(r-a)/[\eta(r-a)+\eta(c-r)]`$。令

```math
\begin{aligned}
v(r)&=1+h_{1/8,1/4}(r)
  \left[\frac{r^2}{2R^2}-\frac12\log(r/R)-1\right],\\
Q(r)&=(1-h(r))v(r)+h(r)\,[v(1/r)+\log r],
            \qquad h=h_{5/8,\,8/5},\\
V(w)&=Q(|1+1/w|)+\log|w|+|w|^2 h_{4,5}(|w|).
\end{aligned}\tag{2}
```

各可去点取光滑延拓。$`Q`$ 在零附近等于 1，$`V`$ 在 $`w=0`$ 附近等于 $`1+\log|1+w|`$，在 $`w=-1`$ 附近等于 $`1+\log|w|`$。无穷远处为二次增长。$`Q`$ 只用于验证平衡条件。

记 $`S=\{R/\sqrt2\le|x|\le R\}`$，$`\nu`$ 为 $`S`$ 上均匀面积概率测度。定义

```math
\phi(z)=1/(z-1),\quad
f(x)=\phi(x)=-1/(1-x),\quad g(y)=\phi(1/y)=y/(1-y).
```

平衡测度为 $`\mu=(f_*\nu+g_*\nu)/2`$。验证如下。令 $`\ell_\rho(z)=\int\log|z-z'|\,d\rho(z')`$。在 $`z`$ 平面先看 $`\mu_0=(\nu+\iota_*\nu)/2`$，$`\iota(z)=1/z`$。圆周平均给 $`\partial_s\ell_{\mu_0}(e^s)=\mu_0\{|z|\le e^s\}`$。在内环 $`S`$ 上，这恰为 $`e^{2s}/R^2-1/2=v_s`$，下标 $`s`$ 表示对 $`\log r`$ 求导。在外环 $`\iota(S)`$ 上斜率为反演后的补数。空隙两端 $`R,1/R`$ 的公切线为 $`1/2+(s-b)/2`$，两支在空隙内均严格高于它。内孔中 $`v`$ 严格高于 $`v(R/\sqrt2)`$，因为两段插值函数在那里各自严格高于最小值。外尾由反演得到同样不等式。故 $`\ell_{\mu_0}-Q`$ 仅在这两环取共同最大值，未遗漏间隙内的接触点。

由

```math
\log|\phi(z)-\phi(z')|=\log|z-z'|-\log|z-1|-\log|z'-1|
```

可知 $`\ell_\mu-V`$ 只多出一个常数和非正的远尾修正。令 $`D=\{1/4\le|x|\le5/8\}`$，$`K=f(D)\cup g(D)`$。两带不交，且 $`K\subset\{|w|\le8/3\}`$，修正在整带为零。$`w=0`$ 对应旧外尾的严格不等式。由[平衡势判据，Leblé–Serfaty 1609.08088v4 式 (1.9)–(1.12)](https://arxiv.org/pdf/1609.08088v4#page=3)，取该文外势为 $`2V`$，接触集和支撑均为 $`\Sigma=f(S)\cup g(S)`$。两个分量由 $`w\mapsto-1-w`$ 互换，密度为 $`1/(\pi R^2)`$ 乘各自逆映射的面积因子。共有四条圆边界，Euler 示性数零。这里不要求背景密度在全平面严格为正。

令 $`F(s)=\nu\{\log|x|\le s\}`$，下文无端点积分均在 $`[\log(R/\sqrt2),b]`$ 上。写 $`\bar v=\int v\,d\nu`$，$`I=\int F^2ds`$。按两独立半径中较大的对数取角平均，$`\iint\log|x-y|\,d\nu(x)d\nu(y)=b-I`$。两支之间 $`\log|1-xy|`$ 的角平均为零，映射产生的单粒子对数项与外势对应项相消。因此均场系数为

```math
A=\frac{\beta}{2}\iint\log|w-w'|\,d\mu(w)d\mu(w')-\beta\int V\,d\mu
=\frac{\beta}{4}(b-I)-\beta\bar v .
```

由 $`v_s=F/2`$ 得 $`v(R)-\bar v=I/2`$。取 $`t=r^2/R^2`$，得 $`I=\int_{1/2}^1(2t-1)^2dt/(2t)=(\log2)/2-1/4`$。代入即得定理中的 $`A_\beta`$。下文用两个正常数

```math
\gamma=-\tfrac{\beta b}4=\tfrac{\beta\log2}4,\qquad
c_0=-2[A+\beta v(R)]=\gamma+\tfrac\beta8,\qquad
\gamma<c_0<2\gamma .\tag{3}
```

## 2　截带和涨落输入

记 $`\mathcal Z_n`$ 为限于 $`K^n`$ 的积分除以 $`n!`$，$`\mathcal Z_0=1`$。有 $`\log\mathcal Z_n=\log Z_n-\log n!+O(e^{-cn})`$。事实上，固定其余粒子后单点权为 $`|P|^\beta e^{-\beta nV}`$，其中 $`P`$ 的次数为 $`n-1`$。设 $`M=\max_\Sigma |P|e^{-nV}`$，$`\zeta=V-\ell_\mu+\max(\ell_\mu-V)`$。在 $`\Sigma`$ 外对 $`\log|P|-n\ell_\mu`$ 用次调和最大值原理，该函数在无穷远趋于 $`-\infty`$，故

```math
|P|e^{-nV}\le M e^{-n\zeta}.
```

在取最大值的点用半径 $`1/n`$ 的圆盘对 $`|P|^\beta`$ 作次平均，积分分母至少为 $`c_1n^{-2}M^\beta`$。带外 $`\zeta`$ 有正下界，远处二次增长，故逐粒并集界给出结论。同理，取势 $`2v`$ 的单环气体可限于 $`D`$，其平衡律按同一斜率判据为 $`\nu`$。

这里也可直接验证 $`\log\mathcal Z_n=An^2+o(n^2)`$。下界在 $`\mu^{\otimes n}`$ 下使用 Jensen，密度熵有限。上界在紧集 $`K`$ 把对数核从下方截在 $`-M_0`$，补入对角代价 $`O(nM_0)`$ 后对经验测度取上确界。先取 $`n\to\infty`$，再令 $`M_0\to\infty`$。紧性和截断泛函的单调下降使最大值趋于原泛函最大值 $`A`$。

**唯一使用的涨落结果。** 采用 Leblé–Serfaty [arXiv:1609.08088v4，式 (1.1)–(1.2)](https://arxiv.org/pdf/1609.08088v4#page=1)、[第 1.3 节](https://arxiv.org/pdf/1609.08088v4#page=3)、[定理 1 宏观边界情形 (1.13)–(1.15)](https://arxiv.org/pdf/1609.08088v4#page=4) 及[第 4.4 节末的 Laplace 收敛](https://arxiv.org/pdf/1609.08088v4#page=35)，下称 LS。其两体求和计两次，指数前为 $`-\beta/2`$，故两种全平面势分别传入 $`2V`$ 与 $`4v`$，耦合不变。两者光滑、三阶导数 Lipschitz、远处二次增长，满足 H1。接触集邻域内 Laplacian 严格正，边界均为正则圆周，满足 H2、H3。

对实探针 $`\xi\in C_c^{3,1}`$，令 $`\xi^\Sigma`$ 在支撑外作[有界调和延拓](https://arxiv.org/pdf/1609.08088v4#page=2)。多分量时须逐分量满足 $`\int_{\partial\Sigma_i}\partial_{\bf n}^{\rm ext}\xi^\Sigma\,ds=0`$。满足此条件后，$`\sum_i\xi(w_i)-n\int\xi\,d\mu`$ 依分布趋于高斯，均值对 $`\xi`$ 线性，方差为 $`(2\pi\beta)^{-1}\int|\nabla\xi^\Sigma|^2`$。单环时相应换成 $`\nu`$ 和 $`S`$。每个固定实参数的 Laplace 变换也收敛。上述结论先用于全空间。转到受限分布时，出带概率指数小保证分布极限不变，两倍参数的矩界和 Cauchy–Schwarz 保证指数矩收敛。下文不用分量计数作 LS 探针。

## 3　共同转动取出两个相同的单环

设 $`p+l=n`$，两组粒子分别写作 $`f(x_i),g(y_j)`$，$`x_i,y_j\in D`$。两个映射的面积 Jacobian 都是 $`|1-x|^{-4}`$，且 $`V(f(x))=V(g(x))=v(|x|)-\log|1-x|`$。同组两点距离为 $`|x-x'|/(|1-x||1-x'|)`$，跨组距离为 $`|1-xy|/(|1-x||1-y|)`$。故每粒分母、势及面积因子留下的幂次为 $`-\beta(n-1)+\beta n-4=\beta-4`$。定义

```math
\begin{gathered}
J_{p,n}=\frac1{p!}\int_{D^p}|\Delta(x)|^\beta
             \prod_i e^{-\beta n v(|x_i|)}d^2x_i,\\[3pt]
W_{p,l}=J_{p,n}J_{l,n},\qquad J_{0,n}=1.
\end{gathered}
```

分配数 $`\binom np`$ 与 $`1/n!`$ 恰给 $`1/(p!l!)`$。每个 $`W_{p,l}`$ 的被积权再乘 $`|C|^2`$ 才是完整权，其中

```math
C=\prod_{i,j}(1-x_i y_j)^{\beta/2}
 \prod_i(1-x_i)^{(\beta-4)/2}\prod_j(1-y_j)^{(\beta-4)/2}.
\tag{4}
```

各复幂取单位盘上 $`\log(1-z)`$ 在零点为零的分支。因 $`|x|,|y|\le5/8`$，两组**同时**乘 $`e^{i\theta}`$ 时，$`C`$ 关于转动变量在闭单位盘邻域全纯，常数项为 1。基础权 $`W`$ 的积分测度在转动下不变。角平均给 $`\int\overline C\,d\theta/(2\pi)=1`$、$`\int|C|^2d\theta/(2\pi)\ge1`$。故在完整受限律下

```math
H_n:=\frac{\sum_{p+l=n}W_{p,l}}{\mathcal Z_n}
=\mathbf E(1/C)=\mathbf E|1/C|^2\le1 .
\tag{5}
```

对任何只依赖标签和半径的事件，其零次项权除以 $`\mathcal Z_n`$ 也不超过该事件的概率。

**引理 1。** $`H_n\to H>0`$。

令 $`P_j=\sum_i x_i^j`$、$`T_j=\sum_i y_i^j`$。按 (4)，

```math
\log(1/C)=\sum_{j\ge1}\frac{\beta P_jT_j+(\beta-4)(P_j+T_j)}{2j}.
```

在辅助 $`z`$ 平面把 $`z^j,z^{-j}`$ 分别作光滑径向截止，保持在各自的带上不变，在另一带上为零。支撑避开零与无穷远且分别满足 $`|z|\le3/4,|1/z|\le3/4`$，再复合 $`\phi^{-1}`$。实部、虚部均有平衡均值零。两支间的调和延拓只有非零角谐波，两个孔内同样无净通量。共形变换保持边界法向导数与弧长的乘积，旧极点与无穷远处的有界调和奇点可去。故 LS 的通量条件对每个分量成立，有限组和联合收敛。

为控制级数尾，在固定紧支撑、平衡均值与各通量为零的实 $`C^4`$ 函数空间上取和。该空间闭，因为通量可由边界值与固定调和测度作 Green 配对表示。由 LS 在正负固定参数的矩界，取和算子逐点 $`L^2`$ 有界。将各尺寸的 $`L^2`$ 嵌入其 Hilbert 直和，用一致有界原理得算子范数一致有界。因而 $`\|P_j\|_2+\|T_j\|_2\le C_1(1+j)^4(3/4)^j`$，其中截止可固定。由 $`\|P_jT_j\|_1\le\|P_j\|_2\|T_j\|_2`$，上式尾项一致趋零于 $`L^1`$。先截断取分布极限再去截断，$`1/C`$ 依分布趋于某个几乎处处非零的有限复变量 $`Y`$。由 (5) 的二阶矩界，一次矩收敛，模平方用下半连续性，故 $`H_n\to\mathbf E Y\ge\mathbf E|Y|^2>0`$。

**引理 2。** 固定整数 $`q=p-l`$，令 $`p,l\to\infty`$，有

```math
 \log\frac{W_{p,l}}{J_{p,2p}J_{l,2l}}=-(A+\gamma)q^2+o(1).
\tag{6}
```

事实上，$`J_{p,n}/J_{p,2p}`$ 是单环基准律下 $`\beta q\sum v`$ 的指数矩，另一组参数为 $`-\beta q`$。用在 $`D`$ 上等于 $`v`$ 的紧支撑光滑探针。单环支撑连通，延拓在孔内及外部均为常数，故 LS 给极限方差 $`\int v_s^2ds/\beta=I/(4\beta)`$。两组中心化极限均值项相消。对数之和为 $`\beta q(p-l)\bar v+\beta Iq^2/4+o(1)`$，即 (6)。全程只在同粒子数下改变权。

## 4　从整数分配得到实平方

置 $`a_n=\log\mathcal Z_n-An^2`$。有 $`a_n=o(n^2)`$ 且 $`\delta^2 a_n=D_n+o(1)`$。沿一列奇数中心 $`n=2t+1\to\infty`$ 选斜率 $`d_n`$，令

```math
b_j^{(n)}=a_{n+j}-a_n-jd_n .
```

考察满足下述两条件的列。每个固定整数 $`j`$ 有有限极限 $`b_j^{(n)}\to b_j`$。另有 $`0<2\alpha<c_0`$，对每个固定整数 $`m`$、所有充分大的列中尺寸和 $`|q|\le n+m`$ 有

```math
\tfrac12\big(b_{m+q}^{(n)}+b_{m-q}^{(n)}\big)-b_m^{(n)}
\le\alpha q^2+C_m(1+|q|).
\tag{7}
```

下一节给出两种选法。两者都满足 $`b_j\le\alpha j^2+C(1+|j|)`$。

**先控尾。** 令 $`N=n+m=p+l`$，$`q=p-l`$。取

```math
U=\sum_x[v(|x|)-v(R)]-\sum_y[v(|y|)-v(R)] .
```

相应单体函数在两带之外光滑截断。平衡积分为零，辅助平面空隙两端值均为零，调和延拓在空隙为零、孔内为常数。由第 3 节的通量检验，LS 给 $`U`$ 在完整受限律下紧。由 (5) 后的事件比较，零次项在 $`|U|>M`$ 的总损失随 $`M\to\infty`$ 一致消失。

在 $`|U|\le M`$ 内，把 $`W_{p,l}`$ 的积分权改成 $`J_{p,2p}J_{l,2l}`$ 的权，精确的剩余因子为 $`\exp[\beta q^2v(R)+\beta qU]`$。去掉事件限制，由 (5) 的对角项 $`J_{p,2p}^2\le\mathcal Z_{2p}`$。又 $`2p=N+q,2l=N-q`$，故此扇区保留权除以 $`\mathcal Z_N`$ 至多为

```math
\exp\!\left[-(c_0/2-\alpha)q^2+\beta M|q|+C_m(1+|q|)\right].
```

其中二次项来自 $`(A+\beta v(R))q^2=-c_0q^2/2`$ 和 (7) 的 $`\alpha q^2`$。因此只须 $`2\alpha<c_0`$。先选 $`M`$ 控制损失，再令 $`|q|`$ 的截断趋于无穷，得到零次项关于 $`q`$ 的紧性。此步没有把 (6) 用于增长的 $`q`$。

**再取极限。** 用可数对角抽取令 $`X_i=\lim J_{t+i,2(t+i)}/\sqrt{\mathcal Z_{2(t+i)}}\in[0,1]`$ 对所有整数 $`i`$ 同时存在。令 $`p=t+i,l=t+k`$，则 $`i+k=m+1`$、$`q=i-k`$。对固定 $`m`$，先在有限个 $`q`$ 上用 (6)，再由刚证的紧性去掉截断。因 $`2p-n=2i-1`$、$`2l-n=2k-1`$，仿射项相消，得到

```math
H e^{b_m}=
\sum_{i+k=m+1}X_i X_k
\exp\left[\tfrac12(b_{2i-1}+b_{2k-1})-\gamma(i-k)^2\right].
```

对所有 $`m\in\mathbb Z`$ 乘 $`(-1)^{m+1}e^{-\gamma m^2}`$ 求和。由 $`\alpha<c_0/2<\gamma`$ 及 $`b_j`$ 上界，两边绝对收敛。用 $`m^2+(i-k)^2=((2i-1)^2+(2k-1)^2)/2`$ 得

```math
\boxed{\displaystyle
H\sum_{m\in\mathbb Z}(-1)^{m+1}e^{b_m-\gamma m^2}
=\left[\sum_{i\in\mathbb Z}(-1)^i X_i
e^{(b_{2i-1}-\gamma(2i-1)^2)/2}\right]^2\ge0 .}
\tag{8}
```

两个分量共有同一列 $`X_i`$ 是平方成立的关键。式 (8) 要求左侧奇数项的和至少等于偶数项的和。

## 5　双侧界

令 $`O(x)=\sum_{j\ {\rm odd}}e^{-xj^2}`$、$`E(x)=\sum_{j\ {\rm even}}e^{-xj^2}`$，均遍历正负整数并在偶数和中计入零。对 $`x>0`$，
$`E(x)-O(x)=\prod_{k\ge1}(1-e^{-2kx})(1-e^{-(2k-1)x})^2>0`$，由 [Jacobi 三重积，DLMF 20.5.9](https://dlmf.nist.gov/20.5.E9) 取 $`q=e^{-x},p^2=-1`$ 即得。由单调性和端点极限，下式分别有唯一解 $`s_+\in(0,2\gamma)`$、$`s_->0`$，

```math
 O(\gamma-s_+/2)=E(\gamma),\qquad
 e^{s_-/2}O(\gamma)=E(\gamma+s_-/2).
```

我们证明

```math
\boxed{\limsup_n D_n\ge\min(c_0,s_+),\qquad
\liminf_n D_n\le-s_- .}\tag{9}
```

**上极限。** 反设最终 $`\delta^2 a_n\le s`$，其中 $`0<s<\min(c_0,s_+)`$。令 $`\kappa\downarrow0`$，对每个 $`\kappa`$ 在奇整数 $`r\ge-1`$ 上极小化 $`a_r+\kappa(r-M)^2`$，补 $`a_{-1}=0`$ 以统一端点。先固定 $`\kappa`$ 再取 $`M`$ 足够大，令极小点 $`n`$ 趋于无穷。这可行，因为 $`a_r=o(r^2)`$ 保证取得极值，靠近 $`M`$ 的奇数最终优于任意固定有界区间。

取 $`d_n=(a_{n+1}-a_{n-1})/2`$。对固定 $`j`$，由 $`b_{\pm1}^{(n)}=\delta^2a_n/2`$ 向两侧迭代得 $`b_j^{(n)}\le sj^2/2`$。对偶数 $`j`$，极小性给 $`b_j^{(n)}+b_{-j}^{(n)}\ge-2\kappa j^2`$，两项各有下界。对奇数 $`j`$ 用 $`2b_j^{(n)}\ge b_{j-1}^{(n)}+b_{j+1}^{(n)}-s`$ 得下界。因此逐个偏移可抽取共同有限极限。对 $`N=n+m`$，(7) 左端等于 $`\tfrac12\sum_{|j|<|q|}(|q|-|j|)\delta^2a_{N+j}`$，故 (7) 可取 $`\alpha=s/2`$，有限个小尺寸仅多线性项。

在 (8) 中，奇数项和至多为 $`O(\gamma-s/2)`$，偶数项由 $`b_j+b_{-j}\ge0`$ 配对取算术几何平均，至少为 $`E(\gamma)`$。与 $`s<s_+`$ 矛盾。

**下极限。** 反设最终 $`\delta^2 a_n\ge-s`$，其中 $`0<s<s_-`$。改取奇整数 $`r\ge-1`$ 上 $`a_r-\kappa(r-M)^2`$ 的极大点 $`n`$，仍使 $`\kappa\downarrow0,n\to\infty`$。取 $`d_n=2\kappa(n-M)`$。所有允许的偶偏移满足 $`b_j^{(n)}\le\kappa j^2`$。对奇偏移，由两侧偶偏移和二阶差分下界得 $`b_j^{(n)}\le\kappa(j^2+1)+s/2`$，有限个小尺寸处将 $`s`$ 换成固定常数。这里 $`a_{-1}`$ 只用来处理 $`n+j=0`$。每个固定 $`j`$ 还有 $`b_j^{(n)}+b_{-j}^{(n)}\ge-sj^2`$，故可抽取共同有限极限。将全域上界用于 $`m\pm q`$，由固定 $`m`$ 的下界，(7) 对任取 $`0<\alpha<c_0/2`$ 最终成立。

极限中奇数项和至多为 $`e^{s/2}O(\gamma)`$，偶数项配对后至少为 $`E(\gamma+s/2)`$，又与 (8) 冲突。这证明 (9)。

若 $`\gamma\ge1`$，取 $`s=\gamma-1/2`$，有

```math
e^{s/2}O(\gamma)\le O(\gamma-s/2)
\le\frac{2e^{-3/4}}{1-e^{-6}}<1 .
```

两个偶数和均大于 1，且 $`s<c_0`$，故 (9) 给出文首的双侧界。证明中奇数中心只用于选取偏移，(9) 对全尺寸序列成立。没有预设两分量占据数的极限律。
