# 盘外电场能否维持另一种平衡态？二维单分量等离子体的变分原理

[English](README.md) · [英文 PDF](proof.pdf)

**摘要**　固定任意有限观察盘外的电荷和盘内粒子数，若盘内服从相应的对数 Gibbs 分布，整个无限平面上的平稳过程是否必然使自由能极小？本文给出一个适用于各固定正逆温的证明，供独立复核。将远处电荷产生的均匀场与盘内偶极矩单独配对，借助平稳分部积分确定其期望。再对盘半径作高斯加权平均，利用两个实空间核的非负性，选出一列相对于同点数中性盘的单位面积相对熵趋零的半径。标记经验场的大偏差原理由此确定自由能极小性。证明不预设二点衰减、超均匀性、遍历性或过程来自某一有限容器。

这条结论与 Boursier–Leblé 的极小态唯一定理合用，给出 $`0<\beta\le2`$ 的平稳单位强度 DLR 唯一性。一般低温下极小态能否有多个仍待解决。

## 1　物理问题、截断约定与结果

最低朗道能级 $`\nu=1/3`$ 的平面 Laughlin 位置概率正比于

```math
 \prod_{i<j}|z_i-z_j|^6\,
 \exp\!\left(-\sum_i |z_i|^2/(2\ell_B^2)\right)\prod_i d^2z_i .
```

把位置按平均密度 $`1/(6\pi\ell_B^2)`$ 缩放为单位强度，得到逆温六的二维单分量等离子体，均匀负背景抵消平均正电荷。即使有限圆盘的中心已经有唯一极限，仍可问另一种边界准备能否维持不同的平稳局部平衡。困难在于任意远处电荷产生的电场会改变局部相对权，而局部计数二阶矩本身并不能控制这一电场的方差。

设 $`X`$ 是平面上局部有限的随机点测度，$`P`$ 是其平移不变的概率律，$`\mathbb E X=dx`$，$`Z=X-dx`$，$`g(x)=-\log|x|`$。在有界区域 $`\Lambda`$ 内写

```math
 F(X_\Lambda,b)=\tfrac12\iint' g(x-y)\,d(X_\Lambda-b)(x)d(X_\Lambda-b)(y).
 \tag{1}
```

撇号只扣粒子自点。实际背景为 $`1_\Lambda dx`$。DLR 指 Dobrushin–Lanford–Ruelle 条件方程。给定外部和点数 $`n=X(\Lambda)`$ 后，以 $`\Lambda`$ 内独立均匀放置 $`n`$ 个标号点的概率为参照，条件密度正比于

```math
\begin{gathered}
\exp[-\beta\{F(X',1_\Lambda dx)+M_\Lambda(X',X)\}],\\[3pt]
M_\Lambda=\lim_{M\to\infty}\int_{\Lambda\times\Lambda^c}
 g(x-y)\theta_M(y)\,d(X'-X_\Lambda)(x)dZ(y).
\end{gathered}\tag{2}
```

采用 [Leblé，2410.04958，定理 0、(1.7)–(1.8)、(DLR)](https://arxiv.org/pdf/2410.04958#page=3) 的正则系综约定。$`M=2^p`$，$`\theta_M=\sum_{j=0}^p\chi_j`$ 取同一固定原点的光滑二进分片，$`B_M`$ 内为一，$`B_{2M}`$ 外为零，$`0\le\theta_M\le1`$，$`j=1,2,3`$ 阶导数为 $`O(M^{-j})`$，见[原文 §2.1](https://arxiv.org/pdf/2410.04958#page=9)。无需径向分片。对每个固定有界区域，移动能须对 $`P`$ 几乎处处构型和二项参照律几乎处处的同点数重排存在有限实值。原文定理 0 对有限盘极限证明了每一同点数重排的存在性。对本文极小性方向，只需所有固定圆盘的条件律。另加可按盘任意选择的均匀外电场将改变定义。

**定理。** 固定 $`\beta>0`$。设 $`P`$ 平稳、单位强度，且在上述约定下满足 (2)。则 $`P`$ 极小化平稳单位强度类上的

```math
 \mathcal F_\beta(P)=\operatorname{ent}(P\mid\Pi^1)
             +\tfrac{\beta}{2}\widetilde{\mathbb W}(P,1).
 \tag{3}
```

$`\operatorname{ent}`$ 是相对于单位 Poisson 过程的比熵，$`\widetilde{\mathbb W}`$ 是 [Leblé–Serfaty（LS），1502.02970，(1.8)、§2.7.4](https://arxiv.org/pdf/1502.02970#page=18) 的重整化电能。此处的 $`1/2`$ 与 (1) 一致。记 $`B=B_R`$、$`A=\pi R^2`$，用 $`G_{R,n}`$ 表示同盘内**背景密度为 $`n/A`$** 的中性正则系综，$`Q_R=\sum_n P\{X(B)=n\}G_{R,n}`$。则还有

```math
 \lim_{R\to\infty}\frac{\operatorname{Ent}(P_B\mid Q_R)}{R^2}
 =\lim_{R\to\infty}\frac{\operatorname{Var}X(B_R)}{R^2}=0 .
 \tag{4}
```

先证明沿一列半径熵密度趋零，再证明极小性，最后用极小态的谱性质推得 (4)。由此既可检验低频电荷涨落，也明确了条件平衡和整体相选择之间尚差的极小态唯一性问题。

**与已有证明的分界。** [Boursier–Leblé（BL），2611.17174，命题 1.1、定义 2.3](https://arxiv.org/pdf/2611.17174#page=12) 对良好 DLR 态给出变分原理，含对数加权的截断二点函数绝对可积条件 (G3)。Damböck 的 U1–U3〔1〕和极小性补证〔2〕处理给定软盘或硬盘的体内子列极限，用有限模型给出的强低频界控制远场。本文沿用文献〔1〕第 2 节的跨界核，结合第 5 节的中性盘比较，另证任意平稳解所需的可积性与带符号的尺度平均。文献〔3〕在略高于二的温区讨论良好 DLR 态的唯一性。

## 2　从局部条件律到计数矩和样本强度

### 2.1　为什么外势是调和函数

固定 $`B=B_R`$。强度一保证圆周几乎必无点。定义

```math
 h_M(x)=\int_{B^c}\theta_M(y)\log\frac{|y|}{|y-x|}\,dZ(y).
```

在足够远处将被积函数按 $`x`$ 展至二次，余项在闭盘上一致由 $`C_R |y|^{-3}`$ 控制，对 $`X+dx`$ 几乎必然可积。其余远场项是一次、二次调和多项式。盘内有粒子时，固定新构型中除一粒外的所有位置，(2) 与 Fubini 允许这一粒在几乎处处新位置移动。扣掉收敛的余项及近场后，次数至多二的多项式列加常数逐点几乎处处收敛。选有限个满秩插值点可知各非常数系数收敛。由 $`h_M(0)=0`$ 得 $`h_M\to h`$ 在闭盘上一致，$`h`$ 在盘内调和。近场外点与闭盘有正距，连续背景的对数积分在闭盘上连续。若盘内无粒子，取含粒子的更大同心盘再扣有限环带。全空配置在排除前只对零点数重排作规定，相关能量项取零。

因此条件相对权只依赖外部与点数，旧内部位置贡献公共常数。即使 (2) 先按 Leblé 的有界测试重采样恒等式给出，将测试乘任意外部及计数的有界函数也得到同一正规条件核。

### 2.2　排斥给出局部矩

条件于 $`B_7`$ 外部与总点数 $`N`$。当指定的 $`j`$ 粒都在 $`B_1`$ 时，分别沿独立均匀方向平移长度四。新点仍在 $`B_7`$。对条件密度取对数作角平均。外势的均值不变，与未移动粒子的对数距离平均不减。对任意同动点对，先平均其中一个角度，新对数距离的平均至少为 $`\log4`$，原距离至多二。均匀背景的损失至多 $`C_\beta j`$。Jensen 回到密度，每组平移保体积，积分后用并集界得

```math
 P\{X(B_1)\ge j\mid X_{B_7^c},N\}
 \le {N\choose j}\exp\{C_\beta j-\beta\tbinom j2\log2\}.
 \tag{5}
```

在 $`N\le e^{aj}`$ 上取 $`0<a<\beta\log2/2`$，右侧有高斯型尾界。余下事件由 $`\mathbb E N=49\pi`$ 给指数尾，故固定窗计数有各阶矩。

### 2.3　平移同一条件律，排除随机的背景密度

按 $`\widehat f(k)=\int e^{-ik\cdot x}f(x)dx`$，写 $`\mathbb E|Z(f)|^2=\int|\widehat f|^2d\mu`$。对固定光滑紧支函数乘任意平面波，二阶矩一致有界，故 $`\sup_a\mu(B_1(a))<\infty`$。平移群的不变信息记为 $`\mathcal I`$。条件平均点测度仍平移不变，写成 $`(1+q)dx`$，$`\mathbb E q=0`$。由平移的谱投影，$`\mu(\{0\})=\mathbb E q^2`$。亦可对扩大圆盘的平均密度应用均方遍历定理，故 $`q`$ 删除任何固定有界区域后仍由外部确定。

在 $`X-a`$ 上取 $`B-a`$ 的条件核，换回 $`X`$。由平稳性，这是同一条件律，截断变为 $`\theta_M(y-a)`$。两外势之差除常数后为

```math
 \sum_{ij}x_i a_j Z\!\left(-\frac{y_i}{|y|^2}\partial_j\theta_M(y)\right)+o_{L^1}(1)
 \ \longrightarrow\ q\,x\cdot T a .
 \tag{6}
```

余项在固定盘上一致，由外环上 $`O_{R,a}(M^{-3})`$ 乘 $`O(M^2)`$ 的期望质量控制。括号内核的傅里叶变换受 $`C(1+M|k|)^{-2}`$ 控制，在非零频率趋零。其零频矩阵 $`T_M`$ 有界，取同一确定子列 $`T_M\to T`$。因 $`\nabla\cdot(y/|y|^2)=2\pi\delta_0`$，有 $`\operatorname{tr}T_M=2\pi`$。单位格质量界及谱投影给主项在 $`L^2`$ 收敛，确定了全外势差的极限。

两种极限密度之比正比于 $`\exp[-\beta q(Ta)\cdot\sum x'_i]`$。正点数时它必须对单粒子重排恒定。取两个坐标位移和可数个整数半径，得非空构型上 $`q=0`$。全空构型上 $`q=-1`$，由 $`\mathbb E q=0`$ 排除该成分。于是

```math
 \mu(\{0\})=0,\qquad X(B_R)/A\longrightarrow1\quad\text{于 }L^2 .
 \tag{7}
```

若一开始已规定样本密度一，可省去 (6)。若约定每盘以自己的中心截断，先在严格包含小盘的移心大盘内重采样，再固定两盘之间的位置和小盘点数。大盘使用的截断原点便给同一小盘的另一表示。

## 3　外场与偶极矩的平均作用能

### 3.1　哪一个量先有可积性

记 $`Y_M=X_B(h_M)`$、$`Y=X_B(h)`$。先取盘内原背景密度一、点数 $`n`$ 的有限 Gibbs 律作参照。它旋转不变，调和均值给参照下 $`Y`$ 的均值为零。真实条件律相对于它的权为 $`e^{-\beta Y}`$，归一积分由 Jensen 至少为一。故

```math
 \mathbb E(e^{\beta Y}\mid X_{B^c},n)\le1,\qquad \mathbb E Y^+<\infty .
 \tag{8}
```

这只控制正部。不能直接将期望移进一个无限远处未绝对收敛的积分。

选光滑径向 $`\xi`$ 在 $`B_{2R}`$ 为零、$`B_{3R}`$ 外为一。把核和截断同时随中心 $`z`$ 平移，定义两个联合平稳场

```math
\begin{gathered}
F_M(z)=\int \xi(y-z)\theta_M(y-z)\frac{y-z}{|y-z|^2}\,dZ(y),\\[3pt]
V(z)=\int\frac{(R^2-|x-z|^2)_+}{2}\,dZ(x).
\end{gathered}
```

$`F_M`$ 是截断外势的一次系数，$`m=\nabla V(0)=\int_B x\,dX(x)`$ 是盘内偶极矩。只有 $`z=0`$ 的场用于 (2)。以下需要

```math
\begin{gathered}
Y_M=m\cdot F_M(0)+H_M,\\[3pt]
H_M\to H\text{ 于 }L^1,\quad
 F_M(0)\to F\text{ 几乎必然},\quad
 \nabla F_M(0)\to D\text{ 于 }L^2 .
\end{gathered}\tag{9}
```

一次系数的几乎必然极限来自 §2.1。对其他各项作如下估计。

1. 在任一固定有界区域，局部计数二阶矩使平稳约化二阶测度在紧集上有限。固定差 $`u=y-x`$，近重合的跨界条件 $`x\in B,x+u\notin B`$ 留下的面积至多 $`C_R|u|`$。对数奇性乘这个面积仍有界。这就充分保证近场绝对可积，无需二点密度上界。对远处三阶余项，用 $`|y|^{-3}`$ 在单位格上的可求和性及统一二阶计数矩，乘盘内点数后仍在 $`L^1`$ 收敛。
2. 远处的二次谐波和外场梯度的主体均为 $`|y|^{-2}`$ 乘光滑零均值角函数。以光滑径向分片分壳，完整半径 $`L`$ 壳的傅里叶变换至多 $`C_R\min(L|k|,(L|k|)^{-2})`$，分别由角均值为零和两次分部积分得到。对每个非零 $`k`$ 的倍增壳和绝对收敛，总上界为 $`C_R(1+|k|)^{-2}`$。含截断及其导数的有限个末壳可非径向，各由 $`C_R(1+M|k|)^{-2}`$ 控制。由 (7) 和谱测度的单位格界，乘子在 $`L^2(\mu)`$ 收敛。二次系数乘盘内二阶空间矩后在 $`L^1`$ 收敛。此处使用 $`\theta_M`$ 至多三阶导数。

### 3.2　对截幅后的电场作平稳分部积分

取 $`T_b(f)=\zeta(|f|/b)f`$，$`\zeta`$ 光滑非增，在 $`[0,1]`$ 为一，在 $`[2,\infty)`$ 为零。$`DT_b`$ 一致有界。固定 $`b,M`$，对平稳向量场 $`VT_b(F_M)`$ 的散度取期望，

```math
 \mathbb E[m\cdot T_b(F_M(0))]
 =-\mathbb E[V(0)\operatorname{tr}\{DT_b(F_M(0))\nabla F_M(0)\}].
 \tag{10}
```

$`V`$ 在盘边只有弱导数，可先以紧支函数对 $`z`$ 分部积分。有限截断下所有乘积仅需局部计数二阶矩。此处不对极限电场或条件密度求导。

先令 $`M\to\infty`$。左边由 $`2b|m|`$ 支配，右边可先把 $`\nabla F_M(0)`$ 换成 $`D`$，误差至多 $`C\|V(0)\|_2\|\nabla F_M(0)-D\|_2`$，再用 $`C|V(0)||D|`$ 支配。再令 $`b\to\infty`$。右边趋于 $`-\mathbb E[V(0)\operatorname{tr}D]`$。左边的正部由 $`(m\cdot F)^+\le Y^++|H|`$ 控制，负部绝对值单调增加，故负部也可积。最后对每个有限 $`M`$ 在 (10) 单独取恒等映射，这给出同一右端极限。因此

```math
\begin{gathered}
\mathbb E[m\cdot F]=-\mathbb E[V(0)\operatorname{tr}D]
 =\lim_M\mathbb E[m\cdot F_M(0)],\\[3pt]
Y\in L^1,\qquad \mathbb E Y=\lim_M\mathbb E Y_M\le0 .
\end{gathered}\tag{11}
```

这一步只需期望收敛，不要求 $`\sup_M\mathbb E|F_M|^2<\infty`$。这里 $`D`$ 是有限截断梯度的均方极限，无须认定为极限场的逐样本导数。

### 3.3　低频处的截断差

以 $`\Gamma`$ 表示 $`Z`$ 的约化协方差，规范为 $`\mathbb E[Z(dx)Z(dy)]=dx\,d\Gamma(y-x)`$。有限截断时由平稳性

```math
\begin{gathered}
\mathbb E Y_M=\int J_{R,M}(u)\,d\Gamma(u),\\[3pt]
J_{R,M}(u)=\int_{x\in B,\,x+u\notin B}\theta_M(x+u)
                 \log\frac{|x+u|}{|u|}\,dx .
\end{gathered}
```

去掉截断记作 $`J_R`$，取 $`J_R(0)=0`$。此核连续，支撑于 $`B_{2R}`$ 的闭包。$`M>4R`$ 时核差只在 $`M-R\le|u|\le2M+R`$。在该环上对完整圆盘积分，$`\int_B\log(|x+u|/|u|)dx=0`$。因此可把 $`\theta_M(x+u)`$ 换成 $`\theta_M(x+u)-\theta_M(u)`$，得到核差的逐点界 $`C_R M^{-2}`$。三阶导数用未相减的粗界 $`C_R M^{-4}`$ 即可。于是

```math
 |\widehat{J_{R,M}-J_R}(k)|\le C_R\min(1,M^{-2}|k|^{-3}) .
 \tag{12}
```

特别要注意 $`\widehat J_{R,M}(0)=0`$，先对每个固定外点积分即得。下一节将看到 $`\widehat J_R(0)>0`$。若没有 (7)，直接丢掉截断会遗漏原子贡献。作为核验，等概率混合强度零和强度二的 Poisson 律，平均强度一，约化协方差恰为 $`\delta_0+du`$。有限截断的配对为零，直接换成 $`J_R`$ 却给出 $`\int J_R(u)du>0`$。该混合律违反 (6)–(7) 的结论，仅用于检验极限交换。

对连续紧支且傅里叶变换对 $`\mu`$ 绝对可积的核，平稳协方差恒等式 $`\int J\,d\Gamma=\int\widehat J\,d\mu`$ 可先用偶的光滑近似恒等卷积，再于两侧分别取极限。下节给出所需衰减。由 (7)、(11)、(12) 和单位格界，

```math
 \mathbb E Y=\int\widehat J_R\,d\mu .
 \tag{13}
```

## 4　中性背景修正使哪个核进入熵界

记 $`d=n-A`$，$`u_B=1_B dx/A`$，$`\ell_R(x)=(1-|x|^2/R^2)/2`$ 于盘内，$`L=X_B(\ell_R)-n/4`$。均匀概率盘的势为 $`-\log R+\ell_R`$，$`\int \ell_Rdu_B=1/4`$。用

```math
 X_B-1_Bdx=(X_B-n u_B)+d u_B
```

展开 (1)，盘内更换背景带来的位置相关项为 $`+dL`$。连续背景与自点删除无关，其余 $`d^2`$ 项只依赖点数。对给定外部及点数，真实条件律相对于 $`G_{R,n}`$ 的权为 $`e^{-\beta(Y+dL)}`$。参照律旋转不变，$`G_{R,n}(Y)=0`$。对归一因子用 Jensen，再对同点数的条件律混合用熵凸性，

```math
 0\le\mathcal H_R:=\operatorname{Ent}(P_B\mid Q_R)
 \le\beta\{\mathbb E[dG_{R,n}(L)]-\mathbb E(Y+dL)\}.
 \tag{14}
```

由 (13) 与 $`d=Z(1_B)`$、$`L=Z(1_B(\ell_R-1/4))`$，

```math
\begin{gathered}
\mathbb E(Y+dL)=\int\widehat K_R\,d\mu,\\[3pt]
K_R(u)=J_R(u)+\int_{x\in B,\,x+u\in B}(\ell_R(x)-1/4)\,dx .
\end{gathered}\tag{15}
```

两个核在零点都为零，故自点不贡献常数。附加卷积的傅里叶变换是两个圆盘测试的乘积。对 $`S=J,K`$ 都有

```math
\begin{gathered}
S_R(u)=R^2S_1(u/R),\quad
 \widehat S_R(k)=R^4\widehat S_1(Rk),\\[3pt]
|\widehat S_1(k)|\le C(1+|k|)^{-5/2}.
\end{gathered}\tag{16}
```

$`J`$ 的几何结论见 [BL 引理 6.4 (6.7)–(6.8)、附录 B.7](https://arxiv.org/pdf/2611.17174#page=38)。亦可写 $`J_1=1_{B_1}*\log^+|\cdot|-a(r)\log r`$，$`a(r)`$ 为移出圆盘的面积，$`a'(r)=\sqrt{4-r^2}`$ 于 $`0<r<2`$。第一项的 Laplacian 有界，第二项的 Laplacian 在零和二附近分别至多为 $`C(1+|\log r|)/r`$、$`C(2-r)^{-1/2}`$，无额外边界质量。用径向 Bessel 积分即得 (16)。卷积的两个因子各衰减至少 $`|k|^{-3/2}`$，这由盘指示的 Bessel 公式以及 $`\ell_1 1_{B_1}=\int_0^1 t1_{B_t}dt`$ 可见。

**两个核在实空间均非负。** 令 $`r=|u|`$，$`\rho=|x|`$，半径取一。

- $`0<r<1`$ 时，跨界被积函数 非负。固定 $`\rho`$，被移出的角度占比随 $`\rho`$ 增大，因为移出条件为 $`\cos\phi>(1-r^2-\rho^2)/(2r\rho)`$。$`\ell_1-1/4`$ 径向递减且整盘均值零，故移出部分的积分非正，保留部分非负。
- $`1\le r<2`$ 时，对完整圆盘用调和均值，$`J_1`$ 等于两盘交集上 $`\log(r/|x+u|)`$ 的积分。作镜像 $`x\mapsto-u-x`$，$`K_1`$ 等于交集上 $`\log(r/\rho)+1/4-\rho^2/2`$ 的积分。若 $`r\ge e^{1/4}`$ 则逐点非负。其余情形用 $`-\log\rho\ge(1-\rho^2)/2`$。沿与交集相交的射线，半径范围 $`[a,b]`$ 满足 $`b\le1`$、$`a^2\le r^2-1`$，后者由未截断两根乘积得到。按面积元 $`\rho\,d\rho`$ 计算的 $`\rho^2`$ 均值为 $`(a^2+b^2)/2\le r^2/2`$。该射线上被积函数的均值至少为 $`\log r+3/4-r^2/2\ge1-\sqrt e/2>0`$。
- $`r\ge2`$ 或 $`r=0`$ 时两核均为零。

特别地，$`J_1`$ 非零且实空间积分为正。此处不要求傅里叶变换非负。

## 5　先控制计数方差，再选出相对熵小的半径

### 5.1　半径的高斯平均

分别取 $`S=J,K`$，记 $`j_S(|k|)=\widehat S_1(k)`$ 和 $`I_S(R)=R^4\int j_S(R|k|)\,d\mu(k)`$。对每个 $`T\ge1`$，

```math
 \int_1^\infty e^{-R^2/T^2}\,\frac{I_S(R)}{R^3}\,dR\ge-C .
 \tag{17}
```

先切走 $`|k|>1`$。该部分的绝对值由 $`C\int_1^\infty R^{-3/2}dR\int_{|k|>1}|k|^{-5/2}d\mu`$ 控制。仅在低频补入 $`0<R<1`$，代价至多 $`C\mu(B_1)`$。固定 $`T`$ 后低频积分绝对收敛。由径向性将 $`R\,dR`$ 补成二维面积元除以 $`2\pi`$，高斯变换给

```math
 \int_0^\infty R e^{-R^2/T^2}j_S(R|k|)\,dR
 =\frac{T^2}{2}\int_{\mathbb R^2} S_1(u)e^{-T^2|k|^2|u|^2/4}\,du\ge0 .
 \tag{18}
```

这证明 (17)，且不要求 $`\mu`$ 径向。若在分离高频前就补到零，单位格质量界不足以保证绝对可积。

对 $`J`$，左侧 (17) 由 (11) 逐半径非正，而在 (18) 的 $`|k|\le1/T`$ 区间右侧至少为 $`cT^2`$。因此 $`0\ge cT^2\mu(B_{1/T})-C`$，从而

```math
 \mu(B_s)\le Cs^2\quad(0<s\le1),\qquad \mathbb E d^2\le C R^2\quad(R\ge1).
 \tag{19}
```

第二式用 $`|\widehat{1_B}|^2\le C\min(R^4,R|k|^{-3})`$。在 $`|k|\le1/R`$ 取第一项，其外倍增壳取第二项，逐壳贡献至多 $`CR^2 2^{-j}`$，高频用单位格界。这一步仍允许面积级方差。

### 5.2　任意固定逆温的中性盘引理

这里采用中性盘比较，将证明列出以说明没有整数幂限制。令 $`u_i=x_i/R`$，$`S_n=\sum_i|u_i|^2`$。忽略与位置无关的因子，$`G_{R,n}`$ 缩到单位盘后为

```math
\begin{gathered}
G_n(du)=Z_{\rm hard}^{-1}\,1_{\max |u_i|\le1}
 \prod_{i<j}|u_i-u_j|^\beta e^{-\beta n S_n/2}\,d^{2n}u,\\[3pt]
L=n/4-S_n/2 .
\end{gathered}\tag{20}
```

去掉指示函数的归一化律记为 $`G_n^0`$。对应外势 $`|u|^2`$ 及盘外为无穷的同一势具有相同平衡测度，即单位盘面积概率。二者均符合 [LS §2.1 的 (H1)–(H5)](https://arxiv.org/pdf/1502.02970#page=10)，包括下半连续性、支撑上常密度以及光滑边界的零指数。由[推论 1.1 (1.9)、(1.11)](https://arxiv.org/pdf/1502.02970#page=5)，两配分函数的对数中所有 $`n^2,n\log n,n`$ 项相消，含支撑面积项。因此

```math
 a_n=\operatorname{Ent}(G_n\mid G_n^0)
 =-\log G_n^0\{\max |u_i|\le1\}=o(n).
```

由齐次伸缩，$`b_n=\beta n/2`$，$`k_n=n+\beta n(n-1)/4`$，

```math
 G_n^0(e^{sS_n})=(1-s/b_n)^{-k_n},\qquad
 G_n^0(S_n)=n/2+2/\beta-1/2 .
```

中心化对数母函数在 $`|s|\le b_n/2`$ 内至多 $`C_\beta s^2`$，因 $`k_n/b_n^2=O_\beta(1)`$。两种符号的熵变分界给 $`|G_n(S_n)-G_n^0(S_n)|\le a_n/s+C_\beta s`$。取 $`s=\sqrt{1+a_n}`$，大 $`n`$ 时落在允许范围，故

```math
 |G_n(L)|=o_\beta(\sqrt n),\qquad
 \mathbb E|dG_{R,n}(L)|=o(R^2).
 \tag{21}
```

空盘取零。第二式利用任意 $`\varepsilon>0`$ 下的 $`|G_n(L)|^2\le\varepsilon^2 n+C_{\beta,\varepsilon}`$、$`\mathbb E n=A`$、(19) 和 Cauchy。特别地，点数 $`n`$ 与 $`d`$ 不需独立。

### 5.3　只用熵的下极限

将 (21) 代入 (14)，对 $`K`$ 应用 (17)，

```math
 0\le\int_1^\infty e^{-R^2/T^2}\frac{\mathcal H_R}{R^3}\,dR
 \le O_\beta(1)+o(\log T).
```

这是因为 $`\int_1^\infty e^{-R^2/T^2}dR/R=\log T+O(1)`$，而 (21) 第二项除以 $`R^2`$ 后趋零。在 $`[1,T]`$ 上高斯权至少为 $`e^{-1}`$，所以

```math
 \frac1{\log T}\int_1^T\frac{\mathcal H_R}{R^2}\,\frac{dR}{R}\longrightarrow0,\qquad
 \liminf_{R\to\infty}\frac{\mathcal H_R}{R^2}=0 .
 \tag{22}
```

如只需选择半径，可对 (14) 的非负右端作同样处理。它由计数混合和连续谱核积分组成。$`\mathcal H_R`$ 本身的可测性也可由将两律拉回单位盘后取可数生成分割的相对熵上确界得到。以下只沿 (22) 给出的一列确定半径取极限。

## 6　从小熵盘到整个过程

### 6.1　为什么不要求遍历性

令 $`\mathcal M_\beta`$ 为 (3) 的平稳单位强度极小态集。对面积一、密度一的宏观圆盘，LS 的标记经验场记录每个宏观位置及其附近按 $`\sqrt n`$ 放大的局部点配置。由 [LS 定理 1](https://arxiv.org/pdf/1502.02970#page=4)、§§2.7–2.8 和引理 3.2，有限速率纤维平稳且几乎处处强度一，速率为各纤维自由能超出最小值部分的积分。因此零速率要求几乎处处纤维属于 $`\mathcal M_\beta`$。常纤维律构成闭类，良速率零集紧，给出 $`\mathcal M_\beta`$ 的紧性。电能按配置能量取期望，比熵对有限混合仿射，故该集凸。

对任意有限列光滑非负紧支 $`f_j`$，令 $`F_j(X)=e^{-X(f_j)}`$，记

```math
 \mathcal V=\{(P'F_j)_j:P'\in\mathcal M_\beta\},\qquad
 U_{R,j}(X)=A^{-1}\int_B F_j(X_B-x)\,dx ,
```

其中 $`X_B-x`$ 表示把盘内点整体平移 $`-x`$。$`\mathcal V`$ 紧凸，零速率标记律的去标签测试向量属于 $`\mathcal V`$。

在 $`G_{R,n}`$ 下同时按 $`\lambda=\sqrt{n/A}`$ 伸缩坐标与盘，得到面积 $`n`$ 的中性盘，背景密度一。对数势的加法常数随固定点数归入归一化。该盘再按宏观面积一书写，外势为盘内 $`\pi|u|^2`$、盘外无穷，故可应用 LS 定理 1。令 $`\mathcal D_\lambda`$ 表示缩放。固定 $`\eta>0`$，良速率和闭集上界给出充分大 $`n`$ 时

```math
 G_{R,n}\{\operatorname{dist}(U_{\lambda R}(\mathcal D_\lambda X),\mathcal V)\ge\eta\}
 \le e^{-c_\eta n}.
 \tag{23}
```

这里是对空间平均的断言。缩放前后的差逐粒积分后至多 $`C_j(n/A)|\lambda-1|`$，因为 $`\int|f_j(\lambda z)-f_j(z)|dz\le C_j|\lambda-1|`$ 于 $`\lambda`$ 接近一时成立。于是点数带 $`\mathcal D=\{|n-A|\le A^{3/4}\}`$ 内差一致为 $`o(1)`$。

把点数带纳入坏事件 $`E_R=\mathcal D\cap\{\operatorname{dist}(U_R,\mathcal V)\ge2\eta\}`$。按点数混合后 $`Q_R(E_R)\le e^{-c'_\eta A}`$，二值熵收缩给

```math
 P(E_R)\le\frac{\mathcal H_R+\log2}{c'_\eta A}\longrightarrow0
 \tag{24}
```

于 (22) 的半径列。(19) 同时给 $`P(\mathcal D^c)\to0`$。测试有界且到凸集的距离为凸函数，所以 $`\operatorname{dist}(\mathbb E_P U_R,\mathcal V)\to0`$。平稳性给 $`\mathbb E_P U_{R,j}=P F_j+O_j(R^{-1})`$，误差只来自固定宽度的边带。令 $`\eta\to0`$，即得 $`(P F_j)_j\in\mathcal V`$。对可数决定律的 Laplace 测试族逐次取前若干项，由紧性和有限交性质得到同一极小态与 $`P`$ 的全部测试相同。这证明 (3)，没有把某一指定中心当成典型标签。

### 6.2　回到每个观察半径

[Huesmann–Leblé，2404.18588，第 4 页及 §1.4](https://arxiv.org/pdf/2404.18588#page=4) 指出 LS 极小态具有有限重整化电能，从而在固定正则尺度有相容的平稳电场满足有限二阶矩。由其[命题 4.8](https://arxiv.org/pdf/2404.18588#page=38)及[定义 4.3、引理 4.4](https://arxiv.org/pdf/2404.18588#page=36)，

```math
 \int_{|k|\le1}|k|^{-2}d\mu(k)<\infty,\qquad
 \sum_{j\ge0}2^{-2j}\operatorname{Var}X(B_{2^j})<\infty .
 \tag{25}
```

(19) 单独不足以给 (25)。此处使用的是已证极小性。

对有连续谱密度的流体，写 $`d\mu(k)=S(k)d^2k/(2\pi)^2`$，$`\overline S(q)`$ 为等半径圆上的角平均。则 (25) 要求

```math
 \int_0^1 \overline S(q)\,\frac{dq}{q}<\infty .
```

因此，哪怕 $`\overline S(q)`$ 趋于零，若在所有充分小的波数下仍有 $`\overline S(q)\ge c/\log(1/q)`$、$`c>0`$，也排除了该条件平衡。对只有计数数据的情形，若 $`\operatorname{Var}X(B_R)/R^2`$ 在所有充分大的倍增半径都不低于 $`c/\log R`$，同样违反 (25)。两条都是渐近检验，单个有限波数或有限视野无法作此判断。这里使用完整位置密度的静态结构因子，包含粒子自点，未扣除朗道轨道形状因子。

令 $`f(t)`$ 分别为 $`|\widehat{1_{B_1}}|^2,|\widehat J_1|,|\widehat K_1|`$ 的径向函数。三者均不超过 $`C(1+t)^{-5/2}`$，故

```math
 R^2f(R|k|)+\int_1^\infty s f(s|k|)\,ds
 \le C\begin{cases}|k|^{-2},&0<|k|\le1,\\ |k|^{-5/2},&|k|>1,\end{cases}
 \qquad R\ge1 .
```

右侧对 $`\mu`$ 可积，左侧第一项在各非零频率趋零。支配收敛与 Tonelli 给

```math
\begin{gathered}
M(R)=\operatorname{Var}X(B_R)+|\mathbb E Y|+|I_K(R)|,\\[3pt]
M(R)=o(R^2),\qquad \int_1^\infty M(R)\frac{dR}{R^3}<\infty .
\end{gathered}\tag{26}
```

代回 (14)、(21) 得 (4)。这一步避开了由对数平均直接推逐点极限的漏洞。即使在对数半径上有一致连续性，越来越稀疏的等高峰也能使平均趋零。

## 7　哪些温度可以判定唯一

**外部结果给出的高温结论。** [BL 定理 2(i)、命题 1.1](https://arxiv.org/pdf/2611.17174#page=3) 的量词不同。前者给出 $`0<\beta\le2`$ 全部平稳单位强度极小态的唯一性，后者对各逆温处理良好 DLR 态的极小性。BL [§6.1](https://arxiv.org/pdf/2611.17174#page=35) 的电能为 LS 规范的一半，正合 (3)。本文由 (3) 接定理 2(i)，并用其[命题 2.4](https://arxiv.org/pdf/2611.17174#page=13) 和 [Leblé 定理 0](https://arxiv.org/pdf/2410.04958#page=3) 取得中心极限的 DLR 存在性。这里从一开始便在定理 0 中选取式 (2) 的同一组非负光滑二进分片，满足该文 §2.1 的环带支撑和零至三阶导数界，不交换截断约定。由此在 (2) 的平稳单位强度类中，$`0<\beta\le2`$ 只有 $`\mathrm{Gin}_\beta`$。无须对未知过程另设良好性。BL [§7.4](https://arxiv.org/pdf/2611.17174#page=44) 用旋转平均相同及参照过程在平稳律中的极端性去掉旋转平均，单靠平移和旋转对称性无法得到这一点。

## 补充文献

以下三篇笔记出自 Jacob Damböck 的 *Large disk fluctuations of the two-dimensional Coulomb gas*，均采用版本 `33325dd3bd8f244466cfcf75e850c1982796b1cf`。

〔1〕A variational argument for arbitrary bulk centers，`uniqueness.md`。

〔2〕The unaveraged bulk limit minimizes free energy at all temperatures，`minimize.md`。

〔3〕Uniqueness for a right neighborhood of two，`unique-two.md`。
