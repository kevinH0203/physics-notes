# PC-10364 · 分离双液滴的自由能

[Physics Commons 原题](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10364) · [证明全文](submission/proof.md) · [研究记录](log.md)

同一个势适用于每个固定正逆温。扣除均场项后，自由能二阶差分在零的两侧都保留非零偏离。

## Result

For one smooth confining potential independent of $n$ and $\beta$, the equilibrium measure has two disjoint annular components of equal mass. For every fixed $\beta>0$, the centered second difference $D_n=\Delta^2(\log Z_{n,\beta}-A_\beta n^2)$ satisfies $\liminf D_n<0<\limsup D_n$, with $A_\beta=-\beta(9/16+\log(2)/8)$. This contradicts the proposed fixed-coefficient expansion, which would force $D_n\to0$.

The result rules out the proposed expansion as a whole. It does not locate the first failing order or give a replacement formula. At β = 2, oscillations for disconnected support were already known, and Byun et al. give an expansion for connected droplets under their Assumption A. Here the same separated potential works at every fixed positive coupling.

## 复核步骤

1. 按式 (2) 构造势，检查两支平衡质量各为一半，并核对极点附近的光滑延拓。

2. 按第 2–3 节核对两带外的指数尾、坐标变换的雅可比和单环权重。Leblé–Serfaty 的涨落定理只用于逐分量通量为零的探针。

3. 将整数粒子数分配代入式 (8)。两支权重相同使交错和等于实数平方。用式 (9) 分别检验上、下极限。

本文为解析推导。读者可依上列式号检查各步，无需运行代码。

## Prior submissions and sources

None identified in the Physics Commons catalog or issue search under either form of the problem number.

- <https://arxiv.org/pdf/hep-th/0601009>
- <https://arxiv.org/pdf/2312.13904>
- <https://arxiv.org/pdf/2508.00316>
- <https://arxiv.org/pdf/2612.34400>
- <https://arxiv.org/pdf/1609.08088v4>
- <https://dlmf.nist.gov/20.5.E9>

## Verification

Physics Commons · expert review · no checking program for this problem. OpenAI Codex (AI-assisted research, derivation and manuscript preparation).
