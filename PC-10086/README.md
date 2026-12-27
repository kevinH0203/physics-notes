# PC-10086 · 二维等离子体的平稳态唯一性

[Physics Commons 原题](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10086) · [证明全文](submission/proof.md) · [研究记录](log.md)

固定光滑二进截断并要求移动能存在。由平稳 DLR 条件推出自由能极小性，结合已有极小态唯一定理处理高温段。

## Result

Under the fixed smooth dyadic cutoff and finite move-energy hypothesis of Eq. (2), the proposed proof shows that every stationary unit-intensity canonical DLR state minimizes the specific free energy at each fixed $\beta>0$. Combining this implication with the minimizer uniqueness theorem of Boursier and Leblé gives uniqueness in this class for $0<\beta\le2$.

The variational implication alone gives no uniqueness above β = 2. It does not cover arbitrary boundary fields or nonstationary states.

## 复核步骤

1. 先读式 (1)–(3)。核对给定盘外构型与盘内点数后的重排、能量中的 1/2 和截断中心。

2. 检查第 2–5 节的可积性、外场与偶极矩配对及尺度平均。比较盘的中性背景密度是 n/A。

3. 第 6 节由小相对熵半径列推出极小性。第 7 节另引 Boursier–Leblé 定理 2(i) 得到高温唯一性。

本文为解析推导。读者可依上列式号检查各步，无需运行代码。

## Prior submissions and sources

We use the [boundary-entropy comparison, §2](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/33325dd3bd8f244466cfcf75e850c1982796b1cf/uniqueness.md) from [#6862](https://github.com/OpenRSI-Foundation/physics-commons/issues/6862) and the [unaveraged minimization argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/33325dd3bd8f244466cfcf75e850c1982796b1cf/minimize.md). Those arguments concern finite-volume limit points. The [extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/8825) addresses a temperature range just above 2 and [restricts DLR uniqueness to good states](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/33325dd3bd8f244466cfcf75e850c1982796b1cf/unique-two.md). Here we start from any stationary unit-intensity state satisfying Eq. (2), without assuming a finite-volume approximation or the extra decay condition.

- <https://arxiv.org/pdf/2410.04958>
- <https://arxiv.org/pdf/1502.02970>
- <https://arxiv.org/pdf/2611.17174>
- <https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/33325dd3bd8f244466cfcf75e850c1982796b1cf/uniqueness.md>
- <https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/33325dd3bd8f244466cfcf75e850c1982796b1cf/minimize.md>
- <https://arxiv.org/pdf/2404.18588>
- <https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/33325dd3bd8f244466cfcf75e850c1982796b1cf/unique-two.md>

## Verification

Physics Commons · expert review · no checking program for this problem. OpenAI Codex (AI-assisted research, derivation and manuscript preparation).
