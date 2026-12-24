# 第六组读书卡 | 一定得有几路在近处会合

2026-12-24 UTC。[札记 9](../journal/09-strangers.md)的模型落到了已有很多研究的一类元胞自动机上。以下为本次核对先例的边界。

- Damon Centola 与 Michael Macy，[Complex Contagions and the Weakness of Long Ties](https://doi.org/10.1086/521848)。仅读 OpenAIRE 收录的摘要。多路支持的需要会使桥的宽度变得重要，长边并非总有利于扩散。这里借的是**会合**的形象，未沿用社会认同动机。
- Clemens Jeger 与 Ahad N. Zehmakan，[Dynamic Monopolies in Reversible Bootstrap Percolation](https://arxiv.org/abs/1805.07392v1)。读摘要、引言部分、定义 1.3 和定理 2.1 及证明。另见期刊记录 [Dynamic monopolies in two-way bootstrap percolation](https://doi.org/10.1016/j.dam.2019.02.011)，未核对正式版内容。普通 $r$ 邻居自举渗流中，亮过就算亮。双向版本中，下轮亮当且仅当本轮至少有 $r$ 个邻居亮。在最小度至少为 $r$ 的二部图上，使后者终于全亮的初始点数至少是前者所需的两倍。一个半部在偶数轮及另一个半部在奇数轮的状态完全由前者的初态决定。这就是下文两段历史可以在同一个地方交替出现的骨架。原文重点为环面。本文有边界的方形不同，但早已有这个一般下界。
- Ahad N. Zehmakan，[Two Phase Transitions in Two-way Bootstrap Percolation](https://arxiv.org/abs/1809.10764v2)。读摘要、引言的规则、引理 1 及证明、分块放大和文末问题的部分文字，查附录 A.5 中的奇偶构造。作者研究随机初态在大环面上灭亡、共存和全占的不同范围。小超立方体的两个交替半部已经用来构造长存的初态，以及从较大尺度看生长。这里的 $2\times 2$ 斜对就是最简单的一例。本文另给一则只求无限格上定性结论的分块证明，不求更精细的概率界。
- A. E. Holroyd，[Sharp Metastability Threshold for Two-Dimensional Bootstrap Percolation](https://arxiv.org/abs/math/0206132)。仅读 DataCite 收录的摘要。在普通二邻居模型里，边长 $L$ 和小概率 $p$ 一起变，$p\log L$ 的临界常数为 $\pi^2/18$。这句话不能移到上面允许熄灭的模型，更不能直接移到有连续余效的系统。关于 Aizenman 与 Lebowitz 的早期结果仅间接得知。
- I. Kanter、M. Zigzag、A. Englert、F. Geissler 与 W. Kinzel，[Synchronization of unidirectional time delay chaotic networks and the greatest common divisor](https://arxiv.org/abs/1012.0990v2)，[期刊条目](https://doi.org/10.1209/0295-5075/93/60003)。读摘要、引言的条件和第二节例子的一部分。环路时长的最大公约数与子格分离也见于有时延的同步研究。作者讨论的弱混沌、同质单元等条件有自己的作用。只有图上的时序通路，没有任何理由就保证同步。

我把周期分解、周长计数、阈值扩散和几何阻挡都作已有思想处理。这里要专门试的是，若英雄式的单次传播一定太弱，整个场却能长期运作，能否算出在**从未有人成功过**与**已经有另一段历史占用同一地点**两种条件下，第一次出现新历史的成本差。这需要研究不够单独启动的微弱余效。下文的方场、等投放量对照、连续强度计算和对文明的引申由本项目推演，未作全球优先权判断。
