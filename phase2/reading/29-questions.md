# 第二十九组读书卡 | 旧事和新题都要挤在一起

2026-12-24 UTC。沿两条数学线索找。普通图里给定边数，怎样保得住最多的“至少有一对曾遇到过”的群？只记得谁和谁同时存在过，能排得出日子来吗？

## 先问第一句的反面

- J. W. Moon、L. Moser，[On a Problem of Turán](https://real.mtak.hu/201267/)，1962，283–286。由 OpenAIRE 条目定位，读匈牙利科学院图书馆公开扫描件的英文正文和摘要，俄文摘要未读。式 (7) 由三点团的计数下界四点团。第 285 页的式 (10) 已明确列出一般的相邻三阶团数关系，作者说可由同类论证得到。这里[用在补图上](../theory/39-requests.md)，底下那条递推就是这个式子。切勿将它写成本项目新得的图论界。
- Christian Reiher，[The Clique Density Theorem](https://arxiv.org/abs/1212.2454v2)，另有[刊本](https://doi.org/10.4007/annals.2016.184.3.1)。读预印本摘要，引言式 (1.1) 一带，第三节的命题 3.1 与证明开头，核对文末 [7]、[9]。引言区分 Moon 和 Moser 对一般情形的陈述和后来的证明。第三节有加权版本。密度在特定值时这条凸下界紧，夹在其间未必紧。N. G. Hadžiivanov、V. S. Nikiforov，*The Nordhaus-Stewart-Moon-Moser inequality*，Serdica 4 (1978) 344–350，MR543156，经此间接了解，未读原文。这里没有用一般情形的最优密度定理。

## 给一串无向的会面找出两头

- Yixin Cao，[Recognizing (Unit) Interval Graphs by Zigzag Graph Searches](https://arxiv.org/abs/2010.03354v1)。摘要，选读引言、第三节关于次序及共同邻居、定理 3.3 和推论 3.4 附近段落。连通的单位区间图，除了整个翻转和**闭邻居完全相同**的点互换，次序固定。有一处要留心，v1 第三节定义 umbrella ordering 的一行写作 if and only if。对 $u<v<w$，两端相交会迫使中间那段和两端都相交，反向推回去不对。三段长一，起点 0、0.7、1.4，就是个反例。这里仅用前一方向和下列另一本的陈述。
- Pavel Klavík、Jan Kratochvíl、Yota Otachi、Ignaz Rutter、Toshiki Saitoh、Maria Saumell、Tomáš Vyskočil，[Extending Partial Representations of Proper and Unit Interval Graphs](https://arxiv.org/abs/1207.6960v2)。DataCite 摘要，读第三节同邻居的定义，引理 3.1、3.2 及接下来的次序讨论。沿适当的全序，每个点连同它的邻居恰占一段。连通时上述自由度就是全部。Xiaotie Deng、Pavol Hell、Jing Huang，[Linear-time representation algorithms for proper circular-arc graphs and proper interval graphs](https://doi.org/10.1137/S0097539792269095)，经这两篇间接了解，未读原文。

[推导四十](../theory/40-traces.md)另给只用一批等长时间段的证明。本文借来的是判定次序的原理。隔了漫长的年月，一份关于工作真正用过哪些先后的记录，怎样与另一份关于谁曾一同在场的记录合用，什么样的联系值得先安排，能不能用当时多留一阵来替将来省时间，是这里要研究的问题。
