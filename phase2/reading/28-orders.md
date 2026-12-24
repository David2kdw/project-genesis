# 第二十八组读书卡 | 会有几天的历史

2026-12-24 UTC。查 DataCite 和 OpenAIRE，部分回读 arXiv 正文。未作穷尽性检索。下面涉及偏序、随机图、短路和可靠性的数学有很长的前史。因关心的问题不一样，若只在同一个题名下检索，会漏掉另几家极接近的工作。

## 在某一批过去里写下零星的几句

- Luca Bombelli、Itai Seggev、Sam Watson，[A Computation of the Expected Number of Posts in a Finite Random Graph Order](https://arxiv.org/abs/0809.2258v2)。看摘要、引言若干段和所引文献条目。由一张随机图，按一个次序定向，补足传递性，得到随机图偏序。这样的随机生成过程也有人叫 transitive percolation。在偏序里，跟**所有**其他元素都能比出先后的一个叫 post。它和预先定几天令所有其他地方都同它们直接比较，有明显差别。Pu Gao、Arnav Kumar，[The dimension of sparse and co-sparse random graph orders](https://arxiv.org/abs/2504.19029v2)，读引言里有关定义和来源的几段。Barak 和 Erdős、Albert 和 Frieze 关于该模型的早期工作经此间接了解。均匀选偏序和这样得到偏序的性质差得很远。
- Noga Alon、Béla Bollobás、Graham Brightwell、Svante Janson，[Linear Extensions of a Random Partial Order](https://doi.org/10.1214/aoap/1177005202)，仅 OpenAIRE 摘要。固定选边概率时，相容的线性顺序数目的渐近分布。Bollobás、Brightwell，[The Structure of Random Graph Orders](https://doi.org/10.1137/S0895480194281215)，仅 OpenAIRE 所列摘要。讨论 post 的出现和用它把偏序拆开来估算不可比的对数、相容全序数的对数等。未据此引用具体常数。
- Klaus Simon、Davide Crippa、Fabian Collenberg，[On the distribution of the transitive closure in a random acyclic digraph](https://doi.org/10.1007/3-540-57273-2_69)，仅 OpenAIRE 摘要。明列第一点含自己的可达集大小的分布。用点数减去这个随机变量，正是[式 (195)](../theory/35-history.md)，后者另给了一步递推的推导。摘要还给出固定选边率时欠缺数的极限。
- Paul Horn、Malik Magdon-Ismail，[Spreading Processes and Large Components in Ordered, Directed Random Graphs](https://arxiv.org/abs/1209.2088v2)。读摘要、定理 1 及第二节证明中数路径、估期望等段。当 $p=(c+o(1))\ln n/n$，$c>0$ 为常数，从第一点能到的占比依概率趋于 $[1-1/c]_+$。他们在低于临界值时还给出可达数的幂次。逐个起点都这样看，从后段的点数折回求总和，就有式 (197) 的平方。无须借用“发生过文明的星球互相传消息”之类假设，顺序本身已有转折。
- Colin McDiarmid、David Penman、Vasileios Iliopoulos，[Linear Extensions and Comparable Pairs in Partial Orders](https://arxiv.org/abs/1603.02901v3)，读摘要、引言开头和命题 5 及证明。若至少有 $\delta$ 比例的对能比，$\delta$ 趋于 1，最大的相容全序数除以 $n!$ 再开 $n$ 次方，量级是 $\max(1-\delta,1/n)$。能比的比例已经很高、关于全序的信息仍然只占一小部分，这件事本身早有数学根据。这里还希望在工作量、对日子的平均信息和猜题成绩都相近时，对照哪种安排会使别的成绩差得很远。

## 写下谁赢了几次

Zoltán Király、Dömötör Pálvölgyi，[Acyclic orientations with degree constraints](https://arxiv.org/abs/1806.03426v1)。读 OpenAIRE 摘要、第二节定理 2 和证明。给各点入度下限，贪心地取下一个可以作源的点。作者也说明是已在流传的办法。各点得分精确给定的无环定向特别简单，拿掉满分的点就能反复读出所有结果。这里用它来给过去留下的信息量估价。若连**哪些人比过**也不知道，问题另当别论。

## 看几件东西就有把握

- Arnab Bhattacharyya、Elena Grigorescu、Kyomin Jung、Sofya Raskhodnikova、David P. Woodruff，[Transitive-Closure Spanners](https://arxiv.org/abs/0808.1787v1)，看摘要、定义 1.1、涉及有向直线及区间连乘的相关工作段落。加一些合乎原有先后的箭头，要求原先可达的每对都能在规定的步数内走到，用边越少越好。经此间接了解 Alon 和 Schieber 关于区间连乘的工作。给定全序再有意添加捷径，和各处只凭自己办事的需要使用一对日子，会有不同的代价。
- Sariel Har-Peled、Manor Mendel、Dániel Oláh，[Reliable Spanners for Metric Spaces](https://arxiv.org/abs/2007.08738v4)。读 OpenAIRE 摘要、引言选段和引理 3.2 及证明。**直接的下界先例。** 在所有不同点距离相同的度量里，允许知道网络后挑选受损点，若还想保持给定的可靠性和距离伸长至多 $h$，需要至少 $n^{1+1/h}$ 量级的边。删掉度数大的点，再数有限步内能达到多少点。与[研究时先想到的办法](../journal/51-hubs.md)同源，连幂次都一样。他们有对余下哪些点能完整服务的要求，并且还给出多种构造。这里只考察剩多少成对的先后能有证据，路必须按过去的日子向前。[推导三十六](../theory/36-days.md)给这组条件下的两侧界和步数可增长时的一项结果。不能把这里达到的边数当作对上述论文构造的改进。
- Arnold Filtser、Hung Le，[Locality-Sensitive Orderings and Applications to Reliable Spanners](https://arxiv.org/abs/2101.07428v3)。读 OpenAIRE 摘要、引言相关段落、引理 12 和第 5.2 节关于单调路的几行。线上的两步、距离不增加、$n\cdot O(\log^2 n+\nu^{-1}\log n\log\log n)$ 条边可行。关键条件之一是损失的点事前确定，不能先知道随机选出的线再挑着弄坏。Kevin Buchin、Sariel Har-Peled、Dániel Oláh，[Sometimes reliable spanners of almost linear size](https://doi.org/10.20382/jocg.v13i1a6)，仅 OpenAIRE 摘要，讨论另一批随机化的构造。

[没有名册的访问](../theory/37-search.md)只计算一种查询方式。双向搜索、相遇概率和计数方法都很常见。目前未逐一比对局部图查询和有序随机图上搜路的专门文献。以上是构造本书论据时查到的前例，不能据此认定其余各式都没有人先做过。
