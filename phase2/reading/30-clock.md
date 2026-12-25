# 第三十组读书卡 | 既不知道日期，也不知道快慢

2026-12-25 UTC。查 DataCite、OpenAIRE 的公开条目，按下列范围回读。以下论文没有一篇作通读。涉及更新、寿命变换、矩问题的工具都已有相当长的历史。

## 远处一个指定时刻

Bojan Basrak、Marina Dajaković，[On renewal theory for cluster processes](https://arxiv.org/abs/2211.03749v2)。摘要、第二节中平稳版本的构造和定理 2.1、推论 3.7 的陈述。只需普通的独立同分布间隔，有限正均值，非格点。站在从一次更新起往后很远的地方看，有限窗口内的点列趋于平稳版本。平稳版本中包住观察点的那一段，抽到的机会与其长度成正比，再在它内部均匀落点。正是[下一篇推导](../theory/43-numbers.md)用的事实。为了能在同一条很长的记录上选多个相距越来越远的窗口，正文另用重新开始的时刻逐一论证。不直接把一个窗口的定理当成多个窗口独立的保证。没有采用论文研究的簇过程推广。

## 两种很早就在使用的变换

- Ludwig Baringhaus、Rudolf Grübel，[Nonparametric two-sample tests for increasing convex order](https://arxiv.org/abs/0902.1439v1)，[期刊 DOI](https://doi.org/10.3150/08-BEJ151)。读摘要、式 (1.2) 至 (1.5) 及相邻段。把寿命超过某个数的部分取期望，也就是从这个数开始，把生存函数积到无穷。精算里的 stop-loss transform。这里在平均间隔相同时用凸序比较，不作两样本显著性检验。
- Tommaso Lando、Sirio Legramanti，[Bootstrap-based tests for the total time on test and the excess wealth orders](https://arxiv.org/abs/2310.13339v2)。摘要、引言中两个变换的定义和第四节开头。若寿命分布为 $F$，均值 $\mu$，在 $p$ 分位点 $Q(p)$ 之前把生存函数积分，再除以 $\mu$，是归一的 total time on test 变换。**从那个分位点往后**积分再除以 $\mu$，则是它的补数，亦为归一的 excess wealth 变换。这里出现的 $G(Q(p))$ 正是后者，均值取 1。v2 的引言还把后一积分写成最大值的期望，按第一组显示公式应取超过分位点的**正差**的期望。本文按积分定义。例如固定 $Q=1$ 时，最大值的期望比正差的期望多 1。
- Bengt Klefsjö，*Some tests against aging based on the total time on test transform*，OpenAIRE 所收 Umeå 1980 报告元数据和摘要，标识 `oai:DiVA.org:umu-78993`。所示摘要特别提醒公式转写有误，未据之使用式子。Barlow 和 Campo（1975）经此间接了解。Richard D. Gill，[The Total Time on Test Plot and the Cumulative Total Time on Test Statistic for a Counting Process](https://doi.org/10.1214/aos/1176350062)，仅 OpenAIRE 摘要。关于取随机数目事件仍能适用一些大样本结论的条件。

以上是我认出 $G$ 所属的那族函数后补查的。在这里我关心，若时间和寿命根本不作为观察值，凭许多份别人不能分清先后的比例，为什么还可以遇到这两个变换。

## 认出来和算得准

Daniel Gerth、Bernd Hofmann、Christopher Hofmann、Stefan Kindermann，[The Hausdorff Moment Problem in the light of ill-posedness of type I](https://arxiv.org/abs/2104.06029v2)。摘要、引言相关段落、第二节勒让德多项式的记号及命题 5 起头。在单位区间上用矩恢复一个函数，在他们所讨论的空间中严重不适定。这里对概率分布用全部矩定律的初等唯一性，也用到把勒让德多项式移到单位区间上来找相同的一段矩。没有把他们在特定函数空间中的稳定性定理移用过来。

Jeannette Janssen、Mahya Ghandehari，[An optimization parameter for seriation of noisy data](https://arxiv.org/abs/1803.10354)，仅 DataCite 摘要。沿合适次序，越接近主对角线相似度不减的矩阵称 Robinson 相似矩阵。这里两场雪在几份清单里不分彼此，排对了也有这种性质。连同[区间图](29-questions.md)可见这一类恢复次序的问题和已有研究的关系。本文只用一种很严格的成段关系，不采用该文处理扰动的算法。
