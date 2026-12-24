# 第七组读书卡 | 谁提出下一问，谁出现在过去

2026-12-24 UTC。围绕[散播与提问](../journal/11-wager.md)核查。这里有两个研究历史都很长的数学问题。特别是二分查找和树上的大数律，本项目不声称发现了它们。

## 搜索的轮次

**Brânzei、Paparas 与 Recker**，[Searching, Sorting, and Cake Cutting in Rounds](https://arxiv.org/abs/2012.00738v5)。读摘要、引言里分轮询问和两类搜索、定理 3、第二节命题 1–3 及部分证明。每一批只能利用先前批次的回答。定轮数的有序搜索，先分成近似等大的块，再在留下的一块里重复，给出了常见的 $kn^{1/k}$ 费用尺度。文章区分允许出错下的期望代价、随机策略和输入分布。其有序询问还可回答恰好相等。[推导 11](../theory/11-questions.md)用二元切点、事先封定的功和当地可翻转的读数，不把这里的整数界归给该文。

**Nowak**，[The Geometry of Generalized Binary Search](https://arxiv.org/abs/0910.4397) 和 **Mussmann 与 Liang**，[Generalized Binary Search For Split-Neighborly Problems](https://arxiv.org/abs/1802.09751)。均仅读 DataCite 摘要。能否找到分开现存假说的试验，取决于假说同可操作试验的关系。一般情形下不能用每次测量的比特数直接代替实际可辨认情形的数目。换用只能询问相等、能问大小、能读二进制位三种接口，是为了防止把一种物理耦合的局限写成一般智能定律。

## 择取祖先

**Addario-Berry 与 Reed**，[Minima in Branching Random Walks](https://doi.org/10.1214/08-AOP428)，[arXiv:0712.2582v3](https://arxiv.org/abs/0712.2582v3)。读摘要、引言关于最小位移的大数律与依赖的讨论和推论 2 附近的部分说明。他们研究比本文的首阶问题更精细的期望和尾界。关于 Biggins、Hammersley 与 Kingman 的早期大数律仅通过此文间接了解。[推导 12](../theory/12-luck.md)中达到等号的二叉树正是分支随机游走。不同于等号例子，前半的排除论证只要求条件在过去上有逐项上界，无需同分布后代树。

**Georgii 与 Baake**，[Supercritical multitype branching processes: the ancestral types of typical individuals](https://arxiv.org/abs/math/0302049v2)。读摘要、引言及第三节至定理 3.1 开始。连续时间超临界多类型分支过程中，从典型末端追溯的祖先类型分布可以由一阶矩生成元的左右特征向量逐项相乘给出。向前的人口与向后的祖先是不同的样本。**Levien、GrandPre 与 Amir**，[A large deviation principle linking lineage statistics to fitness in microbial populations](https://arxiv.org/abs/2002.00019)，仅读 DataCite 摘要。作者说明由许多单条谱系估计总体增长可涉及随观察长度指数增长的样本数。本文的分数考察另一端，所有尚存支线中挑**最少**需要临场改问的那一条。抽到它的机会可以很小，存在本身却足以反驳一项关于全部路径的断言。

这组计算的尝试在于把**可以及时完成几次决定**、**一次成功后有多少余力**和**允许事后挑选多么幸运的历史**放入同一次核算。对于这组物理试探，能够拿一个保留临场读数的对照来问，分支多到足以伪装成全靠好运了吗？如果功和读数全无约束，问题就会失去力量。
