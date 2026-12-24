# 第二十五组读书卡 | 环上的邻居

2026-12-24 UTC。[问题的起点](../journal/39-underneath.md)。目的是辨认在哪一步已经回到别人研究过的问题，换掉同步条件以后，又是哪一种没有跟着换过去的性质造成差别。

**Martin、Odlyzko 与 Wolfram**，[Algebraic Properties of Cellular Automata](https://doi.org/10.1007/BF01223745)，1984，[作者网站重印本](https://www-users.cse.umn.edu/~odlyzko/doc/arch/cellular.automata.pdf)。读摘要、开头数页、§3A 开头至式 (3.3)、3B 的第一个引理及其证明、定理 3.3、3.4 的陈述及后一条证明结尾。这里第 90 号是将左邻和右邻相加，看奇偶，单个起点会出现二项系数模二的花纹。有限环可以在特征多项式里按绕回的关系化简。原作关于哪些状态可到达、在到达循环以前可以走多少步的结论，比这里需要的深得多。我们的相邻两格含自己，放在两倍周长的环上交错占点，便可同这种演化比较。**不能**直接借相同周长的第 90 号的消失步数。

**Carmona-Pírez 等**，[Finding ground states of a square Newman-Moore lattice with sides equal to a Mersenne number using the Rule 60 cellular automaton](https://arxiv.org/abs/2407.19898v2)。读摘要、引言、§2 定义、引理 2.1 至 2.3、随后二项式论证的开头、§3 的边界定义和引理 3.2 的陈述。其式 (2) 正是本书共用天空而有通知时的一层变换。任一环上第一步以后必有偶数个占位。环上边界数可由比特翻转或沿环绕一圈来数。此文的主要问题是特殊周长下的周期轨迹与自旋模型基态。本书只借用最简单的演化规则。文中 [6] 等被引论文，除本卡单列者外，属间接了解。

**Sfairopoulos 等**，[Cellular automata in d dimensions and ground states of spin models in (d+1) dimensions](https://arxiv.org/abs/2309.08059v4)。读摘要、式 (4)、(5) 及附近关于三角模型和它的高维推广的段落。第 60 号的叫法有独立核对。少一维的演化在多一维的静态图上留下约束，边界很重要。这有助于说明为何本书里一张标出**终于在哪里有过成功**的剖面图，可以恰好画出逐步更新的过程。没有从自旋系统推断真的文明也有相同规律。

**Fatès**，[Asynchronism Induces Second Order Phase Transitions in Elementary Cellular Automata](https://arxiv.org/abs/nlin/0703044v2)，读摘要、引言后半、§2.1 的开头与关于有限尺寸和亚稳态的讨论段落。改变同步更新的概率可能定性地改变观察结果，文章用数值方法讨论某些规则下的普适类。有限系统可以落入吸收态，即使大的系统看起来仍有活动。自己的模型只在某些情况下会变为元胞自动机。下面一层是另一群地点，所有学生都一直在听。每一处都在第一天得到确定答案时立刻使用。没有再掷一枚是否执行更新的币。在这个模型里，单听任意一座学校的读数未必看得出同一层究竟怎样相联。

另读 **Vadali 与 Turner** [Equality of cycle lengths in one- and two-dimensional σ automata](https://arxiv.org/abs/2502.10898v2) 的 DataCite 摘要，检索预印本里关于边界的几行。书中环的计算未用文中的固定边界方法。这里的检索限于辨认具体先例。对环上恒等式不主张新颖性。[有限终止的构造](../journal/40-border.md)是按本书的等待条件自行推得，未能判明它在更广的随机系统中是否有先例。
