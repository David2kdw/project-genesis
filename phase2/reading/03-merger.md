# 第三组读书卡 | 为什么河流的数学会跟来

2026-12-24 UTC。[一日问题](../journal/03-day.md)已有模型，以下是向相邻文献追索，尤其是确认哪些想法有先例。这次是窄范围检索，不能证明不存在更近的已知结果。

## 两条路一旦合流

- **Rongfeng Sun**，[Convergence of Coalescing Nonsimple Random Walks to the Brownian Web](https://arxiv.org/abs/math/0501141)，仅 DataCite 摘要。由此回查更具体的泊松树。**Ferrari、Fontes 与 Wu**，[Two-dimensional Poisson Trees converge to the Brownian web](https://doi.org/10.1016/j.anihpb.2004.06.003) · [预印本](https://arxiv.org/abs/math/0304247)，仅 OpenAIRE 记录中的预印本摘要。同一份时空点过程能产生多条彼此相关、最终合流的随机路径。这是有悠久历史的研究。读这两篇的摘要没有核实证明，也没有把它们的缩放极限直接用于本项目。
- **Roy、Saha 与 Sarkar，2016**，[Hack's law in a drainage network model](https://doi.org/10.1214/15-AAP1134) · [arXiv:1501.01382v4](https://arxiv.org/abs/1501.01382v4)，读摘要、§1 模型及定理 1.2、§2 命题 2.3 及前面的转移概率、定理 1.4 证明之前使用宽度鞅的段落。他们在格点排水网络里向下一层最近的开放点汇水，逆向追一个点接到的水。汇水区域两侧边界的差有鞅性质，河道延伸超过 $n$ 层的概率有 $n^{-1/2}$ 尾。这里的长度、流域和对偶路径各有精确含义。作者另一个关于长度与面积的 $2/3$ 指数不要混进来。

合流、非负鞅、尺度的平方根、用吸收边界反射法并非我首创。[推导 1](../theory/01-lead.md)在一类可以逐站改变等待尺度、改变几何的泊松日程上直接估计合流，并与两种只能看边际的实验相比较。读到上述排水文章的命题时，那份推导的主干已写好。不能据此声称数学上的优先权。

## 哪些点来得及

**Khetrapal 与 Surya**，[Boundary Term Contribution to the Volume of a Small Causal Diamond](https://arxiv.org/abs/1212.0629v1)，读摘要、式 (2) 和式 (4) 周边。式 (4) 将平坦时空中两个相向光锥相交的体积化为正常数乘固有时长的时空维次幂。若把 $ct$ 当长度，代入两端时间差 $L/c+w$、空间差 $L$，再把时间坐标除回 $c$，和[推导 2](../theory/02-routes.md)中的等速椭球计算相同。沿途收到和回传都用同一种亚光速时，用欧氏路程也能有这个公式。这里没有研究弯曲时空，也没有从相对论推出任何文明的工程能力。

## 时间本来就能编码

**Aptel 与 Tchamkerten**，[Bits Through Queues With Feedback](https://arxiv.org/abs/1710.06190v1)，读摘要、开篇和 §2 的图 2 及模型。把消息编进一系列到达时间，从离开时间估计它。经此间接知道 Anantharam 与 Verdú 的 [Bits through queues](https://doi.org/10.1109/18.481773)。旧文原文未读。OpenAIRE 把旧文题名、多个 DOI 和一个明显不相干的描述并在同一条，舍弃该描述。

**Selen 等**，[The age of information in gossip networks](https://arxiv.org/abs/1310.7919) 和 **Kaswan 等**，[Age of Information in Gossip Networks](https://arxiv.org/abs/2312.16163)，均仅读 DataCite 摘要。信息是否够新、怎样更新更及时也已有专门文献。不要把“比特之外还有时间”说成新发现。

想问的细微差别在这里。在一个上下游都不能选择发送日期、也没有谁在译出起点消息的世界里，**仍然能有一段历史通过它省下的时间改变另一段历史可以做的事吗**？如果一切都无期限，迟早会做成，时间只会把事情提前。真正有争议的部分是多个各有期限的事情如何改动对方的期限。
