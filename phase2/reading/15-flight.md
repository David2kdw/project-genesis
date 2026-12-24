# 第十五组读书卡 | 两只鸽子之间

2026-12-24 UTC。第十一章的一段地球插曲。这一轮重读项目[文献笔记](../../literature/notes/collective.md)、[数据处理和结论](../../results/flights/README.md)、[测量代码](../../experiments/paths.py)和[表](../../results/flights/measures.csv)。没有重新阅读本节涉及的原论文或向外取数。

Sasaki 与 Biro（2017）[原实验](https://doi.org/10.1038/ncomms15049)。先一只鸽子独飞一段，之后成对飞行，每隔一段换走较有经验的一只，上一段的新手成为下一段的老手。原作者考察效率变化及路线的相似性，另有固定配对与独飞对照。**两只鸽子的中点是本书用于讨论研究者如何造出一个主体的例子。** 不能把下列中点比较写成原作者的主张，更不能据此否定鸟群有协同活动。第一轮检查见第一轮笔记 SB17、V21、D24、BFK。

本轮只多算了一步。第一轮把两只的轨迹统一到一张时间表，含端点处理和投影。设起终点间直线距离为 $D$，两条路长为 $L(1+\delta)$ 和 $L(1-\delta)$，每条路的分数为直线距离除以路长，分数算术平均

$$
A=\frac{D}{L(1-\delta^2)}.
$$

所以两分数是 $A(1\pm\delta)$。沿路取两只位置的中点，做同样的计分，记为 $C$。$\delta^2,A,C$ 已在表里。中点胜过两者的条件为 $C>A$ 且 $(C-A)^2>A^2\delta^2$。按[复算脚本](../experiments/third.py)给输入各留千万分之一的相对误差，以下计数不变。这是在调表格打印精度，与测量误差、选样或动物之间的差异无关。

```text
python -m phase2.experiments.third

mean_m_cutoff,flights,higher_than_average,higher_than_both
250,329,329,151
all,409,399,172
```

主处理、接力组、双飞、可用记录。第一行用平均距离至多 250 米作进一步筛选，第二行不限这个距离。假设一段中两条路在横向来回偏离，恰好能互相抵消，取中点就会把弯去掉。它总不长于两条路长的平均，却未必比其中较短的一条短，也并非必定获得比两分数平均更好的分数。这里按**每次飞行**单算，许多次涉及同几只鸟，不能当作几百次独立试验。没有尝试用这个类比估计地外智能。

资料归属与改动说明同[第一轮](../../results/flights/README.md)。G. Valentini, T. Pavlic, S. I. Walker, S. C. Pratt, D. Biro & T. Sasaki, *Naïve individuals promote collective exploration in homing pigeons*, [Figshare v1](https://doi.org/10.6084/m9.figshare.14043362.v1)，以及先前核对清单用的 S. Banerjee, A. B. Kao & F. Francisco, *A tale of two birds*, [Figshare v1](https://doi.org/10.6084/m9.figshare.28950032.v1)。沿用两资料的 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可提供上面的衍生表。第一轮完成投影、截取、配对、聚合和筛选等，本轮对已有分数另作比较计数。
