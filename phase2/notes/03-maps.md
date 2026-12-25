# 篇末注三　共同的知识

## 第九章　合不起来的星图

一条路相加就能校准两端，见 [Singer](https://arxiv.org/abs/0905.3174v2)，读过开头。大群的大小与少量添删边的稳定性，用了 [Bollobás、Janson 与 Riordan](https://arxiv.org/abs/math/0504589v3) 的非均匀随机图结果，读过有关定理、例子与相邻说明，未通读证明。[读书卡 14](../reading/14-instruments.md)列出节号。此处再加一天的成败怎样影响另一天的观测。钟的刻度与每道光的本来读数均独立均匀。把某一群的钟全拨快一格，把它们用到的光都照原数减一格，因而连观测的可能性也相同。

设有 $n$ 只钟，每对晚上可试的概率为 $4/n$。若今天最大一群占 $x$，余下各群都小，共用猜想时，下一天的占比在极限中是

$$
z=\big[x+(1-x)/8\big](1-e^{-4z})
$$

的最大非负解。只用它算一晚要先保证没有第二大群也占着可观的比例。见[推导 18](../theory/18-calibration.md)式 (88) 至 (91) 和[校准实验](../results/calibration/README.md)。若每条路至多能传固定几跳，把纸做得更大也会使有把握的新配合越来越少。纸上的一天，不能随意当成真实星系里的一天。

## 第十章　只有一天的同盟

[札记 21](../journal/21-gamble.md)记下失败的程序检查。只在头一天合拍的条件下看两岛相聚，隔日换办法和再留几天的命运才有了比较的机会。若要把样本合起来算，头一天合与不合的两批应按一比七加权。事先各取同样多的历史，为了让发生机会较小的那一批也看得清楚。见[推导 19](../theory/19-quarters.md)及[两岛实验](../results/islands/README.md)。永不重逢的变体保留了每一对在指定一天的机会，撤去了跨日独立性。其余日子里的规则也无法保证在任意有限星图里永远接得上。

## 第十一章　第三只鸽子

[Sasaki 与 Biro 的实验](https://doi.org/10.1038/ncomms15049)，第一轮读了正文文字与图说。[Valentini 等的分析](https://doi.org/10.7554/eLife.68653)，读摘要及讨论、对象与预处理选段。原文所报筛选数和本书的有差别。本书另定投影、起终点、缺失和间隔处理，见[第一轮笔记](../../literature/notes/collective.md)和[航迹分析](../../results/flights/README.md)。第二轮沿用已处理的双飞记录，增加胜过两者的计数，见[读书卡 15](../reading/15-flight.md)和[复算程序](../experiments/third.py)。

航迹资料来自 G. Valentini、T. Pavlic、S. I. Walker、S. C. Pratt、D. Biro 与 T. Sasaki，[Naïve individuals promote collective exploration in homing pigeons](https://doi.org/10.6084/m9.figshare.14043362.v1)。另用 S. Banerjee、A. B. Kao 与 F. Francisco，[A tale of two birds](https://doi.org/10.6084/m9.figshare.28950032.v1) 作清单核对。上述衍生计数依 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。书中改变风向等情形全是设想。

把出题者或开发者划进来会改变算作经验的部分，参见 François Chollet 的 [On the Measure of Intelligence](https://arxiv.org/abs/1911.01547v2)，读过有关选段，见[读书卡 12](../reading/12-definitions.md)。对河口另外还要问，沟挖得长究竟对谁好。有关行动者和自身意义的不同要求见[读书卡 8](../reading/08-agency.md)。
