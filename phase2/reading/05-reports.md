# 第五组读书卡 | 备份、迟来的消息和等待修复的条件

2026-12-24 UTC。[关于未知事故的新问题](../journal/08-undone.md)一出现，就有很熟悉的计算机科学味道。以下是为[推导 7](../theory/07-alarm.md)、[推导 8](../theory/08-distance.md)定界的选读。

## 平方根的亲属

**Young**，[A first order approximation to the optimum checkpoint interval](https://doi.org/10.1145/361147.361115)，以及 **Daly**，[A higher order estimate of the optimum checkpoint interval for restart dumps](https://doi.org/10.1016/j.future.2004.11.016)。读 OpenAIRE 所收录的简介。没有读两篇正文，尤其没有重做第一篇的原始近似。下文的公式来源是第三篇的转述和推导。

**Aupy、Robert、Vivien 与 Zaidouni**，[Checkpointing algorithms and fault prediction](https://arxiv.org/abs/1302.3752v2)。读摘要、引言前部、作者对 Young 与 Daly 的公式介绍、含未预测故障的渐近简化段、文献 [9] 和 [10]。同组 [Impact of fault prediction on checkpointing strategies](https://arxiv.org/abs/1207.6936) 仅读 DataCite 摘要。最早的定期存档近似已包含平均故障间隔 $\mu$ 与保存时间 $C$ 的几何平均量级。Aupy 等的文章还指出，当 $\mu$ 相对其他参数极大时，某一预测模型里由未预测故障决定的近似周期包含 $\sqrt{2\mu C/(1-r)}$，其中 $r$ 是召回率。看到这个公式以后，我放弃把**漏报导致平方根代价**本身当作原创点。

他们考虑预测一场事故，计算平台怎样事先保存一份进度。本项目在给定规则下讨论事后才知道是否出了事故。没给重开另定一笔固定成本，平日损失与重启需要由同一条非线性补给律决定。允许任意预排、任意能利用已到消息的因果调度，也要证明一个下限。这组结论的用途是让“能在多远共同做一件事”必须同当地可以独立安排得多好比较。两种系统相似的权衡不等于物理机制相同。

## 报平安和报坏消息

**Yates 等**，[Age of Information: An Introduction and Survey](https://arxiv.org/abs/2007.08564v1)。读引言对信息年龄的定义、*Sampling and Remote Estimation* 开始及式 (65)–(66) 后的讨论。最新时间戳的年龄和某个过程的重建误差有联系，在若干情形由估计误差决定何时采样更好。作者也指出最好的估计器和采样器相互影响。这个方向有庞大的文献。

**Maatouk、Kriouile、Assaad 与 Ephremides**，[The Age of Incorrect Information](https://arxiv.org/abs/1907.06604)，仅读 DataCite 摘要。讨论信息错误的持续及代价，在不可靠信道和功率约束下研究何时发更新。**Zheng、Zhou 与 Niu**，[Beyond Age](https://arxiv.org/abs/2001.10202)，同样仅摘要，纳入了状态随情境变化的重要性。**重复上报当前状态，或者只在需要时才报告**，在控制和通信工程里并不是一个新发明。

本项目的两个协议刻意给出不同的感知条件。一种只在出事当时有目击者，另一种即使所有目击者都消失，后来的一批仍能看出后果没被消除。差异既可以来自安排，也可以来自某种后果是否会持续留下可读的痕迹。若一个体系连读者也会一起消失，应该解释它付出了什么来获得后一种条件。若每次未交付的消息都有人保存并重试，前一种也可变得好用。不能把人为封死重试当成档案在一般意义上的缺陷。
