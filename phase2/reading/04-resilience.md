# 第四组读书卡 | 容易恢复有几种意思

2026-12-24 UTC。检索和阅读的先后很重要。本轮先有阈值和局部调时的想法，随后查相邻文献。初次看到“从未成功的一环”是在实现本轮的规则之后。

## 均匀地错开

**Degesys、Rose、Patel 与 Nagpal**，[DESYNC](https://doi.org/10.1109/IPSN.2007.4379660)，仅 OpenAIRE 摘要。无线节点把周期事件错开成均匀的轮转，可以分摊和避免冲突。**Buranapanichkit、Deligiannis 与 Andreopoulos**，[Convergence of Desynchronization Primitives in Wireless Sensor Networks](https://arxiv.org/abs/1411.2862v1)，读摘要以及 DESYNC 和 PCO-based Inhibitory Coupling 两小节开头。前者把自己的发送相位向前后两邻居的中点移动。后者在一段监听时间内根据前面邻居的发送来调整。单靠局部作用形成均匀错开的安排有工程先例。本文关心收敛次数，给出的假设与[本项目](../theory/03-calendar.md)所用“只有相邻两次充满才调整、根据共同存量安排自己的下一次”不同。我的模型中使接收和工作成为可能的那股存量也会反过来被日程影响。无线网络不是其物理验证。

## 变得稳健，变得易损

**Carlson 与 Doyle**，[Highly Optimized Tolerance](https://doi.org/10.1103/PhysRevLett.84.2529) 及[相关预印本](https://arxiv.org/abs/cond-mat/9812127)，仅读 OpenAIRE 所列两条摘要。针对一类扰动的效率与稳健，可以和面对另一类扰动时的强烈易损性共存。文中的设计、渗流模型、幂律都不是这里的前提。不把这一对直觉当作本书首创。

**Magnuszewski 等，2015**，[Resilience and Alternative Stable States of Tropical Forest Landscapes under Shifting Cultivation Regimes](https://doi.org/10.1371/journal.pone.0137497) · [PMC4584006](https://pmc.ncbi.nlm.nih.gov/articles/PMC4584006/)，JATS v1。读 Europe PMC 摘要、正文方法式 (4)、工程恢复时间定义、结果中两类恢复能力的关系和农业产出段落、讨论开头与模型局限段。作者把能承受多大损害仍会回来，同受小的标准扰动以后多久回来分开。在其动力学模型中，相同的前者可以有很不同的后者，最高生产也可能损及前者。这些是有实地参数依据的模型研究，论文明确提示其不宜直接作为具体管理操作的根据。经该文文献 40 间接核对 **Holling，1996**，*Engineering resilience versus ecological resilience*，收于 *Engineering Within Ecological Constraints*，31–44 页，[书的入口](https://doi.org/10.17226/4919)。本轮未读原章。

本项目的 $G-g_{\max}$ 是日程还能承受的一次间隔延长，$C$ 是从零能否启动的被动峰值。两者都不等于标准扰动后的恢复时间。尤其值得把“在数学上迟早会回来”和“有多少时间可以等它回来”另列一项。第一轮的[拥挤试验](../../results/crowding/README.md)已经给过这方面的警告。

## 如何把一件事做第二次

**Sootla、Mauroy 与 Goncalves**，[Shaping Pulses to Control Bistable Monotone Systems Using Koopman Operator](https://arxiv.org/abs/1605.06252)，仅 DataCite 摘要。以有限时长的干预改变双稳态系统最终去向和分析切换函数也有前例。本文只作为数学背景线索。**Rudan** 的 [RINGO 黑启动试验论文记录](https://hdl.handle.net/2117/356570)，只读 OpenAIRE 所列说明首尾。这里给一个工程上的直观参照，维持供电与断电后怎样才能依次恢复供电，是要分别设计和试验的能力。不依据该记录作“首次”或具体工程效果的判断。

对我有约束力的是，已有的恢复力研究、脉冲控制和非同步研究都能解释这些局部想法。需要在**相同机会的相对时间变化**与**谁有能力把另一件事重新做起来**的联系中检验我的外推。即使写出了一个原来没料到的循环，它也不能充当外星文明的样本。
