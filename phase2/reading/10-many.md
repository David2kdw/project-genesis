# 第十组读书卡 | 很多支线为什么仍然不够

2026-12-24 UTC。第一轮的[共同错误](../../research/journal/03-shared.md)和[多试几回](../../research/journal/25-traffic.md)在这里重逢。一个极懂得分配的历史，能不能连后来应当做什么也早早定下来？

## 以什么量衡量会增长的东西

- J. L. Kelly Jr.，*A New Interpretation of Information Rate*，Bell System Technical Journal **35**(4)，917–926，1956。**间接**。此轮 OpenAIRE 题名查询超时，书目信息由下文 Moffett 与 Eckford 的文献 [2] 和 Rivoire 与 Leibler 的 [35] 交叉核对。没有声称读过原文。[Kelly 的赛马算式](../theory/15-skies.md)由后者的第四节了解，只有一种状态中奖时，按概率分，最优对数增长率相对于预知胜者的情形少掉状态熵。这个结果和作者提出年代都很清楚。
- Rivoire 与 Leibler，[The Value of Information for Populations in Varying Environments](https://arxiv.org/abs/1010.5092v1)。继[第一组](01-inheritance.md)之后，重读式 (10)–(11)、(16)、(17)–(20) 周围的讨论和书目 [35]、[53]。长期典型增长、给定一串环境后的条件均值和服从不同环境的实现要分开。他们引用的 Tanny，*On multitype branching processes in a random environment*，Advances in Applied Probability **13**，464–497，1981，我只间接了解。本文单类型、给定天气后二项分支，直接用二阶矩足够。
- Moffett 与 Eckford，[Kelly Bets and Single-Letter Codes](https://arxiv.org/abs/2104.14277v2)。DataCite 摘要、预印本引言谈几何增长、分散风险、通信和率失真的部分、投资游戏开头和文献 [2]。生物信息处理和编码的联系有很专门的工作，不能把宏观增长同可传递的指令数直接等同。本篇的得分只论**现实中真正用上的做法**能否预定或猜中。知道一段应答程序和能预告它会做什么可以相差极远。
- Busseti、Ryu 与 Boyd，[Risk-Constrained Kelly Gambling](https://arxiv.org/abs/1603.06183v1)。本轮看第一轮[摘记](../../literature/notes/engines.md)并重查引言开头。投资遭受回撤的风险与最大化长期对数增长有专门的区分。这里只作为对照。我们还要问会不会因为没有任何一处成功，彻底失去再分配的能力。

## 让所有投法与同一份标准相比

- Karatzas 与 Kardaras，[The Numéraire Portfolio in Semimartingale Financial Models](https://arxiv.org/abs/0803.1877v1)。DataCite 摘要、引言对比率和对数最优的讨论、§2.1 定义 2.1 和紧接的历史说明。若某一参照组合使其他策略相对于它的财富过程都是超鞅，便可以给许多策略一起下界限。文中还说明更早作者对鞅和超鞅的不同要求。本项目[式 (68)](../theory/15-skies.md)是有限天气、有限组合下的初等论证，使用的是这个古老的思想。没有用到一般半鞅存在定理。
- Cuchiero、Schachermayer 与 Wong，[Cover’s universal portfolio, stochastic portfolio theory and the numeraire portfolio](https://arxiv.org/abs/1611.09631)。只读 DataCite 摘要。可事后挑选的固定组合与一个无须事先知道序列的投资方案，在长期表现上有重要联系。这里沿着完整族谱事后挑一支，与事后在固定投资规则中挑一种不同。还要区分规则数是固定的、随时长次指数增长的、还是可以在每一步任意另编。
- Hou，[Lower deviations for the maximum of a branching random walk in a random environment in time](https://arxiv.org/abs/2611.34031)。仅 DataCite 预印本摘要。讨论时间环境、给定与平均掉环境的不同偏差，摘要中明确每个节点至少有一个后继。本项目允许中断，且上界可任意根据旧史改换部署。这里只记相关问题，并未验证该文的证明。普通分支随机游走及祖先的抽样另见[第七组](07-decisions.md)。

这组工作的启发用在三个地方。用对数增长率衡量长期净余量。先用同一份最有利的分配给整片天空定一种比较的标准。最后承认最大化这个增长率、让一条长路径符合一份事先写定的安排、在有限日期之前有高概率至少留下一个后继各自有不同的答案。本轮将启动时刻、试探能力的价格和预先限制实际行为的余地放在一起计算，没有把任何一个单独原理当作外星文明的观测发现。
