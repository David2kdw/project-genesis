# 第四十八组读书卡 | 为何先查脚印，再查走法

2026-12-25 UTC。[读书卡 47](47-hill.md) · [推导 89](../theory/89-wake.md)

先在[海岸](../theory/88-beacons.md)上试只看上一批的日子。用 DataCite 查 voter model 与 synchronous、parallel，coordination 与 learning、equilibrium selection，用 OpenAIRE 查 adaptive learning coordination games。找的是两类相邻的旧问题。这一组全是数学与模型。

### 一直往前走的那一点

Luca Becchetti、Vincenzo Bonifaci、Emilio Cruciani、Francesco Pasquale，[On a Voter Model with Context-Dependent Opinion Adoption](https://arxiv.org/abs/2305.07377v2)。读 v2 摘要、§1 开头与 §1.1、§2 的模型、定理 2 与固定概率的证明提要，查附录 D 引理的说法，未读全篇或核时间界。这里一种常见的计法是每处挑一个邻居，按规定的机会接受对方的状态。可以所有地方同时更新，也可以只选一处。作者让接受的机会取决于两方的状态。其中无偏、会停留的一个情形，最后固定为 1 的机会跟最初的 1 在全图所占的度数份额相同。

本书那段只有两种做法的历史可以认出这是老问题。海岸只有一个**指定方向**的邻居，原文 §2 取对称邻接。故单给一个短证，不搬用别的图上的定理。想追的是，为何按各自的所得和观察改主意，竟能在一段条件里完全像抄了邻居，过了那一段，又会隔一位也能引人改变。没把这些东西都看成对某种主张的赞成者。

### 记得牢和改得动

Luca Dall’Asta，[Coordination problems on networks revisited: statics and dynamics](https://arxiv.org/abs/2106.02548v1)。读 v1 摘要、§II 与 §V.C 开头、§VI 末几段，查目录、引文线索。未核对统计物理推导、参数范围与数值相图。模型中一种选择会因邻居的选择变得更值得做。文章提出的问题正是，哪些均衡存在，与按一种办法一步步走，终于把自己带去了哪里，有什么关系。要将连锁反应、随机稳定、实际在有限日子能走到的地方分开。作者讨论有较强的初期记忆时可能陷在低效结果中的情形，末尾也讨论网络结构与计算近似的限制。§V.C 开头一种学习方式累积过去邻居的行动次数并加初值。我们用的是上一批的分条件计数，换一批旧的就不用了。最后留下的一张行事表，有一些格子甚至可能是更老的记录教会的。记录厚度和改主意的代价要分开。

Naoki Funai，[An Adaptive Learning Model in Coordination Games](https://doi.org/10.3390/g4040648)。仅 OpenAIRE 摘要。文中一种按以往报酬评估所选行动的修订法，在指定条件下几乎必然趋于纳什均衡。摘要也提到在某些游戏可能停到其他安排。我们的居民给每处原来两项选择的分数，许用事后知道的邻居行动学习，毋须真的收一次赔款。两种修订的保证不应混用。

Yangbo Song，[Social Learning with Coordination Motives](https://arxiv.org/abs/1509.02981)。仅 DataCite 摘要。分期的群体获取关于外界状况的信号，也有协调动机，还可以考虑有代价的观察。作者比较多种均衡与选择标准下，规模对学习的作用。这里没有另抽一个等大家一起认出的世界状态。**要认清的周围那一圈，自己也在改动下一圈将看到的东西。**

以上前例均未用作海岸实验的数值输入。把更新有时会绕圈、噪声可能让系统脱出旧处境说成这本书头一次想到的事，会夸大工作。可另行查算的是这一道水门给出的两种传递速度、同一份数量的旧事拆成大小两种册子时对下一种生活的约束。
