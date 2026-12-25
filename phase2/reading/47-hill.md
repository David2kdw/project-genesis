# 第四十七组读书卡 | 让对方知道我的事

2026-12-25 UTC。[札记 89](../journal/89-boats.md) · [推导 88](../theory/88-beacons.md)

给山上的船两次试航，想到了开课以前能否看见邻居正在动手。把能看见开课同能看见**确实**开课拆开。用 OpenAIRE 查 assurance game、trust、coordination games、electronic mail game，DataCite 查 electronic mail game 与 coordination。下列为对照，最后两个是对这次解释尤其有用的警告。文献不是按定理穷尽搜索的，不主张优先权。

## 你知道这是一张随手给的签

Fredrik Jansson、Kimmo Eriksson，[Cooperation and Shared Beliefs about Trust in the Assurance Game](https://doi.org/10.1371/journal.pone.0144191)。2015。[PMC4671566](https://pmc.ncbi.nlm.nih.gov/articles/PMC4671566/)，读 JATS 摘要、引言与模型、两个实验的设计、主要表格、结果和讨论，未读补充数据、未重跑统计。两人各自选一种做法。稳妥一项给自己 100 瑞典克朗，另一项看对方选法，同时选择才有 150，否则 0。换匿名对手，结束前没有其他人的决定与结果的反馈，最后抽一局付钱。

- 实验一用问题给参与者分成两类，中位上的一些人另分。作者也指出，自己会不会合作、看见的别人更不更容易信人、知道别人怎样看自己，有些效应未必容易拆开。
- 实验二有 104 人。告诉参与者标签是任意分的，两种签都用，起初给哪张随机。尤其要读表 3 的 `ad:abc`。**自己也知道自己的签**，又知道对方听说了自己是“高”或“低”信任者，自己没有对方的标签。这两回选冒险一项的占比是 59%、25%。正文把差写作 31 个百分点，按表内的两个比例应约为 34 个百分点。没有原数据复核，此处只用原表各比例。另一种条件 `abc:ad`，知道对方的标签，对方不知道自己的。两种自己的标签下，对方签为“高”时合作比例都较高。
- 作者以递归的信任解释它，特意提出换掉信任这层含义是否仍有效。人如何理解这种标签、有无想顺应它的意思，不能当作由这组比例算出来的后验概率。在海岸上，先前那一位看不到自己造成的印象。光亮有实际来源，没法任意挑一句说。没有按这里的奖惩定门槛。

## 你有没有看到我看到的信号

Dominik Grafenhofer、Wolfgang Kuhle，[Observing Each Other’s Observations in the Electronic Mail Game](https://arxiv.org/abs/1501.00882v1)。读 v1 摘要、§1、§2、§3 的命题 2 到 6 及部分证明、§4，浏览附录，未逐式查证明。文中有些排字须小心。如 §2 的 $G_b$ 中双方都择 A 收 0，命题 2 的证明中却有 A 可保有 $M$ 一句。只须 A 得分非负而偏离得 $-L$，该处均衡论证就走得下去。没有引用其中各误差的具体界。

作者的两位先看各自的收信数，另有一条带误差的消息，可估计对方的收信数。对方依哪一种下判断也重要。精度够高时作者给出多种均衡，包含两人各自偏重不同信号的情形。这种逆转的**一般警告已有前例**。不可将知道得越多、越知道别人的事，直接换算成能一致行动得越好。山下没有无限的回执，也不在猜抽到了哪一个收益表。看见的是前一位已作的**行动**。先手所受影响由末端回来，于是同一次误报的机会会进入两道方向不同的不等式。

Ariel Rubinstein，*The Electronic Mail Game: Strategic Behavior Under “Almost Common Knowledge”*，1989，*American Economic Review* 79(3)，385–391。[书目信息见上文 v1 第 13 页](https://arxiv.org/pdf/1501.00882v1#page=13)。另查 OpenAlex 题名返回 429，未再取。此处是据上文及下列摘要间接了解原作论题，不把上文的对称变体当成原博弈。K. de Jaegher，[“Need to Know” Versus “Spread the Word”: Collective Action in the Multi-Player Electronic Mail Game](https://hdl.handle.net/10419/322777)，仅 OpenAIRE 摘要。多人可以有多种沟通联络办法，摘要区分要求特定联络网的均衡和许多不同网络都足够的均衡。需要另查能否转用到本书第一处不等回信的承诺方式。

## 不要先把责任交给第一位

- Rick K. Wilson、Carl M. Rhodes，[Leadership and Credibility in N-Person Coordination Games](https://doi.org/10.1177/0022002797041006003)。仅 OpenAIRE 摘要。四人实验，领导者类型不确定会降低其促成协调的作用。这里短账、长账混居，有条件地促成开课。两题都要问接收者由信号推得什么。
- Roberto Weber、Colin F. Camerer、Yuval Rottenstreich、Marc Knez，[The Illusion of Leadership: Misattribution of Cause in Coordination Games](https://doi.org/10.1287/orsc.12.5.582.10090)。仅 OpenAIRE 摘要。作者报告受试者会把与组大小有关的不同结果算在被指定讲话的一位身上。就海湾而言，第一位有实际改变后继行动的机会。但全体长账一律开时，也许头一位真留了，第二位照旧开。应该分别试第一位是否**曾使一套办法建立**，以及现在换掉第一位，别人还开不开。
