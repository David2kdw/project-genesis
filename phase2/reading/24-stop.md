# 第二十四组读书卡 | 把最后一次错放在哪里

2026-12-24 UTC。为[换钟](../theory/26-front.md)补三处先例和界线。

## 是第一次察觉，还是第一次做错

**Moustakides**，[Multiple Optimality Properties of the Shewhart Test](https://arxiv.org/abs/1401.3408v1)，[期刊入口](https://doi.org/10.1080/07474946.2014.916927)。读预印本摘要、引言开头、§1.1 特别是 (1.4) 到 (1.6)、§2 的 (2.1) 到 (2.3) 及 §2.3 末尾。想让一次警报刚好落在改变刚发生的那几步里，和让平均延迟最短，原来就是两个问法。作者在修改过的 Shiryaev、Lorden、Pollak 准则下得到 Shewhart 的最优性，须留意给定此前没有误报和某些情形下事前随机化的位置。经典几篇原作仅透过这篇间接知道。这里的[式 (135)](../theory/27-retirement.md)保护的是变更**以后做的事**，在看见当天结果以前就已经输了或赢了。也没有发一次警报就不再行动的自由。不能直接搬一个最佳停时过来。

**Huang 与 Veeravalli**，[Finite-Horizon Quickest Change Detection Balancing Latency with False Alarm Probability](https://arxiv.org/abs/2511.12803)，仅读 DataCite 摘要。这里又有一个容易混的量。能以很大把握将检测迟到的日子控制在多少以内，在有限的一段时间里允许的误报概率有多大？我们即使允许预报员在预报第一次不对以后用无限的日子考虑要不要停止，也拿不掉**这一次**。

## 什么条件下错误总数可以有界

**Littlestone**，[Learning quickly when irrelevant attributes abound](https://doi.org/10.1007/BF00116827)，只读 OpenAIRE 记录中的摘要，论在线给出答案，接着观察正误，学习中犯错总数的界限，特别是许多不相干属性下的线性阈值算法。不据此判断减半算法最早由谁提出。

**Ahmadi、Blum 与 Yang**，[Fundamental Bounds on Online Strategic Classification](https://arxiv.org/abs/2302.12355v2)，读摘要及 §4.1.1 开头至例 4.2 第一种办法。作者回顾了很有名的减半法。每次彻底把错误的一半扔掉，始终有一位不会错的，就只会错对数次。本文按二为底自行数了一次。作者要说的恰好是落空的情形。星形图上，一位位专家都能让经过中央的同一个人选中不同的叶子。多数表决却可能让人停在中央。各专家假若自己主持局面可以全都判对。判错的合成判断不能把任何一位丢掉。假如这里的接收者也能用它的判断改变发出那两份东西的方式，得重新检查谁在何种意义下错了。

## 哪些地方还没有被波及

**Farjas 与 Roura**，[Cell size distribution in a random tessellation of space governed by the Kolmogorov–Johnson–Mehl–Avrami model](https://arxiv.org/abs/0810.2616v1)，[期刊入口](https://doi.org/10.1103/PhysRevB.78.144101)。读预印本摘要、引言中 Poisson–Voronoi 的来历、§II 式 (3) 及 (17) 附近。成核生长中，某一点未变的概率可以靠一块区域内不曾有过一次相关成核来算。这套物理和几何早已存在。本文取了一个非常简化的特例，同时出现、同速前进，在平面上。问两个地方各自最早何时遇上，算两个圆盘并集的空白概率，再比较两地相错的时间，算的是有多少回同一天发出来的东西，到了第三处能教会它一件事。未读 Kolmogorov 等最早几篇原作，也没有复现作者的晶粒大小估计。
