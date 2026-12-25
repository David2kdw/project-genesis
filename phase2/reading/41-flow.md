# 第四十一组读书卡 | 原来已有人替另一种问题算过这一条

2026-12-25 UTC。[札记 76](../journal/76-thin.md) · [推导 69](../theory/69-relief.md)。先有单一前任图上每条路能走多长的独立计数，继而用流量算一般情形，想起 Poljak。按矩阵幂、秩、同时行走、时变网络相关词查 OpenAIRE、DataCite，后者有几次超时。找到指名转述，**前例非常直接**。

- Svatopluk Poljak，[Maximum rank of powers of a matrix of a given pattern](https://doi.org/10.1090/S0002-9939-1989-0963575-5)，1989。OpenAIRE 摘要只说依靠一个可能有独立价值的组合结果。出版网站对自动代理有访问限制，没有取原文。卷页 106(4), 1137–1144 及具体定理内容由下篇文献 [10]、定理 1 **间接得知**。一个图上同时出发的 $p$ 步游走，相同步数不许到同一点，最多几条？取互不相交的圈和路，把总点数减去 $p$ 乘路数，取最大。这恰是我将要写到书里的一面。若原文已有其他静态结论，需一起比对。这里不主张新发现图论定理。
- Maximilien Gadouleau，[Maximum Rank and Periodic Rank of Finite Dynamical Systems](https://arxiv.org/abs/1512.01448v2)，读 v2 的摘要、引言、2.1、2.2 定理 2 和推论、上界证明开头，以及文献 [10]。未读全篇。也看了 OpenAIRE 上 [On the Rank and Periodic Rank of Finite Dynamical Systems](https://doi.org/10.37236/7017) 的摘要，题名有别，引述定理一概以 v2 为准。该文将组合量 $\alpha_p$ 同同步更新的有限动力系统的最大像集联系起来。若只要求所用箭头是给定图的子集，二元字母表亦可。若**非要每条都用**，至少三个符号时适用，二元已有反例。恰好用来提醒读者，一种为了让记忆尽可能丰富而设计的世界，与一种强迫后人记住尽可能多种旧关系的世界，有多大的不同。在我这里 $Q_p=\alpha_p$。第 (410) 式叙述的是已有结果。用“早先的记忆能保住多少”去问“后来要给多少重新学的机会”是此书的问法。
- Martin Groß、Jan-Philipp W. Kappmeier、Daniel R. Schmidt、Melanie Schmidt，[Approximating Earliest Arrival Flows in Arbitrary Networks](https://doi.org/10.1007/978-3-642-33090-2_48)。只读 OpenAIRE 摘要。作者说明多个汇的早到流并非一般存在。由这篇摘要间接知道 Gale、Minieka 等关于单汇的历史线索，未读那些论文。(405) 后的同时性不是要求一批货一旦抵达一位使用者便交付给它，再为另一年的使用者拼一批。**今年的成果明年还能帮人**，且在接力前的一层只要求数到多少总数，能给同一批路补齐前缀。这条区别也并不构成新颖性论证。

静态的割、整数流和环流用的是标准教材结论。原先想到的从交易途中倒推单一前任的叙述现在放在后面。先叙述整个图的结论，再用年年回来的一处机会演示罕见的借用可以导致多大的损失。
