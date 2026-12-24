# 第十四组读书卡 | 相隔很远的仪器怎样成为一群

2026-12-24 UTC · [猜想的来由](../journal/20-sky.md)。第二项是实际用于证明的定理。其余几项是模型前例及对照。

## 读数和大小

- Amit Singer，[Angular Synchronization by Eigenvectors and Semidefinite Programming](https://arxiv.org/abs/0905.3174v2)。读摘要及 §1 开头的无误差、误差积累和应用段。由两个角度之差复原各个角度，若无误差，连通就够。有一棵树就可以逐个相加，得到只差一个共同原点的读法。不连通的两边不能互相比。对测量误差敏感也直接写在原文里。我们的模型用有限个刻度和准确的同时采样，除去了这项很真实的麻烦。这里的读数推断及连通性判据都是已有原理。
- Béla Bollobás、Svante Janson 与 Oliver Riordan，[The phase transition in inhomogeneous random graphs](https://arxiv.org/abs/math/0504589v3)，读摘要、式 (2.17)、定理 3.1、3.6、3.9、例 4.1–4.3、定理 6.2 及相邻说明，未通读证明。给定少数几种点，各种点的比例有概率极限。按类型配对，以某个常数除以总点数为概率独立抽边。带权的分枝过程给出最大连通部分占比的极限，可用指数方程的最大非负解求出。在这里用的不可约情形，第二大部分占比趋零，改动少量边后大部分的占比也稳定。“少量”须相对于顶点总数趋零。原文条件比这里的有限种类广。**它没有直接给出本项目相邻两天的演化**，要证明为何可以按几种点分组、为何小群体的影响可以忽略、为何反复使用后仍有需要的条件。尤其不能把类型之间本来就不通的几张图一律当成一张不可约图。

## 图的连通也会改变图

- Gross 与 Blasius，[Adaptive Coevolutionary Networks](https://arxiv.org/abs/0709.1858)，仅 DataCite 摘要。网络和点的状态一起改变早有专门研究。Parshani、Buldyrev 与 Havlin，[Interdependent networks](https://arxiv.org/abs/1004.3989)，仅 DataCite 摘要。两个网络间的依赖引起级联失效，减弱依赖强度改变转变的性质。这里不照搬其临界点。
- Sun、Radicchi 与 Bianconi，[Triadic percolation on multilayer networks](https://arxiv.org/abs/2510.09341)，仅 DataCite 摘要。某些点调节其他点之间的作用，会让渗流过程本身有很丰富的动力学。在这里，下一次的图另行抽取，连通性通过**新的判断**影响哪些尝试会保留到下一次。旧图的某条路径提供实验材料，旧图本身也要消失。这个问题和研究调节关系的图有相通之处。

## 为什么允许不相容的设想

- Devezer、Nardin、Baumgaertner 与 Buzbas，[Scientific discovery in a model-centric framework](https://doi.org/10.1371/journal.pone.0216125)，Europe PMC 摘要。研究科学家策略、知识多样性、发现与留在真模型上的时间、可重复性的区别。这些目标并不必然一起实现。我们的仪器没有信念，也没有长久的隐藏读法可被后世发现。它有一个很短的实验期限。猜错可能影响以后是否还有做另一种判断的机会。
- Cantor 等，[Social network architecture and the tempo of cumulative cultural evolution](https://doi.org/10.1098/rspb.2020.3107)，Europe PMC 摘要。在模拟中结构化关系可能有助于重新组合却妨碍传播，也可能使产物更容易消失。Akçakır、Lang 与 Lamberson，[Copy or collaborate?](https://doi.org/10.1038/s44260-025-00058-8)，Europe PMC 摘要，指出在其模型中复制和合作的分量不同，最有利的网络可以不同。**“分散探索，集中利用”“多样性有时很重要”都谈不上新鲜**。我们试图更精确地说出，哪些时候每一条路都可取相同的成功率，却无法使整批行动同时符合一个可能的世界，还要让这对下一批仪器继续能比较读数。要为这样的权衡给出一段拥有起源和死亡的历史。
