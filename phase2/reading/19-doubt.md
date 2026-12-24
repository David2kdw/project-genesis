# 第十九组读书卡 | 最想做的两件事

2026-12-24 UTC。写完[那两道题和两条断言](../theory/22-two.md)后，查什么时候会想到多问一下，有哪些前例能动摇“因为更没把握”这个说法。

## 只听最高的一声

- Botvinick、Braver、Barch、Carter 与 Cohen，[Conflict monitoring and cognitive control](https://doi.org/10.1037/0033-295X.108.3.624)，Europe PMC 摘要。处理信息时的冲突可以提醒系统需要动用控制。作者以两项建模研究来表达和考察这条假说。**“有几个不同的响应都很强，要查一查”已有很近的祖先。** 不把本项目的一位回声说成哪一处神经组织在做的事。
- Jiang 与 Gupta，[Minimum-Margin Active Learning](https://arxiv.org/abs/1906.00025v1)，读摘要、§2.1 中的设定和定义 1、§2.2 起始段和参考文献 [18]。最高与次高的分差小，优先去问标记。这是作者用来起步的做法，他们提出的办法要再取多套模型中最小的分差。原文指向 Scheffer、Decomain 与 Wrobel (2001)，该出处只间接读到。Bahri 等的[一组比较](https://arxiv.org/abs/2210.03822)，只读 DataCite 摘要，尝试打开的文件超过本地给单篇设的大小界限，未细看。我们的 $G$ 是分差为零这一位，实验里的打听只为做好眼前的事。多次以后保留下来的规矩，来自对整套动作的成败作选择，程序从没收到一批待挑出来请老师标注的练习。
- D’Amour 等，[Underspecification Presents Challenges for Credibility in Modern Machine Learning](https://arxiv.org/abs/2011.03395v2)，读摘要、引言两项主张、§2 定义部分、§5 两组图像压力测试的文字和表 1–2。原环境的测试把不同方案看成同样好，仍可能没有规定它们遇到某类变化会怎样。若只看原测试 50 个 ResNet-50 准确率的离散程度，再看像素化的图像，同样一批模型，表 1 所报标准差从 .001 到 .024。这里重要的是模型之间拉开距离。若一律变差同样多，未必有同一种解释。Geirhos 等，[Shortcut Learning in Deep Neural Networks](https://arxiv.org/abs/2004.07780)，仅读 DataCite 摘要。把眼前管用、越出旧题就不灵的窍门作为共同线索来研究。
- 本项目的区别在于把“旧时的一样”推到逐个行动都一样，接着对**一整类**做法用空间拼接证明限制，再让一项旧时用到过的本领与两项没有的本领合起来，强迫出现一个新题答案。没有声称最先提出“恰当的限制有助于迁移”，也没有让一颗行星独自发明比较第一第二的本事。

## 一定是没把握才问吗

- Desender、Boldt 与 Yeung，[Subjective Confidence Predicts Information Seeking in Decision Making](https://doi.org/10.1177/0956797617744771)，另 Desender 等[后续研究](https://doi.org/10.1523/JNEUROSCI.2620-18.2019)，均为 Europe PMC 摘要。前者在知觉题里配平准确率，以证据的强度、变动性拉开主观信心。信心较低的条件下，人更常取额外的证据。后者考察作第一次知觉判断后与信心有关的神经信号能否预测继续寻求证据。Van Marcke 与 Desender，[Context-dependent role of confidence in information-seeking](https://doi.org/10.1016/j.cognition.2025.106219)，同样只读摘要。前期经验怎样改变信心，会影响后期信心和一轮轮求证的关系。不能只按使用了几次打听来排“信心”。
- Carlebach 与 Yeung，[Flexible use of confidence to guide advice requests](https://doi.org/10.1016/j.cognition.2022.105264)，Europe PMC 摘要。在再看一遍证据与问一位虚拟顾问之间做选择。不知道顾问的可靠程度时，**自己有把握的时候更愿意问**，可以借自己的答案了解顾问质量。已给出可靠程度时，方向倒转。这里没有检验人会不会索性不问。我特别喜欢这个反例。老师今天还能教我什么，取决于还有没有值得拿它教的明天。它甚至可以先做一回学生。下面那片海里的白带，假若试一下的结果未必可信，事态也会改变。
- Mazor、Maimon-Mor、Charles 与 Fleming，[Paradoxical evidence weighting in confidence judgments for detection and discrimination](https://doi.org/10.3758/s13414-023-02710-8)，读 [JATS v1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10584752/) 摘要、开头蚂蚁的例子和图 1 说明、讨论部分与结论。判断哪一处更像有信号，同判断有没有信号，用到两处证据的方式可以不同。他们在辨别信心上看到支持所选一方的证据占便宜，也发现检测问题上相反方向的偏差。Boldt 等，[How disconfirmatory evidence shapes confidence in decision-making](https://doi.org/10.1038/s44271-025-00325-3)，读 [JATS v1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571896/) 摘要、颜色实验回归分析段和讨论的部分、限制和结论。再看九份资料，反而是同选择不合的颜色对报告信心的作用大。作者提出与类别边界有关的解释，特别提醒到其他感觉还要另做研究。Kozyra、O’Neill 与 Fleming，[Confidence Is Detection-Like in High-Dimensional Spaces](https://doi.org/10.1162/opmi.a.359)，Europe PMC 摘要。当当事人要考虑的候选比实验者以为的多，甚至可能在遵循贝叶斯计算时出现貌似只看支持证据的行为。

综上，外面的人很容易看见“分明少一位，为什么没问”，又把自己知道的考卷分布拿来批评水底的东西。本项目在写了那一幅双缝以前，整个海里都没有哪一份资料提过这件事。第一套规矩面对新题时的失败，可以随着它在旧题上愈加无懈可击而愈难改变。只要不把我的考卷偷放回它的历史，就很难拿这种失败嘲笑它不愿多想一下。
