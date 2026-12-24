# 第十七组读书卡 | 是谁算了那笔账

2026-12-24 UTC。[札记 24](../journal/24-multitude.md)里的绳索问题有两个很直接的数学近邻。

- Krishnamachari，[Finite Block Length Rate-Distortion Theory for the Bernoulli Source with Hamming Distortion](https://arxiv.org/abs/2602.24243v2)，DataCite 摘要、预印本图 3 及随后历史注记，另查读式 (20)–(22) 附近片段。二元独立同分布信源与汉明失真有标准的率失真界。允许 $b$ 次任意的二选一询问时，想让尽量多的丝分别使对劲，便遇上这个老问题。Shannon 1959 的 *Coding Theorems for a Discrete Source with a Fidelity Criterion* 是经上述预印本间接得知，未读原文。Hoeffding 的 [Probability Inequalities for Sums of Bounded Random Variables](https://doi.org/10.1080/01621459.1963.10500830) 仅读 OpenAIRE 合并记录的摘要。本文会直接写出对独立随机正负号用指数函数放大的那一步。计数、信息界和随机符号和的估算都属已有手段。
- Plan 与 Vershynin，[One-bit compressed sensing by linear programming](https://arxiv.org/abs/1109.4299)，以及 Ai 等，[One-bit compressed sensing with non-Gaussian measurements](https://arxiv.org/abs/1208.6279)。仅 DataCite 摘要。一位的观测可以来自线性组合的符号，复原能力与稀疏性及测量的性质有关。河口之外的薄片重装时没有稀疏假定。更关心的是不必逐一复原也能做的事，尤其是在看过信号以后，连哪几处合为一体都可以改变时还存在什么限制。

此外还有一个比喻本身的先例。

- Hauser，[Morphological Computation – A Potential Solution for the Control Problem in Soft Robotics](https://doi.org/10.1142/9789813149137_0087) 和 Laschi 与 Mazzolai，[Lessons from Animals and Plants](https://doi.org/10.1109/MRA.2016.2582726)。均仅见 OpenAIRE 转录摘要，后者所示文字可能是导言选段。利用构形、材料和动态响应本身减轻控制上的困难，是明确的既有主张。若让同一框上面的丝在正式出力以前试一次，框本身就做完了加法。这项能力很值得另计成本。更换了能作的物理运算，关于最少几次信息交换的计算要跟着改。

## 会过期的一位

- Polyanskiy 与 Wu，[Strong data-processing inequalities for channels and Bayesian networks](https://arxiv.org/abs/1508.06025v4)，读预印本式 (16) 及前后、§6.2 定理 20 和注 5 的主要段落。对独立换向，式 (16) 的单根相对熵收缩系数正是 $(1-2p)^2$。若多根合在一起，任意相关的输入不能一般性地沿用这一个数。注 5 也指出用链式法则所能得的多位熵界。本文[推导 20](../theory/20-sails.md)只用无条件均匀独立的情形，给出基本推导。未查 Samorodnitsky 或该文 [AG76] 的原文。
- 查到 Wyner 与 Ziv [1973，第一篇](https://doi.org/10.1109/TIT.1973.1055107) 和 Wyner [第二篇](https://doi.org/10.1109/TIT.1973.1055108)的著录。OpenAIRE 在第一条没有摘要，第二条给出一段自称是第一篇的摘要，介绍二元对称信道的熵界。这两篇均未直接阅读，不按那份摘要的条目归属来引用。正文没有声称信息随独立噪声衰减是新结果。把“有多少部位能在知道今日风向以后分别正确行动”放到关心的结果上，是本轮设想的一个用处。
