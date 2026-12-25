# 第三十一组读书卡 | 两种东西同用一座钟

2026-12-25 UTC。围绕[第六十篇札记](../journal/60-different.md)查 DataCite 与 OpenAIRE。

## 重叠的周期

N. J. Fine、H. S. Wilf，[Uniqueness theorems for periodic functions](https://doi.org/10.1090/S0002-9939-1965-0174934-9)。只核了 OpenAIRE 作者、题名及 DOI。出版站点的 robots.txt 限制 AI 代理访问，没有取正文。Stuart A. Rankin，[Fine-Wilf graphs and the generalized Fine-Wilf theorem](https://arxiv.org/abs/0906.1780)，DataCite 摘要。对整数周期 $p,q$，在同一串字里重合的长度达到 $p+q-\gcd(p,q)$，两种周期强制出现最大公因数那一个周期。该摘要还交代与 Lyndon、Schutzenberger 工作的关系。原论文**实数周期的具体表述、证明和优先权未由原文核对**。下面把实数两周期的刚性及长度边界视作这一经典问题的内容处理，重给自足证明，不把它列为新定理。

## 只问距离够不够短

Anthony Bonato、Jeannette Janssen，[Infinite Random Geometric Graphs](https://arxiv.org/abs/0908.2590v1)，[期刊标识](https://doi.org/10.1007/s00026-011-0111-8)。读 v1 摘要、第二节推论 5 附近和第三节定理 6、引理 7 的条件及其充分性、定理 9 前后。相距小于某门槛才有机会相邻。文中用到保持距离按单位向下取整的映射 step-isometry。在直线上，把每一个坐标按同一格长拆成第几格，以及格内的余数。在保留整数部分的同时，给所有格子的余数作同一严格递增的满射变换，整数距离不会改变。这给[推导四十五](../theory/45-periods.md)的一种期限看不见的变形一个来历。这里只取这个充分方向。反射也能保距离，不能一般地要求映射永远保向。这里的图保留所有合条件的边。没有用文中随机删边得到同构类型的定理。

## 由图恢复几何

- Varsha Dani、Josep Díaz、Thomas P. Hayes、Cristopher Moore，[Reconstruction of Random Geometric Graphs: Breaking the Omega(r) distortion barrier](https://arxiv.org/abs/2107.14323)。仅 DataCite 摘要。从均匀撒在方形区域内的点的邻接矩阵，靠图距离和近处的共同邻居数估计距离。与[按相遇者的变化计时](../theory/44-clock.md)有相似处。
- Han Huang、Pakawut Jiradilok、Elchanan Mossel，[Reconstructing Riemannian Metrics From Random Geometric Graphs](https://arxiv.org/abs/2511.05434)。仅 DataCite 摘要。采样流形上点，依赖距离的概率决定连边，研究成对距离恢复。这里换成同一直线上有共同名字的两种硬性相遇条件，点没有已知概率律。

未作完备检索。这里的问题把日期、期限、间隔的分布和计量单位一起拿掉，以几种过期习惯共同留下的材料，何时仍能迫使所有解释用同一种相对计时法为目标。
