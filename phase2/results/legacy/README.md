# 两回天气

[第 29 篇推导](../../theory/29-later.md) · [计算](../../models/legacy.py)

```sh
python -m phase2.experiments.legacy --out runs/phase2/legacy
diff -r phase2/results/legacy runs/phase2/legacy -x README.md
python -m unittest phase2.tests.test_legacy
```

约 12 秒。无外部输入。概率与期望以整数及分数计算，落表时转浮点，十二位有效数字。小规模另作了逐个天气、干扰和符号枚举。

- [twice](twice.csv) 比较同一过程集中到第一处（one）与每隔 segment 天移往另一处（many），每处一对，合计 sites 对，每天恰有一对混用。逐日对过两种安排中两只旧钟、一新一旧、两只新钟的处数。built 表示旧用途自己值得造感官的有几处，informed 和 surprised 沿用[前一组的计分](../front/README.md)，是所有地方的和。later 是前者仅在值得时才造，later_blind 是后者遇第一次反常就造，各自留一个位置，后来者依式 (152) 在见过一次新答案后预计总共答对几次。没造时留一个均匀随机位置。这里新任务每地只做一次，不能把这两列当成旧用途的分数加进去。
- [clouds](clouds.csv) 旧用途混用期 $n$ 天，答案独立以 error 的概率反向，确知日程。correct 为式 (155) 按真位置加权，next_extra 为式 (156)。later 为用所存位置做一次新任务的正确概率。gross 为这 $n$ 天旧用途的累计预报收益，net_if_bought 扣四份造价，ceiling 是该用途若买，任何策略的净收益上界。干扰零时，选一处而放弃其余地方的票，做预报通常也有损失。这里所有行均按一定买来算。

两项用途下的强弱可以倒过来。以两对、每段十七天为例，两段分开时都还值得购入。集中获得的旧收益超过两段合计，给新用途留下的却少近半次成功。另一方面，总共只有十二天，分成两段以后，新用途也不一定能占到便宜。详细条件见推导。
