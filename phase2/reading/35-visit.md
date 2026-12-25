# 第三十五组读书卡 | 让能接应的人动起来

2026-12-25 UTC。[一条路](../journal/68-road.md)引出的检索。经 OpenAIRE、DataCite 检索 mobile facility、message ferry、data mule、dynamic vehicle routing 等。无一篇通读。算法、运筹学中，这类行动和当地服务早有十分直接的先例。

- Ryo Sugihara、Rajesh Gupta，[Data Mule Scheduling in Sensor Networks: Scheduling under Location and Time Constraints](https://escholarship.org/uc/item/69g3t3hg)，只读 OpenAIRE 报告摘要，CSE ID CS2007-0911。一个移动的收集者，路过固定地点可近距离接收数据。控制路线、速度和给谁多少通信时间，也就控制了某项任务可动手的时间段。若让船的去处改变工作的窗口，这点应当承认先例。
- Veeraruna Kavitha、Eitan Altman，[Analysis and design of message ferry routes in sensor networks using polling models](https://inria.hal.science/inria-00498266v1)，只读 OpenAIRE 摘要。借移动中继在传感器与基站之间传递，用轮询服务模型讨论路线。与我这里不同的关键是，若一件事的下一步要看上一步的结果，而且这项改问的本领恰装在船身上，**每轮**都要看船在何处。
- Yoad Zur、Michael Segal，[Improved solution to data gathering with mobile mule](https://arxiv.org/abs/1910.09011v1)，摘要、前两页关于传送和丢失的描述、§3.1 起头。传感器按树汇集，安排一位移动者去重新收取其中一处故障时受影响的材料，按欧氏旅行长度算代价。本文的两条限制来自信号到达的日期和可在同一片地方连续响应几次。不以路上走得最少为目标。
- Karmel S. Shehadeh，[Distributionally Robust Optimization Approaches for a Stochastic Mobile Facility Fleet Sizing, Routing, and Scheduling Problem](https://arxiv.org/abs/2009.10894)，以及 Michał Okulewicz、Jacek Mańdziuk，[Dynamic Vehicle Routing Problem: A Monte Carlo approach](https://arxiv.org/abs/2006.09996)，均仅 DataCite 摘要。一篇在需求有不确定性时同时谈设施数、路线、日程、成本，一篇考虑任务的地点可能在开始后才揭晓。这里先刻意给出所有地点，探知各地要什么的工作才刚开始。未由摘要比较各自算法。

另见[第七组](07-decisions.md)及[推导十一](../theory/11-questions.md)中的分批试探。三维里对距离倒数作球平均，用的是牛顿球壳定理的基本几何，在推导里重算一遍。这里没有调查移动服务选址与并行查询理论的一切交会，不作优先权判断。
