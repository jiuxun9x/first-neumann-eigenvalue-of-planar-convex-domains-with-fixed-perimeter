# 两个固定周长问题的文献核查

检索截至 2026 年 12 月 14 日。检索对象为公开可查的论文、预印本、作者与期刊页面、数学会议问题集、公开研究目录及代码档案。以下链接优先指向原文和定理所在页。

## 结论与核查边界

在本次查到的文献中，没有找到已覆盖下表任一完整命题的在先证明或反例。两个问题本身都有明确的历史出处。稿件可能的贡献在于一般凸域上的上界及取等分类。检索会遗漏未公开稿、尚未收录的工作和以不同表述出现的结果，因而不能证明优先权。本文献核查与证明正确性的审核分开进行。

| 核对项 | 谱问题 | 几何问题 |
| --- | --- | --- |
| 研究对象 | 有界非空平面凸开集的第一正 Neumann 特征值 | 有内点的平面凸体，质量均匀分布于面积 |
| 目标 | $P^2\mu_1\le16\pi^2$ | $P^2A/I\le108$，$I$ 关于面积质心 |
| 全部取等者 | 正方形和正三角形 | 正三角形 |
| 需要与已有工作区分的部分 | 对称性、宽度与边数均不受限 | 任意凸体、不限于具两条正交对称轴的凸体 |
| 本稿论证 | 第 2–7 节和附录 A–C，含计算机辅助验证 | 第 2 节，纯解析证明 |

## 谱问题的来源与进展

1. **定面积问题。** [Kornhauser 与 Stakgold（1952）](https://doi.org/10.1002/sapm195231145)提出了固定面积、单连通平面域的圆盘极大化问题，见[后续论文的历史回顾](https://www.numdam.org/item/AIHPC_2012__29_2_199_0.pdf#page=1)。[Szegő（1954）](https://doi.org/10.1512/iumj.1954.3.53017)解决这一情形。[Weinberger（1956）](https://doi.org/10.1512/iumj.1956.5.55021)给出高维定体积结果。固定面积的上界控制 $A\mu_1$。转到固定周长后多出 $P^2/A$，这个因子即使在矩形中也没有统一上界。
2. **2009 年的问题。** [Oberwolfach 会议报告第 405 页，第 2 节第 3 问](https://publications.mfo.de/bitstream/handle/mfo/3107/OWR_2009_06.pdf?isAllowed=y&sequence=1#page=51)将定周长问题和两种候选形状记在 Richard Laugesen 名下。前一问由 Iosif Polterovich 提出，涉及固定面积下两个特征值的几何平均。[Laugesen 与 Siudeja 的问题 9.2](https://arxiv.org/pdf/0907.1562#page=17)要求确定所有有界平面凸域中的极大者。[同文定理 3.1](https://arxiv.org/pdf/0907.1562#page=3)已经证明所有三角形的尖锐上界及等号。
3. **平行四边形。** [Raiko（2018），定理 2](https://arxiv.org/pdf/1810.07025#page=4)给出边长比和最小角满足一定关系时的上界。[Léna 与 Rohleder（2024），定理 3.7](https://arxiv.org/pdf/2305.11799#page=10)处理全部平行四边形，只有正方形取等。这两篇都将零特征值编号为 1。
4. **对称性及几何约束。** [Henrot、Lemenant 与 Lucardesi 的猜想 1.1、定理 1.2、引理 1.3 和推论 1.4](https://arxiv.org/pdf/2210.17225#page=2)给出完整猜想，对有两条对称轴的凸域证明上界及取等分类，两轴不必正交。他们还得到最小宽度 $w$ 给出的估计 $\mu_1\le\pi^2w^2/A^2$，故 $Pw\le4A$ 是充分条件。平行四边形和中心对称凸域的结果见[第 4 节命题 4.3 和注 4.5](https://arxiv.org/pdf/2210.17225#page=13)。[Bogosel、Henrot 与 Michetti，定理 2.6](https://arxiv.org/pdf/2402.04117#page=8)证明平面定周长问题的极大者存在，[图 3](https://arxiv.org/pdf/2402.04117#page=20)展示数值优化结果。
5. **相邻的新工作。** [Endo 与 Osting](https://arxiv.org/abs/2609.02784)研究定面积凸四边形。[Luo 与 Xie](https://arxiv.org/abs/2611.26729)研究固定面积且至多有给定边数的简单多边形。[Dai 与 Sun](https://arxiv.org/abs/2609.38953)的定周长结果针对三角形上前两个正特征值的调和平均。题名中出现上界反例的 [Ji 的论文](https://arxiv.org/abs/2611.27370)考察 Dirichlet 量 $\lambda_1 A^3/I$。这些预印本的目标泛函、几何约束或边界条件与本稿不同。

## Pólya 猜想的原文

- [Pólya（1955），第 114–115 页](https://www.e-periodica.ch/cntmng?bot=1&pid=com-001%3A1955%3A29%3A%3A12#page=4)讨论 Blaschke 结果给出的 $4I_1 I_2/A^4\le1/27$，其中 $I_1,I_2$ 是关于质心的两个主惯性矩。取协方差矩阵 $C$，有 $I_1I_2=A^2\det C$。这正是本文第 2.2 节的面积估计，所有三角形都取等。滑动顶点的方法可参看 [Campi、Colesanti 与 Gronchi，第 90–91 页](https://www.openstarts.units.it/items/ac389773-c662-480b-986a-f7e12e2a9494)。
- 已核读 [Pólya 的布达佩斯原刊，第 3–4 卷（1960/61），第 233–239 页](https://annalesm.elte.hu/annales03-04-1960-61/Annales_1960-61_T-III-IV.pdf#page=233)。第 233 页规定面积质心与单位面密度。第 234 页的 **Conjecture I** 对凸域提出 $AL^2/I\le108$，其中 $L=P$，并给出正三角形取等。原文未明确断言取等者唯一。本稿单独证明唯一性。第 237 页提及粗上界 192 并略去证明。原文定理 II 讨论固定边数时的 $I/A^2$ 极小化。
- [Gastaldello、Henrot 与 Lucardesi，期刊版第 582 页定理 5.1](https://journalofconvexanalysis.com/articles/jca31029/jca31029.pdf?v=2#page=20)证明具有两条相互垂直对称轴时的最大值为 96，所有菱形取等。稿件按期刊版排列作者。
- [AIM 专题会议报告第 5 页](https://aimath.org/pastworkshops/symmetrybreakingrep.pdf#page=5)记录了极大者的多边形归约和三角形子情形。本文在第 2 节用二阶变分排除五个及以上顶点，再处理四边形和非多边形取等的可能。

## 证明工具与检索方法

Reilly 的[定理 1](https://doi.org/10.1512/iumj.1977.26.26036)给出 Hessian 积分公式。[Klartag，第 2 节](https://arxiv.org/pdf/0705.0832#page=5)及 [Barthe 与 Klartag，命题 10](https://www.weizmann.ac.il/math/klartag/sites/math.klartag/files/uploads/64-1-31.pdf#page=6)给出 Neumann 方程与负阶 Sobolev 范数的相关方差估计。本文第 3.1 节把 $\nabla u$ 改为 $\nabla u+tX$ 后优化 $t$，得到额外的平方项。直径上界可见 [Kröger，定理 1 与注 1](https://doi.org/10.1090/S0002-9939-99-04804-2)。

检索使用普通网页索引、arXiv 题录与全文、Consensus 论文检索、期刊和作者主页、会议及开放问题资料、公开 AI 数学研究目录、GitHub 与 Zenodo。以早期论文和近期引用它们的论文交叉追踪，核对定理陈述、边界条件、特征值编号、比值方向和取等者。关键词组合包括以下几组。

- fixed perimeter, prescribed perimeter, convex planar domain, Neumann fundamental tone, first positive eigenvalue, second Neumann eigenvalue, square, equilateral triangle, Laugesen, Siudeja, Henrot, Lemenant, Lucardesi
- Pólya, moment of inertia, centroidal polar moment, moment d’inertie, Blaschke–Santaló diagram, equilateral triangle, rhombi, 108, 192, area perimeter squared
- solution, counterexample, conjecture, open problem, computer-assisted proof, spectral gap, convex body, mean-zero gradient, Neumann problem, Hessian estimate

筛选时分别回查了固定面积的谱极值、边界质量的惯性矩、Dirichlet 特征值比值和通常称作 Pólya 谱猜想的特征值计数问题。上表的几何命题采用面积质量与质心极惯性矩。
