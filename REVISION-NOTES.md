# 固定周长两条不等式的证明审核

2026 年 12 月 14 日。英文稿 44 页。以下行号指[交付的单文件 TeX](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex)。两条定理的陈述与本轮改写前逐字一致。

## 结论和范围

**定理 1.1** 对每个有界、非空的平面凸开集，$P^2\mu_1\le16\pi^2$，取等者恰为正方形和正三角形。证明用计算机辅助区间估计。归一化 $P=4\pi$、质心置零可以通过伸缩和平移实现。假定 $\mu_1\ge1$ 是为排除其他可能的极大者。光滑边界、多边形、给定对称性、有限边数及试函数的选型均未作为原域的附加条件。

**定理 1.2** 对所有有内点的平面凸体，$P^2 A\le108 I$，仅正三角形取等。第 2 节给出独立解析证明。$I$ 是关于面积质心的极惯性矩。两条命题及已有结果的区别详见[文献核查](LITERATURE.md)。

本轮未发现能推翻这两条陈述的反例或尚未处理的实质性证明缺口。谱定理的结论依赖附录 A–C 的计算、程序实现和附录 C.3 的浮点语义。全部数值阶段已通过本机复跑。独立人工审查、完整的第二套区间实现和形式化证明仍待完成。

## 加强的 Poincaré 不等式

第 3.1 节换用一个标量 Neumann 方程。光滑凸外逼近上取 $\Delta u=w-\overline w$、$\partial_nu=0$。边界曲率的符号控制 Hessian 平方积分。在原域上对 $\nabla u+tX$ 的两个分量使用 Poincaré 不等式。令 $Q=\mathbb E w^2$，$B=\mathbb E[X\cdot\nabla w]$，当 $\mathbb Ew=0$ 且 $\mathbb E\nabla w=0$ 时得到

$$
(-Q+tB)^2\le\mu_1^{-1}\mathbb E|\nabla w|^2(Q+2t^2).
$$

取 $t=-B/2$ 即得式 (3.1)。再取 $w=|X|^2-T$，其中 $T=I/A$。极坐标积分给出 $3M_4\ge4T^2$，与式 (3.1) 合用得到 $\mu_1T\le12/7$。由定理 1.2 得纯解析上界 $P^2\mu_1\le1296/7$。要把常数降到 $16\pi^2$，本稿继续使用扇区试函数和区间验证。

## 结构与推导的修改位置

保留第 1–7 节和附录 A–C 的证明顺序。原引言拆成问题陈述、1.1 的谱问题史、1.2 的矩问题史和 1.3 的证明思路。第 3.1 节原来的边界曲线、有向面积和弱迹论证已整体替换。新增附录 A.3 与 C.4，列出程序中原有的静态权重和系数。公式 (3.2) 改为所用的 Hessian 积分恒等式。其余已有编号公式和两条定理保留编号，原有 88 个标签全部保留。式 (6.1) 和 (6.2) 用同一方向符号，代数内容不变。

| 位置 | 最终稿 | 修改及核查 |
| --- | --- | --- |
| 标题、摘要、引言，定理 1.1、1.2 | [行 1–226](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1) | 由两种取等域的精确谱值引出问题，区分定面积和定周长、两轴和正交两轴。指出 Pólya 原文的取等例及本稿的唯一性论证。给出式 (1.1) 与极坐标积分的联系。 |
| 第 2.1–2.2 节，式 (2.1)–(2.4) | [行 227–319](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L227) | 补出退化线段的宽度积分、滑动顶点的适用范围与坐标三角形的协方差行列式。 |
| 第 2.3 节，式 (2.5)–(2.8) | [行 320–459](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L320) | 补出每条边两端的独立系数、旋转平均。五边形放宽到循环有序方向，列出三个相位和，排除错误的块次序。 |
| 第 2.4 节，定理 1.2 的等号 | [行 460–531](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L460) | 展开四边形的随机表示、均值和二阶矩。补出局部扰动的支撑、面积不变、上下边界间距与二阶变分。 |
| 第 3.1 节，式 (3.1)–(3.3) | [行 532–622](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L532) | 用上述标量方程代替原证明。写出光滑外逼近的构造、统一梯度界和薄层误差。在原域用最优 Poincaré 常数。 |
| 第 3.2–3.3 节，式 (3.4)–(3.8) | [行 623–766](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L623) | 补足截断 Bessel 函数的导数符号和级数方向，重算 33 个有理 Bernstein 系数。重新引入当前域的协方差，展开六、八次矩的校正。 |
| 第 4.1–4.2 节，引理 4.1 | [行 767–968](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L767) | 区分顶点片段与单调段。补出法向跳跃、混合偏导、删减往返的方向及各行比较所用的代价平移。 |
| 第 4.3–4.4 节，式 (4.7)–(4.12) | [行 969–1122](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L969) | 原交替次数与插入后的扇区数分别记号。说明新增峰谷的次序和法向选择，显式比较误差余量。逼近时沿用原域的积分界和极限端点范围。 |
| 第 5.1 节，式 (5.1)–(5.4) | [行 1123–1267](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1123) | 补出角度正则化与带符号换元、公共射线贡献的抵消、斜率零点和末端零测集。明确复系数三元组与实单项式的线性组合。 |
| 第 5.2–5.3 节，式 (5.5)–(5.9) | [行 1268–1452](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1268) | 区分单点最大值、网格下界和截断后等号。分别列出两种求和的插值扣减。插入峰须同时调整公共峰系数并先合并同角点的贡献。 |
| 第 5.4–5.5 节，式 (5.10)–(5.12) | [行 1453–1565](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1453) | 给出峰上的迹与法向导数、两种方向能量和一阶消失条件。零均值修正指未修改的模型场。 |
| 第 6.1–6.2 节，式 (6.1)–(6.12) | [行 1566–1813](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1566) | 交代公共迹与交错符号。展开缺区面积、极角导数、弧长与弦长之差、常角处的测度及两种割线斜率。 |
| 第 6.3–6.4 节，式 (6.13)–(6.16) | [行 1814–1925](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1814) | 补出单个扇区多项式延拓与均值分子。先在真实射线上代入改进割线界，再扩大取下确界的范围。 |
| 第 7 节，式 (7.1)–(7.5) 和定理 1.1 | [行 1926–2083](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1926) | 列出全部星号项候选权重，明确按第 7 节行号选附录 C.4 的参数列。区分整圈共用数据与逐盒固定的系数。按相同谷区间核算第 6 行，保留每臂扣减。 |
| 附录 A.1–A.3 | [行 2084–2257](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2084) | 补正一维统一插值误差的非负常数条件，列出实际网格的端点析取条件、闭环路径递推、整数容量和四种余角权重。 |
| 附录 B.1–B.3 | [行 2258–2535](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2258) | 展开两个模型的积分、半角对数与精确消失项、相位截断、Gram 矩阵误差和密度的带符号系数。区分斜率、长度、数组的舍入方向。 |
| 附录 C.1–C.4 | [行 2536–2863](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2536) | 写出积分换元、导数因子、角点相消的绝对误差、分母阈值与逐项传播界。列出九套公共数据，补零后共 387 项。 |
| 参考文献 | [行 2864–2953](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2864) | 按出版信息和原文定位核对早期问题、已证特例与有关工具。涉及近期预印本处明确标注 arXiv 编号。 |

## 对抗性审查中影响复算的细节

- **插值误差，[行 2113–2208](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2113)。** 在 $[a,b]$ 上从 $f''\le C$ 推出 $f\ge L-C(b-a)^2/8$ 还需要 $C\ge0$。例如 $f(x)=-x^2$、$C=-2$ 在 $[0,1]$ 的端点不满足这一写法。现从凹性先得 $f(x)\ge L(x)-C(x-a)(b-x)/2$，再使用非负上界。实际各表的 $C$ 均为正数。
- **插入峰，[行 1390–1452](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1390)。** 计算的关键是 $\min_v(\underline\Pi(v)+\underline p(v))$。将两个最小值分开会损失相关性。对原始数据重算，第二、三行在分开取最小时为 $-14326,-11904$，按同一角点合并时为 $35474,41720$，单位均为 $10^{-7}$。负值只说明较松估计不足以排除这两行。
- **端点与共享参数，[行 1984–2083](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L1984)、[行 2113–2208](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2113)。** 明确程序实际额外保留最高端为 1.944 的整条网格。收紧这一行的独立试验没有改变四个余角上界及两个低谷排除下界。第 7 节第 6 行的第 0、5 臂共用同一谷格，最低总和为 $0.0005$。扣去六次 $10^{-5}$ 后仍有 $0.00044$。这个余量属于试函数积分。
- **运算误差，[行 2390–2535](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2390)、[行 2616–2771](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex#L2616)。** 检查初始整数绝对值后再转换为有符号 64 位数组。二进制浮点部分逐根盒检查舍入模式和异常，角点求和按各项绝对值估算，允许正负抵消。运行依赖正确舍入、渐进下溢、逐线程保留异常标志、禁止浮点收缩和重结合。

## 审核与复跑记录

据维护者提供的模型信息，**GPT-6.3 Astra（Max）** 给出了原证明并完成审核。**OpenAI Codex 同样使用 GPT-6.3 Astra（Max）**，整理了论文，给出第 3.1 节的标量证明，修订并复跑了验证程序。发布版只更新论文首页的 AI 使用说明，摘要、正文、附录和程序均与审查定稿一致。

本轮共 18 位 AI 子代理参与，任务范围各异。写作前分三批独立审查原证明、外部文献、程序和新的标量论证。改写后换人审查几何段、谱段、区间实现和措辞。固定中间稿 R3 的文字必要性、指代精确性和编辑总体结论均为 FAIL，包含 16 组具体意见。修订后的 R4 由新读者通读，20 项指定表述复核全部通过，含前述 16 组和 4 项补充。该结果仅涉及指定的修改点。数学与程序另行核查。

### 末轮修订

最后一轮全文审查重算了第 3.2 节的有理数表，复核了两条定理的适用范围、极限和等号，并提出六项表述建议。第 1.3 节在式 (1.1) 前重申 $\mu_1\ge1$。第 4.1 节将混合偏导的计算限于 $x<R$，端点取连续极限。第 5.1 节区分复三元组及其分量。式 (6.1)、(6.2) 统一用 $n_\omega=e^{i\omega}$ 表示峰方向。第 6.2 节写出弦长与切向投影的积分关系。附录 C.3 列出了实际进入三角级数的自变量和半角公式。

该处需要区分 $\omega$ 与 $\delta$。前者可能超过 1.5。核对过程序，验证时只对 $\delta$ 及其不超过 1 的非负倍数调用正弦和余弦级数。较大的角度由 $n_\omega=(m+i\ell)e^{i\delta}/M$ 与有理半角公式重构。正文已同步。引言也补列了中心对称凸域的已知结果。

最后另有两位新审查者针对上述改动及相关程序和公式复核，未报告新的待修正问题。归档前对照了原稿与定稿的定理、公式和标签，检查了 44 页的排版缩略图，并将压缩包中的 TeX 解压后重新编译。两份 PDF 按版面提取的文字一致。

- 原始压缩包 SHA-256 为 `ef5ed35ff284d2e2b98e99e283e2fd14b26e4f0f37c005a5b1de3f780f4ee9c3`。本轮改写前 TeX 为 `41465b8bbea7770b3d9c4a944ed53b38a107333a66358ebbb2cc7f4ea697554d`，审查定稿为 `ce1890fdf71432c35f4fe103b0dafe7aa9aafb40d5390d984940e103c7914f1b`，更新归属说明后的发布稿为 `bfbc3bc53c44f03f8bd3027d949db2fe82ce848c5c7101798ceb5681fcc59acd`。
- 本轮重新运行改写前、加严表格与浮点检查后、增加整数转换前检查后的三套程序。九个阶段均通过，三次标准输出逐字节相同。另按 11 个最大余角范围和 8 个共享谷半径分段重新计算覆盖与最小总和。
- 最终保留 14 个计算文件。相对改写前，`geometry.py`、`cycles.py`、`inserted.py`、`sectors.py` 核对更精细的表值和任务数，`affine.hpp` 加入不精确下溢和结束时舍入检查，`density.py`、`weak.py`、`triangle.py` 增加整型转换前检查。其余 6 个文件逐字节相同。论文可单独编译，数值结论需要上述程序。
- 各项试验的范围不同。独立的有理数、符号运算、积分对照、程序分模块重放和检查编译选项可以交叉发现错误，不能代替完整的独立证明。

## 六扇区区间复跑统计

系数行从 0 开始编号。第 3 行重用上一段的短臂范围，第 4 行把第 0 臂分为两段，第 6 行的两条臂共用同一谷半径分段。

| 系数行 | 任务数 | 初始盒 | 接受叶盒 | 下界调用 | 未决盒 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 2 | 11,960 | 19,044 | 20,056 | 0 |
| 1 | 2 | 19,656 | 32,914 | 34,808 | 0 |
| 2 | 2 | 29,848 | 71,568 | 77,528 | 0 |
| 3 | 3 | 40,144 | 152,018 | 170,357 | 0 |
| 4 | 7 | 84,786 | 186,188 | 202,066 | 0 |
| 5 | 6 | 42,336 | 118,713 | 133,261 | 0 |
| 6 | 20 | 32,890 | 193,358 | 252,057 | 0 |
| 7 | 6 | 11,340 | 150,948 | 277,469 | 0 |
| 8 | 6 | 6,156 | 219,110 | 398,107 | 0 |
| 合计 | 54 | 279,116 | 1,143,861 | 1,565,709 | 0 |
