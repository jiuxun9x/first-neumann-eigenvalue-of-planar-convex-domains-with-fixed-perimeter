# The First Positive Neumann Eigenvalue of Planar Convex Domains with Fixed Perimeter

固定周长平面凸域的第一正 Neumann 特征值最优上界与 Pólya 质心极惯性矩猜想

[Paper (PDF)](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.pdf) · [LaTeX source](first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex) · [Verification code](certificate/) · [审核与修订记录](REVISION-NOTES.md) · [文献核查](LITERATURE.md)

**Tags** `spectral-geometry` · `neumann-eigenvalues` · `fixed-perimeter` · `convex-domains` · `moment-of-inertia` · `polya-conjecture` · `computer-assisted-proof`

This repository contains the preprint *The first positive Neumann eigenvalue at fixed perimeter*. It presents a computer-assisted proof that the square and the equilateral triangle are the only maximizers among convex plane domains of a given perimeter. Section 2 gives an analytic proof of Pólya’s conjecture on the polar moment of inertia about the centroid.

## Research Status and Disclaimer

> The mathematical manuscript in this repository is primarily AI-generated. The maintainer is responsible only for curating and publishing these materials and has not independently verified the proofs or conclusions.
>
> All results should still be treated as tentative claims rather than established theorems, with no guarantee of correctness, completeness, originality, or reliability. Independent human verification, critique, corrections, and counterexamples are welcome. Hosting these materials does not imply traditional mathematical authorship.

The maintainer reports that **GPT-6.3 Astra (Max)** developed and reviewed the original proofs. **OpenAI Codex using GPT-6.3 Astra (Max)** revised the manuscript, derived the scalar argument in Section 3.1, and updated and ran the verification programs. Additional AI reviewers examined the mathematics, exposition, and calculations.

All nine verification stages passed locally under the arithmetic assumptions in Appendix C.3. The implementation has not been formally verified. Independent human review of the proofs remains outstanding.

## Reproduction

From the repository root, run `python3 -B certificate/verify.py` with Python 3.9 or later, NumPy, and GNU C++ with OpenMP support. The verification code uses assertions and strict floating-point settings. Run `shasum -a 256 -c SHA256SUMS` to check the files.

## 阅读顺序

2026 年 12 月 14 日修订，英文论文共 44 页。两条定理见第 3 页，定周长问题的历史和证明思路见第 1 节。图 1 在第 14 页，图 2 在第 26 页。谱定理的总证明在第 31 页，所用区间估计列在附录 A–C。

| 结果 | 位置 | 证明方式 |
| --- | --- | --- |
| $P^2\mu_1\le16\pi^2$，只有正方形和正三角形取等 | 定理 1.1，第 2–7 节及附录 | 解析归约与计算机辅助验证 |
| $P^2 A\le108I$，只有正三角形取等 | 定理 1.2，第 2 节，从第 5 页起 | 独立解析证明 |
| $\mu_1 I/A\le12/7$，从而 $P^2\mu_1\le1296/7$ | 第 1.3 和 3.1 节 | 解析估计 |
| 三组或四组高低接触点 | 第 3–4 节及附录 A | 径向试函数与支撑函数的比较 |
| 原四峰、插入峰及小余角三峰 | 第 5 节及附录 B | 特征函数搬移与逐扇区估计 |
| 大余角三峰 | 第 6–7 节及附录 C | 三次试函数和 54 组区间估计 |

两条命题均涵盖一般有界平面凸域。程序只参与定理 1.1 的最优常数证明。可直接从第 2 节读完 Pólya 惯性矩猜想的证明，再按第 1.3 节的思路阅读谱问题。具体修改和核查边界见[审核说明](REVISION-NOTES.md)。

## 复现

在本目录编译。正文和图都在同一份 TeX 中，编译不读取程序、日志或原始压缩包。需要包含 AMS、TikZ、hyperref 的 LaTeX 环境。

```sh
latexmk -pdf -halt-on-error first-neumann-eigenvalue-of-planar-convex-domains-with-fixed-perimeter.tex
```

从初始范围重新验证全部九个阶段，使用 Python 3.9 或更高版本、NumPy、支持 C++17 和 OpenMP 的 GNU g++。脚本默认先找 `g++-15`，再找 `g++`。若系统的 `g++` 是 Apple Clang，可通过 `CXX` 指定已安装的 GNU 编译器。

```sh
python3 -B certificate/verify.py
```

本次环境为 macOS arm64、Python 3.9.6、NumPy 2.0.2、GNU g++ 15.2.0。可用 `CXX=g++-15 OMP_NUM_THREADS=5 python3 -B certificate/verify.py` 指定编译器和线程数。请保留脚本中的浮点选项，使用 IEEE binary64、就近舍入、渐进下溢，保持 Python 与 C++ 断言启用。运行会在临时目录编译，成功时最后一行为 `PASS all nine stages`。单个模块通过只涉及该模块负责的估计。

| 文件 | 作用 |
| --- | --- |
| `geometry.py`、`endpoints.py` | 分别验证支撑函数的比较、余角总和与第 7 节端点范围 |
| `fixed.py` | 共享定点有向区间及圆周率的有理包围 |
| `square.py`、`triangle.py` | 处理等号点的纯扇区和三角形小余角联合估计 |
| `density.py`、`weak.py` | 普通峰和插入峰的余角密度 |
| `cycles.py`、`inserted.py` | 两种四峰闭环的有向下界 |
| `sectors.py`、`sectors.cpp`、`affine.hpp`、`templates.hpp` | 九套公共边界数据、54 组验证范围、区间运算和递归覆盖 |
| `verify.py` | 顺序执行全部九个阶段，遇错退出 |
