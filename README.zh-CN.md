# 径向傅里叶集中不等式的精确前因子与负集体积下界

**janahesse580 · v1.0.0 · 2026-12-27 · 研究预印本 · 未经同行评议**

[English](README.md) · [版本归档](https://github.com/janahesse580-star/radial-fourier-concentration/releases/tag/v1.0.0)

版本 DOI [10.5281/zenodo.25691975](https://doi.org/10.5281/zenodo.25691975)

[论文 PDF](paper/radial.pdf)（21 页） · [LaTeX 源文件](paper/radial.tex) · [英文文献对照](docs/radial-comparison.md)

## 径向傅里叶不等式的精确前因子与负集体积下界

对径向非零函数，假设函数与傅里叶变换都可积，变换相位取 $-2\pi i x\cdot\xi$。定理 1.1 证明

$$
\sup_h\frac{\|h\|_2^2}{\|h\|_1\|\widehat h\|_1}
\sim \frac Cn e^{-\kappa n},\qquad
\kappa=\frac{2G}{\pi}-\frac{\log 2}{2},
$$

其中 $G$ 是 Catalan 常数。[Edwin 的定理 1.4](https://arxiv.org/abs/2611.08224v4) 已经确定指数率，其证明也包含基本外函数。本文把多项式因子确定为 $n^{-1}$，并给出乘法常数。径向函数不限制符号时 $C$ 约为 36.873521636。对原函数和变换每增加一侧非负要求，常数就乘 $2/\pi$。要求两者均非负时约为 14.944275429。

**定理 1.2、4.1 和 10.1** 对高斯测试求出精确常数，证明近极值函数两侧的径向质量必须趋向指定分布，并计算固定二阶矩预算下的损失。在对称测试点，两侧非负且积分均为一时，$2\pi|x|^2/n$ 的均值预算都达到 $3/4$ 就足以保留常数。结论先固定预算，再让维数增大。

**定理 9.1 和 9.2** 推广到带权幂、球内质量和截断逆幂。截断半径平方为 $nv/(2\pi)$，只要 $v$ 固定在 $(0,2/\pi)$ 内，逆幂次数 $np$ 中的 $p\ge1$ 可以任意增长。这是连续函数的积分估计，不能据此直接推断真实堆积的离散点对谱。

**定理 11.1** 由实径向函数严格负集的总体积推出等体积半径的 Airy 次项下界。负集允许不连通或无界。对原点取零的径向傅里叶本征函数，匹配非正集上界还要引用 Lewis 和 Xu 的预印本。Edwin 问题 1.5 没有限定径向，完整问题仍未解决。

程序用高精度积分复算常数，检查鞍点反演、转折区的符号样本和 Airy 求积中的舍入误差。最大网格有 65,536 个节点。日志同时保留原始双精度结果和重算前 36 项后的数值。有限样本仅用于排错。

## 复算与研究说明

在干净的 Python 3.12 虚拟环境中运行下列命令。重新排版需有 Tectonic，默认只检验发布文件和复算日志。

```sh
python -m pip install -r requirements.txt
python verify.py
python verify.py --skip-examples --pdf
```

janahesse580 设定目标、指导研究并授权公开。OpenAI Codex 深度参与数学推导、证明复核、文献检索、编程、复算和成稿。以上均为内部核验，尚未经过外部同行评议。文献对照仅涉及实际核查的来源，不作首创保证。一般欧氏等球最密堆积指数 $-\log_2(\Delta_n)/n$ 的极限问题仍未解决。

论文、源稿、文档和结果日志采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，原创程序采用 [Apache 2.0](LICENSE)。范围见 [NOTICE](NOTICE)。
