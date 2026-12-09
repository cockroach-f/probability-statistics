# 第 7 章 参数估计

!!! tip "本章目标"

    1. 会用**矩估计**与**极大似然估计**求点估计量。
    2. 会按**无偏性、有效性、相合性**评价点估计。
    3. 会构造正态总体均值与方差的置信区间（$\sigma$ 已知 / 未知），以及两正态总体差的区间；了解大样本比例区间。

**本章在全书中的位置。** 第 6 章准备了统计量与抽样分布；本章把它们变成“给未知参数一个说法”（点估计）或“给一个靠谱范围”（区间估计）。假设检验（第 8 章，本站未收录）与区间估计是同一枚硬币的两面。

---

## 7.1 求点估计的方法

设总体分布函数为 $F(x;\theta)$（或密度 / 分布律），$\theta$ 为未知参数（可以是向量）。用样本构造 $\hat\theta=\hat\theta(X_1,\ldots,X_n)$，称为 $\theta$ 的**点估计量**；代入样本值后得到**估计值**。

### 7.1.1 矩估计法

!!! info "基本思想"

    **用样本矩估计总体矩**，再解出参数。

设 $\theta=(\theta_1,\ldots,\theta_k)$。令总体 $j$ 阶原点矩 $\mu_j(\theta)=E(X^j)$ 等于样本 $j$ 阶原点矩 $A_j=\dfrac{1}{n}\sum X_i^j$（$j=1,\ldots,k$），解方程组得 $\hat\theta$。

!!! example "例题 7.1"

    总体均值 $\mu$、方差 $\sigma^2$ 都未知。求矩估计。

    **解。** $E(X)=\mu=A_1=\overline{X}$，故 $\hat\mu=\overline{X}$。
    $E(X^2)=\sigma^2+\mu^2=A_2$，故

    $$\hat\sigma^2=A_2-\overline{X}^2=\dfrac{1}{n}\sum(X_i-\overline{X})^2.$$

    （注意矩估计的方差用的是除以 $n$，不是 $n-1$。）

!!! example "例题 7.2"

    $X\sim U(a,b)$，$a,b$ 未知。求矩估计。

    **解。** $E(X)=(a+b)/2=\overline{X}$，$D(X)=(b-a)^2/12=B_2$（样本二阶中心矩）。解得

    $$\hat a=\overline{X}-\sqrt{3B_2},\qquad \hat b=\overline{X}+\sqrt{3B_2}.$$

    若已知 $a=0$，则仅由 $E(X)=b/2$ 得 $\hat b=2\overline{X}$。

!!! example "例题 7.3"

    总体密度 $f(x)=\begin{cases}\theta x^{\theta-1},&0<x<1,\\0,&\text{其他}\end{cases}$（$\theta>0$）。求 $\theta$ 的矩估计。

    **解。** $E(X)=\dfrac{\theta}{\theta+1}=\overline{X}\Rightarrow\hat\theta=\dfrac{\overline{X}}{1-\overline{X}}$。

### 7.1.2 极大似然估计（MLE）

!!! info "基本思想"

    选择使**样本出现的可能性最大**的参数值。

**离散：** 似然函数 $L(\theta)=\prod_{i=1}^n P\{X=x_i;\theta\}$。
**连续：** $L(\theta)=\prod_{i=1}^n f(x_i;\theta)$。

使 $L(\theta)$ 最大的 $\hat\theta$ 为极大似然估计。常对 $\ln L$ 求导。

!!! example "例题 7.4"

    $X\sim P(\lambda)$。似然 $L=\prod\dfrac{\lambda^{x_i}e^{-\lambda}}{x_i!}$，$\ln L=(\sum x_i)\ln\lambda-n\lambda-\cdots$。

    $$\dfrac{\partial\ln L}{\partial\lambda}=\dfrac{\sum x_i}{\lambda}-n=0\Rightarrow\hat\lambda=\overline{X}.$$

!!! example "例题 7.5"

    $X\sim N(\mu,\sigma^2)$，两参数都未知。MLE 为

    $$\hat\mu=\overline{X},\qquad \hat\sigma^2=\dfrac{1}{n}\sum(X_i-\overline{X})^2.$$

    （与矩估计一致；$\hat\sigma^2$ 仍除以 $n$。）

!!! example "例题 7.6"

    $X\sim U(a,b)$。似然在 $a\le x_{(1)}$ 且 $b\ge x_{(n)}$ 时为 $(b-a)^{-n}$，否则为 0。要使区间最短且盖住全部数据，得

    $$\hat a=X_{(1)},\qquad \hat b=X_{(n)}.$$

    （与矩估计不同！）

!!! example "例题 7.7"

    抽查 7 名学生裸眼视力：$4.4,4.5,4.6,4.8,4.9,5.0,5.1$。设总体 $N(\mu,\sigma^2)$，求 $\mu,\sigma^2$ 的矩估计值 / MLE 值。

    **解。** $\bar x=(4.4+\cdots+5.1)/7=4.757\ldots\approx 4.76$。
    $\widehat{\sigma^2}=\dfrac{1}{7}\sum(x_i-\bar x)^2$（具体数值按展开计算）。二者公式相同。

---

## 7.2 点估计的评价标准

### 1. 无偏性

!!! definition "定义 7.1"

    若 $E(\hat\theta)=\theta$（对一切 $\theta$），则称 $\hat\theta$ 为 $\theta$ 的**无偏估计**。若 $\lim_{n\to\infty}E(\hat\theta)=\theta$，称**渐近无偏**。

常见结论：$\overline{X}$ 是 $\mu$ 的无偏估计；$S^2=\dfrac{1}{n-1}\sum(X_i-\overline{X})^2$ 是 $\sigma^2$ 的无偏估计；$\dfrac{1}{n}\sum(X_i-\overline{X})^2$ 是渐近无偏但有限样本有偏。

### 2. 有效性

对同一参数的两个无偏估计，$\operatorname{Var}$ 更小者更**有效**。在所有无偏估计中方差最小者称为**最小方差无偏估计（MVUE）**。

!!! example "例题 7.8"

    设 $\hat\mu_1=\overline{X}$，$\hat\mu_2=X_1$，$\hat\mu_3=(X_1+X_n)/2$（i.i.d. 方差 $\sigma^2$）。三者都是 $\mu$ 的无偏估计，且

    $$D(\hat\mu_1)=\sigma^2/n,\quad D(\hat\mu_2)=\sigma^2,\quad D(\hat\mu_3)=\sigma^2/2,$$

    故 $\hat\mu_1$ 比另外两个都有效。

### 3. 相合性（一致性）

!!! definition "定义 7.2"

    若 $\hat\theta\xrightarrow{P}\theta$，则称 $\hat\theta$ 为**相合估计**。

由大数定律，$\overline{X}$ 是 $\mu$ 的相合估计。矩估计、MLE 在很宽条件下都具有相合性。

---

## 7.3 区间估计

!!! definition "定义 7.3（置信区间）"

    对给定 $\alpha\in(0,1)$（常取 0.05），若能找到统计量 $\underline{\theta},\overline{\theta}$，使

    $$P\{\underline{\theta}<\theta<\overline{\theta}\}=1-\alpha,$$

    则称随机区间 $(\underline{\theta},\overline{\theta})$ 为 $\theta$ 的**置信水平为 $1-\alpha$ 的置信区间**。$1-\alpha$ 叫置信度。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C7_ConfidenceInterval.jpg">
<source src="assets/videos/C7_ConfidenceInterval.mp4" type="video/mp4">
</video>
<figcaption>动画 7-1　置信区间：重复抽样时，约 $1-\alpha$ 比例的区间盖住真参数；单次区间要么盖住要么没有。</figcaption>
</figure>

### 7.3.1 单个正态总体均值 $\mu$

**（1）$\sigma^2$ 已知：** 枢轴量 $\dfrac{\overline{X}-\mu}{\sigma/\sqrt{n}}\sim N(0,1)$，

$$\left(\overline{X}-u_{1-\alpha/2}\dfrac{\sigma}{\sqrt{n}},\ \overline{X}+u_{1-\alpha/2}\dfrac{\sigma}{\sqrt{n}}\right).$$

**（2）$\sigma^2$ 未知：** 枢轴量 $\dfrac{\overline{X}-\mu}{S/\sqrt{n}}\sim t(n-1)$，

$$\left(\overline{X}-t_{1-\alpha/2}(n-1)\dfrac{S}{\sqrt{n}},\ \overline{X}+t_{1-\alpha/2}(n-1)\dfrac{S}{\sqrt{n}}\right).$$

### 7.3.2 单个正态总体方差 $\sigma^2$

枢轴量 $\dfrac{(n-1)S^2}{\sigma^2}\sim\chi^2(n-1)$，

$$\left(\dfrac{(n-1)S^2}{\chi^2_{1-\alpha/2}(n-1)},\ \dfrac{(n-1)S^2}{\chi^2_{\alpha/2}(n-1)}\right).$$

### 7.3.3 单侧置信区间

例如只要下界：$\mu>\overline{X}-t_{1-\alpha}(n-1)S/\sqrt{n}$（$\sigma$ 未知）。

### 7.3.4 大样本比例 / 0-1 分布

若 $X\sim B(1,p)$，$\hat p=\overline{X}$，大样本时

$$\hat p\pm u_{1-\alpha/2}\sqrt{\dfrac{\hat p(1-\hat p)}{n}}.$$

### 7.3.5 两个正态总体

均值差（方差未知但相等）用合并方差与 $t(n_1+n_2-2)$；方差比用 $F$ 分布。

!!! example "例题 7.9"

    幼儿身高服从正态。抽 5～6 岁儿童 10 人，得 $\bar x=105$，$s=4$（单位 cm）。求 $\mu$ 的置信水平 0.95 的区间（$\sigma$ 未知）。

    **解。** $t_{0.975}(9)\approx 2.262$，$2.262\cdot 4/\sqrt{10}\approx 2.86$，区间约 $(102.14,\ 107.86)$。

!!! example "例题 7.10"

    自动包装机洗衣粉重量 $\sim$ 正态。抽 10 袋得 $\bar x=501$，$s=1.2$（克）。求 $\sigma^2$ 的 0.95 置信区间。

    **解。** $(n-1)s^2=9\times 1.44=12.96$。查 $\chi^2_{0.025}(9)$、$\chi^2_{0.975}(9)$ 代入公式。

!!! example "例题 7.11"

    抽 100 件产品，60 件合格。求合格率 $p$ 的近似 0.95 置信区间。

    **解。** $\hat p=0.6$，$u_{0.975}=1.96$，半宽 $1.96\sqrt{0.6\times 0.4/100}\approx 0.096$，区间约 $(0.504,\ 0.696)$。

!!! warning "易错点"

    1. 置信水平 0.95 **不是**“参数落在这个已算出的区间的概率是 0.95”——参数是常数；概率是对随机区间而言的。
    2. $\sigma$ 未知时用 $t$ 而不是 $u$；不要用错自由度。
    3. 方差区间的分位数：分子相同，分母左边用较大的 $\chi^2_{1-\alpha/2}$，右边用较小的 $\chi^2_{\alpha/2}$。

---

## 本章知识点归纳总结

| 方法 / 标准 | 要点 |
|---|---|
| 矩估计 | 样本矩 = 总体矩 |
| MLE | 最大化似然 / 对数似然 |
| 无偏 | $E(\hat\theta)=\theta$；$S^2$ 除 $n-1$ |
| 有效 | 无偏中方差小者优 |
| 相合 | $\hat\theta\xrightarrow{P}\theta$ |
| 均值区间 | $\sigma$ 知用 $u$；不知用 $t$ |
| 方差区间 | 用 $\chi^2(n-1)$ |
| 比例区间 | 大样本正态近似 |

---

## 练习题

!!! example "练习 1"

    $X\sim\operatorname{Exp}(\lambda)$（密度 $\lambda e^{-\lambda x}$，$x>0$）。求 $\lambda$ 的矩估计与 MLE。

??? success "解答"

    $E(X)=1/\lambda=\overline{X}\Rightarrow\hat\lambda=1/\overline{X}$。MLE 同样：$\ln L=n\ln\lambda-\lambda\sum x_i$，得 $\hat\lambda=1/\overline{X}$。

!!! example "练习 2"

    说明为何 $\dfrac{1}{n}\sum(X_i-\overline{X})^2$ 不是 $\sigma^2$ 的无偏估计，而其 $n/(n-1)$ 倍才是。

??? success "解答"

    期望为 $\dfrac{n-1}{n}\sigma^2$。乘以 $n/(n-1)$ 即得 $S^2$。

!!! example "练习 3"

    $\sigma=0.1$ 已知，$n=16$，$\bar x=2.05$。求 $\mu$ 的 0.99 置信区间。

??? success "解答"

    $u_{0.995}\approx 2.576$，半宽 $2.576\times 0.1/4=0.0644$，区间 $(1.9856,\ 2.1144)$。

!!! example "练习 4"

    比较：同一正态样本，$\sigma$ 未知时的 $t$ 区间通常比“误用 $u$ 且把 $s$ 当 $\sigma$”更宽。为什么？

??? success "解答"

    $t_{1-\alpha/2}(n-1)>u_{1-\alpha/2}$（$n$ 有限），且用 $S$ 估计 $\sigma$ 带来额外不确定性，区间更宽才能保持同样置信水平。

!!! example "练习 5"

    两独立正态样本，$n_1=n_2=10$，测得某种性能差。写出 $\mu_1-\mu_2$ 的置信区间所用枢轴量（方差未知相等）。

??? success "解答"

    $\dfrac{(\overline{X}-\overline{Y})-(\mu_1-\mu_2)}{S_w\sqrt{1/10+1/10}}\sim t(18)$。

!!! note "未覆盖章节"

    课件框架中的第 8 章假设检验、第 9 章方差分析与回归分析不在本站范围内，请以课堂与教材为准。

---

**下一章。** → [全课程总结](summary.md) · [公式速查](formulas.md)
