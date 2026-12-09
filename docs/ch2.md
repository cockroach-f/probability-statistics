# 第 2 章 随机变量及其分布

!!! tip "本章目标"

    1. 理解随机变量与分布函数 $F(x)$ 的定义及三条基本性质（单调、归一、右连续）。
    2. 掌握离散型分布律与连续型概率密度，会由其中一个求另一个。
    3. 熟练运用 0-1、二项、泊松、均匀、指数、正态分布。
    4. 会求随机变量函数 $Y=g(X)$ 的分布。

**两份课件说明。** 第 2 章有两份几乎相同的幻灯（一份带页码）。内容均为 §2.1–§2.4，无实质差异；本站按统一结构编写。

**本章在全书中的位置。** 第 1 章的事件 $A$ 对应这里的 $\{X\in B\}$。分布函数把“所有事件的概率”压缩成一个函数 $F$；第 3 章的期望、方差都是对分布的积分（求和）。

---

## 2.1 随机变量及其分布函数

!!! definition "定义 2.1（随机变量）"

    设随机试验的样本空间为 $\Omega$。若对每个 $\omega\in\Omega$，都有一个实数 $X(\omega)$ 与之对应，且对任意实数 $x$，$\{\omega:X(\omega)\le x\}$ 是随机事件，则称 $X$ 为**随机变量**（random variable, r.v.）。

直观：把每个试验结果“打分”成一个数。掷骰子的点数、灯泡寿命、一天内的电话呼叫次数，都是随机变量。

!!! definition "定义 2.2（分布函数）"

    $$F(x)=P\{X\le x\},\quad x\in\mathbb{R}$$

    称为 $X$ 的**分布函数**。

!!! theorem "定理 2.1（分布函数的性质）"

    1. $F(x)$ **单调不减**；
    2. $0\le F(x)\le 1$，且 $F(-\infty)=\lim_{x\to-\infty}F(x)=0$，$F(+\infty)=\lim_{x\to+\infty}F(x)=1$；
    3. $F$ **右连续**：$F(x+0)=F(x)$。

    反之，满足以上三条的函数一定是某个随机变量的分布函数。

由分布函数可以算区间概率：

$$P\{a<X\le b\}=F(b)-F(a),\qquad P\{X=b\}=F(b)-F(b-0).$$

连续型情形 $P\{X=b\}=0$，于是 $P\{a\le X\le b\}=F(b)-F(a)$。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C2_CDF_PDF.jpg">
<source src="assets/videos/C2_CDF_PDF.mp4" type="video/mp4">
</video>
<figcaption>动画 2-1　分布函数 $F(x)$ 与密度 $f(x)$：面积是概率，高度不是概率。</figcaption>
</figure>

---

## 2.2 离散型随机变量及其分布律

!!! definition "定义 2.3（离散型 r.v. 与分布律）"

    若 $X$ 的可能值只有有限个或可列个 $x_k$，记

    $$p_k=P\{X=x_k\},\quad k=1,2,\ldots$$

    则称 $\{p_k\}$ 为 $X$ 的**分布律**（概率质量函数）。它满足 $p_k\ge 0$，$\sum_k p_k=1$。分布函数为

    $$F(x)=\sum_{x_k\le x}p_k$$

    （阶梯函数，在 $x_k$ 处跳跃 $p_k$）。

### 常见离散分布

!!! success "关键公式：0-1 分布（两点分布）$B(1,p)$"

    $$P\{X=k\}=p^k(1-p)^{1-k},\quad k=0,1\quad(0<p<1).$$

    描述一次试验中事件是否发生。

!!! success "关键公式：二项分布 $B(n,p)$"

    $$P\{X=k\}=C_n^k p^k(1-p)^{n-k},\quad k=0,1,\ldots,n.$$

    $n$ 重伯努利试验中事件发生的次数。$n=1$ 时退化为 0-1 分布。

!!! success "关键公式：泊松分布 $P(\lambda)$"

    $$P\{X=k\}=\dfrac{\lambda^k e^{-\lambda}}{k!},\quad k=0,1,2,\ldots\quad(\lambda>0).$$

    描述单位时间（或空间）内稀有事件发生的次数。当 $n$ 很大、$p$ 很小且 $\lambda=np$ 适中时，二项分布可用泊松近似。

!!! success "关键公式：超几何分布 $H(n,M,N)$"

    $$P\{X=k\}=\dfrac{C_M^k C_{N-M}^{n-k}}{C_N^n}.$$

    有限总体不放回抽样中“抽到的不合格品件数”。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C2_BinomialPoisson.jpg">
<source src="assets/videos/C2_BinomialPoisson.mp4" type="video/mp4">
</video>
<figcaption>动画 2-2　二项分布随 $p$ 偏斜；泊松分布随 $\lambda$ 右移并逐渐对称。</figcaption>
</figure>

!!! example "例题 2.1"

    $N$ 件产品中有 $M$ 件不合格，随机抽取 $n$ 件，$X=$ 不合格品件数。写出 $X$ 的分布律。

    **解。** $X\sim H(n,M,N)$，见超几何公式，其中 $k$ 的取值范围为 $\max(0,n-(N-M))$ 到 $\min(n,M)$。

---

## 2.3 连续型随机变量及其概率密度

!!! definition "定义 2.4（连续型 r.v. 与概率密度）"

    若存在非负可积函数 $f(x)$，使得

    $$F(x)=\int_{-\infty}^{x} f(t)\,\mathrm{d}t,$$

    则称 $X$ 为**连续型随机变量**，$f$ 为**概率密度函数**。此时

    $$P\{a<X\le b\}=\int_a^b f(x)\,\mathrm{d}x,\qquad f(x)=F'(x)\ \text{（在连续点）}.$$

密度的性质：$f(x)\ge 0$，$\displaystyle\int_{-\infty}^{+\infty}f(x)\,\mathrm{d}x=1$。**$f(x)$ 本身不是概率**，$f(x)\,\mathrm{d}x$ 才近似等于落在 $[x,x+\mathrm{d}x]$ 的概率。

### 常见连续分布

!!! success "关键公式：均匀分布 $U(a,b)$"

    $$f(x)=\begin{cases}\dfrac{1}{b-a},&a<x<b,\\0,&\text{其他}.\end{cases}$$

!!! success "关键公式：指数分布 $\operatorname{Exp}(\lambda)$"

    $$f(x)=\begin{cases}\lambda e^{-\lambda x},&x>0,\\0,&x\le 0.\end{cases}\qquad(\lambda>0)$$

    常用来描述等待时间。具有**无记忆性**：

    $$P\{X>s+t\mid X>s\}=P\{X>t\}.$$

!!! success "关键公式：正态分布 $N(\mu,\sigma^2)$"

    $$f(x)=\dfrac{1}{\sqrt{2\pi}\,\sigma}\exp\!\left(-\dfrac{(x-\mu)^2}{2\sigma^2}\right),\quad x\in\mathbb{R}.$$

    $\mu$ 是对称中心，$\sigma$ 控制“胖瘦”。$\sigma$ 相同、$\mu$ 不同时曲线平移；$\mu$ 相同、$\sigma$ 不同时峰值与宽度变化。

### 标准正态分布与 $3\sigma$ 原则

$X\sim N(\mu,\sigma^2)$ 时，令

$$Z=\dfrac{X-\mu}{\sigma}\sim N(0,1),$$

$N(0,1)$ 的密度记作 $\varphi(x)$，分布函数记作 $\Phi(x)$。查表时用

$$P\{X\le x\}=\Phi\!\left(\dfrac{x-\mu}{\sigma}\right),\qquad \Phi(-x)=1-\Phi(x).$$

!!! success "关键公式：$3\sigma$ 原则"

    $$P\{|X-\mu|\le\sigma\}\approx0.6827,\quad P\{|X-\mu|\le 2\sigma\}\approx0.9545,\quad P\{|X-\mu|\le 3\sigma\}\approx0.9973.$$

    落在 $[\mu-3\sigma,\mu+3\sigma]$ 之外的概率不到 0.3%，实际中常把该区间外的观测视为异常。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C2_Normal.jpg">
<source src="assets/videos/C2_Normal.mp4" type="video/mp4">
</video>
<figcaption>动画 2-3　正态密度随 $\mu,\sigma$ 变化，以及 $1\sigma,2\sigma,3\sigma$ 面积。</figcaption>
</figure>

!!! example "例题 2.2"

    设 $X\sim N(0,1)$，计算 $P\{X\le 1.96\}$、$P\{|X|\le 1\}$。

    **解。** $P\{X\le 1.96\}=\Phi(1.96)\approx0.975$。$P\{|X|\le 1\}=2\Phi(1)-1\approx0.6827$。

!!! example "例题 2.3"

    设 $Y\sim N(1.5,4)$，即 $\mu=1.5$，$\sigma=2$。求 $P\{Y\le 3.5\}$。

    **解。** $P\{Y\le 3.5\}=\Phi\!\left(\dfrac{3.5-1.5}{2}\right)=\Phi(1)\approx0.8413$。

!!! example "例题 2.4（车门高度）"

    男子身高 $X\sim N(170,36)$（单位 cm）。设计车门高度使碰头机会在 1% 以下，门至少多高？

    **解。** 要 $P\{X>h\}\le 0.01$，即 $\Phi\!\left(\dfrac{h-170}{6}\right)\ge 0.99$。查表 $\Phi(2.33)\approx0.99$，故

    $$\dfrac{h-170}{6}\ge 2.33\Rightarrow h\ge 170+14.0=184.0\ \mathrm{cm}.$$

---

## 2.4 随机变量的函数的分布

已知 $X$ 的分布，求 $Y=g(X)$ 的分布。

**离散情形：** 列出 $Y$ 的可能值，合并相同值的概率。

!!! example "例题 2.5"

    $X$ 的分布律为 $P\{X=k\}=\dfrac{1}{5}$（$k=-2,-1,0,1,2$）。求 $Y=X^2$ 的分布律。

    **解。** $Y$ 取 $0,1,4$。$P\{Y=0\}=P\{X=0\}=1/5$，$P\{Y=1\}=P\{X=\pm1\}=2/5$，$P\{Y=4\}=P\{X=\pm2\}=2/5$。

**连续情形（单调函数）：** 若 $y=g(x)$ 严格单调、可导，反函数 $x=h(y)$，则

$$f_Y(y)=f_X\!\bigl(h(y)\bigr)\,\lvert h'(y)\rvert.$$

更一般地，可先求 $F_Y(y)=P\{g(X)\le y\}$，再求导。

!!! example "例题 2.6"

    $X\sim N(0,1)$，求 $Y=X^2$ 的密度（$\chi^2(1)$ 分布）。

    **解。** 对 $y>0$，

    $$F_Y(y)=P\{X^2\le y\}=P\{-\sqrt{y}\le X\le\sqrt{y}\}=\Phi(\sqrt{y})-\Phi(-\sqrt{y})=2\Phi(\sqrt{y})-1.$$

    $$f_Y(y)=\dfrac{\mathrm{d}}{\mathrm{d}y}F_Y(y)=2\varphi(\sqrt{y})\cdot\dfrac{1}{2\sqrt{y}}=\dfrac{1}{\sqrt{2\pi y}}e^{-y/2},\quad y>0.$$

!!! example "例题 2.7"

    证明：若 $X\sim N(\mu,\sigma^2)$，$Y=aX+b$（$a\neq 0$），则 $Y\sim N(a\mu+b,(a\sigma)^2)$。

    **解。** $F_Y(y)=P\{aX+b\le y\}$。若 $a>0$，$F_Y(y)=\Phi\!\left(\dfrac{(y-b)/a-\mu}{\sigma}\right)=\Phi\!\left(\dfrac{y-(a\mu+b)}{|a|\sigma}\right)$；
    $a<0$ 时不等式变向，最终仍得 $N(a\mu+b,a^2\sigma^2)$。

!!! example "例题 2.8"

    $X\sim U(-\pi/2,\pi/2)$，$Y=\tan X$。求 $Y$ 的密度。

    **解。** $X$ 的密度 $f_X(x)=\dfrac{1}{\pi}$（$|x|<\pi/2$）。$y=\tan x$ 在 $(-\pi/2,\pi/2)$ 严格增，反函数 $x=\arctan y$，$x'=1/(1+y^2)$。故

    $$f_Y(y)=\dfrac{1}{\pi}\cdot\dfrac{1}{1+y^2},\quad y\in\mathbb{R}$$

    （柯西分布）。

---

## 本章知识点归纳总结

| 类型 | 分布 | 记号 | 核心公式 |
|---|---|---|---|
| 离散 | 0-1 | $B(1,p)$ | $p^k(1-p)^{1-k}$ |
| 离散 | 二项 | $B(n,p)$ | $C_n^k p^k(1-p)^{n-k}$ |
| 离散 | 泊松 | $P(\lambda)$ | $\lambda^k e^{-\lambda}/k!$ |
| 离散 | 超几何 | $H(n,M,N)$ | $C_M^k C_{N-M}^{n-k}/C_N^n$ |
| 连续 | 均匀 | $U(a,b)$ | $1/(b-a)$ |
| 连续 | 指数 | $\operatorname{Exp}(\lambda)$ | $\lambda e^{-\lambda x}$（$x>0$） |
| 连续 | 正态 | $N(\mu,\sigma^2)$ | 标准化后查 $\Phi$ |

分布函数三条：$F$ 单调不减、$F(\pm\infty)$ 归一、右连续。连续型：$F' = f$，面积是概率。

---

## 练习题

!!! example "练习 1"

    设 $F(x)=\begin{cases}0,&x<0,\\x/2,&0\le x<1,\\1,&x\ge 1.\end{cases}$ 这能作为分布函数吗？若把 $x/2$ 改成 $x$，呢？

??? success "解答"

    原 $F$：在 $x\to 1^-$ 时 $F\to 1/2$，但 $F(1)=1$，右连续成立，且单调、归一，可以。若改成 $F(x)=x$（$0\le x<1$），则 $F(1^-)=1=F(1)$，也是合法的连续型 $U(0,1)$ 的分布函数。

!!! example "练习 2"

    $X\sim B(4,1/2)$，求 $P\{X\ge 3\}$ 与分布函数在 $x=2.5$ 处的值。

??? success "解答"

    $P\{X=3\}=C_4^3(1/2)^4=4/16$，$P\{X=4\}=1/16$，故 $P\{X\ge 3\}=5/16$。
    $F(2.5)=P\{X\le 2\}=P\{0\}+P\{1\}+P\{2\}=(1+4+6)/16=11/16$。

!!! example "练习 3"

    $X\sim\operatorname{Exp}(1)$，利用无记忆性求 $P\{X>5\mid X>2\}$。

??? success "解答"

    $P\{X>5\mid X>2\}=P\{X>3\}=e^{-3}$。

!!! example "练习 4"

    $X\sim N(\mu,\sigma^2)$，证明 $P\{|X-\mu|\le 3\sigma\}=2\Phi(3)-1$。

??? success "解答"

    $P\{|X-\mu|\le 3\sigma\}=P\{|Z|\le 3\}=\Phi(3)-\Phi(-3)=2\Phi(3)-1$。

!!! example "练习 5"

    设 $X$ 密度为 $f(x)=x/8$（$0<x<4$），求 $Y=2X+1$ 的密度。

??? success "解答"

    $x=(y-1)/2$，在 $1<y<9$ 上，$f_Y(y)=f_X((y-1)/2)\cdot\tfrac12=\dfrac{y-1}{16}\cdot\tfrac12$ 等待——$f_X((y-1)/2)=\dfrac{y-1}{2}/8=\dfrac{y-1}{16}$，再乘 $|h'|=1/2$：

    $$f_Y(y)=\dfrac{y-1}{32},\quad 1<y<9.$$

    检验：$\int_1^9(y-1)/32\,\mathrm{d}y=\bigl[(y-1)^2/64\bigr]_1^9=64/64=1$。

!!! example "练习 6"

    设 $X\sim N(0,1)$，$Y=aX+b$（$a\neq 0$）。直接用例题 2.7 的结论写出 $Y$ 的分布，并求 $P\{Y\le a+b\}$（设 $a>0$）。

??? success "解答"

    $Y\sim N(b,a^2)$。$P\{Y\le a+b\}=\Phi\!\left(\dfrac{a+b-b}{a}\right)=\Phi(1)$。

---

**下一章预告。** 第 3 章给分布“取摘要”：数学期望、方差与分位数。→ [第 3 章 随机变量的数字特征](ch3.md)
