# 第 3 章 随机变量的数字特征

!!! tip "本章目标"

    1. 会算离散 / 连续型随机变量的数学期望，掌握期望的线性性质与函数期望公式。
    2. 理解方差的含义，会用 $D(X)=E(X^2)-[E(X)]^2$，记住常用分布的期望与方差。
    3. 理解分位数（含中位数）的定义，会求指数分布与标准正态的分位数。

**本章在全书中的位置。** 分布函数完整描述了随机变量，但往往信息过多。期望给出“中心”，方差给出“分散程度”，分位数给出“分位点位置”——它们是第 4 章协方差、第 5 章切比雪夫不等式、第 7 章点估计的原料。

---

## 3.1 数学期望

### 3.1.1 引例与定义

甲乙两射手各射 10 枪，环数分布不同。若只比较“平均环数”，就需要一个把分布压成单个数的指标——数学期望。

!!! definition "定义 3.1（数学期望）"

    **离散型**：$X$ 取 $x_k$ 的概率为 $p_k$，若 $\sum |x_k|p_k<\infty$，则

    $$E(X)=\sum_k x_k p_k.$$

    **连续型**：$X$ 密度为 $f$，若 $\int |x|f(x)\,\mathrm{d}x<\infty$，则

    $$E(X)=\int_{-\infty}^{+\infty} x f(x)\,\mathrm{d}x.$$

### 3.1.2 随机变量函数的期望

不必先求 $Y=g(X)$ 的分布：

!!! success "关键公式：函数的期望"

    $$E\bigl(g(X)\bigr)=\sum_k g(x_k)p_k\quad\text{或}\quad E\bigl(g(X)\bigr)=\int_{-\infty}^{+\infty} g(x)f(x)\,\mathrm{d}x.$$

### 3.1.3 期望的性质

1. $E(C)=C$（$C$ 为常数）；
2. $E(aX+b)=aE(X)+b$；
3. $E(X_1+\cdots+X_n)=E(X_1)+\cdots+E(X_n)$（**无需独立**）；
4. 若 $X,Y$ 独立，则 $E(XY)=E(X)E(Y)$。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C3_ExpectationVariance.jpg">
<source src="assets/videos/C3_ExpectationVariance.mp4" type="video/mp4">
</video>
<figcaption>动画 3-1　期望是分布的“重心”；方差衡量相对重心的分散程度。</figcaption>
</figure>

!!! example "例题 3.1"

    某车站 8:00–9:00 与 9:00–10:00 都有一班车，乘客在 8:00–10:00 内均匀到达。求候车时间 $X$ 的期望。

    **解。** 到达时刻在 $[0,2]$（小时）上均匀。若落在 $[0,1]$，等到 1；若落在 $[1,2]$，等到 2。
    令到达时刻为 $T\sim U(0,2)$，则 $X=1-T$（$T\le 1$）或 $X=2-T$（$T>1$）。

    $$E(X)=\int_0^1(1-t)\cdot\tfrac12\,\mathrm{d}t+\int_1^2(2-t)\cdot\tfrac12\,\mathrm{d}t=\tfrac14+\tfrac14=\tfrac12\text{（小时）}=30\text{ 分钟}.$$

!!! example "例题 3.2（三包问题）"

    电视机寿命 $X$（天）密度 $f(x)=\dfrac{1}{1000}e^{-x/1000}$（$x>0$）。不足 30 天包换，30–365 天包修，费用分别为 1000、200 元，365 天后费用 0。求厂家“三包”费用的期望。

    **解。** 费用 $Y=g(X)$：$g=1000$（$X<30$），$200$（$30\le X\le 365$），$0$（$X>365$）。

    $$E(Y)=1000\,P\{X<30\}+200\,P\{30\le X\le 365\}.$$

    $X\sim\operatorname{Exp}(\lambda)$，$\lambda=1/1000$，$P\{X\le x\}=1-e^{-\lambda x}$。

    $$P\{X<30\}=1-e^{-0.03},\quad P\{30\le X\le 365\}=e^{-0.03}-e^{-0.365}.$$

    代入即可得数值（约 $1000\times 0.0296+200\times 0.278\approx 85.2$ 元）。

---

## 3.2 方差

!!! definition "定义 3.2（方差与标准差）"

    $$D(X)=E\bigl[(X-E(X))^2\bigr],\qquad \sigma(X)=\sqrt{D(X)}.$$

!!! success "关键公式：计算方差的实用式"

    $$D(X)=E(X^2)-[E(X)]^2.$$

### 方差的性质

1. $D(C)=0$，$D(aX+b)=a^2 D(X)$；
2. 若 $X,Y$ 独立，则 $D(X+Y)=D(X)+D(Y)$（可推广到两两独立的有限和）；
3. $D(X)=0$ 当且仅当 $P\{X=C\}=1$。

!!! example "例题 3.3"

    设 $E(X)$、$D(X)$ 存在，记 $\mu=E(X)$。证明 $E[(X-\mu)^2]\le E[(X-c)^2]$ 对一切实数 $c$ 成立，等号当且仅当 $c=\mu$。

    **解。** $E[(X-c)^2]=E[(X-\mu+\mu-c)^2]=D(X)+(\mu-c)^2\ge D(X)$。

    **含义：** 期望是使均方误差最小的常数——“最佳常数预测”。

!!! example "例题 3.4"

    设 $X$ 的密度为 $f(x)=\begin{cases}x,&0\le x<1,\\2-x,&1\le x\le 2,\\0,&\text{其他}.\end{cases}$ 求 $E(X)$、$D(X)$。

    **解。**

    $$E(X)=\int_0^1 x\cdot x\,\mathrm{d}x+\int_1^2 x(2-x)\,\mathrm{d}x=\int_0^1 x^2\,\mathrm{d}x+\int_1^2(2x-x^2)\,\mathrm{d}x=\tfrac13+\bigl[x^2-\tfrac{x^3}{3}\bigr]_1^2=1.$$

    $$E(X^2)=\int_0^1 x^3\,\mathrm{d}x+\int_1^2 x^2(2-x)\,\mathrm{d}x=\tfrac14+\int_1^2(2x^2-x^3)\,\mathrm{d}x=\tfrac14+\bigl[\tfrac{2x^3}{3}-\tfrac{x^4}{4}\bigr]_1^2=\tfrac76.$$

    $$D(X)=\tfrac76-1=\tfrac16.$$

### 常见分布的期望与方差

| 分布 | $E(X)$ | $D(X)$ |
|---|---|---|
| $B(1,p)$ | $p$ | $p(1-p)$ |
| $B(n,p)$ | $np$ | $np(1-p)$ |
| $P(\lambda)$ | $\lambda$ | $\lambda$ |
| $U(a,b)$ | $(a+b)/2$ | $(b-a)^2/12$ |
| $\operatorname{Exp}(\lambda)$ | $1/\lambda$ | $1/\lambda^2$ |
| $N(\mu,\sigma^2)$ | $\mu$ | $\sigma^2$ |

!!! note "前后联系"

    正态 $N(\mu,\sigma^2)$ 标准化后期望 0、方差 1，与记号中的参数一致。二项 $X=\sum_{i=1}^n X_i$（$X_i\sim B(1,p)$ 独立）立刻给出 $E(X)=np$、$D(X)=np(1-p)$——这是第 4 章用独立性算数字特征的雏形。

---

## 3.3 分位数

!!! definition "定义 3.3（$p$ 分位数）"

    设 $0<p<1$。若 $x_p$ 满足 $P\{X\le x_p\}\ge p$ 且 $P\{X\ge x_p\}\ge 1-p$，则称 $x_p$ 为 $X$ 的 **$p$ 分位数**。对连续型严格增的 $F$，即

    $$F(x_p)=p\qquad\text{或}\qquad x_p=F^{-1}(p).$$

    $p=0.5$ 时，$x_{0.5}$ 称为**中位数**。标准正态 $N(0,1)$ 的 $p$ 分位数常记作 $u_p$，由对称性 $u_{1-p}=-u_p$。

!!! example "例题 3.5"

    $X\sim\operatorname{Exp}(1/3)$（即 $\lambda=1/3$），求 $x_{0.90}$。

    **解。** $F(x)=1-e^{-x/3}$（$x>0$）。令 $1-e^{-x/3}=0.90$，得 $e^{-x/3}=0.10$，$x_{0.90}=-3\ln 0.1=3\ln 10\approx 6.91$。

---

## 本章知识点归纳总结

- **期望**是加权平均（离散）或重心（连续）；线性可加，不要求独立；独立时乘积的期望等于期望的乘积。
- **方差**用 $E(X^2)-\mu^2$ 算；独立则方差可加；乘常数时方差乘平方。
- **分位数**是分布函数的反问题；$u_p$ 是标准正态分位数表的查表对象（第 6、7 章反复用）。

---

## 练习题

!!! example "练习 1"

    $X\sim B(n,p)$，用 $X=\sum X_i$ 求 $E(X)$、$D(X)$。

??? success "解答"

    $E(X_i)=p$，$D(X_i)=p(1-p)$，独立可加：$E(X)=np$，$D(X)=np(1-p)$。

!!! example "练习 2"

    $X\sim U(a,b)$，直接积分验证 $E(X)=(a+b)/2$，$D(X)=(b-a)^2/12$。

??? success "解答"

    $E(X)=\int_a^b x/(b-a)\,\mathrm{d}x=(a+b)/2$。$E(X^2)=\int_a^b x^2/(b-a)\,\mathrm{d}x=(a^2+ab+b^2)/3$，于是 $D(X)=(b-a)^2/12$。

!!! example "练习 3"

    $X\sim N(-3,25)$，$Y=2X-4$。求 $E(Y)$、$D(Y)$ 及 $Y$ 的分布。

??? success "解答"

    $E(Y)=-10$，$D(Y)=100$，$Y\sim N(-10,100)$。

!!! example "练习 4"

    设 $E(X)=0$，$D(X)=1$。求 $E[(2X+1)^2]$。

??? success "解答"

    $E[(2X+1)^2]=E[4X^2+4X+1]=4E(X^2)+1=4(D(X)+0)+1=5$。

!!! example "练习 5"

    查表知 $u_{0.975}\approx 1.96$。求 $N(0,1)$ 的 $0.025$ 分位数，以及 $N(2,9)$ 的 $0.975$ 分位数。

??? success "解答"

    $u_{0.025}=-1.96$。$X=2+3Z$，故 $x_{0.975}=2+3\times 1.96=7.88$。

!!! example "练习 6"

    证明：对非负整数值随机变量 $X$，有 $E(X)=\sum_{k=1}^\infty P\{X\ge k\}$（在期望存在时）。

??? success "解答"

    $E(X)=\sum_{n=1}^\infty n\,P\{X=n\}=\sum_{n=1}^\infty\sum_{k=1}^n P\{X=n\}=\sum_{k=1}^\infty\sum_{n=k}^\infty P\{X=n\}=\sum_{k=1}^\infty P\{X\ge k\}$。

---

**下一章预告。** 第 4 章进入“两个（多个）随机变量如何一起描述”。→ [第 4 章 多维随机变量及其分布](ch4.md)
