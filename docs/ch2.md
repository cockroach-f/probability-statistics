# 第 2 章 随机变量及其分布

!!! tip "本章目标"

    1. 理解随机变量与分布函数，掌握 $F$ 的三条性质并用 $F$ 算区间概率。
    2. 会写离散型的分布律、连续型的概率密度，并在二者之间用 $F$ 沟通。
    3. 熟记 0-1、二项、泊松、均匀、指数、正态的密度/分布律与典型题型。
    4. 会求随机变量函数 $Y=g(X)$ 的分布（离散列表合并；连续用分布函数法或公式法）。

**本章在全书中的位置。** 第 1 章用“事件语言”描述随机性；本章把结果数值化，后面第 3 章的期望方差、第 4 章的联合分布、第 5 章的极限定理都建立在分布之上。

---

## 2.1 随机变量及其分布函数

!!! definition "定义（随机变量）"

    设 $\Omega=\{\omega\}$ 是随机试验 $E$ 的样本空间，若对任意 $\omega\in\Omega$，有唯一确定的实数 $X=X(\omega)$ 与之对应，则称 $X$ 为随机变量（random variable，r.v.）。

!!! definition "定义（分布函数）"

    设 $X$ 为 r.v.，对任意实数 $x$，称

    $$F(x)=P\{X\le x\},\quad x\in(-\infty,+\infty)$$

    为 $X$ 的**分布函数**。

**性质：**

1. $F(x)$ 单调不减；
2. $0\le F(x)\le 1$，且 $F(-\infty)=\lim_{x\to-\infty}F(x)=0$，$F(+\infty)=\lim_{x\to+\infty}F(x)=1$；
3. $F(x)$ 右连续：$F(x)=F(x+0)$。

用分布函数计算概率：

$$P\{a\lt X\le b\}=F(b)-F(a),\qquad P\{X=b\}=F(b)-F(b-0).$$

---

## 2.2 离散型随机变量及其分布律

离散 r.v.——可能值为有限个或可列个。

!!! definition "定义（分布律）"

    设 $X$ 的所有可能值为 $x_k$（$k=1,2,\ldots$），$P\{X=x_k\}=p_k$，则称 $\{p_k\}$ 为 $X$ 的**分布律**（概率分布）。它满足 $p_k\ge 0$，$\sum_k p_k=1$。

分布函数：$F(x)=P\{X\le x\}=\sum_{x_k\le x}p_k$（阶梯函数）。


### 几种常见的离散分布

#### （一）0-1 分布

$X$ 只可能取 0、1，分布律：$P\{X=1\}=p$，$P\{X=0\}=1-p$（$0\lt p<1$），记 $X\sim B(1,p)$。

#### （二）二项分布

$n$ 重伯努利试验中，每次 $A$ 出现的概率为 $p$，$X$ 为 $A$ 出现的次数，则

$$P\{X=k\}=C_n^k p^k(1-p)^{n-k},\quad k=0,1,\ldots,n,$$

记 $X\sim B(n,p)$。当 $n$ 很大、$p$ 很小、$\lambda=np$ 适中时，可用泊松分布近似：

$$C_n^k p^k(1-p)^{n-k}\approx\dfrac{\lambda^k e^{-\lambda}}{k!}.$$

#### （三）泊松分布

$X$ 可能取 $0,1,2,\ldots$，分布律

$$P\{X=k\}=\dfrac{\lambda^k e^{-\lambda}}{k!},\quad k=0,1,2,\ldots\quad(\lambda>0),$$

记 $X\sim P(\lambda)$。

---

## 2.3 连续型随机变量及其概率密度

!!! definition "定义（概率密度）"

    设 $X$ 的分布函数为 $F(x)$，若存在非负可积函数 $f(x)$，使得对任意 $x$，

    $$F(x)=\int_{-\infty}^{x} f(t)\,\mathrm{d}t,$$

    则称 $X$ 为连续型 r.v.，$f(x)$ 为 $X$ 的**概率密度函数**（密度）。

**性质：**

1. 非负性：$f(x)\ge 0$；
2. 规范性：$\int_{-\infty}^{+\infty}f(x)\,\mathrm{d}x=1$；
3. 对任意实数 $a\lt b$，$P\{a\lt X\le b\}=\int_a^b f(x)\,\mathrm{d}x$；
4. 在 $f$ 的连续点，$F'(x)=f(x)$。

!!! warning "注"

    1. 连续 r.v. 取任一点的概率为 0：$P\{X=a\}=0$。因此 $P\{a\le X\le b\}=P\{a\lt X\lt b\}$ 等四种写法概率相同。
    2. **零概率事件 ≠ 不可能事件**。


### 几种常见的连续分布

#### （一）均匀分布

若 $X$ 仅在有限区间 $(a,b)$ 上取值，且在其内取值具有“等可能”性，则服从均匀分布：若 $a\le c\lt c+l\le b$，则 $P\{c\lt X\lt c+l\}$ 只与长度 $l$ 有关。

!!! definition "定义"

    $$f(x)=\begin{cases}\dfrac{1}{b-a},&x\in(a,b),\\0,&\text{其它.}\end{cases}$$

    记 $X\sim U(a,b)$。分布函数 $F(x)=0$（$x\le a$），$(x-a)/(b-a)$（$a\lt x\lt b$），$1$（$x\ge b$）。

<figure>
<img alt="均匀分布的密度" src="assets/figures/ch2_uniform.png" />
<figcaption>图 2-1　均匀分布 $U(a,b)$ 的密度：在 $(a,b)$ 上是高度为 $\dfrac{1}{b-a}$ 的水平线段，区间外为 $0$。</figcaption>
</figure>

<figure>
<img alt="均匀分布的分布函数" src="assets/figures/ch2_uniform_cdf.png" />
<figcaption>图 2-2　均匀分布的分布函数：$x\le a$ 时为 $0$，在 $(a,b)$ 上从 $0$ 直线上升到 $1$，$x\ge b$ 时为 $1$。</figcaption>
</figure>

#### （二）指数分布

实际背景：随机事件发生所需等待时间、电子元件寿命等。

!!! definition "定义"

    $$f(x)=\begin{cases}\lambda e^{-\lambda x},&x>0,\\0,&x\le 0.\end{cases}\quad(\lambda>0)$$

    记 $X\sim\operatorname{Exp}(\lambda)$。$F(x)=1-e^{-\lambda x}$（$x>0$）。

<figure>
<img alt="指数分布的密度" src="assets/figures/ch2_exp_pdf.png" />
<figcaption>图 2-3　指数分布的密度：在 $x=0$ 处最高，随后单调下降，并逐渐趋于 $0$。</figcaption>
</figure>

<figure>
<img alt="指数分布的分布函数" src="assets/figures/ch2_exp_cdf.png" />
<figcaption>图 2-4　指数分布的分布函数：从原点出发单调上升，逐渐趋于 $1$。</figcaption>
</figure>

**无记忆性：** 对任意 $s,t>0$，

$$P\{X>s+t\mid X>s\}=P\{X>t\}.$$

#### （三）正态分布

实际背景：受大量相互独立因素共同影响、无一因素起主导作用时，描述该现象的 r.v. 常近似服从正态分布。

!!! definition "定义"

    $$f(x)=\dfrac{1}{\sqrt{2\pi}\,\sigma}\exp\!\left(-\dfrac{(x-\mu)^2}{2\sigma^2}\right),\quad -\infty\lt x<\infty$$

    （$\sigma>0$），记 $X\sim N(\mu,\sigma^2)$。

**正态曲线的性质：**

1. 钟形：中间高，两边低；
2. 关于 $x=\mu$ 对称；
3. 在 $\mu\pm\sigma$ 处有拐点，以 $x$ 轴为渐近线；
4. $\mu$ 为位置参数，$\sigma$ 为形状参数。

<figure>
<img alt="正态曲线随标准差的变化" src="assets/figures/ch2_normal_curves.png" />
<figcaption>图 2-5　三条正态密度曲线，中心相同。$\sigma=0.05$ 的红色曲线最高最尖，$\sigma=0.10$ 次之，$\sigma=1.5$ 的蓝色曲线最矮最平。$\sigma$ 越小，取值越集中在中心附近。</figcaption>
</figure>

**标准正态分布** $X\sim N(0,1)$：密度 $\varphi(x)=\dfrac{1}{\sqrt{2\pi}}e^{-x^2/2}$，分布函数 $\Phi(x)=\int_{-\infty}^{x}\varphi(t)\,\mathrm{d}t$。查表时用到 $\Phi(-x)=1-\Phi(x)$。

<figure>
<img alt="标准正态密度" src="assets/figures/ch2_std_normal.png" />
<figcaption>图 2-6　标准正态密度 $\varphi(x)$，关于纵轴对称。曲线上标出的两个点是拐点，位于 $\pm\sigma$；标准正态的 $\sigma=1$。</figcaption>
</figure>

!!! example "例题"

    设 $X\sim N(0,1)$，计算：

    1. $F(2.35)=\Phi(2.35)=0.9906$
    2. $P\{X<-1.24\}=\Phi(-1.24)=1-\Phi(1.24)=1-0.8925=0.1075$
    3. $P\{|X|<1.54\}=2\Phi(1.54)-1=2\times0.9382-1=0.8764$

    表的逆用：已知 $\Phi(z)=0.9$，则 $z\approx1.28$。当 $x>6.0$ 时，一般认为 $\Phi(x)\approx1$。

!!! theorem "定理（标准化）"

    若 $X\sim N(\mu,\sigma^2)$，则 $X^*=\dfrac{X-\mu}{\sigma}\sim N(0,1)$。从而

    $$F(x)=P\{X\le x\}=\Phi\!\left(\dfrac{x-\mu}{\sigma}\right),\qquad P\{a\lt X\le b\}=\Phi\!\left(\dfrac{b-\mu}{\sigma}\right)-\Phi\!\left(\dfrac{a-\mu}{\sigma}\right).$$

!!! example "例题"

    设 $Y\sim N(1.5,4)$（即 $\mu=1.5$，$\sigma=2$），计算：

    1. $F(3.5)=P\{Y<3.5\}=\Phi(1)=0.8413$
    2. $P\{Y<-4\}=\Phi(-2.75)=1-\Phi(2.75)=1-0.9970=0.0030$
    3. $P\{Y>2\}=1-\Phi(0.25)=1-0.5987=0.4013$
    4. $P\{|Y|<3\}=\Phi\!\left(\dfrac{3-1.5}{2}\right)-\Phi\!\left(\dfrac{-3-1.5}{2}\right)=\Phi(0.75)-\Phi(-2.25)$

!!! example "例题（车门高度，p57）"

    设计公共汽车车门高度，要求男子碰头机会在 1% 以下。设男子身高 $X\sim N(170,36)$（单位 cm），问车门高度至少应为多高？

    **解。** 要 $P\{X>h\}\le0.01$，即 $\Phi\!\left(\dfrac{h-170}{6}\right)\ge0.99$。查表 $\Phi(2.33)\approx0.99$，故

    $$\dfrac{h-170}{6}\ge2.33\Rightarrow h\ge170+13.98\approx183.98\ \mathrm{cm}.$$

!!! example "例题（$3\sigma$ 原则，p57）"

    设 $X\sim N(\mu,\sigma^2)$，计算 $P\{|X-\mu|\le3\sigma\}$。

    **解。** $P\{|X-\mu|\le3\sigma\}=\Phi(3)-\Phi(-3)=2\Phi(3)-1=2\times0.9987-1=0.9973$。

    虽然正态变量取值范围是 $(-\infty,+\infty)$，但 99.73% 的值落在 $(\mu-3\sigma,\mu+3\sigma)$ 内，这就是**正态分布的 $3\sigma$ 原则**。

---

## 2.4 随机变量的函数的分布

已知 r.v. $X$ 和连续函数 $y=g(x)$，则 $Y=g(X)$ 也是 r.v.，称 $Y$ 为 $X$ 的函数。

### 1. 离散情形：由分布律求 $Y=g(X)$ 的分布律

!!! example "例题"

    设 $X$ 的分布律为

    | $X$ | $-2$ | $-1$ | $0$ | $1$ | $2$ |
    |---|---|---|---|---|---|
    | $P$ | 0.3 | 0.2 | 0.1 | 0.3 | 0.1 |

    求：(1) $Y=3X+2$ 的分布律；(2) $Z=X^2$ 的分布律。

    **解。**

    (1) $Y$ 取 $-4,-1,2,5,8$，概率依次为 0.3, 0.2, 0.1, 0.3, 0.1（一一对应，概率不变）。

    (2) $Z$ 取 $0,1,4$：$P\{Z=0\}=P\{X=0\}=0.1$，$P\{Z=1\}=P\{X=\pm1\}=0.2+0.3=0.5$，$P\{Z=4\}=P\{X=\pm2\}=0.3+0.1=0.4$。

!!! example "例题"

    设 $P\!\left\{X=\dfrac{n\pi}{2}\right\}=\left(\dfrac12\right)^n$（$n=1,2,\ldots$），求 $Y=\sin X$ 的分布律。

    **解。** $\sin(n\pi/2)$ 按 $n$ 模 4 分类：
    - $n=4k+1$：$\sin=1$；
    - $n=4k+3$：$\sin=-1$；
    - $n$ 为偶数（$n=4k$ 或 $n=4k+2$）：$\sin=0$。

    于是（几何级数，$|r|=1/16$）

    $$
    \begin{aligned}
    P\{Y=1\}&=\sum_{k=0}^{\infty}\left(\dfrac12\right)^{4k+1}
      =\dfrac{1/2}{1-1/16}=\dfrac{8}{15},\\
    P\{Y=-1\}&=\sum_{k=0}^{\infty}\left(\dfrac12\right)^{4k+3}
      =\dfrac{1/8}{1-1/16}=\dfrac{2}{15},\\
    P\{Y=0\}&=\sum_{k=1}^{\infty}\left(\dfrac12\right)^{4k}+\sum_{k=0}^{\infty}\left(\dfrac12\right)^{4k+2}
      =\dfrac{1/16}{15/16}+\dfrac{1/4}{15/16}=\dfrac{1}{3}.
    \end{aligned}
    $$

    三者之和 $8/15+2/15+1/3=1$。

### 2. 连续情形：由密度求 $Y=g(X)$ 的密度

常用方法：(1) **分布函数法**；(2) **公式法**。

!!! example "例题（$f_X(x)=x/8$，$Y=2X+8$）"

    设 $X$ 具有概率密度

    $$f_X(x)=\begin{cases}x/8,&0\lt x<4,\\0,&\text{其它,}\end{cases}$$

    求 $Y=2X+8$ 的概率密度。

    **解（公式法）。** $y=2x+8$ 严格增，$x=(y-8)/2$，$\mathrm{d}x/\mathrm{d}y=1/2$。当 $0\lt x<4$ 时 $8\lt y<16$，故

    $$f_Y(y)=f_X\!\left(\dfrac{y-8}{2}\right)\cdot\dfrac12
      =\dfrac{(y-8)/2}{8}\cdot\dfrac12
      =\dfrac{y-8}{32},\quad 8\lt y<16$$

    （其它为 0）。亦可先写 $F_Y(y)=P\{2X+8\le y\}=F_X((y-8)/2)$ 再求导，结果相同。

!!! example "例题（$X\sim N(0,1)$，$Y=X^2$）"

    设 $X\sim N(0,1)$，求 $Y=X^2$ 的概率密度。

    **解（分布函数法）。** 对 $y\le0$，$F_Y(y)=0$。对 $y>0$，

    $$F_Y(y)=P\{X^2\le y\}=P\{-|X|\le\sqrt{y}\}=\Phi(\sqrt{y})-\Phi(-\sqrt{y})=2\Phi(\sqrt{y})-1.$$

    求导得

    $$f_Y(y)=\dfrac{1}{\sqrt{y}}\varphi(\sqrt{y})=\dfrac{1}{\sqrt{2\pi y}}e^{-y/2},\quad y>0$$

    （即自由度为 1 的 $\chi^2$ 密度；其它为 0）。

!!! theorem "定理（p62）"

    设 $X$ 具有密度 $f_X(x)$，$-\infty\lt x<\infty$，又设 $g(x)$ 处处可导且恒有 $g'(x)>0$（或恒有 $g'(x)<0$），则 $Y=g(X)$ 的密度为

    $$f_Y(y)=f_X\!\bigl(h(y)\bigr)\,\lvert h'(y)\rvert,$$

    其中 $h$ 为 $g$ 的反函数。

!!! example "例题"

    设 $X$ 具有密度 $f(x)=e^{-x}$（$x>0$；其它为 0），求 $Y=X^2$ 的密度。

    **解（分布函数法）。** 对 $y>0$，$F_Y(y)=P\{X^2\le y\}=P\{0\lt X\le\sqrt{y}\}=\int_0^{\sqrt{y}}e^{-x}\,\mathrm{d}x=1-e^{-\sqrt{y}}$，故

    $$f_Y(y)=\dfrac{1}{2\sqrt{y}}e^{-\sqrt{y}},\quad y>0.$$

!!! example "例题（p64）"

    设 $X\sim N(\mu,\sigma^2)$，试证 $Y=aX+b$（$a\neq0$）也服从正态分布。

    **证。** 由定理，$h(y)=(y-b)/a$，$h'(y)=1/a$，代入正态密度即得 $Y\sim N(a\mu+b,a^2\sigma^2)$。

!!! example "例题（p64）"

    设 $X\sim U(-\pi/2,\pi/2)$，$Y=\tan X$，求 $Y$ 的概率密度。

    **解。** $f_X(x)=\dfrac{1}{\pi}$（$|x|<\pi/2$）。$y=\tan x$ 在 $(-\pi/2,\pi/2)$ 严格增，反函数 $x=\arctan y$，$x'=1/(1+y^2)$。故

    $$f_Y(y)=\dfrac{1}{\pi}\cdot\dfrac{1}{1+y^2},\quad y\in\mathbb{R}$$

    （柯西分布）。

---

## 本章知识点归纳总结

1. 用 r.v. 描述随机现象是近代概率最重要的方法；对 r.v. 既要知道它可能取哪些值，更要知道它以怎样的概率取这些值。
2. 分布函数 $F(x)=P\{X\le x\}$：$F(-\infty)=0$，$F(+\infty)=1$，单调不减，右连续。
3. 离散型用分布律，连续型用密度；常见分布见下表。

| 类型 | 分布 | 记号 | 核心 |
|---|---|---|---|
| 离散 | 0-1 | $B(1,p)$ | $p^k(1-p)^{1-k}$ |
| 离散 | 二项 | $B(n,p)$ | $C_n^k p^k(1-p)^{n-k}$ |
| 离散 | 泊松 | $P(\lambda)$ | $\lambda^k e^{-\lambda}/k!$ |
| 连续 | 均匀 | $U(a,b)$ | $1/(b-a)$ |
| 连续 | 指数 | $\operatorname{Exp}(\lambda)$ | $\lambda e^{-\lambda x}$（$x>0$），无记忆性 |
| 连续 | 正态 | $N(\mu,\sigma^2)$ | 标准化后查 $\Phi$；$3\sigma$ 原则 |



**下一章预告。** 第 3 章讨论期望、方差与分位数——在分布之上提取最有用的数字特征。→ [第 3 章 随机变量的数字特征](ch3.md)
