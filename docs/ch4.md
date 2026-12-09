# 第 4 章 多维随机变量及其分布

!!! tip "本章目标"

    1. 会写二维离散分布律与连续联合密度，会由联合求边缘与条件。
    2. 会判断独立性；会求简单二维函数（和、商、极值）的分布。
    3. 掌握 $E(X\pm Y)$、$D(X\pm Y)$、协方差与相关系数；分清“独立”与“不相关”。

**本章在全书中的位置。** 把第 2–3 章的“一个数”推广到“一对数/一组数”。抽样分布、回归分析都建立在多维框架上。

---

## 4.1 多维随机变量及其联合分布

**引例：** $E_1$ 任取一人测身高 $X$ 与体重 $Y$；$E_2$ 射击一枪观察弹着点 $(X,Y)$。

!!! definition "定义"

    若 $X,Y$ 均为定义在同一 $\Omega$ 上的 r.v.，则称 $(X,Y)$ 为**二维随机变量**（二维随机向量）。

### 分布函数

$$F(x,y)=P\{X\le x,\ Y\le y\}.$$

性质：关于 $x,y$ 均不减；$0\le F\le1$；$F(-\infty,y)=F(x,-\infty)=0$，$F(+\infty,+\infty)=1$；右连续；矩形概率

$$P\{x_1\lt X\le x_2,\ y_1\lt Y\le y_2\}=F(x_2,y_2)-F(x_1,y_2)-F(x_2,y_1)+F(x_1,y_1).$$

### 离散型分布律

$P\{X=x_i,Y=y_j\}=p_{ij}\ge0$，$\sum_i\sum_j p_{ij}=1$。

!!! example "例题（p92）"

    袋中 16 个小球（10 白 6 黑），不放回取两次。令

    $$X=\begin{cases}1,&\text{第 1 次黑},\\0,&\text{第 1 次白},\end{cases}
    \quad
    Y=\begin{cases}1,&\text{第 2 次黑},\\0,&\text{第 2 次白}.\end{cases}$$

    求 $(X,Y)$ 的分布律。

    **解。** $P\{X=1,Y=1\}=\dfrac{6}{16}\cdot\dfrac{5}{15}=\dfrac{1}{8}$，$P\{X=1,Y=0\}=\dfrac{6}{16}\cdot\dfrac{10}{15}=\dfrac{1}{4}$，$P\{X=0,Y=1\}=\dfrac{10}{16}\cdot\dfrac{6}{15}=\dfrac{1}{4}$，$P\{X=0,Y=0\}=\dfrac{10}{16}\cdot\dfrac{9}{15}=\dfrac{3}{8}$。

!!! example "思考题"

    $X$ 在 $1,2,3,4$ 中等可能取值，$Y$ 在 $1$ 至 $X$ 中等可能取整数值。求 $(X,Y)$ 的分布律和 $F(2,2)$。

    **解。** $P\{X=i,Y=j\}=\dfrac{1}{4}\cdot\dfrac{1}{i}$（$1\le j\le i\le4$）。表格：

    | $Y\backslash X$ | 1 | 2 | 3 | 4 |
    |---|---|---|---|---|
    | 1 | $1/4$ | $1/8$ | $1/12$ | $1/16$ |
    | 2 | 0 | $1/8$ | $1/12$ | $1/16$ |
    | 3 | 0 | 0 | $1/12$ | $1/16$ |
    | 4 | 0 | 0 | 0 | $1/16$ |

    $F(2,2)=P\{X\le2,Y\le2\}=\dfrac14+\dfrac18+\dfrac18=\dfrac12$。

!!! example "例题（p93）"

    把三个小球等可能放入编号 1,2,3 的三个盒子，$X=$ 落入盒 1 的球数，$Y=$ 落入盒 2 的球数。求分布律，并计算 $P\{X=Y\}$，$P\{X>Y\}$。

    **解。** 总结果 $3^3=27$。$(X,Y)$ 可能值满足 $x+y\le3$。可算得 $P\{X=Y\}=\dfrac{7}{27}$，$P\{X>Y\}=\dfrac{10}{27}$（详见联合表）。

### 连续型概率密度

若 $F(x,y)=\int_{-\infty}^{y}\int_{-\infty}^{x}f(u,v)\,\mathrm{d}u\mathrm{d}v$，则称 $f$ 为联合密度。性质：$f\ge0$；$\iint f=1$；落在平面区域 $G$ 的概率等于 $f$ 在 $G$ 上的二重积分。

!!! example "例题（p95）"

    $$f(x,y)=\begin{cases}6e^{-2x-3y},&x>0,y>0,\\0,&\text{其它.}\end{cases}$$

    1. 求 $F(x,y)$；
    2. 求 $P\{X<1,Y<1\}$，$P\{X<1,Y>1\}$，$P\{X>Y\}$。

    **解。** 对 $x>0,y>0$，$F(x,y)=(1-e^{-2x})(1-e^{-3y})$。其余用积分计算。


### 两个常见的二维连续分布

**1. 二维均匀分布：** $D$ 面积为 $S$，则 $f(x,y)=1/S$（$(x,y)\in D$），其它为 0。落在子区域 $A\subset D$ 的概率与 $A$ 面积成正比。

**2. 二维正态分布：** $N(\mu_1,\mu_2,\sigma_1^2,\sigma_2^2,\rho)$，密度含指数二次型（标准公式见教材 p97）。边缘均为正态；$\rho=0$ 时独立。

<figure>
<img alt="二维正态联合密度曲面" src="assets/figures/ch4_bivariate_normal.png" />
<figcaption>图 4-1　二维正态分布的联合密度曲面：中间隆起成钟形，离中心越远越低。</figcaption>
</figure>

---

## 4.2 边缘分布

$$F_X(x)=F(x,+\infty),\qquad F_Y(y)=F(+\infty,y).$$

离散：$P\{X=x_i\}=\sum_j p_{ij}$。连续：$f_X(x)=\int_{-\infty}^{+\infty}f(x,y)\,\mathrm{d}y$。

!!! example "例题（p100）"

    设 $(X,Y)$ 的分布函数为

    $$F(x,y)=\begin{cases}1-e^{-x}-e^{-y}+e^{-x-y-\lambda xy},&x>0,\ y>0,\\0,&\text{其它,}\end{cases}\qquad \lambda>0.$$

    求关于 $X$ 和 $Y$ 的边缘分布函数。

    **解。** 令 $y\to+\infty$，此时 $e^{-y}\to0$，$e^{-x-y-\lambda xy}=e^{-x}\,e^{-y(1+\lambda x)}\to0$，故

    $$F_X(x)=F(x,+\infty)=\begin{cases}1-e^{-x},&x>0,\\0,&x\le0.\end{cases}$$

    同理 $F_Y(y)=1-e^{-y}$（$y>0$），$y\le0$ 时为 0。

!!! example "例题（p102）"

    $$f(x,y)=\begin{cases}\dfrac{24}{5}y(2-x),&0\le x\le1,\ 0\le y\le x,\\0,&\text{其它.}\end{cases}$$

    求边缘密度及 $P\{X<1/2\}$。

<figure>
<img alt="例题 p102 的三角形区域" src="assets/figures/ch4_region_triangle.png" />
<figcaption>图 4-2　例题 p102 的密度非零区域：直线 $y=x$ 下方、$x$ 轴上方、$0\le x\le 1$ 围成的三角形，即 $0\le y\le x\le 1$。</figcaption>
</figure>

!!! example "例题"

    $$f(x,y)=\begin{cases}6,&x^2\le y\le x,\\0,&\text{其它.}\end{cases}$$

    求边缘密度（先确定 $(x,y)$ 的范围：$0\le x\le1$ 且 $x^2\le y\le x$）。

<figure>
<img alt="直线与抛物线之间的区域" src="assets/figures/ch4_region_parabola.png" />
<figcaption>图 4-3　密度 $f(x,y)=6$ 的非零区域：夹在直线 $y=x$ 与抛物线 $y=x^2$ 之间的黄色区域，$0\le x\le 1$。</figcaption>
</figure>

!!! example "例题（单位圆上均匀）"

    $(X,Y)$ 在 $x^2+y^2\le1$ 上均匀，$f=1/\pi$。当 $|x|\le1$ 时，

    $$f_X(x)=\int_{-\sqrt{1-x^2}}^{\sqrt{1-x^2}}\dfrac{1}{\pi}\,\mathrm{d}y=\dfrac{2}{\pi}\sqrt{1-x^2}.$$

<figure>
<img alt="单位圆均匀分布区域" src="assets/figures/ch4_unit_circle.png" />
<figcaption>图 4-4　单位圆 $x^2+y^2\le 1$ 上的二维均匀分布区域（阴影部分）。</figcaption>
</figure>

!!! example "例题（p103）"

    若 $(X,Y)\sim N(\mu_1,\mu_2,\sigma_1^2,\sigma_2^2,\rho)$，则边缘 $X\sim N(\mu_1,\sigma_1^2)$，$Y\sim N(\mu_2,\sigma_2^2)$（与 $\rho$ 无关）。


!!! example "例题（边缘为正态，联合非二维正态）"

    设二维随机变量 $(X,Y)$ 的概率密度为

    $$f(x,y)=\dfrac{1}{2\pi}e^{-\frac12(x^2+y^2)}\,(1+\sin x\sin y).$$

    试求关于 $X$、$Y$ 的边缘概率密度函数。

    **解。** 利用奇偶函数的积分性质：在 $y\in\mathbb{R}$ 上 $\sin y$ 为奇函数、$e^{-y^2/2}$ 为偶函数，故 $\int_{-\infty}^{+\infty}e^{-y^2/2}\sin y\,\mathrm{d}y=0$，于是

    $$f_X(x)=\int_{-\infty}^{+\infty}f(x,y)\,\mathrm{d}y=\dfrac{1}{\sqrt{2\pi}}e^{-x^2/2},$$

    同理 $f_Y(y)=\dfrac{1}{\sqrt{2\pi}}e^{-y^2/2}$。

    **注：** 此例说明，边缘分布均为正态分布的二维随机变量，其联合分布不一定是二维正态分布。

---

## 4.3 条件分布

——已知一个 r.v. 取定的条件下，另一个 r.v. 的分布。

### 条件分布函数

$$F_{X\mid Y}(x\mid y)=P\{X\le x\mid Y=y\}.$$

### 离散型：条件分布律

若 $P\{Y=y_j\}>0$，则

$$P\{X=x_i\mid Y=y_j\}=\dfrac{p_{ij}}{P\{Y=y_j\}}=\dfrac{p_{ij}}{p_{\cdot j}}.$$

!!! example "例题（$Y=2$ 条件下 $X$ 的条件分布律）"

    设 $(X,Y)$ 的联合分布律为

    | $Y\backslash X$ | 1 | 2 | 3 | 4 |
    |---|---|---|---|---|
    | 1 | 0.1 | 0 | 0.1 | 0 |
    | 2 | 0.3 | 0 | 0.1 | 0.2 |
    | 3 | 0 | 0.2 | 0 | 0 |

    求在 $Y=2$ 条件下 $X$ 的条件分布律。

    **解。** $P\{Y=2\}=0.3+0+0.1+0.2=0.6$。于是

    $$
    \begin{aligned}
    P\{X=1\mid Y=2\}&=\dfrac{0.3}{0.6}=\dfrac12,\\
    P\{X=2\mid Y=2\}&=0,\\
    P\{X=3\mid Y=2\}&=\dfrac{0.1}{0.6}=\dfrac16,\\
    P\{X=4\mid Y=2\}&=\dfrac{0.2}{0.6}=\dfrac13.
    \end{aligned}
    $$

### 连续型：条件概率密度

当边缘密度 $f_Y(y)>0$ 时，

$$f_{X\mid Y}(x\mid y)=\dfrac{f(x,y)}{f_Y(y)};\qquad
f_{Y\mid X}(y\mid x)=\dfrac{f(x,y)}{f_X(x)}\quad(f_X(x)>0).$$

!!! example "例题（p108，单位圆上均匀的条件密度）"

    设 $(X,Y)$ 在单位圆域 $x^2+y^2\le1$ 上均匀，$f(x,y)=1/\pi$。求 $f_{X\mid Y}(x\mid y)$。

    **解。** 先得边缘（$|y|\le1$）

    $$f_Y(y)=\dfrac{2}{\pi}\sqrt{1-y^2}.$$

    于是当 $|y|<1$ 且 $|x|\le\sqrt{1-y^2}$ 时，

    $$f_{X\mid Y}(x\mid y)=\dfrac{1/\pi}{(2/\pi)\sqrt{1-y^2}}=\dfrac{1}{2\sqrt{1-y^2}},$$

    其它为 0。即在 $Y=y$ 条件下，$X$ 在 $\bigl(-\sqrt{1-y^2},\sqrt{1-y^2}\bigr)$ 上均匀。

!!! example "例题"

    设 $(X,Y)$ 具有概率密度

    $$f(x,y)=\begin{cases}\dfrac{6}{(x+y+1)^4},&x>0,\ y>0,\\0,&\text{其它.}\end{cases}$$

    试求：(1) $f_{X\mid Y}(x\mid y)$；(2) $P\{-1\le X\le1\mid Y=1\}$。

    **解。** (1) 当 $y>0$ 时，

    $$f_Y(y)=\int_0^{+\infty}\dfrac{6}{(x+y+1)^4}\,\mathrm{d}x=\dfrac{2}{(y+1)^3},$$

    故当 $x>0$ 时

    $$f_{X\mid Y}(x\mid y)=\dfrac{6/(x+y+1)^4}{2/(y+1)^3}=\dfrac{3(y+1)^3}{(x+y+1)^4}.$$

    (2) 因 $X>0$，$\{-1\le X\le1\}$ 即 $\{0\lt X\le1\}$。在 $Y=1$ 条件下 $f_{X\mid Y}(x\mid 1)=\dfrac{3\cdot 2^3}{(x+2)^4}=\dfrac{24}{(x+2)^4}$，所以

    $$P\{-1\le X\le1\mid Y=1\}=\int_0^{1}\dfrac{24}{(x+2)^4}\,\mathrm{d}x=1-\dfrac{8}{27}=\dfrac{19}{27}.$$

!!! example "例题（由边缘与条件求联合，再求另一边缘）"

    设 $X$ 在 $(0,1)$ 上随机取值；当 $X=x$ 时，$Y$ 在 $(x,1)$ 上随机取值。求 $Y$ 的概率密度。

    **解。**

    $$f_X(x)=\begin{cases}1,&0\lt x<1,\\0,&\text{其它,}\end{cases}
    \qquad
    f_{Y\mid X}(y\mid x)=\begin{cases}\dfrac{1}{1-x},&x\lt y<1,\\0,&\text{其它.}\end{cases}$$

    联合密度

    $$f(x,y)=f_X(x)f_{Y\mid X}(y\mid x)=\begin{cases}\dfrac{1}{1-x},&0\lt x\lt y<1,\\0,&\text{其它.}\end{cases}$$

    故当 $0\lt y<1$ 时，

    $$f_Y(y)=\int_0^y\dfrac{1}{1-x}\,\mathrm{d}x=-\ln(1-y),$$

    其它为 0。

!!! example "例题"

    设

    $$f(x,y)=\begin{cases}3x,&0\le y\lt x<1,\\0,&\text{其它.}\end{cases}$$

    求：(1) $f_{Y\mid X}(y\mid x)$；(2) $P\{Y\le1/8\mid X=1/4\}$；(3) $P\{Y\le1/8\mid X<1/4\}$。

    **解。** (1) 当 $0\lt x<1$ 时，$f_X(x)=\int_0^x 3x\,\mathrm{d}y=3x^2$，故

    $$f_{Y\mid X}(y\mid x)=\dfrac{3x}{3x^2}=\dfrac{1}{x}\quad(0\lt y\lt x).$$

    (2) $P\{Y\le1/8\mid X=1/4\}=\int_0^{1/8}4\,\mathrm{d}y=1/2$。

    (3) 由条件概率定义，

    $$P\!\left\{Y\le\dfrac18\,\middle|\,X<\dfrac14\right\}=\dfrac{P\{Y\le1/8,\,X<1/4\}}{P\{X<1/4\}}.$$

    分母 $P\{X<1/4\}=\int_0^{1/4}3x^2\,\mathrm{d}x=\dfrac{1}{64}$。分子中 $0\le y\le1/8$、$y\lt x<1/4$，

    $$P\!\left\{Y\le\dfrac18,\,X<\dfrac14\right\}=\int_0^{1/8}\!\!\int_y^{1/4}3x\,\mathrm{d}x\,\mathrm{d}y=\dfrac{11}{1024}.$$

    故所求概率为 $\dfrac{11/1024}{1/64}=\dfrac{11}{16}$。

---

## 4.4 随机变量的独立性

事件 $A,B$ 相互独立 $\Leftrightarrow P(AB)=P(A)P(B)$。

!!! definition "定义"

    若对任意 $x,y\in\mathbb{R}$ 都有 $F(x,y)=F_X(x)F_Y(y)$，则称 $X$ 与 $Y$ **相互独立**。此时

    $$P\{X\le x,\,Y\le y\}=P\{X\le x\}P\{Y\le y\}.$$

    独立时，联合分布与边缘分布相互确定。

!!! example "例题（指数型联合分布函数）"

    设

    $$F(x,y)=\begin{cases}1-e^{-x}-e^{-y}+e^{-x-y},&x>0,\,y>0,\\0,&\text{其它.}\end{cases}$$

    判断 $X$ 与 $Y$ 的独立性。

    **解。** $F_X(x)=F(x,+\infty)=1-e^{-x}$（$x>0$），故 $X\sim\operatorname{Exp}(1)$；同理 $Y\sim\operatorname{Exp}(1)$。从而 $F(x,y)=F_X(x)F_Y(y)$，故相互独立。

!!! example "例题（经验判断）"

    甲掷均匀硬币两次，记正面出现次数为 $X$；乙掷均匀骰子一次，记点数为 $Y$。问 $X$ 与 $Y$ 是否独立？

    **解。** “甲掷硬币”与“乙掷骰子”互不影响，两试验独立，从而 $X,Y$ 相互独立。

### 二维离散型的独立性

$X,Y$ 独立 $\Leftrightarrow$ $P\{X=x_i,Y=y_j\}=P\{X=x_i\}P\{Y=y_j\}$，即 $p_{ij}=p_{i\cdot}p_{\cdot j}$。

!!! example "例题（2 白 3 黑，有放回 / 无放回）"

    袋中 2 白 3 黑，取两次，每次一球。令

    $$X=\begin{cases}1,&\text{第 1 次白},\\0,&\text{第 1 次黑,}\end{cases}
    \quad
    Y=\begin{cases}1,&\text{第 2 次白},\\0,&\text{第 2 次黑.}\end{cases}$$

    问有放回与无放回时 $X,Y$ 是否独立？

    **解（有放回）。** 联合表：

    | $Y\backslash X$ | 0 | 1 | $P\{Y=j\}$ |
    |---|---|---|---|
    | 0 | 9/25 | 6/25 | 3/5 |
    | 1 | 6/25 | 4/25 | 2/5 |
    | $P\{X=i\}$ | 3/5 | 2/5 | 1 |

    对一切 $i,j$ 有 $P\{X=i,Y=j\}=P\{X=i\}P\{Y=j\}$，故独立。

    **解（无放回）。** 联合表：

    | $Y\backslash X$ | 0 | 1 | $P\{Y=j\}$ |
    |---|---|---|---|
    | 0 | 6/20 | 6/20 | 3/5 |
    | 1 | 6/20 | 2/20 | 2/5 |
    | $P\{X=i\}$ | 3/5 | 2/5 | 1 |

    例如 $P\{X=0,Y=0\}=6/20\neq(3/5)(3/5)$，故不独立。

!!! example "例题（p115-2）"

    已知 $X$ 与 $Y$ 的边缘分布律分别为

    | $X$ | $-1$ | $0$ | $1$ |  | $Y$ | $0$ | $1$ |
    |---|---|---|---|---|---|---|---|
    | $P$ | $1/4$ | $1/2$ | $1/4$ |  | $P$ | $1/2$ | $1/2$ |

    (1) 若 $X,Y$ 相互独立，求 $(X,Y)$ 的分布律；
    (2) 若已知 $P\{XY=0\}=1$，求 $(X,Y)$ 的分布律。

    **解（独立情形）。** $p_{ij}=P\{X=x_i\}P\{Y=y_j\}$：

    | $Y\backslash X$ | $-1$ | $0$ | $1$ | $P\{Y\}$ |
    |---|---|---|---|---|
    | 0 | 1/8 | 1/4 | 1/8 | 1/2 |
    | 1 | 1/8 | 1/4 | 1/8 | 1/2 |
    | $P\{X\}$ | 1/4 | 1/2 | 1/4 | 1 |

    **解（$P\{XY=0\}=1$）。** 则 $P\{XY\neq0\}=0$，即 $X=\pm1$ 时必有 $Y=0$，$Y=1$ 时必有 $X=0$。结合边缘得：

    | $Y\backslash X$ | $-1$ | $0$ | $1$ | $P\{Y\}$ |
    |---|---|---|---|---|
    | 0 | 1/4 | 0 | 1/4 | 1/2 |
    | 1 | 0 | 1/2 | 0 | 1/2 |
    | $P\{X\}$ | 1/4 | 1/2 | 1/4 | 1 |

### 二维连续型的独立性

$X,Y$ 独立 $\Leftrightarrow$ $f(x,y)=f_X(x)f_Y(y)$（在公共连续点），等价于 $F(x,y)=F_X(x)F_Y(y)$。

!!! example "例题（区域 $D$ 上均匀）"

    设 $(X,Y)$ 服从某区域 $D$ 上的均匀分布。若 $D$ 不是矩形，则一般 $f(x,y)$ 不能写成只含 $x$ 的函数与只含 $y$ 的函数之积，故 $X,Y$ **不独立**。

!!! example "例题（矩形上均匀）"

    设 $D=\{(x,y):a\le x\le b,\;c\le y\le d\}$ 上均匀，则

    $$f(x,y)=\dfrac{1}{(b-a)(d-c)}\quad((x,y)\in D),$$

    且 $f_X(x)=1/(b-a)$（$a\le x\le b$），$f_Y(y)=1/(d-c)$（$c\le y\le d$），故 $f=f_X f_Y$，**独立**。

!!! example "例题（p113，二维正态）"

    设 $(X,Y)\sim N(\mu_1,\mu_2,\sigma_1^2,\sigma_2^2,\rho)$。边缘 $X\sim N(\mu_1,\sigma_1^2)$，$Y\sim N(\mu_2,\sigma_2^2)$。联合密度可分解为边缘密度之积当且仅当 $\rho=0$。故二维正态时：**独立 $\Leftrightarrow$ $\rho=0$（不相关）**。

!!! theorem "定理（连续型独立的充要条件）"

    若 $(X,Y)$ 有密度 $f$，则 $X,Y$ 相互独立的充要条件是：
    (1) $f(x,y)\neq0$ 的区域为矩形 $a\lt x\lt b,\;c\lt y\lt d$（可为无穷）；
    (2) 在该区域上 $f(x,y)$ 可写成 $g(x)h(y)$ 的形式。

!!! example "例题"

    $$f(x,y)=\begin{cases}e^{-(x+y)},&x>0,\,y>0,\\0,&\text{其它.}\end{cases}$$

    支撑为直角形“矩形”（第一象限），且 $f(x,y)=e^{-x}e^{-y}$，故独立。

!!! example "例题"

    $$f(x,y)=\begin{cases}6,&x^2\le y\le x,\\0,&\text{其它.}\end{cases}$$

    支撑 $x^2\le y\le x$ 不是矩形，故 **不独立**。

### 判断独立性的常用方法

1. 含义或经验：两 r.v. 取值互不影响则独立；
2. $F(x,y)=F_X(x)F_Y(y)$；
3. 离散：$p_{ij}=p_{i\cdot}p_{\cdot j}$；连续：$f=f_X f_Y$，或看支撑是否为矩形并可分离变量。

### 多维随机变量的推广（p98）

设 $X_i=X_i(\omega)$（$i=1,\ldots,n$）均为 r.v.，则称 $(X_1,\ldots,X_n)$ 为 **$n$ 维随机变量**。

- **联合分布函数** $F(x_1,\ldots,x_n)=P\{X_1\le x_1,\ldots,X_n\le x_n\}$。
- **多维离散**：联合分布律 $P\{X_1=x_{i_1},\ldots,X_n=x_{i_n}\}$。
- **多维连续**：存在非负 $f(x_1,\ldots,x_n)$ 使 $F$ 为对其的 $n$ 重积分。
- **边缘分布**：将 $F$ 中其余分量趋于 $+\infty$。
- **独立性**：$F(x_1,\ldots,x_n)=\prod_{i=1}^n F_{X_i}(x_i)$（连续型则联合密度等于各边缘密度之积）。

---

## 4.5 多维随机变量函数的分布

问题：已知 $(X,Y)$ 的联合分布，求 $Z=g(X,Y)$ 的分布。

### 离散型

!!! example "例题（$Z=X+Y$）"

    设 $(X,Y)$ 的分布律为（括号内为该格上的 $X+Y$）

    | $X\backslash Y$ | $-1$ | $0$ | $1$ |
    |---|---|---|---|
    | 1 | 0.07（0） | 0.28（1） | 0.15（2） |
    | 2 | 0.09（1） | 0.22（2） | 0.19（3） |

    求 $Z=X+Y$ 的分布律。

    **解。** 合并同值：

    | $Z$ | 0 | 1 | 2 | 3 |
    |---|---|---|---|---|
    | $P$ | 0.07 | $0.28+0.09=0.37$ | $0.15+0.22=0.37$ | 0.19 |

!!! example "例题（$X+Y$ 与 $2X-Y$）"

    设 $(X,Y)$ 的分布律为

    | $X\backslash Y$ | 1 | 2 | 3 |
    |---|---|---|---|
    | 0 | 0.1 | 0.3 | 0.1 |
    | 1 | 0.2 | 0.2 | 0.1 |

    分别求 $X+Y$ 与 $2X-Y$ 的分布律。

    **解。** 各格上 $X+Y$ 取 $1,2,3,2,3,4$；$2X-Y$ 取 $-1,-2,-3,1,0,-1$。合并得

    | $X+Y$ | 1 | 2 | 3 | 4 |
    |---|---|---|---|---|
    | $P$ | 0.1 | 0.5 | 0.3 | 0.1 |

    | $2X-Y$ | $-3$ | $-2$ | $-1$ | 0 | 1 |
    |---|---|---|---|---|---|
    | $P$ | 0.1 | 0.3 | 0.2 | 0.2 | 0.2 |

### 连续型：分布函数法

先求 $F_Z(z)=P\{g(X,Y)\le z\}=\iint_{g(x,y)\le z}f(x,y)\,\mathrm{d}x\mathrm{d}y$，再对 $z$ 求导。
!!! example "例题（区域 $D$ 上均匀，$Z=X+2Y$）"

    设 $(X,Y)$ 服从区域 $D$ 上的均匀分布，其中 $D$ 由 $x$ 轴、$y$ 轴及直线 $x+2y=2$ 围成。求 $Z=X+2Y$ 的密度。

    **解（分布函数法）。** $D$ 为直角三角形，面积为 1，故 $f(x,y)=1$（$(x,y)\in D$）。$Z$ 的值域为 $[0,2]$。

    - $z<0$ 时 $F_Z(z)=0$；$z>2$ 时 $F_Z(z)=1$。
    - 当 $0\le z\le2$ 时，$F_Z(z)=P\{X+2Y\le z\}=z^2/4$。

    故

    $$f_Z(z)=\begin{cases}z/2,&z\in(0,2),\\0,&\text{其它.}\end{cases}$$


### （一）$Z=X+Y$ 的分布（卷积）

$$f_Z(z)=\int_{-\infty}^{+\infty}f(x,z-x)\,\mathrm{d}x=\int_{-\infty}^{+\infty}f(z-y,y)\,\mathrm{d}y.$$

若 $X,Y$ 独立，则 $f_Z(z)=\int f_X(x)f_Y(z-x)\,\mathrm{d}x$（卷积）。

!!! example "例题（串联电阻）"

    简单电路中两电阻 $R_1,R_2$ 串联且相互独立，密度均为

    $$f(x)=\begin{cases}\dfrac{10-x}{50},&0\le x\le10,\\0,&\text{其它.}\end{cases}$$

    求总电阻 $R=R_1+R_2$ 的概率密度。

    **解（卷积）。** $R$ 的取值范围为 $(0,20)$，$f_R(r)=\int_{-\infty}^{+\infty}f(x)f(r-x)\,\mathrm{d}x$。被积函数非零要求 $0\le x\le10$ 且 $0\le r-x\le10$，即 $\max(0,r-10)\le x\le\min(r,10)$。

    当 $0\lt r\le10$ 时，

    $$f_R(r)=\int_0^{r}\dfrac{10-x}{50}\cdot\dfrac{10-(r-x)}{50}\,\mathrm{d}x=\dfrac{r\,(r^2-60r+600)}{15000}.$$

    当 $10\lt r<20$ 时，

    $$f_R(r)=\int_{r-10}^{10}\dfrac{10-x}{50}\cdot\dfrac{10-(r-x)}{50}\,\mathrm{d}x=\dfrac{(20-r)^3}{15000}.$$

    其它为 0。

!!! example "例题（p119，$N(0,1)$ 之和）"

    设 $X,Y$ 相互独立且均服从 $N(0,1)$，求 $Z=X+Y$ 的密度。

    **解。** $f_X(x)=\dfrac{1}{\sqrt{2\pi}}e^{-x^2/2}$，同理 $f_Y$。卷积得

    $$f_Z(z)=\dfrac{1}{\sqrt{4\pi}}e^{-z^2/4},$$

    即 $Z\sim N(0,2)$。

!!! theorem "正态分布的可加性（p119）"

    设 $X,Y$ 相互独立，$X\sim N(\mu_1,\sigma_1^2)$，$Y\sim N(\mu_2,\sigma_2^2)$，则

    $$X+Y\sim N(\mu_1+\mu_2,\,\sigma_1^2+\sigma_2^2).$$

### （二）$M=\max(X,Y)$ 与 $N=\min(X,Y)$（$X,Y$ 独立）

$$
\begin{aligned}
F_{\max}(z)&=P\{\max(X,Y)\le z\}=F_X(z)F_Y(z),\\
F_{\min}(z)&=P\{\min(X,Y)\le z\}=1-\bigl(1-F_X(z)\bigr)\bigl(1-F_Y(z)\bigr).
\end{aligned}
$$

推广：若 $X_1,\ldots,X_n$ 相互独立，则

$$F_{\max}(z)=\prod_{i=1}^n F_{X_i}(z),\qquad
F_{\min}(z)=1-\prod_{i=1}^n\bigl(1-F_{X_i}(z)\bigr).$$

!!! example "例题（p120，串联 / 并联系统）"

    系统 $L$ 由两个相互独立的子系统 $L_1,L_2$ 组成，联接方式分别为 (i) 串联 (ii) 并联。寿命分别为 $X,Y$，且 $X\sim\operatorname{Exp}(\alpha)$，$Y\sim\operatorname{Exp}(\beta)$。求系统寿命的分布。

    **解。**

    - **串联**：系统寿命 $N=\min(X,Y)$，

      $$F_N(z)=1-e^{-(\alpha+\beta)z}\quad(z>0),$$

      即 $N\sim\operatorname{Exp}(\alpha+\beta)$。

    - **并联**：系统寿命 $M=\max(X,Y)$，

      $$F_M(z)=(1-e^{-\alpha z})(1-e^{-\beta z})\quad(z>0).$$


## 4.6 多维随机变量的数字特征

### 二维函数的期望

$$E[g(X,Y)]=\sum_i\sum_j g(x_i,y_j)p_{ij}\quad\text{或}\quad\iint g(x,y)f(x,y)\,\mathrm{d}x\mathrm{d}y.$$

!!! example "例题"

    设 $(X,Y)$ 的分布律为

    | $X\backslash Y$ | 1 | 2 | 3 |
    |---|---|---|---|
    | 0 | 0.1 | 0.2 | 0.1 |
    | 1 | 0.3 | 0.1 | 0.2 |

    求 $E(X+Y)$ 和 $E(XY)$。

    **解。** $E(X)=0\cdot0.4+1\cdot0.6=0.6$，$E(Y)=1\cdot0.4+2\cdot0.3+3\cdot0.3=1.9$，故 $E(X+Y)=2.5$。$E(XY)=1\cdot1\cdot0.3+1\cdot2\cdot0.1+1\cdot3\cdot0.2=1.1$。

!!! example "例题"

    $$f(x,y)=\begin{cases}8xy,&0\le x\le y\le1,\\0,&\text{其它.}\end{cases}$$

    求 $E(XY)$，$E(X)$。

**期望性质：** $E(aX+bY)=aE(X)+bE(Y)$；独立时 $E(XY)=E(X)E(Y)$。

!!! example "例题（p125，有球的盒子数）"

    将 $r$ 个球放入 $N$ 个盒，每球等可能。求有球的盒子数 $X$ 的期望。

    **解。** 令 $X_i=1$ 若第 $i$ 盒有球，否则 0。则 $X=\sum X_i$，$E(X_i)=1-(1-1/N)^r$，故 $E(X)=N\!\left[1-(1-1/N)^r\right]$。

!!! example "例题（民航停车）"

    20 位旅客、10 个车站，每人等可能下车且独立。$X=$ 停车次数。令 $X_i=$“第 $i$ 站有人下”，则 $E(X_i)=1-(9/10)^{20}$，$E(X)=10\!\left[1-(9/10)^{20}\right]$。

**方差：** 独立时 $D(X\pm Y)=D(X)+D(Y)$；一般 $D(X\pm Y)=D(X)+D(Y)\pm2\operatorname{Cov}(X,Y)$。

!!! example "例题（p126）"

    $X\sim B(n,p)$，用 $X=\sum_{i=1}^n X_i$（$X_i\sim B(1,p)$ 独立）得 $E(X)=np$，$D(X)=np(1-p)$。

!!! example "例题"

    $X\sim U(1,3)$，$Y\sim N(2,4)$ 独立。求 $E(3X-4Y-1)$，$D(3X-4Y-1)$。

    **解。** $E(X)=2$，$D(X)=(2)^2/12=1/3$；$E(Y)=2$，$D(Y)=4$。故期望 $3\cdot2-4\cdot2-1=-3$；方差 $9\cdot(1/3)+16\cdot4=3+64=67$。

**正态可加性：** $X,Y$ 独立且正态，则 $aX+bY$ 仍正态。

!!! example "例题（活塞与气缸）"

    活塞直径 $X\sim N(22.4,0.03^2)$，气缸直径 $Y\sim N(22.5,0.04^2)$，独立。求活塞能装入气缸的概率 $P\{X\lt Y\}=P\{X-Y<0\}$。

    **解。** $X-Y\sim N(-0.1,0.03^2+0.04^2)$，标准化后查 $\Phi$。

---

## 4.7 矩、协方差及相关系数

- **$k$ 阶原点矩** $\mu_k=E(X^k)$；**$k$ 阶中心矩** $m_k=E[(X-E(X))^k]$。
- **协方差** $\operatorname{Cov}(X,Y)=E[(X-EX)(Y-EY)]=E(XY)-E(X)E(Y)$。
- **相关系数** $\rho_{XY}=\dfrac{\operatorname{Cov}(X,Y)}{\sqrt{D(X)D(Y)}}$。

**性质：** $|\rho|\le1$；$|\rho|=1$ 当且仅当存在 $a,b$ 使 $P\{Y=aX+b\}=1$。$\rho>0$ 正相关，$\rho<0$ 负相关，$\rho=0$ **不相关**。

!!! warning "独立与不相关"

    相互独立 $\Rightarrow$ 不相关；反之不然。独立指无任何关系，不相关仅指无线性关系。

!!! example "例题"

    $(X,Y)$ 在单位圆 $x^2+y^2\le1$ 上均匀。可证 $X,Y$ 不相关但不正独立。

!!! example "例题（p130）"

    $$f(x,y)=\begin{cases}12xy,&0\lt y\lt x^2,\ 0\lt x<1,\\0,&\text{其它.}\end{cases}$$

    求 $\operatorname{Cov}(X,Y)$，$\rho_{XY}$。

    **解。** 计算得 $E(X)=4/5$，$E(Y)=2/5$，$E(XY)=4/15$，再求 $D(X),D(Y)$ 后得 $\rho_{XY}\approx0.5738$。

对二维正态：独立 $\Leftrightarrow$ 不相关。

### 协方差矩阵与 $n$ 维正态

!!! definition "协方差矩阵"

    $(X,Y)$ 的协方差矩阵为

    $$\begin{pmatrix}\operatorname{Cov}(X,X)&\operatorname{Cov}(X,Y)\\ \operatorname{Cov}(Y,X)&\operatorname{Cov}(Y,Y)\end{pmatrix}
    =\begin{pmatrix}D(X)&\operatorname{Cov}(X,Y)\\ \operatorname{Cov}(Y,X)&D(Y)\end{pmatrix}.$$

    一般地，$(X_1,\ldots,X_n)$ 的协方差矩阵为 $\bigl(\operatorname{Cov}(X_i,X_j)\bigr)_{n\times n}$，它是对称非负定矩阵。

!!! theorem "$n$ 维正态 r.v. 的性质（p135）"

    1. 若 $(X_1,\ldots,X_n)^\mathrm{T}$ 服从 $n$ 维正态分布，则每一分量 $X_i$ 都是正态变量；反之，若 $X_1,\ldots,X_n$ 相互独立且各自正态，则 $(X_1,\ldots,X_n)^\mathrm{T}$ 服从 $n$ 维正态。
    2. （线性变换）若 $(X_1,\ldots,X_n)^\mathrm{T}$ 为 $n$ 维正态，且 $Y_1,\ldots,Y_k$ 均为诸 $X_i$ 的线性函数，则 $(Y_1,\ldots,Y_k)^\mathrm{T}$ 服从 $k$ 维正态。
    3. $n$ 维正态向量的各分量相互独立 $\Leftrightarrow$ 协方差矩阵为对角矩阵（各分量两两不相关）。


---

## 本章知识点归纳总结

| 主题 | 要点 |
|---|---|
| 联合 | 离散 $p_{ij}$；连续 $f(x,y)$；矩形概率 |
| 边缘 / 条件 | 求和或积分；条件 = 联合 / 边缘 |
| 独立 | 联合 = 边缘乘积 |
| 数字特征 | $E(X\pm Y)$ 总成立；独立时 $E(XY)=E(X)E(Y)$，$D$ 可加 |
| 相关 | $\|\rho\|\le1$；独立⇒不相关；正态时等价 |



**下一章预告。** 第 5 章：切比雪夫不等式、大数定律与中心极限定理。→ [第 5 章 大数定律与中心极限定理](ch5.md)
