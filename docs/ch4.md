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

$$P\{x_1<X\le x_2,\ y_1<Y\le y_2\}=F(x_2,y_2)-F(x_1,y_2)-F(x_2,y_1)+F(x_1,y_1).$$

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

![二维正态联合密度示意](assets/figures/ch4_bivariate_normal.png)

### 两个常见的二维连续分布

**1. 二维均匀分布：** $D$ 面积为 $S$，则 $f(x,y)=1/S$（$(x,y)\in D$），其它为 0。落在子区域 $A\subset D$ 的概率与 $A$ 面积成正比。

**2. 二维正态分布：** $N(\mu_1,\mu_2,\sigma_1^2,\sigma_2^2,\rho)$，密度含指数二次型（标准公式见教材 p97）。边缘均为正态；$\rho=0$ 时独立。

---

## 4.2 边缘分布

$$F_X(x)=F(x,+\infty),\qquad F_Y(y)=F(+\infty,y).$$

离散：$P\{X=x_i\}=\sum_j p_{ij}$。连续：$f_X(x)=\int_{-\infty}^{+\infty}f(x,y)\,\mathrm{d}y$。

!!! example "例题（p102）"

    $$f(x,y)=\begin{cases}\dfrac{24}{5}y(2-x),&0\le x\le1,\ 0\le y\le x,\\0,&\text{其它.}\end{cases}$$

    求边缘密度及 $P\{X<1/2\}$。

![密度非零区域 $0\le y\le x\le1$](assets/figures/ch4_region_parabola.png)

!!! example "例题"

    $$f(x,y)=\begin{cases}6,&x^2\le y\le x,\\0,&\text{其它.}\end{cases}$$

    求边缘密度（先确定 $(x,y)$ 的范围：$0\le x\le1$ 且 $x^2\le y\le x$）。

!!! example "例题（单位圆上均匀）"

    $(X,Y)$ 在 $x^2+y^2\le1$ 上均匀，$f=1/\pi$。当 $|x|\le1$ 时，

    $$f_X(x)=\int_{-\sqrt{1-x^2}}^{\sqrt{1-x^2}}\dfrac{1}{\pi}\,\mathrm{d}y=\dfrac{2}{\pi}\sqrt{1-x^2}.$$

![单位圆均匀分布区域](assets/figures/ch4_unit_circle.png)

!!! example "例题（p103）"

    若 $(X,Y)\sim N(\mu_1,\mu_2,\sigma_1^2,\sigma_2^2,\rho)$，则边缘 $X\sim N(\mu_1,\sigma_1^2)$，$Y\sim N(\mu_2,\sigma_2^2)$（与 $\rho$ 无关）。

---

## 4.3 条件分布

离散：若 $P\{Y=y_j\}>0$，则 $P\{X=x_i\mid Y=y_j\}=p_{ij}/P\{Y=y_j\}$。

连续：在适当条件下，$f_{X\mid Y}(x\mid y)=f(x,y)/f_Y(y)$（$f_Y(y)>0$）。

---

## 4.4 随机变量的独立性

若对任意 $x,y$，$F(x,y)=F_X(x)F_Y(y)$（等价：离散 $p_{ij}=P\{X=x_i\}P\{Y=y_j\}$；连续 $f(x,y)=f_X(x)f_Y(y)$ a.e.），则称 $X,Y$ **相互独立**。

---

## 4.5 多维随机变量函数的分布

常用分布函数法或卷积公式。例如独立时 $Z=X+Y$ 的密度为卷积 $f_X*f_Y$。

---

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

    活塞直径 $X\sim N(22.4,0.03^2)$，气缸直径 $Y\sim N(22.5,0.04^2)$，独立。求活塞能装入气缸的概率 $P\{X<Y\}=P\{X-Y<0\}$。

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

    $$f(x,y)=\begin{cases}12xy,&0<y<x^2,\ 0<x<1,\\0,&\text{其它.}\end{cases}$$

    求 $\operatorname{Cov}(X,Y)$，$\rho_{XY}$。

    **解。** 计算得 $E(X)=4/5$，$E(Y)=2/5$，$E(XY)=4/15$，再求 $D(X),D(Y)$ 后得 $\rho_{XY}\approx0.5738$。

对二维正态：独立 $\Leftrightarrow$ 不相关。

---

## 本章知识点归纳总结

| 主题 | 要点 |
|---|---|
| 联合 | 离散 $p_{ij}$；连续 $f(x,y)$；矩形概率 |
| 边缘 / 条件 | 求和或积分；条件 = 联合 / 边缘 |
| 独立 | 联合 = 边缘乘积 |
| 数字特征 | $E(X\pm Y)$ 总成立；独立时 $E(XY)=E(X)E(Y)$，$D$ 可加 |
| 相关 | $\|\rho\|\le1$；独立⇒不相关；正态时等价 |

---

## 练习题

!!! example "练习 1（p92）"

    重做 16 球不放回取两次的 $(X,Y)$ 分布律。

??? success "解答"

    见正文：$1/8,1/4,1/4,3/8$。

!!! example "练习 2（单位圆）"

    求单位圆均匀分布下 $X$ 的边缘密度。

??? success "解答"

    $f_X(x)=\dfrac{2}{\pi}\sqrt{1-x^2}$（$|x|\le1$）。

!!! example "练习 3（有球盒子）"

    $r$ 球 $N$ 盒，$E(X)=?$

??? success "解答"

    $N[1-(1-1/N)^r]$。

!!! example "练习 4"

    说明“不相关但不独立”的单位圆例子在说明什么。

??? success "解答"

    $\rho=0$ 只排除线性相关，仍可能有非线性依赖（落在圆盘上）。

---

**下一章预告。** 第 5 章：切比雪夫不等式、大数定律与中心极限定理。→ [第 5 章 大数定律与中心极限定理](ch5.md)
