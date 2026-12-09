# 第 4 章 多维随机变量及其分布

!!! tip "本章目标"

    1. 掌握二维联合分布函数、联合分布律与联合密度，会求边缘分布。
    2. 会求条件分布，会判断随机变量的独立性。
    3. 会求二维随机变量函数（和、商、极值等）的分布。
    4. 掌握 $E(X+Y)$、$E(XY)$、协方差、相关系数；理解不相关与独立的关系。

**课件结构。** 前半份幻灯覆盖 §4.1–§4.5（联合、边缘、条件、独立性、函数分布），后半份覆盖 §4.6–§4.7（数字特征、矩与相关）。本站合并为一章。

---

## 4.1 多维随机变量及其联合分布

!!! definition "定义 4.1（二维随机变量与联合分布函数）"

    若 $X(\omega),Y(\omega)$ 都是随机变量，则称 $(X,Y)$ 为**二维随机变量**（随机向量）。联合分布函数为

    $$F(x,y)=P\{X\le x,\,Y\le y\}.$$

**离散型：** 联合分布律 $p_{ij}=P\{X=x_i,Y=y_j\}$，满足 $p_{ij}\ge 0$，$\sum_i\sum_j p_{ij}=1$。

**连续型：** 联合密度 $f(x,y)\ge 0$，

$$F(x,y)=\int_{-\infty}^{y}\int_{-\infty}^{x} f(u,v)\,\mathrm{d}u\,\mathrm{d}v,\qquad P\{(X,Y)\in G\}=\iint_G f(x,y)\,\mathrm{d}x\mathrm{d}y.$$

!!! example "例题 4.1"

    袋中 10 白 6 黑，任取 2 球。令 $X=$ 白球数，$Y=$ 黑球数。注意 $X+Y=2$，写出可能取值。

    **解。** $(X,Y)$ 只能取 $(0,2),(1,1),(2,0)$，概率由超几何给出：

    $$P\{X=k\}=\dfrac{C_{10}^k C_6^{2-k}}{C_{16}^2},\quad k=0,1,2.$$

!!! example "例题 4.2"

    $(X,Y)$ 的联合密度为 $f(x,y)=c$ 当 $x>0,y>0,x+y<1$，否则为 0。求 $c$。

    **解。** $\iint_{x>0,y>0,x+y<1} c\,\mathrm{d}x\mathrm{d}y=c\cdot\tfrac12=1\Rightarrow c=2$。

---

## 4.2 边缘分布

!!! definition "定义 4.2（边缘分布）"

    $$F_X(x)=F(x,+\infty)=P\{X\le x\},\qquad F_Y(y)=F(+\infty,y).$$

    离散：$P\{X=x_i\}=\sum_j p_{ij}$。连续：$f_X(x)=\int_{-\infty}^{+\infty}f(x,y)\,\mathrm{d}y$。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C4_JointMarginal.jpg">
<source src="assets/videos/C4_JointMarginal.mp4" type="video/mp4">
</video>
<figcaption>动画 4-1　联合密度是“小山”；边缘密度是把小山沿一个方向压扁后的影子。</figcaption>
</figure>

!!! example "例题 4.3"

    $(X,Y)$ 在单位圆 $x^2+y^2\le 1$ 上均匀分布，$f=1/\pi$。求边缘密度 $f_X$。

    **解。** 对固定 $x\in(-1,1)$，$y$ 从 $-\sqrt{1-x^2}$ 到 $\sqrt{1-x^2}$：

    $$f_X(x)=\int_{-\sqrt{1-x^2}}^{\sqrt{1-x^2}}\dfrac{1}{\pi}\,\mathrm{d}y=\dfrac{2\sqrt{1-x^2}}{\pi},\quad |x|<1.$$

    **注意：** 联合均匀**不意味着**边缘是均匀的。

!!! example "例题 4.4（二维正态的边缘）"

    若 $(X,Y)\sim N(\mu_1,\mu_2,\sigma_1^2,\sigma_2^2,\rho)$，则边缘 $X\sim N(\mu_1,\sigma_1^2)$，$Y\sim N(\mu_2,\sigma_2^2)$（与 $\rho$ 无关）。

---

## 4.3 条件分布

!!! definition "定义 4.3（条件分布）"

    离散：在 $X=x_i$（$P\{X=x_i\}>0$）条件下，

    $$P\{Y=y_j\mid X=x_i\}=\dfrac{p_{ij}}{P\{X=x_i\}}.$$

    连续：在 $f_X(x)>0$ 处，条件密度

    $$f_{Y\mid X}(y\mid x)=\dfrac{f(x,y)}{f_X(x)}.$$

!!! example "例题 4.5"

    $(X,Y)$ 在单位圆上均匀。求 $f_{Y\mid X}(y\mid x)$。

    **解。** $f_X(x)=2\sqrt{1-x^2}/\pi$（$|x|<1$），故当 $|y|\le\sqrt{1-x^2}$ 时

    $$f_{Y\mid X}(y\mid x)=\dfrac{1/\pi}{2\sqrt{1-x^2}/\pi}=\dfrac{1}{2\sqrt{1-x^2}}.$$

    即：给定 $X=x$ 后，$Y$ 在对称区间上**均匀**。

---

## 4.4 随机变量的独立性

!!! definition "定义 4.4（独立性）"

    若对一切 $x,y$ 有 $F(x,y)=F_X(x)F_Y(y)$，则称 $X,Y$ **相互独立**。等价条件：

    - 离散：$p_{ij}=P\{X=x_i\}P\{Y=y_j\}$；
    - 连续：$f(x,y)=f_X(x)f_Y(y)$（几乎处处）。

!!! theorem "定理 4.1"

    若 $X,Y$ 独立，$g,h$ 为（可测）函数，则 $g(X)$ 与 $h(Y)$ 也独立。

!!! example "例题 4.6"

    二维正态 $(X,Y)$ 中，$X$ 与 $Y$ 独立的充要条件是 $\rho=0$。

!!! warning "易错点：边缘不能唯一确定联合"

    相同的边缘可以对应相依的联合，也可以对应独立的联合。判断独立必须回到联合是否等于边缘乘积，不能只看边缘。

!!! example "例题 4.7"

    $(X,Y)$ 在三角形区域 $D=\{x\ge 0,y\ge 0,x+y\le 1\}$ 上均匀。判断独立性。

    **解。** $f=2$（在 $D$ 上）。$f_X(x)=\int_0^{1-x}2\,\mathrm{d}y=2(1-x)$（$0<x<1$），同理 $f_Y(y)=2(1-y)$。乘积 $4(1-x)(1-y)$ 不等于 $2$，故**不独立**。

---

## 4.5 多维随机变量函数的分布

常见题型：求 $Z=X+Y$、$Z=XY$、$Z=\max(X,Y)$、$Z=\min(X,Y)$ 的分布。

**独立连续和的密度（卷积）：**

$$f_Z(z)=\int_{-\infty}^{+\infty} f_X(x)f_Y(z-x)\,\mathrm{d}x.$$

!!! example "例题 4.8"

    $X,Y$ 独立且同服从 $\operatorname{Exp}(\lambda)$。求 $Z=X+Y$ 的密度。

    **解。**

    $$f_Z(z)=\int_0^z \lambda e^{-\lambda x}\cdot\lambda e^{-\lambda(z-x)}\,\mathrm{d}x=\lambda^2 e^{-\lambda z}z,\quad z>0$$

    （Erlang / $\Gamma(2,\lambda)$ 分布）。

!!! example "例题 4.9（并联 / 串联寿命）"

    两独立子系统寿命 $X,Y$，系统寿命 $Z=\max(X,Y)$（并联）或 $W=\min(X,Y)$（串联）。若 $X,Y$ 有连续分布函数 $F$，则

    $$F_Z(z)=F(z)^2,\qquad F_W(w)=1-\bigl(1-F(w)\bigr)^2.$$

---

## 4.6 多维随机变量的数字特征

!!! success "关键公式"

    $$E(X+Y)=E(X)+E(Y)\quad\text{（恒成立）},$$

    $$E\bigl(g(X,Y)\bigr)=\sum\sum g(x_i,y_j)p_{ij}\ \text{或}\ \iint g(x,y)f(x,y)\,\mathrm{d}x\mathrm{d}y.$$

    独立时 $E(XY)=E(X)E(Y)$。

!!! example "例题 4.10"

    $X\sim B(n,p)$。把 $X$ 写成 $n$ 个独立 0-1 之和，立刻得 $E(X)=np$，$D(X)=np(1-p)$。

!!! example "例题 4.11"

    将 $r$ 个球独立地放入 $N$ 个盒，每球入各盒等概率。令 $X=$ 空盒数。求 $E(X)$。

    **解。** 令 $X_i=1$ 表示第 $i$ 盒空，则 $P\{X_i=1\}=\bigl(1-1/N\bigr)^r$，$X=\sum X_i$，

    $$E(X)=N\bigl(1-1/N\bigr)^r.$$

    （指示变量法：不需要 $X_i$ 独立也能加期望。）

---

## 4.7 矩、协方差及相关系数

!!! definition "定义 4.5（矩）"

    - $k$ 阶原点矩：$E(X^k)$；
    - $k$ 阶中心矩：$E[(X-E(X))^k]$；
    - 混合矩：$E(X^k Y^l)$ 等。

!!! definition "定义 4.6（协方差与相关系数）"

    $$\operatorname{Cov}(X,Y)=E\bigl[(X-EX)(Y-EY)\bigr]=E(XY)-E(X)E(Y),$$

    $$\rho_{XY}=\dfrac{\operatorname{Cov}(X,Y)}{\sqrt{D(X)D(Y)}}\quad\bigl(D(X)D(Y)>0\bigr).$$

    $|\rho|\le 1$；$\rho=\pm 1$ 当且仅当存在线性关系 $P\{Y=aX+b\}=1$（$a\neq 0$）。

### 协方差的运算

$$\operatorname{Cov}(aX+bY,cU+dV)=ac\operatorname{Cov}(X,U)+ad\operatorname{Cov}(X,V)+bc\operatorname{Cov}(Y,U)+bd\operatorname{Cov}(Y,V).$$

$$D(X\pm Y)=D(X)+D(Y)\pm 2\operatorname{Cov}(X,Y).$$

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C4_Correlation.jpg">
<source src="assets/videos/C4_Correlation.mp4" type="video/mp4">
</video>
<figcaption>动画 4-2　相关系数从 $-1$ 到 $1$：散点从反斜线到正斜线；$\rho=0$ 仍可能非线性相关。</figcaption>
</figure>

!!! warning "易错点：不相关 ≠ 独立"

    - 独立 $\Rightarrow$ $\operatorname{Cov}=0$（不相关）；
    - 不相关 $\not\Rightarrow$ 独立（除非二维正态等特殊情形）。
    - 经典反例：$X\sim U(-1,1)$，$Y=X^2$，则 $\operatorname{Cov}(X,Y)=0$ 但明显不独立。

!!! example "例题 4.12"

    计算 $\operatorname{Cov}(4X+3Y+1,-2X+4Y)$。

    **解。** $=4(-2)D(X)+4\cdot 4\operatorname{Cov}(X,Y)+3(-2)\operatorname{Cov}(Y,X)+3\cdot 4 D(Y)$
    $=-8D(X)+16\operatorname{Cov}(X,Y)-6\operatorname{Cov}(X,Y)+12D(Y)=-8D(X)+10\operatorname{Cov}(X,Y)+12D(Y)$。

!!! example "例题 4.13"

    $(X,Y)$ 在单位圆盘上均匀。由对称性 $E(X)=E(Y)=0$，$E(XY)=0$，故 $\rho=0$。但例 4.3 已说明不独立吗？——实际上对圆盘均匀分布，$X,Y$ **不独立**（支撑集不是矩形），却有 $\rho=0$。这是“不相关但不独立”的几何例子。

---

## 本章知识点归纳总结

| 节 | 核心 |
|---|---|
| §4.1 | 联合分布函数 / 律 / 密度 |
| §4.2 | 边缘 = 联合对另一变量求和（积分） |
| §4.3 | 条件 = 联合 / 边缘 |
| §4.4 | 独立 ⇔ 联合 = 边缘乘积 |
| §4.5 | 函数分布；独立和用卷积 |
| §4.6 | 期望线性；指示变量法 |
| §4.7 | $\operatorname{Cov}$、$\rho$；$|\rho|\le 1$；不相关 ≠ 独立 |

---

## 练习题

!!! example "练习 1"

    联合律：$P\{X=0,Y=0\}=0.1$，$P\{X=0,Y=1\}=0.2$，$P\{X=1,Y=0\}=0.3$，$P\{X=1,Y=1\}=0.4$。求边缘，并判断独立。

??? success "解答"

    $P\{X=0\}=0.3$，$P\{X=1\}=0.7$；$P\{Y=0\}=0.4$，$P\{Y=1\}=0.6$。$P\{X=0\}P\{Y=0\}=0.12\neq 0.1$，不独立。

!!! example "练习 2"

    $X,Y$ 独立，$X\sim U(0,1)$，$Y\sim U(0,1)$。求 $P\{X+Y\le 1\}$。

??? success "解答"

    单位正方形下三角形面积 $1/2$。

!!! example "练习 3"

    证明：$D(X+Y)+D(X-Y)=2D(X)+2D(Y)$。

??? success "解答"

    展开右边用协方差定义，交叉项抵消。

!!! example "练习 4"

    若 $Y=3X-4$，求 $\rho_{XY}$。

??? success "解答"

    完全线性正相关，$\rho=1$（因斜率 $>0$）。

!!! example "练习 5"

    $X,Y$ 独立同分布 $N(0,1)$。求 $E(X^2+Y^2)$、$D(X+Y)$。

??? success "解答"

    $E(X^2+Y^2)=2$。$D(X+Y)=2$。

!!! example "练习 6"

    设 $f(x,y)=e^{-(x+y)}$（$x>0,y>0$）。验证独立性并求 $P\{X+Y\le 1\}$。

??? success "解答"

    $f(x,y)=e^{-x}e^{-y}$，独立且各自 $\operatorname{Exp}(1)$。$P\{X+Y\le 1\}=\int_0^1 e^{-x}(1-e^{-(1-x)})\,\mathrm{d}x=1-2e^{-1}$（或用 Erlang：$F_Z(1)=1-e^{-1}(1+1)=1-2/e$）。

---

**下一章预告。** 第 5 章回答：样本均值为何稳定？为何大量独立变量的和看起来像正态？→ [第 5 章 大数定律与中心极限定理](ch5.md)
