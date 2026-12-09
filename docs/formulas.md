# 公式速查

## 第 1 章

$$P(A)=\dfrac{|A|}{|\Omega|}\quad\text{（古典）},\qquad P(A)=\dfrac{m(A)}{m(\Omega)}\quad\text{（几何）}$$

$$P(A\cup B)=P(A)+P(B)-P(AB),\quad P(\overline{A})=1-P(A)$$

$$P(B\mid A)=\dfrac{P(AB)}{P(A)},\quad P(AB)=P(A)P(B\mid A)$$

$$P(B)=\sum_i P(A_i)P(B\mid A_i),\quad P(A_k\mid B)=\dfrac{P(A_k)P(B\mid A_k)}{\sum_i P(A_i)P(B\mid A_i)}$$

$$P_n(k)=C_n^k p^k(1-p)^{n-k}$$

## 第 2 章

$$F(x)=P\{X\le x\},\quad P\{a\lt X\le b\}=F(b)-F(a)$$

| 分布 | 公式 |
|---|---|
| $B(n,p)$ | $C_n^k p^k(1-p)^{n-k}$ |
| $P(\lambda)$ | $\lambda^k e^{-\lambda}/k!$ |
| $U(a,b)$ | $1/(b-a)$ |
| $\operatorname{Exp}(\lambda)$ | $\lambda e^{-\lambda x}$（$x>0$） |
| $N(\mu,\sigma^2)$ | $\dfrac{1}{\sqrt{2\pi}\sigma}\exp(-(x-\mu)^2/(2\sigma^2))$ |

$$Z=\dfrac{X-\mu}{\sigma}\sim N(0,1),\quad P\{|X-\mu|\le 3\sigma\}\approx 0.9973$$

## 第 3 章

$$E(X)=\sum x_k p_k\ \text{或}\ \int x f(x)\,\mathrm{d}x,\quad D(X)=E(X^2)-[E(X)]^2$$

$$E(aX+b)=aE(X)+b,\quad D(aX+b)=a^2 D(X)$$

| | $E$ | $D$ |
|---|---|---|
| $B(n,p)$ | $np$ | $np(1-p)$ |
| $P(\lambda)$ | $\lambda$ | $\lambda$ |
| $U(a,b)$ | $(a+b)/2$ | $(b-a)^2/12$ |
| $\operatorname{Exp}(\lambda)$ | $1/\lambda$ | $1/\lambda^2$ |
| $N(\mu,\sigma^2)$ | $\mu$ | $\sigma^2$ |

## 第 4 章

$$f_X(x)=\int f(x,y)\,\mathrm{d}y,\quad f_{Y\mid X}(y\mid x)=f(x,y)/f_X(x)$$

独立 $\Leftrightarrow$ $f(x,y)=f_X(x)f_Y(y)$

$$\operatorname{Cov}(X,Y)=E(XY)-E(X)E(Y),\quad \rho=\dfrac{\operatorname{Cov}}{\sqrt{D(X)D(Y)}}$$

$$D(X\pm Y)=D(X)+D(Y)\pm 2\operatorname{Cov}(X,Y)$$

## 第 5 章

$$P\{|X-\mu|\ge\varepsilon\}\le\dfrac{\sigma^2}{\varepsilon^2}$$

$$\dfrac{\sum X_i-n\mu}{\sigma\sqrt{n}}\ \approx\ N(0,1),\quad \dfrac{n_A-np}{\sqrt{np(1-p)}}\ \approx\ N(0,1)$$

## 第 6 章

$$\overline{X}=\dfrac{1}{n}\sum X_i,\quad S^2=\dfrac{1}{n-1}\sum(X_i-\overline{X})^2$$

正态总体：$\dfrac{\overline{X}-\mu}{\sigma/\sqrt{n}}\sim N(0,1)$，$\dfrac{(n-1)S^2}{\sigma^2}\sim\chi^2(n-1)$，$\dfrac{\overline{X}-\mu}{S/\sqrt{n}}\sim t(n-1)$

## 第 7 章

矩估计：样本矩 = 总体矩。MLE：$\max L(\theta)$。

均值区间（$\sigma$ 知）：$\overline{X}\pm u_{1-\alpha/2}\sigma/\sqrt{n}$

均值区间（$\sigma$ 不知）：$\overline{X}\pm t_{1-\alpha/2}(n-1)S/\sqrt{n}$

方差区间：$\left(\dfrac{(n-1)S^2}{\chi^2_{1-\alpha/2}},\dfrac{(n-1)S^2}{\chi^2_{\alpha/2}}\right)$
