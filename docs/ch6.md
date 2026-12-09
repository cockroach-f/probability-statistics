# 第 6 章 数理统计的基本概念

!!! tip "本章目标"

    1. 分清总体、个体、样本、样本观察值；理解简单随机抽样。
    2. 会写常用统计量（样本均值、方差、矩、顺序统计量）。
    3. 掌握 $\chi^2$、$t$、$F$ 的构造与基本性质；熟记正态总体下的抽样分布定理。

**本章在全书中的位置。** 概率论从已知分布出发做演绎；数理统计从数据出发反推分布或参数——本章是统计推断的语言层。


---

概率论：从已知分布出发，研究 r.v. 的性质——**演绎**。

数理统计：分布未知或不完全知道，采集数据，通过分析推断分布或参数——**归纳**。

流程图：抽样采集数据 → 样本 → 统计量 → 对总体作出推断。

---

## 6.2 总体与样本

1. **总体**：研究对象的全体（如一批灯泡的寿命）；通常指某项数量指标。**个体**：组成总体的元素。有限总体（某校 2000 名男生身高）与无限总体（湖泊任取水样某指标）。
2. **样本**
    - **简单随机抽样**：随机性（每个个体被抽到机会均等）+ 独立性（抽取不改变总体成分，有放回或总体很大时近似）。
    - 对总体作 $n$ 次简单随机抽样得 $X_1,\ldots,X_n$，称容量为 $n$ 的样本；具体测得的数 $x_1,\ldots,x_n$ 为**样本观察值**。

!!! example "例题（p160）"

    考察某地正常成年人胆固醇含量，随机抽 16 人，数据（mmol/L）：2.07，4.46，3.06，3.94，…（完整数据见教材）。则总体 $X=$ 胆固醇含量，样本容量 16。

来自总体 $X$ 的样本可记 $X_1,\ldots,X_n\overset{\mathrm{iid}}{\sim} X$。

**关系：** 总体（理论分布）→ 样本（r.v.）→ 样本观察值（数）。

---

## 6.4 统计量与抽样分布

!!! definition "定义（统计量）"

    设 $(X_1,\ldots,X_n)$ 来自总体 $X$，称不含未知参数的样本函数 $g(X_1,\ldots,X_n)$ 为总体 $X$ 的一个**统计量**。

!!! example "例题"

    设 $X_1,\ldots,X_n$ 来自 $N(\mu,\sigma^2)$。则 $\bar X$、$S^2$ 是统计量；$\dfrac{\bar X-\mu}{\sigma/\sqrt{n}}$ 含未知参数时**不是**统计量（但作枢轴量时有用）。

### 常用统计量

1. **样本均值** $\displaystyle\bar X=\dfrac{1}{n}\sum_{i=1}^n X_i$，反映 $E(X)$；$E(\bar X)=E(X)$。
2. **样本方差** $\displaystyle S^2=\dfrac{1}{n-1}\sum_{i=1}^n(X_i-\bar X)^2$，反映 $D(X)$；$E(S^2)=D(X)$。样本标准差 $S=\sqrt{S^2}$。
3. **样本 $k$ 阶原点矩** $A_k=\dfrac{1}{n}\sum X_i^k$；**样本 $k$ 阶中心矩** $B_k=\dfrac{1}{n}\sum(X_i-\bar X)^k$。
4. **最小 / 最大顺序统计量** $X_{(1)}=\min X_i$，$X_{(n)}=\max X_i$。

观察值用小写 $\bar x,s^2,s,a_k$ 等。

!!! example "例题"

    1. 总体 $X\sim P(\lambda)$，则 $E(\bar X)=\lambda$，$D(\bar X)=\lambda/n$。
    2. 总体 $X\sim U(1,5)$，可算 $E(\bar X)$、$D(\bar X)$。

### 抽样分布：$\chi^2$、$t$、$F$

统计量的分布称为**抽样分布**。常用三个：

#### （一）$\chi^2$ 分布

**构造：** $X_1,\ldots,X_n\overset{\mathrm{iid}}{\sim}N(0,1)$，则 $\chi^2=\sum_{i=1}^n X_i^2\sim\chi^2(n)$（自由度 $n$）。

若 $X_1,\ldots,X_n$ 来自 $N(\mu,\sigma^2)$，则 $\dfrac{1}{\sigma^2}\sum(X_i-\mu)^2\sim\chi^2(n)$。

<figure>
<img alt="不同自由度的卡方密度" src="assets/figures/ch6_chi2.png" />
<figcaption>图 6-1　$\chi^2$ 分布的密度曲线，自由度 $n=1,4,10,20$。自由度增大时，曲线向右移动并变得平缓。</figcaption>
</figure>

密度（$y>0$）：$f(y)=\dfrac{1}{2^{n/2}\Gamma(n/2)}y^{n/2-1}e^{-y/2}$。

**性质：** 可加性；$E(\chi^2)=n$，$D(\chi^2)=2n$；分位点 $\chi^2_\alpha(n)$ 由 $P\{\chi^2>\chi^2_\alpha(n)\}=\alpha$ 定义（查表时注意左右尾约定）。

#### （二）$t$ 分布

**构造：** $X\sim N(0,1)$，$Y\sim\chi^2(n)$，且 $X$ 与 $Y$ 独立，则

$$T=\dfrac{X}{\sqrt{Y/n}}\sim t(n).$$

<figure>
<img alt="不同自由度的 t 密度" src="assets/figures/ch6_t.png" />
<figcaption>图 6-2　$t$ 分布的密度曲线，自由度 $n=1,2,5,+\infty$。自由度增大时，曲线向中间收拢、峰值升高；$n=+\infty$ 时就是标准正态密度。</figcaption>
</figure>

**性质：** 关于 $t=0$ 对称；$\lim_{n\to\infty}h(t)=\varphi(t)$（标准正态密度）。分位点 $t_\alpha(n)$：$P\{T\lt t_\alpha(n)\}=\alpha$；有 $t_{1-\alpha}(n)=-t_\alpha(n)$。

<figure>
<img alt="t 分布的分位点" src="assets/figures/ch6_t_quantile.png" />
<figcaption>图 6-3　$t$ 分布的分位点：左侧阴影面积为 $\alpha$，对应分位点 $t_\alpha(n)$；右侧红线对应 $t_{1-\alpha}(n)$。由对称性，$t_{1-\alpha}(n)=-t_\alpha(n)$。</figcaption>
</figure>

#### （三）$F$ 分布

**构造：** $X\sim\chi^2(n_1)$，$Y\sim\chi^2(n_2)$ 独立，则

$$F=\dfrac{X/n_1}{Y/n_2}\sim F(n_1,n_2).$$

<figure>
<img alt="F 分布的分位点" src="assets/figures/ch6_F.png" />
<figcaption>图 6-4　$F$ 分布的密度及分位点：左右两侧阴影的面积都是 $\alpha$，左分位点为 $F_\alpha(n_1,n_2)$，右分位点为 $F_{1-\alpha}(n_1,n_2)$。</figcaption>
</figure>

**性质：** 若 $F\sim F(n_1,n_2)$，则 $1/F\sim F(n_2,n_1)$；若 $T\sim t(n)$，则 $T^2\sim F(1,n)$。分位点关系：$F_{1-\alpha}(n_1,n_2)=1/F_\alpha(n_2,n_1)$。


!!! example "例题"

    设 $X_1,\ldots,X_{10}$ 取自 $N(0,0.3^2)$，求 $P\{\sum_{i=1}^{10}X_i^2>1.44\}$。

    **解。** $\sum(X_i/0.3)^2\sim\chi^2(10)$，化为卡方尾概率后查表。

### 正态总体的抽样分布定理

设 $X_1,\ldots,X_n$ 来自 $N(\mu,\sigma^2)$，$\bar X,S^2$ 为样本均值与样本方差，则：

1. $\bar X\sim N\!\left(\mu,\dfrac{\sigma^2}{n}\right)$，即 $\dfrac{\bar X-\mu}{\sigma/\sqrt{n}}\sim N(0,1)$；
2. $\dfrac{(n-1)S^2}{\sigma^2}\sim\chi^2(n-1)$；
3. $\bar X$ 与 $S^2$ 相互独立；
4. $\dfrac{\bar X-\mu}{S/\sqrt{n}}\sim t(n-1)$。

!!! example "例题"

    总体 $X\sim N(80,20^2)$，抽容量 100 的样本，求 $|\bar X-80|>3$ 的概率。

    **解。** $\bar X\sim N(80,4)$，$\dfrac{\bar X-80}{2}\sim N(0,1)$，$P\{|\bar X-80|>3\}=2(1-\Phi(1.5))$。

!!! example "例题（p175）"

    已知某种蔬菜单棵重量服从正态，抽得样本后，用 $\bar X$、$S$ 与抽样分布定理计算有关概率。

**两总体：** $X_1,\ldots,X_{n_1}\sim N(\mu_1,\sigma_1^2)$，$Y_1,\ldots,Y_{n_2}\sim N(\mu_2,\sigma_2^2)$ 独立时，有关于 $\bar X-\bar Y$、$S_1^2/S_2^2$ 的正态 / $t$ / $F$ 结论（第 7 章区间估计直接使用）。

---

## 本章知识点归纳总结

| 概念 | 要点 |
|---|---|
| 总体 / 样本 | iid 抽样；观察值是数，样本是 r.v. |
| 统计量 | 不含未知参数的样本函数 |
| $\chi^2,t,F$ | 由正态构造；查表用分位点 |
| 正态抽样定理 | $\bar X$ 正态；$S^2$ 卡方；二者独立；$t$ 统计量 |



**下一章预告。** 第 7 章：矩估计、最大似然、评价标准与区间估计。→ [第 7 章 参数估计](ch7.md)
