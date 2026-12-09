# 第 5 章 大数定律与中心极限定理

!!! tip "本章目标"

    1. 会用切比雪夫不等式做概率的上界估计。
    2. 理解切比雪夫大数定律与伯努利大数定律的含义（频率稳定）。
    3. 会用独立同分布中心极限定理（林德伯格–勒维）与棣莫弗–拉普拉斯定理做正态近似。

**本章在全书中的位置。** 第 1 章用频率直观引入概率；本章给出严格极限定理。第 6、7 章的“样本均值 ≈ 总体均值”“样本均值近似正态”都建立在本章之上。

---

## 5.1 切比雪夫不等式

!!! theorem "定理 5.1（切比雪夫不等式）"

    设 $X$ 有期望 $\mu=E(X)$ 与方差 $\sigma^2=D(X)<\infty$。则对任意 $\varepsilon>0$，

    $$P\bigl\{|X-\mu|\ge\varepsilon\bigr\}\le\dfrac{\sigma^2}{\varepsilon^2},$$

    或等价地 $P\{|X-\mu|<\varepsilon\}\ge 1-\sigma^2/\varepsilon^2$。

!!! proof "证明思路"

    $$D(X)=E[(X-\mu)^2]\ge\int_{|x-\mu|\ge\varepsilon}(x-\mu)^2 f\ge\varepsilon^2 P\{|X-\mu|\ge\varepsilon\}.$$

    （离散情形把积分换成求和。）

!!! info "直觉"

    方差越小、$\varepsilon$ 越大，偏离中心超过 $\varepsilon$ 的概率上界就越小。切比雪夫**不要求**具体分布类型，因此上界往往比较松，但通用。

!!! example "例题 5.1"

    设 $E(X)=0$，$D(X)=1$。用切比雪夫估计 $P\{|X|\ge 2\}$。

    **解。** $P\{|X|\ge 2\}\le 1/4$。若还知道 $X\sim N(0,1)$，真值约 $0.0456$，可见不等式偏保守。

---

## 5.2 大数定律

!!! definition "定义 5.1（依概率收敛）"

    若对任意 $\varepsilon>0$，$\lim_{n\to\infty}P\{|Y_n-Y|\ge\varepsilon\}=0$，则称 $Y_n$ **依概率收敛**于 $Y$，记作 $Y_n\xrightarrow{P}Y$。

!!! theorem "定理 5.2（切比雪夫大数定律）"

    设 $X_1,X_2,\ldots$ 两两不相关（因而方差可加），$D(X_i)\le C<\infty$，则

    $$\dfrac{1}{n}\sum_{i=1}^n X_i-\dfrac{1}{n}\sum_{i=1}^n E(X_i)\xrightarrow{P}0.$$

    特别地，若独立同分布且方差有限，$E(X_i)=\mu$，则样本均值 $\overline{X}\xrightarrow{P}\mu$。

!!! theorem "定理 5.3（伯努利大数定律）"

    设 $n$ 重伯努利试验中事件 $A$ 出现次数为 $n_A$，$P(A)=p$，则

    $$\dfrac{n_A}{n}\xrightarrow{P}p.$$

    这正是第 1 章“频率稳定性”的数学表述。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C5_LLN.jpg">
<source src="assets/videos/C5_LLN.mp4" type="video/mp4">
</video>
<figcaption>动画 5-1　抛硬币频率 $n_A/n$ 随 $n$ 增大向 $1/2$ 收敛（大数定律）。</figcaption>
</figure>

!!! proof "伯努利大数定律的证明"

    $n_A\sim B(n,p)$，$E(n_A/n)=p$，$D(n_A/n)=p(1-p)/n$。由切比雪夫，

    $$P\bigl\{\lvert n_A/n-p\rvert\ge\varepsilon\bigr\}\le\dfrac{p(1-p)}{n\varepsilon^2}\to 0.$$

---

## 5.3 中心极限定理

大数定律说均值稳定；中心极限定理进一步说：**标准化后的和（或均值）的分布趋向标准正态**。

!!! theorem "定理 5.4（独立同分布中心极限定理）"

    设 $X_1,X_2,\ldots$ i.i.d.，$E(X_i)=\mu$，$D(X_i)=\sigma^2\in(0,\infty)$。则

    $$P\left\{\dfrac{\sum_{i=1}^n X_i-n\mu}{\sigma\sqrt{n}}\le x\right\}\to\Phi(x)\quad(n\to\infty).$$

    亦即 $\overline{X}$ 近似服从 $N(\mu,\sigma^2/n)$。

!!! theorem "定理 5.5（棣莫弗–拉普拉斯定理）"

    设 $n_A\sim B(n,p)$（$0<p<1$），则

    $$P\left\{\dfrac{n_A-np}{\sqrt{np(1-p)}}\le x\right\}\to\Phi(x).$$

    这是中心极限定理在 0-1 变量上的特例，常用于二项分布的正态近似。

<figure class="video" markdown>
<video controls preload="metadata" width="100%" poster="assets/posters/C5_CLT.jpg">
<source src="assets/videos/C5_CLT.mp4" type="video/mp4">
</video>
<figcaption>动画 5-2　独立同分布变量部分和的标准化直方图逐渐贴合标准正态密度。</figcaption>
</figure>

!!! example "例题 5.2（保险）"

    某城市 3 万人参加人寿保险，每人每年付 12 元，若死亡赔偿 2000 元。已知死亡率 $0.005$。求保险公司一年利润不少于 4 万元的概率（近似）。

    **解。** 设死亡人数 $X\sim B(n,p)$，$n=30000$，$p=0.005$。利润

    $$W=12n-2000X=360000-2000X.$$

    $W\ge 40000\Leftrightarrow X\le 160$。$E(X)=np=150$，$\sqrt{np(1-p)}=\sqrt{149.25}\approx 12.22$。

    $$P\{X\le 160\}\approx\Phi\!\left(\dfrac{160.5-150}{12.22}\right)\approx\Phi(0.86)\approx 0.805$$

    （用了连续修正 $160.5$；若不用修正则为 $\Phi((160-150)/12.22)\approx\Phi(0.82)$）。

!!! example "例题 5.3（电话分机）"

    200 台分机，每台有 5% 时间要用外线，且独立。欲使“需要外线的分机数不超过外线数”的概率不小于 0.95，至少需多少条外线？

    **解。** $X\sim B(200,0.05)$，$E(X)=10$，$\sigma=\sqrt{9.5}\approx 3.08$。要 $P\{X\le m\}\ge 0.95$，

    $$\Phi\!\left(\dfrac{m+0.5-10}{3.08}\right)\ge 0.95\Rightarrow\dfrac{m+0.5-10}{3.08}\ge 1.645\Rightarrow m\ge 14.57.$$

    故至少 15 条。

!!! example "例题 5.4"

    加法器收到 20 个独立噪声电压 $V_k$，设 $E(V_k)=0$，$D(V_k)=0.01$。求 $\sum V_k$ 的绝对值超过 0.8 的概率近似值。

    **解。** $S=\sum V_k$，$E(S)=0$，$D(S)=0.2$，$\sigma_S=\sqrt{0.2}\approx 0.447$。

    $$P\{|S|>0.8\}\approx 2\bigl(1-\Phi(0.8/0.447)\bigr)\approx 2(1-\Phi(1.79))\approx 0.073.$$

!!! warning "易错点"

    1. 切比雪夫给的是上界，不能当精确值用。
    2. CLT 是**分布近似**，需要 $n$ 足够大；二项近似时 $np$ 与 $n(1-p)$ 都不宜太小。
    3. 标准化时分母是 $\sigma\sqrt{n}$（对总和）或 $\sigma/\sqrt{n}$（对均值），不要弄反。

---

## 本章知识点归纳总结

| 定理 | 结论 | 用途 |
|---|---|---|
| 切比雪夫不等式 | $P\{|X-\mu|\ge\varepsilon\}\le\sigma^2/\varepsilon^2$ | 与分布无关的粗估计 |
| 切比雪夫大数定律 | $\overline{X}\xrightarrow{P}\mu$ | 样本均值稳定 |
| 伯努利大数定律 | 频率 $\xrightarrow{P}$ 概率 | 频率稳定性 |
| 独立同分布 CLT | 标准化和 → $N(0,1)$ | 均值 / 和的近似分布 |
| 棣莫弗–拉普拉斯 | 二项标准化 → $N(0,1)$ | 二项正态近似 |

---

## 练习题

!!! example "练习 1"

    $D(X)=4$。用切比雪夫估计 $P\{|X-E(X)|\ge 6\}$。

??? success "解答"

    $\le 4/36=1/9$。

!!! example "练习 2"

    独立同分布，$E(X_i)=2$，$D(X_i)=1$。估计 $P\{|\overline{X}_{100}-2|\ge 0.5\}$ 的切比雪夫上界，并用 CLT 给正态近似。

??? success "解答"

    切比雪夫：$D(\overline{X})=1/100$，上界 $(1/100)/0.25=0.04$。
    CLT：$P\{|\overline{X}-2|\ge 0.5\}=P\{|Z|\ge 5\}\approx 0$（$0.5/(1/10)=5$）。

!!! example "练习 3"

    用棣莫弗–拉普拉斯近似：掷均匀硬币 100 次，正面次数在 40 到 60 之间的概率。

??? success "解答"

    $np=50$，$\sigma=5$，$P\{40\le X\le 60\}\approx 2\Phi(2)-1\approx 0.9545$（可用连续修正 $\Phi(2.1)$ 等）。

!!! example "练习 4"

    说明：大数定律保证 $\overline{X}\to\mu$，但并不直接给出 $\overline{X}$ 的近似分布；后者由 CLT 给出。

??? success "解答"

    大数定律是依概率收敛（越来越尖地集中在 $\mu$）；CLT 描述的是放大 $\sqrt{n}$ 倍之后的极限形状为正态。两者层次不同，都需要。

!!! example "练习 5"

    设 $X_i$ i.i.d. 以概率 $1/2$ 取 $\pm 1$。验证 $E(X_i)=0$，$D(X_i)=1$，并写出 $S_n/\sqrt{n}$ 的极限分布。

??? success "解答"

    极限为 $N(0,1)$。

---

**下一章预告。** 进入数理统计：总体、样本、统计量，以及 $\chi^2$、$t$、$F$ 抽样分布。→ [第 6 章 数理统计的基本概念](ch6.md)
