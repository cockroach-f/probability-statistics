"""第 2 章动画."""
import numpy as np
from math import comb, exp, factorial
from common import *  # noqa

try:
    from scipy.stats import binom, poisson
except Exception:
    binom = poisson = None


class C2_CDF_PDF(Scene):
    def construct(self):
        title = CT(r"分布函数 $F$ 与密度 $f$：面积才是概率", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = axes2d((-0.5, 4.5, 1), (-0.1, 1.1, 0.2), x_length=6.8, y_length=3.2).shift(DOWN * 0.35)
        self.play(Create(ax))

        f = ax.plot(lambda x: np.exp(-x) if x >= 0 else 0, x_range=[0, 4.2], color=C_PDF)
        F = ax.plot(lambda x: (1 - np.exp(-x)) if x >= 0 else 0, x_range=[0, 4.2], color=C_CDF)
        fl = CT(r"$f(x)=\mathrm{e}^{-x}$", 26, C_PDF).next_to(ax.c2p(1.2, 0.55), RIGHT)
        Fl = CT(r"$F(x)=1-\mathrm{e}^{-x}$", 26, C_CDF).next_to(ax.c2p(2.5, 0.85), RIGHT)
        self.play(Create(f), FadeIn(fl))
        self.wait(0.4)
        self.play(Create(F), FadeIn(Fl))

        area = ax.get_area(f, x_range=(1, 2), color=C_HL, opacity=0.5)
        brace = CT(r"$P\{1<X\le 2\}=\int_1^2 f=F(2)-F(1)$", 26, C_HL).to_edge(DOWN, buff=0.25)
        self.play(FadeIn(area), FadeIn(brace))
        self.wait(1.6)


class C2_BinomialPoisson(Scene):
    def construct(self):
        title = CT(r"二项分布与泊松分布的形状", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = Axes(x_range=(-0.5, 16, 2), y_range=(0, 0.35, 0.1), x_length=10, y_length=3.6, tips=False).shift(DOWN * 0.2)
        self.play(Create(ax))

        n, p = 12, 0.3
        bars_b = VGroup()
        for k in range(0, 13):
            if binom is not None:
                pk = float(binom.pmf(k, n, p))
            else:
                pk = comb(n, k) * (p ** k) * ((1 - p) ** (n - k))
            bar = Rectangle(width=0.45, height=max(pk * 10, 0.01), color=YELLOW, fill_opacity=0.75, stroke_width=1)
            bar.move_to(ax.c2p(k, 0), DOWN)
            bars_b.add(bar)
        lab1 = CT(r"$B(12,0.3)$", 26, YELLOW).to_corner(UL).shift(DOWN * 0.8 + RIGHT * 0.2)
        self.play(LaggedStart(*[GrowFromEdge(b, DOWN) for b in bars_b], lag_ratio=0.05), FadeIn(lab1))
        self.wait(0.8)

        lam = 3.6
        dots = VGroup()
        for k in range(0, 13):
            if poisson is not None:
                pk = float(poisson.pmf(k, lam))
            else:
                pk = exp(-lam) * lam ** k / factorial(k)
            dots.add(Dot(ax.c2p(k, pk), color=TEAL, radius=0.07))
        lab2 = CT(r"泊松 $P(3.6)$ 点", 26, TEAL).next_to(lab1, DOWN, aligned_edge=LEFT)
        self.play(FadeIn(dots), FadeIn(lab2))
        note = CT(r"$n$ 大 $p$ 小且 $\lambda=np$ 时，二项 $\approx$ 泊松", 26, C_HL).to_edge(DOWN, buff=0.3)
        self.play(FadeIn(note))
        self.wait(1.5)


class C2_Normal(Scene):
    def construct(self):
        title = CT(r"正态分布：$1\sigma,2\sigma,3\sigma$ 原则", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = Axes(x_range=(-4, 4, 1), y_range=(0, 0.45, 0.1), x_length=10, y_length=3.4, tips=False).shift(DOWN * 0.15)
        self.play(Create(ax))
        curve = ax.plot(lambda x: np.exp(-x * x / 2) / np.sqrt(2 * np.pi), x_range=[-4, 4], color=C_PDF)
        self.play(Create(curve))

        def shade(a, b, color, op=0.4):
            return ax.get_area(curve, x_range=(a, b), color=color, opacity=op)

        a1 = shade(-1, 1, BLUE, 0.45)
        t1 = CT(r"$68\%$", 24, BLUE).next_to(ax.c2p(0, 0.2), UP, buff=0.05)
        self.play(FadeIn(a1), FadeIn(t1))
        self.wait(0.5)
        a2 = shade(-2, -1, TEAL, 0.35)
        a2b = shade(1, 2, TEAL, 0.35)
        t2 = CT(r"$95\%$（$\pm 2\sigma$）", 24, TEAL).to_edge(DOWN, buff=0.55).shift(LEFT * 2)
        self.play(FadeIn(a2), FadeIn(a2b), FadeIn(t2))
        a3 = shade(-3, -2, ORANGE, 0.3)
        a3b = shade(2, 3, ORANGE, 0.3)
        t3 = CT(r"$99.7\%$（$\pm 3\sigma$）", 24, ORANGE).to_edge(DOWN, buff=0.55).shift(RIGHT * 2.5)
        self.play(FadeIn(a3), FadeIn(a3b), FadeIn(t3))
        self.wait(1.5)
