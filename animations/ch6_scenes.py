"""第 6 章动画."""
import numpy as np
from common import *  # noqa


class C6_SamplingDist(Scene):
    def construct(self):
        title = CT(r"三大抽样分布：$\chi^2$、$t$、$F$", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = Axes(x_range=(0, 12, 2), y_range=(0, 0.4, 0.1), x_length=5.2, y_length=3.0, tips=False).shift(LEFT * 3.3 + DOWN * 0.3)
        ax2 = Axes(x_range=(-4, 4, 2), y_range=(0, 0.45, 0.1), x_length=5.2, y_length=3.0, tips=False).shift(RIGHT * 3.3 + DOWN * 0.3)
        self.play(Create(ax), Create(ax2))

        # chi-square approx densities for df=2,5,8 via gamma
        def chi2_pdf(x, k):
            if x <= 0:
                return 0
            return (x ** (k / 2 - 1) * np.exp(-x / 2)) / (2 ** (k / 2) * __import__("math").gamma(k / 2))

        colors = [YELLOW, TEAL, ORANGE]
        for k, c in zip([2, 5, 8], colors):
            curve = ax.plot(lambda x, kk=k: chi2_pdf(x, kk), x_range=[0.01, 11.5], color=c)
            self.play(Create(curve), run_time=0.6)
        l1 = CT(r"$\chi^2(2,5,8)$", 24).next_to(ax, DOWN, buff=0.12)

        # t vs normal
        def t_pdf(x, nu):
            return (
                __import__("math").gamma((nu + 1) / 2)
                / (np.sqrt(nu * np.pi) * __import__("math").gamma(nu / 2))
                * (1 + x * x / nu) ** (-(nu + 1) / 2)
            )

        ncurve = ax2.plot(lambda x: np.exp(-x * x / 2) / np.sqrt(2 * np.pi), x_range=[-3.8, 3.8], color=GREY_B)
        tcurve = ax2.plot(lambda x: t_pdf(x, 3), x_range=[-3.8, 3.8], color=RED_C)
        self.play(Create(ncurve), Create(tcurve), FadeIn(l1))
        l2 = CT(r"$t(3)$ 尾更厚；$N(0,1)$ 灰", 22).next_to(ax2, DOWN, buff=0.12)
        self.play(FadeIn(l2))
        note = CT(r"正态样本均值与方差独立 $\Rightarrow$ 构造 $t$", 26, C_HL).to_edge(DOWN, buff=0.22)
        self.play(FadeIn(note))
        self.wait(1.5)
