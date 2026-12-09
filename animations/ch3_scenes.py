"""第 3 章动画."""
import numpy as np
from common import *  # noqa


class C3_ExpectationVariance(Scene):
    def construct(self):
        title = CT(r"期望 = 重心；方差 = 分散程度", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = Axes(x_range=(-0.5, 6.5, 1), y_range=(0, 0.55, 0.1), x_length=9, y_length=3.2, tips=False).shift(DOWN * 0.25 + LEFT * 0.3)
        self.play(Create(ax))

        # mixture-like density: gamma-ish
        def f(x):
            return (x ** 2) * np.exp(-x) / 2 if x > 0 else 0  # mean = 3

        curve = ax.plot(f, x_range=[0.01, 6.2], color=C_PDF)
        self.play(Create(curve))

        mu = 3.0
        mean_line = DashedLine(ax.c2p(mu, 0), ax.c2p(mu, f(mu) + 0.08), color=C_HL)
        mean_lab = CT(r"$E(X)=\mu$（重心）", 26, C_HL).next_to(ax.c2p(mu, 0.45), UP, buff=0.05)
        self.play(Create(mean_line), FadeIn(mean_lab))

        # show spread arrows
        a1 = Arrow(ax.c2p(mu, 0.15), ax.c2p(1.2, 0.15), color=GREY_B, buff=0.05)
        a2 = Arrow(ax.c2p(mu, 0.15), ax.c2p(5.0, 0.15), color=GREY_B, buff=0.05)
        var_lab = CT(r"$D(X)=E[(X-\mu)^2]$ 越大曲线越“胖”", 26).to_edge(DOWN, buff=0.3)
        self.play(GrowArrow(a1), GrowArrow(a2), FadeIn(var_lab))
        self.wait(1.5)
