"""第 7 章动画."""
import numpy as np
from common import *  # noqa


class C7_ConfidenceInterval(Scene):
    def construct(self):
        title = CT(r"置信区间：重复抽样下的覆盖率", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = Axes(x_range=(0, 21, 5), y_range=(8.5, 11.5, 0.5), x_length=10, y_length=3.8, tips=False).shift(DOWN * 0.15)
        self.play(Create(ax))
        mu = 10
        truth = DashedLine(ax.c2p(0, mu), ax.c2p(21, mu), color=C_HL)
        tlab = CT(r"真参数 $\mu$", 24, C_HL).next_to(ax.c2p(20, mu), UP, buff=0.05)
        self.play(Create(truth), FadeIn(tlab))

        rng = np.random.default_rng(11)
        n, sigma, z = 16, 1.0, 1.96
        intervals = VGroup()
        covers = 0
        for i in range(1, 19):
            sample = rng.normal(mu, sigma, size=n)
            xbar = sample.mean()
            half = z * sigma / np.sqrt(n)
            lo, hi = xbar - half, xbar + half
            col = TEAL if lo <= mu <= hi else RED_C
            if lo <= mu <= hi:
                covers += 1
            line = Line(ax.c2p(i, lo), ax.c2p(i, hi), color=col, stroke_width=4)
            intervals.add(line)
        self.play(LaggedStart(*[Create(L) for L in intervals], lag_ratio=0.08), run_time=2.5)
        note = CT(rf"约 $1-\alpha$ 的区间（青绿）盖住 $\mu$；红色未盖住。本例覆盖 ${covers}/18$", 24).to_edge(DOWN, buff=0.25)
        self.play(FadeIn(note))
        self.wait(1.6)
