"""第 5 章动画."""
import numpy as np
from common import *  # noqa


class C5_LLN(Scene):
    def construct(self):
        title = CT(r"大数定律：频率稳定到概率", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = Axes(x_range=(0, 220, 40), y_range=(0, 1.05, 0.25), x_length=10, y_length=3.6, tips=False).shift(DOWN * 0.15)
        xlab = CT(r"$n$", 24).next_to(ax.x_axis, RIGHT)
        ylab = CT(r"$n_A/n$", 24).next_to(ax.y_axis, UP)
        self.play(Create(ax), FadeIn(xlab), FadeIn(ylab))

        rng = np.random.default_rng(7)
        n_max = 200
        toss = rng.integers(0, 2, size=n_max)
        freq = np.cumsum(toss) / np.arange(1, n_max + 1)
        points = [ax.c2p(i + 1, float(freq[i])) for i in range(n_max)]
        graph = VMobject(color=YELLOW, stroke_width=2.5)
        graph.set_points_as_corners(points)
        half = DashedLine(ax.c2p(0, 0.5), ax.c2p(220, 0.5), color=C_HL)
        hlab = CT(r"$p=1/2$", 24, C_HL).next_to(ax.c2p(200, 0.5), UP, buff=0.08)
        self.play(Create(half), FadeIn(hlab))
        self.play(Create(graph), run_time=3)
        note = CT(r"伯努利大数定律：$n_A/n \xrightarrow{P} p$", 28).to_edge(DOWN, buff=0.25)
        self.play(FadeIn(note))
        self.wait(1.2)


class C5_CLT(Scene):
    def construct(self):
        title = CT(r"中心极限定理：标准化和 → 正态", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        ax = Axes(x_range=(-3.5, 3.5, 1), y_range=(0, 0.5, 0.1), x_length=10, y_length=3.4, tips=False).shift(DOWN * 0.2)
        self.play(Create(ax))

        rng = np.random.default_rng(1)
        n_sum = 12
        samples = rng.integers(1, 7, size=(4000, n_sum)).sum(axis=1)
        mu, var = n_sum * 3.5, n_sum * (35 / 12)
        z = (samples - mu) / np.sqrt(var)
        hist, edges = np.histogram(z, bins=28, range=(-3.5, 3.5), density=True)
        centers = 0.5 * (edges[:-1] + edges[1:])
        width = edges[1] - edges[0]
        bars = VGroup()
        for c, h in zip(centers, hist):
            left = ax.c2p(c - width / 2, 0)
            right = ax.c2p(c + width / 2, 0)
            top = ax.c2p(c, h)
            w = float(np.linalg.norm(right - left))
            hh = float(np.linalg.norm(top - ax.c2p(c, 0)))
            rect = Rectangle(width=w, height=max(hh, 0.01), color=BLUE_C, fill_opacity=0.75, stroke_width=0.5)
            rect.move_to(ax.c2p(c, 0), DOWN)
            bars.add(rect)
        self.play(LaggedStart(*[FadeIn(b) for b in bars], lag_ratio=0.02), run_time=1.5)

        curve = ax.plot(lambda x: np.exp(-x * x / 2) / np.sqrt(2 * np.pi), x_range=[-3.4, 3.4], color=ORANGE)
        clab = CT(r"$N(0,1)$ 密度", 26, ORANGE).to_corner(UR).shift(DOWN * 0.9 + LEFT * 0.3)
        self.play(Create(curve), FadeIn(clab))
        note = CT(r"12 枚骰子点数和（标准化）的直方图", 26).to_edge(DOWN, buff=0.25)
        self.play(FadeIn(note))
        self.wait(1.4)
