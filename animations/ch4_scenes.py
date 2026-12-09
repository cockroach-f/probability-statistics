"""第 4 章动画."""
import numpy as np
from common import *  # noqa


class C4_JointMarginal(Scene):
    def construct(self):
        title = CT(r"联合密度与边缘：把小山沿轴向压扁", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        # 2D heatmap-like using dots for joint uniform on triangle
        axes = Axes(x_range=(0, 1.2, 0.2), y_range=(0, 1.2, 0.2), x_length=4.5, y_length=4.5, tips=False).shift(LEFT * 3 + DOWN * 0.2)
        self.play(Create(axes))
        # fill triangle
        tri = Polygon(axes.c2p(0, 0), axes.c2p(1, 0), axes.c2p(0, 1), color=BLUE, fill_opacity=0.45, stroke_width=2)
        tlab = CT(r"联合：三角区域上均匀", 24).next_to(axes, DOWN, buff=0.15)
        self.play(FadeIn(tri), FadeIn(tlab))

        # marginal bars on the right
        axm = Axes(x_range=(0, 1.2, 0.2), y_range=(0, 2.2, 0.5), x_length=4.5, y_length=3.2, tips=False).shift(RIGHT * 2.8 + DOWN * 0.3)
        self.play(Create(axm))
        marg = axm.plot(lambda x: 2 * (1 - x) if 0 <= x <= 1 else 0, x_range=[0, 1], color=C_HL)
        mlab = CT(r"边缘 $f_X(x)=2(1-x)$", 24, C_HL).next_to(axm, DOWN, buff=0.15)
        self.play(Create(marg), FadeIn(mlab))
        note = CT(r"联合均匀 $\not\Rightarrow$ 边缘均匀，也 $\not\Rightarrow$ 独立", 26, ORANGE).to_edge(DOWN, buff=0.2)
        self.play(FadeIn(note))
        self.wait(1.6)


class C4_Correlation(Scene):
    def construct(self):
        title = CT(r"相关系数 $\rho$：线性相关的强度", 32).to_edge(UP, buff=0.2)
        self.play(Write(title))

        def cloud(rho, shift):
            rng = np.random.default_rng(3 + abs(int(10 * rho)) + (0 if rho >= 0 else 17))
            ax = Axes(x_range=(-2.5, 2.5, 1), y_range=(-2.5, 2.5, 1), x_length=3.6, y_length=3.6, tips=False).shift(shift)
            pts = VGroup()
            for _ in range(80):
                x = rng.normal()
                y = rho * x + np.sqrt(max(1 - rho * rho, 0)) * rng.normal()
                pts.add(Dot(ax.c2p(x, y), radius=0.035, color=TEAL))
            lab = CT(rf"$\rho={rho}$", 26).next_to(ax, DOWN, buff=0.12)
            return VGroup(ax, pts, lab)

        g1 = cloud(-0.9, LEFT * 4.2 + DOWN * 0.1)
        g2 = cloud(0.0, ORIGIN + DOWN * 0.1)
        g3 = cloud(0.9, RIGHT * 4.2 + DOWN * 0.1)
        self.play(FadeIn(g1), FadeIn(g2), FadeIn(g3))
        note = CT(r"$\rho=0$ 只说“没有线性相关”，仍可能有非线性关系", 26, C_HL).to_edge(DOWN, buff=0.25)
        self.play(FadeIn(note))
        self.wait(1.6)
