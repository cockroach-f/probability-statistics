"""第 1 章动画."""
import numpy as np
from common import *  # noqa


class C1_EventOps(Scene):
    def construct(self):
        title = CT(r"样本空间上的事件运算", 34).to_edge(UP, buff=0.25)
        self.play(Write(title))

        omega = RoundedRectangle(width=6.2, height=4.0, corner_radius=0.15, color=GREY_B).shift(LEFT * 1.8 + DOWN * 0.2)
        olab = CT(r"$\Omega$", 28, GREY_B).next_to(omega, UL, buff=0.1).shift(RIGHT * 0.3 + DOWN * 0.3)
        A = Circle(radius=1.15, color=C_A, fill_opacity=0.35).move_to(omega.get_center() + LEFT * 0.85 + UP * 0.15)
        B = Circle(radius=1.15, color=C_B, fill_opacity=0.35).move_to(omega.get_center() + RIGHT * 0.85 + UP * 0.15)
        Al = CT(r"$A$", 30, C_A).move_to(A.get_center() + LEFT * 0.35)
        Bl = CT(r"$B$", 30, C_B).move_to(B.get_center() + RIGHT * 0.35)
        self.play(Create(omega), FadeIn(olab), FadeIn(A), FadeIn(B), FadeIn(Al), FadeIn(Bl))

        panel1 = panel(
            CT(r"并 $A\cup B$：至少一个发生", 26),
            CT(r"交 $AB$：同时发生", 26),
            CT(r"差 $A-B$：$A$ 发生 $B$ 不发生", 26),
            CT(r"对立 $\overline{A}=\Omega-A$", 26),
            CT(r"互不相容：$AB=\varnothing$", 26, C_HL),
        ).to_edge(RIGHT, buff=0.25).shift(DOWN * 0.15)
        self.play(FadeIn(panel1, shift=LEFT * 0.2))
        self.wait(0.6)

        # highlight intersection
        inter = Intersection(A, B, color=C_HL, fill_opacity=0.7, stroke_width=0)
        note = CT(r"橙色：交事件 $AB$", 26, C_HL).next_to(omega, DOWN, buff=0.25)
        self.play(FadeIn(inter), FadeIn(note))
        self.wait(1.2)
        self.play(FadeOut(inter), FadeOut(note))

        # disjoint
        A2 = Circle(radius=0.9, color=C_A, fill_opacity=0.35).move_to(omega.get_center() + LEFT * 1.4)
        B2 = Circle(radius=0.9, color=C_B, fill_opacity=0.35).move_to(omega.get_center() + RIGHT * 1.4)
        self.play(Transform(A, A2), Transform(B, B2), Al.animate.move_to(A2.get_center()), Bl.animate.move_to(B2.get_center()))
        note2 = CT(r"互不相容：$A$ 与 $B$ 无重叠", 26, C_HL).next_to(omega, DOWN, buff=0.25)
        self.play(FadeIn(note2))
        self.wait(1.5)


class C1_Bayes(Scene):
    def construct(self):
        title = CT(r"全概率与贝叶斯：原因 $\leftrightarrow$ 结果", 32).to_edge(UP, buff=0.22)
        self.play(Write(title))

        # prior bars
        priors = [0.15, 0.80, 0.05]
        likes = [0.02, 0.01, 0.03]
        names = [r"厂1", r"厂2", r"厂3"]
        colors = [RED_C, TEAL, ORANGE]
        bars = VGroup()
        for i, (p, c, n) in enumerate(zip(priors, colors, names)):
            rect = Rectangle(width=1.2, height=p * 3.5, color=c, fill_opacity=0.7).move_to(LEFT * 4.5 + RIGHT * i * 1.6 + DOWN * (1.6 - p * 1.75))
            lab = CT(n + rf"\\ $P(A_{i+1})={p}$", 22).next_to(rect, DOWN, buff=0.12)
            bars.add(VGroup(rect, lab))
        prior_title = CT(r"先验份额", 28).next_to(bars, UP, buff=0.2)
        self.play(FadeIn(prior_title), LaggedStart(*[FadeIn(b) for b in bars], lag_ratio=0.2))

        arrow = Arrow(LEFT * 1.8, RIGHT * 0.2, color=GREY_B)
        mid = CT(r"$\times$ 次品率\\ 全概率", 24).next_to(arrow, UP, buff=0.1)
        self.play(GrowArrow(arrow), FadeIn(mid))

        pb = sum(p * l for p, l in zip(priors, likes))
        posts = [(p * l) / pb for p, l in zip(priors, likes)]
        post_bars = VGroup()
        for i, (p, c, n) in enumerate(zip(posts, colors, names)):
            rect = Rectangle(width=1.2, height=p * 3.5, color=c, fill_opacity=0.7).move_to(RIGHT * 2.2 + RIGHT * i * 1.6 + DOWN * (1.6 - p * 1.75))
            lab = CT(n + rf"\\ ${p:.2f}$", 22).next_to(rect, DOWN, buff=0.12)
            post_bars.add(VGroup(rect, lab))
        post_title = CT(r"后验 $P(A_i\mid B)$", 28).next_to(post_bars, UP, buff=0.2)
        self.play(FadeIn(post_title), LaggedStart(*[FadeIn(b) for b in post_bars], lag_ratio=0.2))

        formula = MT(r"P(A_k\mid B)=\frac{P(A_k)P(B\mid A_k)}{\sum_i P(A_i)P(B\mid A_i)}", 28).to_edge(DOWN, buff=0.3)
        box = SurroundingRectangle(formula, color=C_HL, buff=0.12)
        self.play(Write(formula), Create(box))
        note = CT(r"次品率最高的厂3，因份额小，后验反而最小", 24, C_HL).next_to(formula, UP, buff=0.15)
        self.play(FadeIn(note))
        self.wait(1.8)
