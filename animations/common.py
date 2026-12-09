"""Shared helpers for 概率论与数理统计 manim scenes (Manim Community + LaTeX)."""
from manim import *  # noqa: F401,F403

C_A = YELLOW
C_B = TEAL
C_HL = ORANGE
C_PDF = BLUE_C
C_CDF = RED_C
C_EMP = PURPLE_B

CTEX = TexTemplate(tex_compiler="xelatex", output_format=".xdv")
CTEX.add_to_preamble(r"\usepackage[UTF8]{ctex}" "\n" r"\usepackage{amsmath,amssymb}")
CTEX.add_to_preamble(r"\setlength{\textwidth}{60cm}\setlength{\hsize}{60cm}\setlength{\linewidth}{60cm}")


def MT(tex: str, size: int = 32, color=WHITE, **kw) -> MathTex:
    return MathTex(tex, font_size=size, color=color, **kw)


def CT(tex: str, size: int = 30, color=WHITE, **kw) -> Tex:
    return Tex(tex, tex_template=CTEX, font_size=size, color=color, **kw)


T = CT


def panel(*lines, size=28, buff=0.22, color=WHITE):
    mobs = [CT(l, size, color) if isinstance(l, str) else l for l in lines]
    return VGroup(*mobs).arrange(DOWN, aligned_edge=LEFT, buff=buff)


def boxed(m, color=GREY_D):
    r = SurroundingRectangle(m, color=color, buff=0.2, corner_radius=0.1)
    r.set_fill(BLACK, opacity=0.75)
    return VGroup(r, m)


def title_bar(s: str, size=34):
    t = CT(s, size).to_edge(UP, buff=0.22)
    bg = BackgroundRectangle(t, fill_opacity=0.85, buff=0.08)
    return VGroup(bg, t)


def axes2d(x_range=(-0.5, 5.5, 1), y_range=(-0.2, 1.2, 0.2), x_length=6.5, y_length=3.8, **kw):
    return Axes(
        x_range=list(x_range),
        y_range=list(y_range),
        x_length=x_length,
        y_length=y_length,
        tips=False,
        axis_config={"stroke_width": 2, "include_numbers": False},
        **kw,
    )
