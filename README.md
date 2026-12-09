# 概率论与数理统计从零到精通

《概率论与数理统计》讲义。覆盖第 1–5 章概率论与第 6–7 章数理统计初步：随机事件与概率、随机变量及其分布、数字特征、多维随机变量、大数定律与中心极限定理、总体与样本及抽样分布、参数估计。每章有直觉讲解、定义与定理、手算例题、易错点、知识点归纳总结、练习题（答案可折叠），关键处嵌入 manim 动画。

**在线阅读：** <https://cockroach-f.github.io/probability-statistics/>

姊妹站点：[复变函数](https://cockroach-f.github.io/complex-functions/) · [电磁场与电磁波](https://cockroach-f.github.io/em-fields-waves/) · [量子力学](https://cockroach-f.github.io/quantum-mechanics/) · [ISAR 文献带读](https://cockroach-f.github.io/isar-tutorial/)

## 进度

- [x] 第 1 章 随机事件与概率
- [x] 第 2 章 随机变量及其分布
- [x] 第 3 章 随机变量的数字特征
- [x] 第 4 章 多维随机变量及其分布
- [x] 第 5 章 大数定律与中心极限定理
- [x] 第 6 章 数理统计的基本概念
- [x] 第 7 章 参数估计
- [x] 全课程总结、公式速查
- [ ] 第 8 章 假设检验（课件有，本站未收录）
- [ ] 第 9 章 方差分析与回归分析（课件有，本站未收录）

## 本地预览

```bash
pip install -r requirements.txt
mkdocs serve
```

## 重新渲染动画

```bash
tools/render_videos.sh
tools/render_videos.sh ch2_scenes.py C2_Normal
```

依赖 Manim Community、ffmpeg、TeX（xelatex + ctex）。
