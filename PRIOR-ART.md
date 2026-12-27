# 在先工作与原创性核查

核查日期为 2026 年 12 月 27 日。范围是[总览](README.md)所定义的实心正多面体、有限多面体并、整份全等。以下区分**同一结论是否已有公开证据、方法从何而来、文字或代码是否有直接重合**。三者分别核查。本文记录检索所见，不能证明全球首创、独立发现或无人已先行投稿。

## 先读这一条

[超理论坛《正多边形能被四等分》第 6 楼](https://chaoli.club/index.php/12478)中，“爱吃鱼的小猪”在标为 12 月 24 日的帖子提到正四面体和正八面体已经得到一些非平凡等分。该楼标有编辑记录，不能从当前页面确定这句话首次出现的时刻。未见份数、连通性、运动表或三维证明。链接指向 [4454aa 的仓库](https://github.com/4454aa/even-sided-regular-polygons-in-eight/tree/58164fb0e1e9445e7ec496ec8349800b1ea84c4a)，查阅了 [12 月 24 日的提交](https://github.com/4454aa/even-sided-regular-polygons-in-eight/commit/589d1316b196fc613b82e5685529969c210163ba)及 [12 月 26 日的提交](https://github.com/4454aa/even-sided-regular-polygons-in-eight/commit/58164fb0e1e9445e7ec496ec8349800b1ea84c4a)。所见主分支公开内容涉及平面多边形。

这条线索使优先权仍有疑问。既不能把它记成对 5、7 或某个特定份数的在先证明，也不能因未找到三维文件便推断两项工作无重合。特别欢迎提供带日期的构造或正文。[同帖第 15 楼](https://chaoli.club/index.php/12478)的正多面体链接指向本仓库，不算独立来源。

## 哪些主张值得进一步核查

| 本版结果 | 最接近的公开材料 | 本次判断 |
|---|---|---|
| 正方体任意份数，其他立体对称群阶的约数 | 平行分层及有限群基本域。正四面体的 8 个经典份数见 [Math Stack Exchange](https://math.stackexchange.com/questions/4132085)。Akiyama、Maehara、Nakamura、Sato 的 [Element number of the Platonic solids](https://doi.org/10.1007/s10711-009-9415-9)（2009 年在线发表，第 4 节图 5）具体给出二、四、八份的逐次平分 | 作为基准，不计新增。即使改用新证书，也不能重新主张这些份数的存在性 |
| [正四面体 7 份](tetra7/README.md)，[9、15 等内部连通实例](connected/README.md)及 [16、20 份](certificates/README.md) | 2021 年的[原问题](https://math.stackexchange.com/questions/4132085)已有四面体与八面体蜂窝的想法。[MathOverflow 2024](https://mathoverflow.net/questions/471611)要求连通，回答包括非正四面体及 Hill 单纯形 | 所查材料没有给出同一正四面体上的这些具体证书。蜂窝思路已有出处。论坛线索仍未消歧 |
| [正八面体 5 份](five/README.md)、[7、11、21 等奇数份](octa5/README.md)、[22 份](eleven/double.md) | 超理论坛第 6 楼，另有平面正六边形的 5、7 份[背景及文献](https://github.com/dtq1997/polygon-dissection) | 未定位到同份数、同实心母体和同连通要求的在先构造。5 份可保向且内部路径连通，值得单独比较。一般的非平凡等分已有在先报告 |
| [正四面体及正八面体的 $6n$](general/connected-6k.md)、[四倍数族](unbounded/INDEX.md) | [Muzika Dizdarević、Timotijević、Živaljević，2025，定理 2.1](https://imi.pmf.kg.ac.rs/kjm/pub/kjom493/kjm_49_3-9.pdf)给出离散四面体三连杆的**有符号**铺砌判据 | 符号关系及该判据带来的必要条件已有在先工作。本版需要额外证明非负、无重叠、边界有限的实铺和三维装配。未找到覆盖整个结论的早期证明，长篇构造待审 |
| [十二面体、二十面体的各族](golden/README.md)及[十二面体的 $6n$](smallgold/D6.md) | [Qian Tang 的二维工作](https://github.com/dtq1997/polygon-dissection/tree/cca097a75c1275f8a2d561c9a6cfe4070d8b05ca)和 [4454aa 手稿](https://github.com/4454aa/even-sided-regular-polygons-in-eight/blob/58164fb0e1e9445e7ec496ec8349800b1ea84c4a/proof/proof.tex) | 奇度边集、半边匹配、边界扩张等方法有明确来源。本版在三维中处理黄金比例坐标、三相位、格板及边界校正。没有查到同等一般性的已发表结果。不能把族中已知对称份数算作新例 |
| [正四面体 5 份的有限取向群排除](arcs/README.md)及[运动群闭包](arcs/dense.md) | Oleksiy Babanskyy 的 [2026 年手稿及主张边界](https://github.com/aconsciousfractal/Congruent-Dissections-of-the-Regular-Tetrahedron/blob/9d29adff0ea51ecf90636515c504f55ef2811d32/PUBLIC_CLAIM_BOUNDARY.md)在凸性和边界角色一致性 BRH 下排除五等分 | BRH 要求原型有固定一组面，每次放置都恰由这些面暴露在母体边界。本版约束相对方向所生成的群，可允许非凸和不连通。两项假设不同，未据此推出一般无解。对方已从现行论证中撤出的旧证明不计入在先定理 |
| [统一网格的限制](tetra7/midpoints.md)和[七等分保向障碍](tetra7/README.md) | Babanskyy 的 [Coxeter 分割](https://github.com/aconsciousfractal/Congruent-Coxeter-pure-partitions-of-the-regular-tetrahedron/tree/378d57f14091a624bc192629c7ed021346ad6dc8)和 [非凸图谱](https://github.com/aconsciousfractal/FCIG-Nonconvex-Coxeter-Pure-Atlas/tree/37218822927b314d6f61fad96e4b253e43c99b79)在固定的 24 个基本室上作分类 | 一般的群作用和精确覆盖已有广泛使用。此处的分母 14 或 21 会引入平移和更细的格点，超出固定 24 室的枚举范围 |
| [有界判定与半可判定](decidability/bounded.md) | [Basu 的实代数几何综述](https://arxiv.org/abs/1409.1534)介绍实闭域有效量词消去 | 这是标准方法的应用。可以核查给定编码与凸片数上界，不能将通用判定原理标为本项目首创 |
| [平移秩](decidability/translation-rank.md)、[有限抵消](decidability/cancellation.md)、[公共不动点](decidability/common-point.md) | [Lev 与 Liu](https://arxiv.org/abs/1804.09920)研究格平移多重铺砌与等分解，提供旗量背景 | 旗量方法有来源。本版给出正多面体、可变取向与具体群条件下的推论。当前检索不足以判定各个引理的优先权 |
| [原型限域的不可判定性](decidability/free-motions.md)和[移动切面](decidability/single-cut.md) | [Demaine 与 Langerman，SoCG 2025](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2025.39)考虑三个给定多边形能否铺平面 | 母体、输入和量词均不同。本版把限制区域作为输入，固定正十二或二十面体和 180 份。只称归约稿，尚需独立核查。一般问题的可判定性仍未解决 |

本版最后补入的[奇数份共同轴](decidability/odd-axis.md)、[近棱方向](tetra5/near-edge.md)、[两对顶点的直径上界](pairs/aligned-gap.md)、[转过 45° 的立方体旋转群](tetra7/twist_pair.md)等是有额外前提的排除或必要条件。已纳入下方的文字和代码抽查，未逐条判定其数学优先权。

### 如何逐项比对

同一个母体和份数可能已有弱版本。若找到更早的闭集路径连通构造，应把存在性归给在先工作，再比较是否能去掉反射、改成内部路径连通或简化数据。若只有示意图，需检查整份是否只用一次等距。等体积、表面拼图、相似小母体、任意分块重拼以及非正四面体都可能看似相关，却回答不同的问题。

两项可直接复算的区别如下。

- [三连杆](unbounded/bounds.md)使用同一尺度 27 的三张离散板。按文献的边长计数，板的尺寸为 27、26、25，在已知模 27 允许类内。[附表](unbounded/k3.json)给出 1,218、1,092、975 根实际杆，检查器逐点核对。算术相容只提供必要条件。
- [分带引理](connected/lemma.md)使用**同一组放置**下的多套原型。在相邻旗四面体两侧交替选择两对边，使所选带在公共面内有正面积交集。这一步关乎内部连通性，不能从体积或闭集在顶点相触得出。

## 检索范围

本次查阅中英文公开网页、Math Stack Exchange、MathOverflow、超理论坛、GitHub 仓库与提交、arXiv 题录与全文检索、所列期刊及会议原文，并用俄语补查正四面体及正八面体的切分。代表检索式如下，平台索引会变化。

- `"regular tetrahedron" "congruent pieces" arbitrary many dissection connected`，`"regular octahedron" "congruent parts"`，结合 five、seven、11、16、20 以及 odd、common axis、rotation group 等。
- `regular dodecahedron regular icosahedron congruent pieces dissection`，`tetrahedron tribones signed tiling 27`，`monohedral tiling common fixed point`。
- `正四面体 全等 七等分`，`正八面体 五等分`，`正多面体 全等等分`，`правильный тетраэдр разрезать на равные части`。
- `tetrahedron dissection congruent`，`octahedron dissection` 及 GitHub 的 `in:readme` 组合。交叉检查相关作者的公开项目，重点阅读各自限定的结论范围。
- `undecidability dissection congruent pieces polygon prescribed isometries`，再核对受限版本的输入和计算模型。

未穷尽非公开通讯、未索引预印本、书刊和其他语种材料。项目内部的二维平行研究也启发了若干判定稿，个别稿件在开头说明来源。其未公开的笔记没有被当作外部先例。没有对每一条辅助不等式或每一个模型筛选分别作全球新颖性检索。

## 文字与代码的有限抽查

[可复算脚本](audit/compare.py)对以下四个固定快照中的 9 份文件做去空白的连续字符匹配，外部文件不随本仓库发布。每份材料单独处理，不跨文件拼接。

| 本地参考目录名 | 固定快照 | 样本 |
|---|---|---|
| `4454aa` | [58164fb0](https://github.com/4454aa/even-sided-regular-polygons-in-eight/tree/58164fb0e1e9445e7ec496ec8349800b1ea84c4a) | `proof/proof.tex`、`proof/sector3.md`、`proof/check8.py`、`decagon/verify.py`、`octagon/verify.py` |
| `dtq1997` | [cca097a7](https://github.com/dtq1997/polygon-dissection/tree/cca097a75c1275f8a2d561c9a6cfe4070d8b05ca) | `README.zh-CN.md` |
| `brh` | [9d29adff](https://github.com/aconsciousfractal/Congruent-Dissections-of-the-Regular-Tetrahedron/tree/9d29adff0ea51ecf90636515c504f55ef2811d32) | `scripts/independent_verifier.py`、`scripts/n5_brh_conditional_certificate.py` |
| `coxeter` | [378d57f1](https://github.com/aconsciousfractal/Congruent-Coxeter-pure-partitions-of-the-regular-tetrahedron/tree/378d57f14091a624bc192629c7ed021346ad6dc8) | `src/tile_cover.py` |

将以上目录放在同一参考目录下，运行 `python3 -B audit/compare.py /path/to/references`。脚本只读取本地文件。本次结果如下。

| 本版样本 | 外部样本 | 连续非空白字符 | 至少命中一次的文件对 |
|---|---:|---:|---:|
| 146 篇研究正文 | 3 篇 | 30 | 0 |
| 148 份计算源码 | 6 份 Python | 64 | 10 |

10 对命中均集中在常规导入语句、主程序入口和禁止关闭断言的提示一带。检查中未见完整算法段落的直接重合。这里的阈值是便于复算的抽查参数。该测试发现不了改写、翻译、相同数学思想或未纳入的来源，也没有验证原始发现过程。**未检出相同段落不能证明原创性。**

[回到研究目录](README.md) · [提交更早来源或更正](https://github.com/yingqi-z20/platonic-dissections/issues)
