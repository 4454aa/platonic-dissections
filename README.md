# 正多面体的全等分割

[按立体和份数查询](https://platonic-dissections.zhangyingqi-150.chatgpt.site/) · [三维演示](https://platonic-dissections.zhangyingqi-150.chatgpt.site/octahedron.html) · [41 种完整实例](CATALOG.md) · [在先工作与原创性核查](PRIOR-ART.md) · [复核指南](REPRODUCE.md) · [离线下载](https://github.com/yingqi-z20/platonic-dissections/releases) · [English](ENGLISH.md)

**正四面体可以分成 7 个全等的路径连通部分。正八面体可以分成 5 个全等部分，每份的内部都路径连通，而且只需旋转和平移。** 两套构造都有小型数据表，分别见[正四面体七等分](tetra7/README.md)和[正八面体五等分](five/README.md)。正四面体的五等分仍未解决。

本版汇编多次 Codex 研究与计算的成果，供独立审查。**未经同行评议，未作形式化证明，不主张优先权。** 已有作者在[超理论坛第 6 楼](https://chaoli.club/index.php/12478)提及这两种立体的非平凡等分，具体份数和构造尚无法比对。请连同[核查记录](PRIOR-ART.md)阅读。

[![正八面体五等分的交互演示，五种颜色对应同一原型的五个位置](demo/preview.png)](https://platonic-dissections.zhangyingqi-150.chatgpt.site/octahedron.html)

## 问题与约定

给定实心正多面体 $P$ 和正整数 $k$，求一个由有限个满维闭凸多面体组成的并 $Q$ 与 $k$ 个欧氏等距变换 $g_i$，使

$$
P=\bigcup_{i=1}^k g_i Q,\qquad
\operatorname{int}(g_iQ)\cap\operatorname{int}(g_jQ)=\varnothing\quad(i\ne j).
$$

同一份里的所有凸块必须一起移动，不能逐块重新拼装。不同份可以共享边界。默认允许镜像和不连通。“保向”只用旋转和平移。“路径连通”允许路径经过边和顶点。“内部路径连通”要求内部的任意两点可在内部连通。没有要求各份凸、与母体相似，或能无碰撞拆卸。

## 可以从数据完整还原的实例

[按母体和份数去重](CATALOG.md)后共有 **41 种**，其中 20 种有保向且内部路径连通的有限构造。每行均有数据和一套生成规则。下表仅列若干入口，同一份数可以有不同构造。

| 母体 | 份数 | 这套构造保证什么 | 如何核对 |
|---|---:|---|---|
| 正四面体 | [7](tetra7/README.md) | 允许反向。删去任意一维豪斯多夫零测集后仍路径连通。所用的七个位置有[内部连通障碍](connected/T7-obstruction.md) | [原型表](tetra7/t7.hex) · [正向](tetra7/check.py) · [逆向](tetra7/backward.py) |
| 正四面体 | [9、15、18、36、48、60](connected/README.md) | 保向，内部路径连通。15 份的一个原型只用 816 个凸块 | [15 份三维坐标](connected/examples/T15.json) |
| 正八面体 | [5](five/README.md) | 保向，内部路径连通。另有每份 3,196 个完整胞体的[闭集连通版](octa5/正八面体五等分.md) | [8,981 字节种子](five/seed5.z) · [整数核验](five/check.py) |
| 正八面体 | [7、21](octa5/README.md) | 允许反向，闭集路径连通 | [逐室核验](octa5/check.py) |
| 正八面体 | [11](eleven/README.md)、[22](eleven/double.md) | 两者都路径连通。11 份可保向，翻倍用中心反演 | [位表](eleven/sets.z) |
| 正八面体 | [9、10、14、15、18、20、28、30、32、36、72、96、120](connected/README.md) | 保向，内部路径连通 | [96 份三维坐标](connected/examples/O96.json) |

[27 个基础证书](certificates/README.md)和[19 个保向内部连通构造](connected/README.md)有重合。部分原型需要按证明分带才能达到列出的连通性。程序检查有限覆盖和邻接关系，几何结论还要用[分带引理](connected/lemma.md)等论证。

## 从实例到任意大份数

下表记录**证明稿的主张**，$n$ 遍历正整数。程序可检验其中的有限计算。尤其是把局部铺法扩张到任意大区域和保持有限多面体性，需要审读文字证明。

| 母体 | 份数及保证 | 证明路径 |
|---|---|---|
| 正四面体 | 全部 $6n$ 可保向且内部路径连通。全部 $4n$ 允许镜像，$n$ 为奇数时也给出内部路径连通构造 | [实杆铺砌](unbounded/README.md) → [六倍数连通化](general/connected-6k.md) · [八倍数](unbounded/even.md) · [四倍奇数](unbounded/connected_odd.md) |
| 正方体 | 任意 $n$，保向且内部路径连通 | 沿一条棱等距分层，得到全等的长方体。这是基本例子 |
| 正八面体 | 全部 $4n$、$6n$ 可保向且内部路径连通 | [四倍数](general/connected-4k-O.md) · [端部铺法](general/octahedron.md) · [六倍数连通化](general/connected-6k.md) |
| 正十二面体 | 全部 $6n$ 允许镜像，全部 $15n$ 可保向。另有 16、80、160 等实例 | [六倍数](smallgold/D6.md) · [十五倍数](golden/fifteen.md) · [专题目录](golden/README.md) |
| 正二十面体 | 全部 $12n$ 允许镜像，全部 $15n$ 可保向。另有 16、18、32、80、160 等实例 | [十二倍数](golden/i12.md) · [十五倍数](golden/fifteen.md) · [18 份](smallgold/I18.md) · [32 份](golden/i32.md) |

后两种立体未要求连通。另有[两者保向 45 份](fortyfive/README.md)、[保向 80 份](golden/proper.md)、[正十二面体保向 18 份](smallgold/D18.md)。基本域分组已经能实现全对称群阶的每个约数，个别份数属于这种已知情形。

正四面体的任意 $6n$ 构造若经审查成立，就在本文模型下肯定回答了 [2021 年关于无界性的提问](https://math.stackexchange.com/questions/4132085)。[2024 年关于连通部分的提问](https://mathoverflow.net/questions/471611)还点名了 16 和 20 份，可直接检查 [T16](certificates/T16.json)、[T20](certificates/T20.json) 和[分带步骤](certificates/README.md)。这些实例本身不蕴含任意大份数的结论。

## 尚未解决什么

- **正四面体五等分。** 稿件给出[顶点独占](tetra5/shared.md)和[有限方向群排除](arcs/README.md)。若有解，相对运动生成的群的闭包须包含整个 $\mathrm{SE}(3)$，见[稠密性证明](arcs/dense.md)。五个位置仍然只有五个。稠密性讨论的是反复复合与取逆。另见[同原像](tetra5/INDEX.md)、[双原像](pairs/README.md)、[三角部循环](triple/cyclic.md)及[同向两对顶点时的直径上界](pairs/aligned-gap.md)。
- **正四面体七等分能否只用保向放置或做到内部连通。** 现有证书使用反向等距。[保持四条无向面法线的取向](tetra7/oriented.md)以及[含母体旋转群的二十面体旋转群](tetra7/icosa_one.md)都有限制。稿件还排除了[转过 45° 的立方体旋转群](tetra7/twist_pair.md)，并给出[四顶点同源](tetra7/finite_one.md)和[共同轴](decidability/odd-axis.md)的必要条件。
- **给定母体和份数能否总在有限时间内回答。** [有界复杂度版本可判定，一般版本半可判定](decidability/bounded.md)。[额外给定一个允许区域的版本](decidability/free-motions.md)有不可判定性论证。原问题没有这个额外输入。见[判定问题导读](decidability/README.md)。
- [放置形式的限制](unbounded/INDEX.md)、[连通障碍](connected/README.md)和[正八面体奇数筛选](octa5/README.md)均有各自的前提。没有证书或没有匹配条目不能推出不存在。

## 从哪里开始核验

在仓库根目录用 Python 3.10 或更新版本运行，不使用 `-O`。下面三条只需要标准库。

```sh
python3 -B five/check.py
python3 -B tetra7/backward.py
python3 -B reproduce.py examples
```

[复核指南](REPRODUCE.md)列出其他命令、依赖、已复查范围和证据限制。下载后可直接用浏览器打开 [查询页](docs/index.html) 或[单文件演示](docs/octahedron.html)。请用版本号和具体路径引用某条结论，若有更早材料，欢迎在 [Issues](https://github.com/yingqi-z20/platonic-dissections/issues) 提供日期、出处、份数、连通性和具体放置以便复核。
