# 正多面体的全等分割

[查询任意份数](https://platonic-dissections.zhangyingqi-150.chatgpt.site/) · [四面体截面](https://platonic-dissections.zhangyingqi-150.chatgpt.site/t16.html) · [八面体演示](https://platonic-dissections.zhangyingqi-150.chatgpt.site/octahedron.html) · [43 种有限实例](CATALOG.md) · [1 至 120 份总表](份数表.csv) · [未决问题](问题清单.md) · [在先工作](PRIOR-ART.md) · [复核](REPRODUCE.md) · [下载](https://github.com/yingqi-z20/platonic-dissections/releases/tag/v0.2.0) · [English](ENGLISH.md)

**一个实心正八面体能分成 27 个全等的部分，每一份的内部都路径连通，只用旋转和平移就能重合。** 另有允许镜像的 51 份构造。对正四面体，新版给出了 16 份内部路径连通的构造，五等分仍未解决。

这是多次 Codex 辅助研究的公开稿，供复核和更正。**未经同行评议或形式化证明，不主张优先权。** [超理论坛第 6 楼](https://chaoli.club/index.php/12478)曾提及两种立体的非平凡等分，未列出份数，尚无法判定与本项目的重合程度。方法来源和逐项对照见[原创性核查](PRIOR-ART.md)。

## v0.2.0 的主要变化

| 题目 | 现在能说什么 | 证据与范围 |
|---|---|---|
| [正八面体 27 份](connected/O27.md) | 27 个放置全保向。九套分星表配合分带，使内部路径连通 | [数据](connected/O27.json) · [逆向检查](audit/oct_inverse.py)从实际胞体顶点重建 50,859 个共享面，23,099 个胞体连成一片 |
| [正八面体 51 份](octa5/正八面体五十一等分.md) | 27 个保向、24 个反向放置 | [全表](octa5/octa51.json)覆盖 3,771,552 个目标小室，各一次。第 4 节排除**这组放置**的内部连通性 |
| [正四面体 16 份](connected/T16.md) | 从原来的沿棱连通加强到内部路径连通，8 个保向、8 个反向放置 | [逐层观察](https://platonic-dissections.zhangyingqi-150.chatgpt.site/t16.html) · [三维坐标](connected/examples/T16.json) · [独立几何检查](audit/coordinates.py)直接核对每份 3,096 个凸块、正面积接触和整体有向边界 |
| [正八面体的两组放置](octa5/两组奇数排除.md) | 在相对朝向为母体对称、中心恰有两个原像时，至少 5 的奇数份恰为 **5、7、9、11、15、21、27、51** | 新增 [13 的排除](octa5/pairs13/README.md)和 27、51 的构造。一般的 13 份仍未决 |
| 正十二面体与正二十面体 | [D32](golden/d32.md)、[D50](smallgold/D50.md)、[I14](golden/i14.md) 和 [I 的全部六倍数](smallgold/I6.md)有构造稿。D50 和 I14 保向 | 只复算了局部模板、代数条件和部分接合。全局铺法依赖手证，未要求连通，未计入 43 种有限实例 |
| [正四面体的交叉格子](connected/grid-family.md) | 32、64 与所有不小于 80 的八倍数均有内部路径连通构造稿，允许镜像 | 与六倍数、四倍奇数及基本例合用，四倍数中尚缺 40、56 的内部连通性 |

**两种计数。** [有限实例表](CATALOG.md)只数有完整数据和重建规则的四面体、八面体实例。[上一版](https://github.com/yingqi-z20/platonic-dissections/releases/tag/v0.1.0)的 41 种增为 **43 种**，新增 O27、O51。83 条构造记录按母体与份数去重，22 种做到内部路径连通，其中 21 种同时保向。T16 增强了性质，只计一次。

[五种立体的总表](份数表.csv)还纳入基础构造和一般证明稿。每种查 1 至 120 份，在 600 个组合中收录 **296** 项，原为 285 项。新增 O27、O51、D32、D50、I14、I42、I54、I66、I78、I102、I114。I42 另有[独立构造](smallgold/I42.md)。126 项超出下表的基础构造范围。以上均为本项目覆盖数，不能用来计算首创数或已解决问题的比例。

## 问题与约定

给定实心正多面体 $P$ 和正整数 $k$，求有限个满维闭凸多面体的并 $Q$ 和 $k$ 个欧氏等距 $g_i$，满足

$$
P=\bigcup_{i=1}^k g_iQ,\qquad
\operatorname{int}(g_iQ)\cap\operatorname{int}(g_jQ)=\varnothing\quad(i\ne j).
$$

每份的所有凸块都随同一个等距变换一起移动。允许共享边界、镜像和不连通。**保向**只用旋转和平移。**闭集路径连通**允许经过棱和顶点。**内部路径连通**要求内点之间能通过全程位于内部的路径相连。没有要求各份凸、与母体相似、同胚于球或可无碰撞拆出。

## 覆盖范围

$n$ 表示任意正整数。基础构造包括对称群阶的所有约数，正方体再用平行分层覆盖所有份数。各行允许重合。未列入的份数不代表无解。

| 母体 | 基础构造 | 无穷族 | 其他构造 | 1 至 120 份 |
|---|---|---|---|---:|
| T 正四面体 | 24 的约数 | [四倍数](unbounded/INDEX.md)、[六倍数](general/connected-6k.md) | [7](tetra7/README.md)、[9、15](connected/README.md)、[10、14](certificates/README.md) | 48 |
| C 正方体 | 任意正整数 | 平行分层 | 均保向且内部路径连通 | 120 |
| O 正八面体 | 48 的约数 | [四倍数](general/connected-4k-O.md)、[六倍数](general/connected-6k.md) | [5](five/README.md)、[7、21、51](octa5/README.md)、[9、10、14、15](connected/README.md)、[11](eleven/README.md)、[22](eleven/double.md)、[27](connected/O27.md) | 54 |
| D 正十二面体 | 120 的约数 | [六倍数](smallgold/D6.md)、[十五倍数](golden/fifteen.md) | [16](golden/README.md)、[32](golden/d32.md)、[50](smallgold/D50.md)、[80](golden/proper.md)、[160](golden/star160.md) | 37 |
| I 正二十面体 | 120 的约数 | [六倍数](smallgold/I6.md)、[十五倍数](golden/fifteen.md) | [14](golden/i14.md)、[16](golden/README.md)、[32](golden/i32.md)、[80](golden/proper.md)、[160](golden/star160.md) | 37 |

T、O 的全部 $6n$ 和 O 的全部 $4n$ 可保向且内部路径连通。T 的 [4 倍奇数](unbounded/connected_odd.md)允许反射且内部路径连通。D、I 的 $15n$、[18 份](smallgold/README.md)、[80 份](golden/proper.md)另有保向构造。无穷族需要审查从局部铺法到全局分割和有限多面体性的论证。

### 基础构造为何成立

母体的全对称群 $G$ 分别有 24、48、48、120、120 个元素。若有阶 $k$ 的子群，取一个一般点在该子群下的 $k$ 个轨道点，按距离最近作闭 Voronoi 区域并与母体相交，即得全等的凸区域。若有指数 $k$ 的子群 $H$，取 $G$ 的一个基本室，把 $H$ 的各像合为原型，各左陪集给出一份。后者不要求连通。

T 的群是 $S_4$，O 的群是 $S_4\times C_2$。$S_4$ 有阶 1、2、3、4、6、8、12、24 的子群，其中 8 阶可用保存一组两两配对的置换。O 还可与中心反演作直积。D、I 的旋转群是 $A_5$，全群为 $A_5\times C_2$。$A_5$ 中可取阶 1、2、3、4、5、6、10、12、60 的子群，其中 6 和 10 可取三阶和五阶循环群的正规化子。再取指数、乘中心反演，合起来覆盖 120 的每个约数。C 的平行分层直接给出任意 $k$ 个全等长方体。

## 从两个小实例入手

[正四面体七等分](tetra7/README.md)的原型删去任意一维豪斯多夫零测集仍路径连通。现有放置有[内部连通障碍](connected/T7-obstruction.md)。[正八面体五等分](five/README.md)可保向且内部路径连通。下图链接到三维演示，内含两套不同原型的说明。

[![正八面体五等分交互演示](demo/preview.png)](https://platonic-dissections.zhangyingqi-150.chatgpt.site/octahedron.html)

## 仍需解决的问题

- **T5。** [方向与顶点稿](orientation.md)推出四角各由一份独占，拉回原型得到两个不同的顶点原像，构成唯一直径对。两处顶角的法线系必须不同。新稿分别处理同向时的[三加一](braid/README.md)、[两加二](pairs/global.md)与另一分支的[相配四循环](twins/matched.md)。相对运动生成的群的闭包须包含整个 $\mathrm{SE}(3)$，见[稠密性](arcs/dense.md)。这些必要条件尚未排除全部放置。
- **保向 T7。** [有限朝向群的归约](tetra7/INDEX.md)只剩三加一型。该型连续转角的实验未完成，其他无限取向仍需单独研究。
- **一般可判定性。** [给定凸片数上界时可判定](decidability/bounded.md)，不限定片数时有半判定。新增[离散运动表求解器](decidability/discrete.md)、[实际对称条件](decidability/motion-kernel.md)和[有限商条件](decidability/finite-quotient.md)。关于[正方体 12 份](decidability/cube.md)的不可判定性归约稿额外输入允许区域。普通正方体 12 份直接分层即可。另见[四页 PDF 导读](decidability/output/pdf/正多面体全等等分判定性导读.pdf)和[修订说明](decidability/复核.md)。

**共同轴论证的限制。** 截面积方程退化时，两组平移互为相反数，不能据此推出各平移为零。[四面体对棱轴的定理 K](decidability/tetra-axis.md)沿用首版的配对条件。[十二、二十面体的定理 Z](decidability/golden-axis.md)按更正后的假设收录，未对无向轴的全部偶数份作统一断言。

## 快速核查

在仓库根目录运行，使用 Python 3.10 或更新版本，启用断言。下列命令只需标准库。

~~~sh
python3 -B lookup.py T5 T16 O27 O51 D14 D50 I14 I54
python3 -B lookup.py --check
python3 -B audit/coordinates.py
python3 -B audit/oct_inverse.py
python3 -B decidability/verify.py --local
~~~

[复核指南](REPRODUCE.md)列出程序、证据范围和依赖。[独立检查](audit/README.md)解释如何只用三维坐标检查覆盖。欢迎在 [Issues](https://github.com/yingqi-z20/platonic-dissections/issues) 提供带日期的更早来源、可重建的构造或反例。引用时请注明版本号、母体、份数和所用的假设。
