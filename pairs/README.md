# 正四面体五等分的双原像研究

设四个母体顶点在同一原型中来自两个不同的点 $A,B$。由[顶点原像限制](../tetra5/vertices.md)与[共享顶点排除](../tetra5/shared.md)，顶点可按 $2+2$ 或 $3+1$ 分配。第五份不含母体顶点。这里允许每份不连通、反射、边界重合，采用有限个闭三维多面体之并、内部两两不交的模型。

**当四个占角位置之间的相对正交变换保持母体四条无向面法线组成的集合时，$2+2$ 已全部排除。** 第五份的方向任意。完整证明从[主定理](global.md)开始。[分类](forced.md)将 99 个代表缩至 3 个，[局部方向](near.md)与[全局方向](global.md)借助[角部与对称条件](orbit.md)排除余下三行。

结合[同向三加一](../braid/README.md)与[四个顶点来自同一点](../tetra5/four.md)的结果，可知任何可能的五等分都必须有两个不同的顶点原像，并且四个占角位置之间至少有一个相对正交变换不保持上述集合。本目录没有排除全部这种情形。下列证明未经过同行评议或证明助手形式化。

**尚未解决的非同向情形**可从[非正规克莱因四元群](v4/README.md)开始。这一支有新的镜面不动点排除和角部限制。各项验证状态和续研入口见[收尾记录](status.md)。

## 已证明的结论

| 适用范围 | 结论与证明 |
|---|---|
| 任意方向，双原像的两种分配 | **共同直径与母体棱长 1 之间有一致的正距离**，见[一般直径上界](gap.md)。用到[循环三份的反射极限](cyclic-limit.md)。没有给出距离的具体值。 |
| 任意方向，甚至仅要求可测与几乎处处覆盖 | 若直径 $d$ 趋于母体棱长 1，则五个位置到各自母体对称的距离都是 $O(1-d)$。见[球帽计数](rigid.md)。 |
| 任意方向，重复原像 | 重复顶点迫使相应份包含一个定量角部，见[角部引理](mandatory.md)。 |
| 任意方向，直径趋于 1 | 面心的平移方程与顶点的反向平移方程相互约束。若行列式非零，两个方向的逐项除法都必须满足阶梯高度在单位区间内，见[互逆平移方程](profiles.md)。 |
| 四占角位置之间保持无向面法线集合 | 这四份的方向符号相同，见[符号限制](signs.md)。第五份可任意摆放。 |
| 同向 $2+2$ | **全排除**。见[主定理](global.md)。其中[分类定理](forced.md)排除 96 行，余下三行在任一置换 $1/8192$ 邻域内用[定量间隔](near.md)排除，其余方向由[几何条件](orbit.md)和[全角度核验](global.md)排除。 |
| 同向双原像的中间结论 | 第五份至多在三个面上接触正面积，至多在两条共端点的棱上接触正长度，见[几何限制](geometry.md)。把母体和原型的同向紧包小四面体的边长差归一为 1 时，母体边长 $m$ 一致大于 3，见[中心倒置四面体](central.md)。 |
| 同向双原像的中间结论 | 按第五份位置放置的紧包小四面体一定伸出母体，见[内含排除](inside.md)。 |
| 同向 $2+2$ | 原型只能包含小四面体的两个指定角，另两个顶点必须全部缺失，见[三顶点排除](three.md)。 |
| 同向 $2+2$ | [独立的直径上界证明](aligned-gap.md)还给出强制对和角部接触条件。结合下界，可行直径只剩 $(2/3,1)$ 的某个闭子区间。 |
| 同向 $2+2$ | 分成两对互相指向的位置，或一对互相指向的位置来自不同原像，都不可能。见[互指棱](reciprocal.md)，其中第 1 条还适用于 $3+1$。 |
| 同向 $2+2$ | 两个强制对不能有相同的第一下标，见[两条强制棱](same.md)。 |
| 同向 $2+2$，且两对分别由同一个母体半转互换 | 完全排除，见[公共半转](common.md)。 |
| 非同向 $2+2$，占角位置组内搬运为 $(01)$ 及 $(23)$ 或 $(01)(23)$ | [两端分别落在两面垂直镜面](v4/fixed.md)的情形不可能。另有[轨道分类](v4/README.md)、[两个对称部分的直径及体积](v4/split.md)和[交换端点时的第三处接触](v4/third.md)。 |

[四小顶点的早期独立证明](apex.md)被[内含排除](inside.md)覆盖。保留其检验程序供交叉检查，不需要把这一路径当成后续定理的前提。

## 复核入口

在项目根目录运行下列命令。需 Python 3 标准库和支持有符号 128 位整数的 C++17 编译器。第二种同时开启未定义行为检测，需要编译器支持该选项。第三条跳过一般直径上界、强制对分类和最后的全角度核验这三项长检验。后四条各检验一项。

~~~sh
python3 -B pairs/verify.py
python3 -B pairs/verify.py --ubsan
python3 -B pairs/verify.py --quick
python3 -B pairs/verify.py --only gap
python3 -B pairs/verify.py --only forced
python3 -B pairs/verify.py --only near
python3 -B pairs/verify.py --only global
~~~

[总入口](verify.py)顺序执行有限检验，核对标准输出与留存日志。任一命令失败或出现差异都会返回非零状态。临时二进制放在独立临时目录中。最后的全角度核验在标准错误流另列分层统计，节点数可因浮点选行顺序而有差异。它使用项目内的[四元数区间](../hinge/rotation.hpp)、[有理数核验](../hinge/linear.hpp)、[局部误差](../hinge/tight.hpp)和[备用选行](../braid/robust.hpp)，保留相对目录结构即可。复核覆盖本目录中使用整数或布尔运算的有限部分，几何推导和跨目录引用需要另读原文核查。

| 证明 | 程序 | 记录 |
|---|---|---|
| 任意方向的双原像直径上界 | [gap/replay.py](gap/replay.py)、[gap/check.cpp](gap/check.cpp)、[整数证书](gap/lattice.txt) | [gap.log](gap.log) |
| 同向两对的 99 个置换代表分类 | [forced/replay.py](forced/replay.py)、[离散枚举](forced/listing.py)、[有理数区间](forced/check.cpp) | [forced.log](forced.log) |
| 三个剩余代表的定量方向间隔 | [局部推理](residual/local.cpp)、[规则核查](residual/rebuild.hpp)、[分支程序](residual/local.hpp) | [near.log](near.log) |
| 三个剩余代表的全角度核验 | [方向遍历](residual/global.cpp)、[立方体检验](residual/cube.hpp)、[开集推理](residual/path.hpp) | [结论](global.log)、[分层统计](global-stats.log) |
| 三个代表的离散恒等式与留存计数核对 | [交叉核对](residual/audit.py) | [audit.log](audit.log) |
| 非正规四元群下两面垂直镜面的不动点排除 | [有理数区间核查](v4/fixed.py) | [fixed.log](v4/fixed.log) |
| 两个强制对有相同第一下标 | [forced/same.cpp](forced/same.cpp)、[旋转区间](forced/rotation.hpp)、[整数检验](forced/fixed.hpp) | [same.log](same.log) |
| 内含排除 | [inside.py](inside.py) | [inside.log](inside.log) |
| 三顶点排除 | [three.cpp](three.cpp) | [three.log](three.log) |
| 同向两对的直径上界 | [profile_check.py](profile_check.py)、[profile.cpp](profile.cpp) | [profile.log](profile.log) |
| 早期四顶点路径 | [check.py](check.py) | [check.log](check.log) |

## 实验和未决问题

本地 work 子目录为探索性草稿，含浮点搜索、参数采样、未采纳的筛选规则及引用临时文件的代码。它们不参与上面的定理复核，不能作为无解证书。余下的主要问题是去掉四个占角位置的同向条件。当前没有把任何数值观察列作一般定理。
