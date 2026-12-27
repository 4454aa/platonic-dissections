# 较大的内含正四面体必须分别靠近四个顶点

**引理。** 正四面体 $T'$ 包含于正四面体 $T$ 中，棱长比 $s>9/13$。则可唯一地将 $T'$ 的四个顶点编号为 $y_0,\ldots,y_3$，使每个 $y_i$ 的第 $i$ 个母体重心坐标至少为 $s$。若某个编号恰好取等，两个正四面体对应面的有向法线相同。

此外，在该编号下，将 $T$ 送到 $T'$ 的相似变换的正交部分是保向旋转，转角 $\theta$ 满足
$$
                 1-\cos\theta\le \frac{9(1-s)^2}{8s^2}.           \tag{1}
$$

该结论适用于[四原像七等分](four_edges.md)的每个位置，那里 $s\ge3/4$。因此所有七个位置的凸包在每个母体角部 $\{x_i\ge s\}$ 都有一个顶点，且这些顶点属于实际各份。对法线不一致的编号，相应顶点必在 $\{x_i>s\}$ 内。

## 1. 选出唯一编号

以 $T'$ 的四个重心坐标列向量组成矩阵 $Y$。可写成
$$
 Y=s A+t{\bf1}^\top,\quad A^\top A=I,\quad A{\bf1}={\bf1},\quad
 {\bf1}^\top t=1-s .
$$
这是将重心坐标差空间上的正交部分扩充为固定 $\mathbf1$ 的四维正交矩阵。记 $A$ 的第 $i$ 行最小值为 $-\epsilon_i$，最大值为 $M_i$。每行和与平方和都为 1，故 $\epsilon_i\ge0$。由 $Y$ 非负，
$$
 t_i\ge s\epsilon_i,\qquad E=\sum_i\epsilon_i\le(1-s)/s<4/9 .
$$
对该行各项 $x$ 累加 $(M_i-x)(x+\epsilon_i)\ge0$，得到
$$
           M_i\ge \frac{1+\epsilon_i}{1+4\epsilon_i}>\frac12,\qquad
           M_i+\epsilon_i\ge \frac{\sqrt3}{2}.
$$
后一式由对右侧分式加 $\epsilon_i$ 后求最小值得到。任意两行的最大值不能出现在同一列，否则由该列之和为 1 可得 $E\ge M_i+\epsilon_i+M_j+\epsilon_j-1\ge\sqrt3-1$，矛盾。于是每行最大值唯一且列互异。重排四个小顶点使最大值都在对角线。

## 2. 每个最大值的亏损

记 $w_i=1-M_i$，$W=\sum_i w_i$，$w=\max_i w_i<1/2$。因 $\operatorname{tr} A>2$，$A$ 在三维差空间中保向，否则该限制的迹至多为 1。故为旋转。令 $P$ 是该旋转平面上的正交投影，恒等时任选差空间内的二维平面。则
$$
     I-\tfrac12(A+A^\top)=(1-\cos\theta)P,\qquad
     w_i\le \tfrac34(1-\cos\theta)=\tfrac38 W .
$$
这里用了坐标单位向量在差空间内的投影长度平方为 $3/4$。

第 $i$ 行的三个非对角项之和为 $w_i$，平方和为 $2w_i-w_i^2$。给三项分别加 $\epsilon_i$ 后都非负，所以平方和不超过和的平方。整理得
$$
  w_i\le w_i^2+2w_i\epsilon_i+3\epsilon_i^2,\qquad
  \epsilon_i\ge f(w_i)=\frac{\sqrt{3w_i-2w_i^2}-w_i}{3}.
$$
若 $w=0$ 已得结论。否则 $f(u)/u$ 随 $u>0$ 递减，故
$$
              E\ge \frac{W}{w}f(w)\ge\frac83 f(w).
$$
在 $1/6\le w\le1/2$ 时，$f(w)\ge1/6$，将两边平方即可验证。这与 $E<4/9$ 矛盾。因此 $w<1/6$。在 $0<w_i<1/6$ 时上面的二次不等式强制 $\epsilon_i>w_i$，否则 $w_i\le6w_i^2$。

于是 $Y_{ii}\ge s(M_i+\epsilon_i)\ge s$，取等只能有 $w_i=0$，即第 $i$ 行恰是第 $i$ 个坐标行，对应的有向法线相同。各列之和为 1 且 $s>1/2$，唯一性成立。

最后，由 $w_i<1/6$，
$$
  \frac{f(w_i)}{\sqrt{w_i}}=
  \frac{\sqrt{3-2w_i}-\sqrt{w_i}}3\ge\frac1{\sqrt6}
  \qquad(w_i>0).
$$
因此 $E\ge\sum_i\sqrt{w_i/6}\ge W/\sqrt{6w}\ge(2/3)\sqrt W$。代入 $W=2(1-\cos\theta)$ 及 $E\le(1-s)/s$ 即得 (1)。
